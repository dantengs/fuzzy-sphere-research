"""Blind variational sampler. No reference code or full Hilbert-space arrays."""
import ctypes as ct
from functools import lru_cache
import resource
import sys
from pathlib import Path
from time import perf_counter, process_time

import numpy as np
from scipy.linalg import eigh

sys.path.insert(0, str(Path(__file__).resolve().parent))
from moments import LINKS, WIDTH, observables

SEEDS = (2067394126, 3797080694)
BLOCKS, DRAWS = 64, 64
TOTAL = len(SEEDS) * BLOCKS


def require(ok, error):
    if not ok:
        raise ArithmeticError(error)


# Residual constraints on orbitals [0,i). Cell bits encode up/down.
def children(i, particles, down, double, orbital_sum):
    for cell in range(4):
        occ = (cell & 1) + (cell >> 1)
        yield (i-1, particles-occ, down-(cell >> 1),
               double-(cell == 3), orbital_sum-(i-1)*occ)


@lru_cache(None)
def ways(i, particles, down, double, orbital_sum):
    up = particles-down
    if (not 0 <= double <= min(down, up) or particles-double > i
            or not 0 <= orbital_sum <= particles*max(i-1, 0)):
        return 0
    if i == 0:
        return int(particles == 0 and orbital_sum == 0)
    return sum(ways(*s) for s in children(i, particles, down, double, orbital_sum))


def unrank(state, rank):
    word = 0
    while state[0]:
        for digit, child in enumerate(children(*state)):
            size = ways(*child)
            if rank < size:
                word = 4*word + digit
                state = child
                break
            rank -= size
        else:
            raise ArithmeticError("rank outside stratum")
    require(rank == 0 and ways(*state) == 1, "bad terminal")
    return word


def strata(n, m):
    return [(n, n, d, a, n*(n-1)//2+m)
            for d in range(n+1) for a in range(min(d, n-d)+1)
            if ways(n, n, d, a, n*(n-1)//2+m)]


def columns(n, c):
    for k in range(int(c >= 2), n//2+1):
        if c not in (0, 3, 6) and 2*k == n:
            continue
        cap = (1 + int(n >= 6) if c < 3 else int(n >= 5) + int(c < 5 and n >= 7))
        if k < 2:
            cap = 0
        for p in range(cap + 1):
            yield k, p, p == 0 or p < cap
    if c == 2:
        for k in range(2, n//2+1):
            yield k, -1, True
            yield k, -2, True


def sample(n, data):
    lib = ct.CDLL(str(Path("local.so").resolve()))
    ptr = np.ctypeslib.ndpointer
    lib.sample_rows.argtypes = [ct.c_int]*5 + [ptr(dtype, ndim, flags="C_CONTIGUOUS")
        for dtype, ndim in ((np.uint32, 2), (np.float64, 3), (np.uint64, 1))]
    lib.sample_rows.restype = ct.c_int
    widths = [len(list(columns(n, i))) for i in range(7)]
    offsets = np.cumsum([0]+widths)
    sections = [slice(lo, hi) for lo,hi in zip(offsets, offsets[1:])]
    for c, width in enumerate(widths):
        data[f"mask{c}"] = np.array([i for i, (_, _, keep) in enumerate(columns(n,c)) if keep])
        for name in ("G", "K", "R"):
            data[f"{name}{c}"] = np.full((TOTAL, width, width), np.nan)
    for i,k in LINKS:
        for op in "AV":
            data[f"{op}{i}{k}"] = np.full((TOTAL, widths[i], widths[k]), np.nan)
    data["completed"] = np.array(0)
    costs = data["costs"] = np.full((2, TOTAL, 2, 2), np.nan)  # M,block,cache,(wall,cpu)
    counts = data["calls"] = np.zeros((2, TOTAL, 2, 4), dtype=np.uint64)
    for m,tag in enumerate(("", "1")):
        layer = strata(n,m)
        sizes = np.array([ways(*s) for s in layer], dtype=np.int64)
        weight = np.repeat(sizes.astype(float)/DRAWS, DRAWS)[:, None]
        data["sizes"+tag] = sizes
        data["words"+tag] = np.zeros((TOTAL,len(layer),DRAWS), dtype=np.uint32)
        sectors = (2,3,4) if m else range(7)
        names = ["B1_",None,"AB1_","VB1_"] if m else ["B","HB","AB","VB"]
        for c in sectors:
            for name in names:
                if name:
                    data[name+str(c)] = np.full((TOTAL,len(layer),widths[c]), np.nan)
        outputs = np.empty((2,4,len(weight),sum(widths)))
        for j,block in enumerate(data["words"+tag]):
            replica,b = divmod(j,BLOCKS)
            for t,state in enumerate(layer):
                _,_,down,d,_ = state
                seq = np.random.SeedSequence([SEEDS[replica],n,m,down,d,b])
                ranks = np.random.Generator(np.random.PCG64DXSM(seq)).integers(
                    sizes[t],size=DRAWS,dtype=np.int64)
                block[t] = [unrank(state,int(r)) for r in ranks]
            for fast in ((0,1) if (j+m)%2 == 0 else (1,0)):
                if j == 0:
                    require(lib.sample_rows(fast,n,m,len(weight),sum(widths),block,
                                            outputs[fast],np.zeros(4,np.uint64)) == 0,"warmup")
                wall,cpu = perf_counter(),process_time()
                code = lib.sample_rows(fast,n,m,len(weight),sum(widths),block,
                                       outputs[fast],counts[m,j,fast])
                costs[m,j,fast] = perf_counter()-wall,process_time()-cpu
                require(code == 0,"local evaluation")
            require(np.array_equal(outputs[0].view(np.uint64),outputs[1].view(np.uint64))
                    and np.isfinite(outputs[1]).all(),"kernel mismatch")
            rows,hrows,arows,vrows = outputs[1]
            for c in sectors:
                sl = sections[c]
                for name,mat in zip(names,outputs[1]):
                    if name:
                        data[name+str(c)][j] = mat[::DRAWS,sl]
                if not m:
                    x,y = rows[:,sl],hrows[:,sl]
                    for name,a,z in (("G",x,x),("K",x,y),("R",y,y)):
                        g = (a*weight).T @ z
                        data[name+str(c)][j] = (g+g.T)/2
            for i,k in LINKS:
                if (i==k) != bool(m):
                    continue
                x,y = sections[i],sections[k]
                for op,mat in (("A",arows),("V",vrows)):
                    data[f"{op}{i}{k}"][j] = ((rows[:,x]*weight).T @ mat[:,y] +
                                               (mat[:,x]*weight).T @ rows[:,y])/2
            if m:
                data["completed"][()] = j+1
    data["dp_entries"] = ways.cache_info().currsize


def roots(g, k, limits):
    scale = np.sqrt(g.diagonal())
    require((scale > 0).all(), "null column")
    norm = scale[:, None]*scale[None, :]
    a, h = g/norm, k/norm
    metric = np.linalg.eigvalsh(a)
    ratio = metric[0]/metric[-1]
    limits[0] = min(limits[0], ratio)
    require(ratio > 1e-10, "metric rank")
    r = np.linalg.inv(np.linalg.cholesky(a))
    h0 = r @ h @ r.T
    h0 = (h0+h0.T)/2
    e, y = eigh(h0,driver="evd")
    limits[2] = max(limits[2],np.linalg.norm(h0 @ y-y*e,axis=0).max())
    require(limits[2] <= 5e-10,"projected eigensolver")
    u = r.T @ y
    err = np.linalg.norm(h @ u - (a @ u)*e, axis=0)
    den = (np.linalg.norm(h)+np.abs(e)*np.linalg.norm(a))*np.linalg.norm(u, axis=0)
    residual = np.max(err/np.maximum(den, np.finfo(float).tiny))
    limits[1] = max(limits[1], residual)
    require(residual <= 2e-8 and np.isfinite(e).all(), "residual")
    return e, u / scale[:, None]


def solve(n, data, means):
    result, spectra = [], []
    for shallow in (True, False):
        levels, vectors, ix = [], [], []
        for c, (g, k) in enumerate(means[:7]):
            index = data[f"mask{c}"] if shallow else np.arange(len(g))
            ix.append(index)
            subset = np.ix_(index,index)
            e,u = roots(g[subset],k[subset],data["limits"])
            levels.append(e)
            vectors.append(u)
        moments = {(i,j): np.array([vectors[i].T @ z[np.ix_(ix[i],ix[j])] @ vectors[j]
                                    for z in means[7+2*l:9+2*l]])
                   for l,(i,j) in enumerate(LINKS)}
        # Preserve every ordered root before any conformal diagnostic.
        energy = np.concatenate(levels)
        gap = energy-energy[0]
        h = levels[3][0]-levels[1][0]
        require(h != 0., "zero spacing")
        spectra.extend(np.r_[h,energy,gap,gap/h])
        obs,flags = observables(n,levels,moments)
        if np.any(obs[6:13] <= 0):
            data["nonpositive"][()] += 1
        for name,ok in flags.items():
            data.setdefault("fail_"+name,np.zeros(2,dtype=np.int64))[int(not shallow)] += int(not ok)
        result.extend(obs)
    return np.array(result), np.array(spectra)


def infer(n, data):
    data["limits"] = np.array([1., 0., 0.])
    data["nonpositive"] = np.array(0)
    for j, sl in enumerate([slice(None), slice(BLOCKS), slice(BLOCKS, TOTAL)]):
        # Axis order: blocks, G/K, column, column. Keep both depths paired.
        matrices = [np.stack([data[f"G{c}"][sl], data[f"K{c}"][sl]], axis=1) for c in range(7)]
        matrices.extend(data[f"{op}{i}{k}"][sl] for i,k in LINKS for op in "AV")
        m = len(matrices[0])
        total = [a.sum(axis=0) for a in matrices]
        means = solve(n, data, [t/m for t in total])
        deleted = []
        for prefix, full in zip(("", "all_"), means):
            size = len(full)
            if j == 0:
                for key in ("value", "se", "bias"):
                    data[prefix+key] = np.full((3, size), np.nan)
                data[prefix+"cov"] = np.full((3, size, size), np.nan)
            data[prefix+"value"][j] = full
            block = data[prefix+f"deleted{j}"] = np.full((m, size), np.nan)
            deleted.append(block)
        for l in range(m):
            sample = solve(n, data, [(t-a[l])/(m-1) for t, a in zip(total, matrices)])
            for block, row in zip(deleted, sample):
                block[l] = row
        for prefix, full, block in zip(("", "all_"), means, deleted):
            delta = block-full
            shift = delta.mean(axis=0)
            centered = delta-shift
            cov = (m-1)/m * (centered.T @ centered)
            data[prefix+"se"][j] = np.sqrt(np.diag(cov))
            data[prefix+"cov"][j] = cov
            data[prefix+"bias"][j] = (m-1)*shift
    require(all(np.isfinite(v).all() for v in data.values()), "nonfinite product")


def main(n, path):
    require(4 <= n <= 8, "invalid size")
    data = {}
    with path.open("xb") as fp:
        wall, cpu = perf_counter(), process_time()
        try:
            with np.errstate(invalid="raise", divide="raise", over="raise"):
                sample(n, data)
                data["sample_wall"] = perf_counter()-wall
                infer(n, data)
        finally:
            data.update(mc_wall=perf_counter()-wall, mc_cpu=process_time()-cpu,
                        mc_rss_kb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
            np.savez(fp, **data)


if __name__ == "__main__":
    main(int(sys.argv[1]), Path(sys.argv[2]))
