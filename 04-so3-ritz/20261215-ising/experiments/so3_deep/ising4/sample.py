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
from moments import FAMILIES, WIDTH, observables

SEEDS = (2284619913, 1479032657)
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


def strata(n):
    return [(n, n, down, d, n*(n-1)//2)
            for down in range(n+1) for d in range(min(down, n-down)+1)
            if ways(n, n, down, d, n*(n-1)//2)]


def columns(n, c):
    for k in range(int(c >= 2), n//2+1):
        if c not in (0, 3) and 2*k == n:
            continue
        maximum = (2 if n >= 6 else 1) if c < 3 else int(n >= 5) + int(n >= 7)
        if k < 2:
            maximum = 0
        for p in range(maximum + 1):
            yield k, p, p == 0 or p < maximum


def sample(n, data):
    layer = strata(n)
    sizes = np.array([ways(*s) for s in layer], dtype=np.int64)
    weight = np.repeat(sizes.astype(float)/DRAWS, DRAWS)[:, None]
    data["sizes"] = sizes
    data["words"] = np.zeros((TOTAL, len(layer), DRAWS), dtype=np.uint32)
    data["completed"] = np.array(0)
    offset = 0
    sections = []
    for c in range(5):
        basis = list(columns(n, c))
        width = len(basis)
        sections.append(slice(offset, offset + width))
        offset += width
        data[f"mask{c}"] = np.array([i for i, (_, _, keep) in enumerate(basis) if keep])
        for name in (("B", "HB") if c == 2 else ("B", "HB", "LB")):
            data[f"{name}{c}"] = np.full((TOTAL, len(layer), width), np.nan)
        for name in ("G", "K"):
            data[f"{name}{c}"] = np.full((TOTAL, width, width), np.nan)
    for v, a, _ in FAMILIES:
        data[f"L{v}"] = np.full((TOTAL, len(list(columns(n, v))), len(list(columns(n, a)))), np.nan)
    lib = ct.CDLL(str(Path("local.so").resolve()))
    ptr = np.ctypeslib.ndpointer
    lib.sample_rows.argtypes = [ct.c_int]*3 + [ptr(np.uint32, 2, flags="C_CONTIGUOUS")] + [
        ptr(np.float64, 2, flags="C_CONTIGUOUS")]*3
    lib.sample_rows.restype = ct.c_int
    rows = np.empty((len(weight), offset))
    hrows, lrows = np.empty_like(rows), np.empty_like(rows)
    for j, block in enumerate(data["words"]):
        replica, b = divmod(j, BLOCKS)
        for t, state in enumerate(layer):
            _, _, down, d, _ = state
            seq = np.random.SeedSequence([SEEDS[replica], n, down, d, b])
            rng = np.random.Generator(np.random.PCG64DXSM(seq))
            ranks = rng.integers(sizes[t], size=DRAWS, dtype=np.int64)
            block[t] = [unrank(state, int(r)) for r in ranks]
        require(lib.sample_rows(n, len(rows), offset, block, rows, hrows, lrows) == 0, "local evaluation")
        require(np.isfinite(rows).all() and np.isfinite(hrows).all() and np.isfinite(lrows).all(), "row nonfinite")
        for c, sl in enumerate(sections):
            x, y = rows[:, sl], hrows[:, sl]
            data[f"B{c}"][j], data[f"HB{c}"][j] = x[::DRAWS], y[::DRAWS]
            if c != 2:
                data[f"LB{c}"][j] = lrows[::DRAWS, sl]
            left = (x*weight).T
            g, k = left @ x, left @ y
            data[f"G{c}"][j] = (g + g.T)/2
            data[f"K{c}"][j] = (k + k.T)/2
        for v, a, _ in FAMILIES:
            i, k = sections[v], sections[a]
            data[f"L{v}"][j] = ((rows[:, i]*weight).T @ lrows[:, k] +
                                (lrows[:, i]*weight).T @ rows[:, k])/2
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
    e, u = eigh(h, a, driver="gvd")
    err = np.linalg.norm(h @ u - (a @ u)*e, axis=0)
    den = (np.linalg.norm(h)+np.abs(e)*np.linalg.norm(a))*np.linalg.norm(u, axis=0)
    residual = np.max(err/np.maximum(den, np.finfo(float).tiny))
    limits[1] = max(limits[1], residual)
    require(residual <= 2e-8 and np.isfinite(e).all(), "residual")
    return e, u / scale[:, None]


def solve(n, data, means):
    result = []
    for shallow in (True, False):
        levels, vectors, ix = [], [], []
        for c, (g, k) in enumerate(means[:5]):
            index = data[f"mask{c}"] if shallow else np.arange(len(g))
            ix.append(index)
            subset = np.ix_(index, index)
            e, u = roots(g[subset], k[subset], data["limits"])
            levels.append(e)
            vectors.append(u)
        moments = [vectors[v].T @ z[np.ix_(ix[v], ix[a])] @ vectors[a]
                   for (v, a, _), z in zip(FAMILIES, means[5:])]
        obs = observables(n, levels, moments)
        if np.any(obs[6:13] <= 0):
            data["nonpositive"][()] += 1
        result.extend(obs)
    return np.array(result)


def infer(n, data):
    data["limits"] = np.array([1., 0.])
    data["nonpositive"] = np.array(0)
    for key in ("value", "se", "bias"):
        data[key] = np.full((3, 2*WIDTH), np.nan)
    data["cov"] = np.full((3, 2*WIDTH, 2*WIDTH), np.nan)
    for j, sl in enumerate([slice(None), slice(BLOCKS), slice(BLOCKS, TOTAL)]):
        # Axis order: blocks, G/K, column, column. Keep both depths paired.
        matrices = [np.stack([data[f"G{c}"][sl], data[f"K{c}"][sl]], axis=1) for c in range(5)]
        matrices.extend(data[f"L{v}"][sl] for v, _, _ in FAMILIES)
        m = len(matrices[0])
        total = [a.sum(axis=0) for a in matrices]
        full = solve(n, data, [t/m for t in total])
        data["value"][j] = full
        deleted = data[f"deleted{j}"] = np.full((m, 2*WIDTH), np.nan)
        for l in range(m):
            deleted[l] = solve(n, data, [(t-a[l])/(m-1) for t, a in zip(total, matrices)])
        delta = deleted-full
        shift = delta.mean(axis=0)
        centered = delta-shift
        cov = (m-1)/m * (centered.T @ centered)
        data["se"][j] = np.sqrt(np.diag(cov))
        data["cov"][j], data["bias"][j] = cov, (m-1)*shift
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
