"""Blind reduction of independent, one-particle half histories. No ED inputs."""
import itertools
import json
import math
import resource
import sys
import time

import numpy as np
from scipy.linalg import eigh

N, H, V0, V1 = 5, 3.16, 9.5, 2.
PATHS, BLOCKS, SEED = 32768, 64, 0x8BF9D413A7210080
BETAS = (0.20, 0.40)
KEYS = ("G", "K", "E0", "E1", "gap")


def check(condition):
    if not condition:
        raise ValueError("invalid input, algebra or sample")


def channels():
    """Ordered up/down pair operators, normalized over both orderings."""
    for s in range(2*N-1):
        ij = [(i, s-i) for i in range(N) if 0 <= s-i < N]
        for odd, strength in enumerate((V0, V1)):
            y = np.array([math.sqrt(math.comb(N-1, i)*math.comb(N-1, j))
                          * ((i-j) if odd else 1) for i, j in ij])
            if np.any(y):
                yield (s, odd), dict(zip(ij, math.sqrt(strength)*y/np.linalg.norm(y)))


def endpoints():
    """Map endpoint scalar amplitudes to signed, sorted Slater row labels."""
    # D2_J is the normalized identity intertwiner between particle and hole
    # antisymmetric J sectors. J=3 follows from the odd channel of H.
    projectors = dict(channels())
    plus = tuple(range(0, 2*N, 2))
    yield plus, np.array([1., 0., 0., 0.])
    pairs = list(itertools.combinations(range(N), 2))
    for i, j in pairs:
        for a, b in pairs:
            if i+j != a+b:
                continue
            coeff = projectors[i+j, 1]
            p3 = (2./V1)*coeff[i, j]*coeff[a, b]
            p1 = int((i, j) == (a, b))-p3
            d = list(plus)
            d[i], d[j] = 2*a+1, 2*b+1
            inv = sum(k > l for k, l in itertools.combinations(d, 2))
            yield tuple(sorted(d)), (-1)**inv*np.array([0., p1/math.sqrt(3), p3/math.sqrt(7), 0.])
    for i in range(N):
        yield tuple(2*j+int(j != i) for j in range(N)), np.array([0., 0., 0., 1/math.sqrt(5)])


def measurement_maps():
    """Original H at the midpoint only. Never form a sector Hamiltonian."""
    labels, lift = zip(*endpoints())
    lift = np.stack(lift)
    check(len(set(labels)) == 22 and np.linalg.norm(lift.T@lift-np.eye(4)) < 1e-12)
    field = np.array([-H*sum(1-2*(i % 2) for i in d) for d in labels])
    # A_p = sum_ij p_ij c_{j down} c_{i up}, with c_up=(c_+ + c_-)/sqrt2.
    # Accumulate the pair-removal map, retaining channel and spectator labels.
    rows = {}
    for key, coeff in channels():
        for k, d in enumerate(labels):
            for i, j in itertools.permutations(range(N), 2):
                a, b = d[i], d[j]
                p = coeff.get((a//2, b//2), 0.)
                if p:
                    spectator = tuple(x for x in d if x != a and x != b)
                    sign = (-1)**(i+j-int(i < j)+(b % 2))
                    row = rows.setdefault((key, spectator), np.zeros(len(labels)))
                    row[k] += sign*p/2.
    return lift, field, np.stack(list(rows.values()))


def cross(x, weights):
    """Ordered distinct-block products for the total and every block deletion."""
    total = x.sum(axis=0)
    sums = np.concatenate((total[None], total-x))
    diagonal = x.transpose(0, 2, 1) @ (weights[None, :, None]*x)
    diag = diagonal.sum(axis=0)
    removed = np.concatenate((diag[None], diag-diagonal))
    n = np.full(len(sums), len(x)-1)
    n[0] += 1
    result = (sums.transpose(0, 2, 1) @ (weights[None, :, None]*sums)-removed)
    return (result + result.swapaxes(1, 2))/(2*n*(n-1))[:, None, None]


def estimate(y, maps):
    lift, field, remove = maps
    x = lift @ y
    g = cross(x, np.ones(len(field)))
    k = cross(x, field)+cross(remove @ x, np.ones(len(remove)))
    energies = np.full((len(g), 2), np.nan)
    residual = np.full(len(g), np.nan)
    gram = np.linalg.eigvalsh(g)
    for i in range(len(g)):
        if gram[i, 0] <= 1e-8 or gram[i, 1]/gram[i, 0] > 1e8:
            continue
        try:
            e, u = eigh(k[i], g[i])
        except np.linalg.LinAlgError:
            continue
        residual[i] = np.linalg.norm(k[i]@u-(g[i]@u)*e)
        if residual[i] <= 1e-8 and np.all(np.isfinite(e)):
            energies[i] = e
    data = dict(zip(KEYS, (g, k, *energies.T, energies[:, 1]-energies[:, 0])))
    valid = bool(np.isfinite(energies).all())
    info = dict(gram_min=gram[0, 0], gevp_residual=residual[0],
                min_gram_including_deletions=gram[:, 0].min(),
                max_gram_condition_including_deletions=np.max(gram[:, 1]/gram[:, 0])
                if np.all(gram[:, 0] > 0) else None,
                max_residual_including_deletions=residual.max(), valid=valid)
    return data, info


def selftest(maps):
    # For uniform spinor (+ + z -), the singlet contact vanishes and the
    # interaction kernel equals 7(1-x²)(1-z²)(1+xz)^3 for bra x and ket z.
    trial = np.array([[1., 0.], [0., math.sqrt(.3)], [0., math.sqrt(.7)], [0., 0.]])
    data, info = estimate(np.tile(trial[None], (4, 1, 1)), maps)
    ref = np.array([[7-5*H, -7/math.sqrt(10)], [-7/math.sqrt(10), 2.8-H]])
    check(info["valid"] and np.max(abs(data["G"]-np.eye(2))) < 1e-12)
    check(np.max(abs(data["K"]-ref)) < 1e-12)
    # Direct enumeration checks the diagonal removal and all deletions.
    x = np.arange(24.).reshape(4, 3, 2)/13
    w = np.array([2., -1., 3.])
    values = cross(x, w)
    for exclusion in range(-1, 4):
        pairs = itertools.permutations([a for a in range(4) if a != exclusion], 2)
        brute = np.mean([x[a].T@np.diag(w)@x[b] for a, b in pairs], axis=0)
        check(np.max(abs(values[exclusion+1]-brute)) < 1e-12)


def se(x):
    # Delete-one-block jackknife, preserving all paired time and level data.
    return x[1:].std(axis=0, ddof=0)*math.sqrt(BLOCKS-1)


def reduce_samples(raw, maps):
    blocks = raw.reshape(BLOCKS, PATHS//BLOCKS, 2, 2, 4, 2).mean(axis=1)
    rows, joint, valid = [], [], True
    for t, beta in enumerate(BETAS):
        # Real projection is exact conjugate symmetrization of each path.
        fine, coarse = blocks[:, t, 0], blocks[:, t, 1]
        extrapolated = (4*fine-coarse)/3.
        row = dict(beta=beta)
        for label, y in (("fine", fine), ("coarse", coarse), ("extrapolated", extrapolated)):
            est, status = estimate(y.real, maps)
            valid = valid and status["valid"]
            central = {key: val[0] for key, val in est.items()}
            errors = {key: se(val) for key, val in est.items()}
            if label == "fine":
                baseline = est
            if label != "extrapolated":
                row[label] = dict(**central, **status, se=errors)
                continue
            row.update(**central, **status, se=errors)
            row["shift_se"] = {key: se(est[key]-baseline[key]) for key in KEYS}
            row["jackknife_bias"] = {k: (BLOCKS-1)*(v[1:].mean(axis=0)-v[0])
                                     for k, v in est.items()}
            row["mean_amplitude"] = y.real.mean(axis=0)
            row["se_amplitude"] = y.real.std(axis=0, ddof=1)/math.sqrt(BLOCKS)
            row["imaginary_before_symmetrization"] = y.imag.mean(axis=0)
            row["se_imaginary"] = y.imag.std(axis=0, ddof=1)/math.sqrt(BLOCKS)
            for key in KEYS:
                v = est[key][1:]
                joint.append(v[:, [0, 0, 1], [0, 1, 1]] if v.ndim == 3 else v[:, None])
        rows.append(row)
    cov = np.cov(np.hstack(joint), rowvar=False, ddof=0)*(BLOCKS-1)
    return rows, cov, valid


def serialize(x):
    if isinstance(x, dict):
        return {k: serialize(v) for k, v in x.items()}
    if isinstance(x, np.ndarray):
        return serialize(x.tolist())
    if isinstance(x, list):
        return [serialize(v) for v in x]
    if isinstance(x, (float, np.floating)) and not math.isfinite(x):
        return None
    return x


def main():
    start = time.perf_counter()
    maps = measurement_maps()
    selftest(maps)
    if sys.argv[1:] == ["--check"]:
        return
    source, output = sys.argv[1:]
    with open(source+".json", encoding="utf-8") as f:
        meta = json.load(f)
    spec = dict(N=N, Ne=N, h=H, V0=V0, V1=V1, paths=PATHS, seed=SEED, dt=1/240, threads=16)
    check(all(meta[k] == v for k, v in spec.items()))
    check(abs(meta["identity_scalar"]) < 2e-12)
    raw = np.fromfile(source, dtype="<c16").reshape(PATHS, 2, 2, 4, 2)
    check(np.all(np.isfinite(raw)))
    # Projection cannot increase norm. Every HS step is unitary apart from
    # transverse evolution and the deterministic scalar.
    bound = np.exp((N*H-meta["identity_scalar"])*np.array(BETAS)/2.)
    check(np.all(np.linalg.norm(raw, axis=3) <= (1+1e-9)*bound[None, :, None, None]))
    rows, cov, valid = reduce_samples(raw, maps)
    result = dict(**spec, blocks=BLOCKS, valid=valid, rows=rows, raw_metadata=meta,
                  covariance_order="beta increasing; each G00,G01,G11,K00,K01,K11,E0,E1,gap",
                  covariance=cov, reduction_s=time.perf_counter()-start,
                  reduction_maxrss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    with open(output, "x", encoding="utf-8") as f:
        json.dump(serialize(result), f, allow_nan=False, indent=2)


if __name__ == "__main__":
    main()
