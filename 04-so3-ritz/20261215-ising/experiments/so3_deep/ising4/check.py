"""Blind post-lock check. This script has no imports from either producer.

Usage inside the isolated audit job:
python check.py N mc.npz ed.npz trial.npz audit.json
"""
import itertools
import json
from math import comb, sqrt
import sys

import numpy as np


SEEDS = (2284619913, 1479032657)
BLOCKS = DRAWS = 64
TOTAL = len(SEEDS) * BLOCKS
SECTORS = ((0, 1), (0, -1), (2, 1), (1, -1), (1, 1))
LINKS = ((3, 1, 0), (4, 0, 1))  # vector, scalar, scalar root
TARGETS = ((0, 0), (1, 0), (0, 1), (2, 0), (3, 0), (4, 0))
MATRIX_TOL, STAT_TOL, NEAR = 2e-9, 2e-7, 1e-8
WIDTH = 23


def require(condition, name):
    if not condition:
        raise ValueError(name)


def array(src, name, shape, kinds="f"):
    data = src[name]
    require(data.shape == shape and data.dtype.kind in kinds and
            np.isfinite(data).all(), name)
    return data


def identical(src, name, expected):
    expected = np.asarray(expected)
    require(np.array_equal(array(src, name, expected.shape, "iu"), expected), name)


def compare(report, name, actual, expected, tol=MATRIX_TOL):
    require(actual.shape == expected.shape, name)
    delta = np.abs(actual - expected)
    require(np.isfinite(delta).all(), name)
    report["max_abs"][name] = float(delta.max())
    report["max_over_tolerance"][name] = float(
        (delta / (tol + tol * np.abs(expected))).max())
    require(report["max_over_tolerance"][name] <= 1, name)


def basis(n):
    # The spin-x basis gives the same M counts. In this basis X=(-1)^n_minus.
    counts = {(m, x): 0 for m in range(4) for x in (-1, 1)}
    rows = []
    for orbitals in itertools.combinations(range(2*n), n):
        m = sum(i // 2 for i in orbitals) - n*(n-1)//2
        if not 0 <= m <= 3:
            continue
        down = sum(i % 2 for i in orbitals)
        counts[m, (-1)**down] += 1
        if m == 0:
            word = sum(1 << i for i in orbitals)
            doubles = n - len({i // 2 for i in orbitals})
            rows.append((word, (down, doubles)))
    dims = [counts[l, x] - counts[l+1, x] for l, x in SECTORS]
    strata = {}
    for i, (_, label) in enumerate(sorted(rows)):
        strata.setdefault(label, []).append(i)
    return np.array(sorted(w for w, _ in rows)), dims, strata


def pair_channels(n):
    # Lower the symmetric and antisymmetric highest weights. Each (i,j)
    # fixes pair M, so its projection onto each channel is a single amplitude.
    channels = np.zeros((2, n, n))
    lower = np.diag(np.sqrt(np.arange(1, n) * np.arange(n-1, 0, -1)), 1)
    for r in range(2):
        v = np.zeros((n, n))
        v[-1, -1-r] = 1.
        if r:
            v[-2, -1] = -1.
        for _ in range(2*(n-1-r)+1):
            v /= np.linalg.norm(v)
            channels[r] += v
            v = lower @ v + v @ lower.T
    return channels


def operators(n, words):
    # Rebuild H and Lambda_z without any recorded interaction matrix.
    loc = {int(w): i for i, w in enumerate(words)}
    size = len(words)
    channels = pair_channels(n)
    v, field, lam = np.zeros((3, size, size))
    raising = np.zeros_like(v)
    plus = {}
    exchange = np.zeros_like(v)
    s = (n-1)/2
    for col, word in enumerate(loc):
        occ = [i for i in range(2*n) if word & (1 << i)]
        swapped = sum(1 << (i ^ 1) for i in occ)
        doubles = sum((word >> (2*i)) & 3 == 3 for i in range(n))
        exchange[loc[swapped], col] = (-1)**doubles
        for p in occ:
            i = p//2
            if not word & (1 << (p ^ 1)):
                row = loc[word ^ (3 << (2*i))]
                field[row, col] = -3.16
                lam[row, col] = -3.16*(i-s)
            if i+1 < n and not word & (1 << (p+2)):
                moved = word ^ (5 << p)
                row = plus.setdefault(moved, len(plus))
                sign = -1 if word & (1 << (p+1)) else 1
                raising[row, col] = sign * sqrt((i+1)*(n-1-i))
        for pos, p in enumerate(occ):
            if p % 2:
                continue
            for qpos, q in enumerate(occ):
                if q % 2 == 0:
                    continue
                i, j = p//2, q//2
                spectators = word ^ (1 << p) ^ (1 << q)
                # Fermion parity for removed pair followed by spectators.
                removed = pos + qpos - (p < q)
                for a in range(max(0, i+j+1-n), min(i+j, n-1)+1):
                    b = i+j-a
                    x, y = 2*a, 2*b+1
                    pair = (1 << x) | (1 << y)
                    if pair & spectators:
                        continue
                    inserted = ((x > y) + bin(spectators % (1 << x)).count("1")
                                + bin(spectators % (1 << y)).count("1"))
                    val = ((-1)**(removed+inserted) *
                           (9.5*channels[0, a, b]*channels[0, i, j]
                            + 2*channels[1, a, b]*channels[1, i, j]))
                    row = loc[spectators | pair]
                    v[row, col] += val
                    lam[row, col] += val*(i+j-2*s)/2
    lift = raising[:len(plus)]
    return v, field+v, lam, lift.T @ lift, exchange


def sectors(report, dims, h, l2, x):
    # First split into exchange orbits, then resolve L^2 within each parity.
    spectra, states = {}, {}
    swap = np.argmax(np.abs(x), axis=0)
    for parity in (-1, 1):
        indices = np.arange(len(x))
        take = (indices < swap) | ((indices == swap) & (np.diag(x) == parity))
        orbit = (np.eye(len(x)) + parity*x)[:, take]
        orbit /= np.linalg.norm(orbit, axis=0)
        angular, u = np.linalg.eigh(orbit.T @ l2 @ orbit)
        for j, (ell, sign) in enumerate(SECTORS):
            if parity != sign:
                continue
            basis = orbit @ u[:, np.abs(angular - ell*(ell+1)) < NEAR]
            require(basis.shape[1] == dims[j], "ED dimension")
            e, z = np.linalg.eigh(basis.T @ h @ basis)
            wave = basis @ z
            compare(report, f"residual{j}", h @ wave, wave*e)
            compare(report, f"angular{j}", l2 @ wave, ell*(ell+1)*wave)
            compare(report, f"parity{j}", x @ wave, parity*wave)
            spectra[j], states[j] = e, wave
    return spectra, states


def cluster_norms(matrix, rows, cols):
    # Frobenius norms are invariant under rotations inside degenerate clusters.
    def starts(e):
        return np.r_[0, np.flatnonzero(np.diff(e) > NEAR)+1]
    sums = np.add.reduceat(matrix**2, starts(rows), axis=0)
    return np.sqrt(np.add.reduceat(sums, starts(cols), axis=1))


def columns(n, ell, x, words, v):
    # Obtain scalar seeds directly from cell populations, then apply the
    # required magnetic multipole. Its exchange parity reverses for ell>0.
    cells = words[:, None] >> (2*np.arange(n)) & 3
    single = ((cells == 1) | (cells == 2)).all(axis=1)
    down = (cells == 2).sum(axis=1)
    spin = (cells == 1).astype(float) - (cells == 2)
    s = (n-1)/2
    m = np.arange(n) - s
    if ell == 1:
        moment = spin @ m / n
    elif ell == 2:
        moment = spin @ (3*m*m-s*(s+1)) / (n*n)
    else:
        moment = np.ones(len(words))
    parity = -x if ell else x
    cols, shallow = [], []
    for k in range(int(ell > 0), n//2+1):
        if 2*k == n and parity < 0:
            continue
        cap = int(n >= 5) + int(n >= 7) if ell == 1 else 1+int(n >= 6)
        if k < 2:
            cap = 0
        vec = (single & (down == k)).astype(float)
        if 2*k < n:
            vec += parity * (single & (down == n-k))
        vec *= moment / sqrt(comb(n, k) * (1 if 2*k == n else 2))
        for p in range(cap+1):
            if p:
                vec = (v @ vec)/(2*n)
            if p == 0 or p < cap:
                shallow.append(len(cols))
            cols.append(vec)
    return np.column_stack(cols), (np.array(shallow), np.arange(len(cols)))


def replay(n, strata):
    draws = np.empty((TOTAL, len(strata), DRAWS), dtype=np.int64)
    weights = []
    for j, ((down, doubles), rows) in enumerate(sorted(strata.items())):
        weights.extend([len(rows) / DRAWS] * DRAWS)
        rows = np.asarray(rows)
        for i, seed in enumerate(SEEDS):
            for b in range(BLOCKS):
                key = np.random.SeedSequence([seed, n, down, doubles, b])
                rng = np.random.Generator(np.random.PCG64DXSM(key))
                sample = rng.integers(len(rows), size=DRAWS, dtype=np.int64)
                draws[i*BLOCKS+b, j] = rows[sample]
    return draws, np.array(weights)


def rebuild(report, mc, trial, j, basis, mask, h, lam, draws, frequencies):
    tag = str(j)
    identical(mc, "mask"+tag, mask[0])
    hb = h @ basis
    vectors = dict(B=basis, HB=hb)
    if j != 2:
        vectors["LB"] = lam @ basis
    for key, mat in vectors.items():
        compare(report, "trial"+key+tag, array(trial, key+tag, mat.shape), mat)
        witness = mat[draws[:, :, 0]]
        compare(report, key+tag, array(mc, key+tag, witness.shape), witness)
    g, k = basis.T @ basis, basis.T @ hb
    compare(report, "HermitianK"+tag, k, k.T)
    blocks = np.empty((TOTAL, 2, len(g), len(g)))
    for i, counts in enumerate(frequencies):
        left = basis.T * counts
        cross = left @ hb
        blocks[i, 0] = left @ basis
        blocks[i, 1] = (cross + cross.T) / 2
    for key, ref, sample in (("G", g, blocks[:, 0]), ("K", k, blocks[:, 1])):
        compare(report, "trial"+key+tag, array(trial, key+tag, ref.shape), ref)
        compare(report, "mc"+key+tag, array(mc, key+tag, sample.shape), sample)
    return np.stack((g, k)), blocks, vectors


def transitions(report, mc, vectors, frequencies):
    refs, blocks = {}, {}
    for u, a, _ in LINKS:
        x, y = vectors[u], vectors[a]
        refs[u] = x["B"].T @ y["LB"]
        compare(report, f"HermitianL{u}", x["LB"].T @ y["B"], refs[u])
        blocks[u] = np.array([((x["B"].T*w) @ y["LB"] + (x["LB"].T*w) @ y["B"])/2
                              for w in frequencies])
        compare(report, f"mcL{u}", array(mc, f"L{u}", blocks[u].shape), blocks[u])
    return refs, blocks


def project_weight(op, target, above):
    # Singular values squared give the eigenvalues of op @ op.T.
    # Include the full left nullspace, also for rectangular maps.
    u, sigma, _ = np.linalg.svd(op, full_matrices=True)
    keep = np.zeros(len(u), dtype=bool)
    keep[:len(sigma)] = sigma**2 > .25
    return np.sum(u[target, keep if above else ~keep]**2)


def coordinates(report, energies, links):
    ambiguous = any(np.any(np.abs(np.delete(energies[j], r)-energies[j][r]) <= NEAR)
                    for j, r in TARGETS)
    report["ambiguous"] |= ambiguous
    e = np.array([energies[j][r] for j, r in TARGETS])
    g = e[1:]-e[0]
    h, he = e[4:6]-e[1:3]
    require(h != 0, "zero descendant spacing")
    strengths, k_weights, p_weights = [], [], []
    for u, a, p in LINKS:
        m = links[u] * (4/((report["n"]+1)*h))
        diff = energies[u][:, None]-energies[a][None, :]
        up, down = m*(diff > NEAR), m*(diff < -NEAR)
        norm = np.dot(up[:, p], up[:, p])
        strengths.append(up[0, p]**2/norm if norm > 1e-20 else 0.)
        k_weights.append(project_weight(up, 0, True))
        p_weights.append(project_weight(sqrt(3)*down.T, p, False))
    values = np.r_[e, g, h, he, g[:3]/h, he/h, strengths, k_weights, p_weights]
    require(values.shape == (WIDTH,) and np.isfinite(values).all(), "coordinates")
    return values, ambiguous


def ed_check(report, ed, dims, h, lam, l2, x):
    rebuilt, states = sectors(report, dims, h, l2, x)
    original, links, direct = {}, {}, {}
    for j, size in enumerate(dims):
        original[j] = array(ed, f"E{j}", (size,))
        compare(report, f"E{j}", original[j], rebuilt[j])
        require(np.all(np.diff(original[j]) >= 0), "ED ordering")
    for u, a, _ in LINKS:
        direct[u] = states[u].T @ lam @ states[a]
        links[u] = array(ed, f"L{u}", (dims[u], dims[a]))
        pair = (original[u], original[a])
        compare(report, f"EDL{u}", cluster_norms(links[u], *pair),
                cluster_norms(direct[u], *pair), STAT_TOL)
    reference, ambiguous = coordinates(report, original, links)
    fresh, near = coordinates(report, rebuilt, direct)
    # If a selected root is degenerate its specific eigenvector is nonunique.
    stop = 17 if near or ambiguous else WIDTH
    compare(report, "ED_coordinates", reference[:stop], fresh[:stop], STAT_TOL)
    compare(report, "ED_energy", array(ed, "energy", (6,)), reference[:6])
    report["ed_positive"] = bool(np.all(reference[6:13] > 0))
    report["ref"] = reference.tolist()


def spectrum(report, label, matrices, links, masks):
    result = []
    for depth in (0, 1):
        energies, coeff = {}, {}
        for j, ((g, k), pair) in enumerate(zip(matrices, masks)):
            ix = np.ix_(pair[depth], pair[depth])
            diag = np.diag(g[ix])
            require(np.all(diag > 0), "metric diagonal")
            scale = np.sqrt(diag[:, None] * diag[None, :])
            a, h = g[ix] / scale, k[ix] / scale
            vals, u = np.linalg.eigh((a + a.T) / 2)
            ratio = float(vals[0] / vals[-1])
            report["min_metric_ratio"][label] = min(report["min_metric_ratio"][label], ratio)
            require(ratio > 1e-10, "metric rank")
            white = u / np.sqrt(vals)
            small = white.T @ h @ white
            energies[j], z = np.linalg.eigh((small + small.T)/2)
            coeff[j] = (white @ z) / np.sqrt(diag)[:, None]
        transformed = {}
        for u, a, _ in LINKS:
            ix = np.ix_(masks[u][depth], masks[a][depth])
            transformed[u] = coeff[u].T @ links[u][ix] @ coeff[a]
        result.extend(coordinates(report, energies, transformed)[0])
    return np.array(result)


def jackknife(report, groups, links, masks):
    m = len(groups[0])
    total = [group.sum(axis=0) for group in groups]
    sums = {j: vals.sum(axis=0) for j, vals in links.items()}
    full = spectrum(report, "mc", [s/m for s in total], {j: s/m for j, s in sums.items()}, masks)
    deleted = np.array([
        spectrum(report, "mc", [(s-group[i])/(m-1) for s, group in zip(total, groups)],
                 {j: (s-links[j][i])/(m-1) for j, s in sums.items()}, masks)
        for i in range(m)])
    center = deleted.mean(axis=0)
    fluctuations = deleted - center
    cov = ((m-1)/m) * (fluctuations.T @ fluctuations)
    return full, np.sqrt(np.diag(cov)), (m-1)*(center-full), cov, deleted


def audit(n, mc, ed, trial, report):
    require(4 <= n <= 8, "size")
    words, dims, strata = basis(n)
    report.update(n=n, ambiguous=False, m0dim=len(words), dims=dims)
    identical(ed, "m0dim", len(words))
    identical(ed, "dims", dims)
    for key in ("ed_wall", "ed_cpu", "ed_rss_kb"):
        require(array(ed, key, (), "fiu") >= 0, key)
    v, h, lam, l2, x = operators(n, words)
    for key, a in (("H", h), ("Lambda", lam), ("L2", l2), ("X", x)):
        compare(report, key, a, a.T)
    ed_check(report, ed, dims, h, lam, l2, x)
    identical(trial, "keys", words)
    bases, masks = zip(*(columns(n, l, sign, words, v) for l, sign in SECTORS))
    widths = np.array([[len(pair[d]) for pair in masks] for d in (0, 1)])
    identical(trial, "dims_trial", widths)
    require(np.all(widths <= dims), "trial dimensions")
    draws, weights = replay(n, strata)
    identical(mc, "words", words[draws])
    identical(mc, "sizes", [len(rows) for _, rows in sorted(strata.items())])
    identical(mc, "completed", TOTAL)
    for key in ("mc_wall", "mc_cpu", "mc_rss_kb", "sample_wall", "dp_entries"):
        require(array(mc, key, (), "fiu") >= 0, key)
    limits = array(mc, "limits", (2,))
    require(1e-10 < limits[0] <= 1 and 0 <= limits[1] <= 2e-8, "solver checks")
    report["observed_words"] = int(np.unique(draws).size)
    report.update(widths=widths.tolist(), strata=len(strata), draws=draws.size, blocks=TOTAL)
    frequencies = np.array([np.bincount(r.ravel(), weights=weights, minlength=len(words))
                            for r in draws])
    refs, blocks, vectors = zip(*(
        rebuild(report, mc, trial, j, b, masks[j], h, lam, draws, frequencies)
        for j, b in enumerate(bases)))
    direct, links = transitions(report, mc, vectors, frequencies)
    trial_all = spectrum(report, "trial", refs, direct, masks).reshape(2, WIDTH)
    report["trial"] = trial_all.tolist()
    variational = trial_all[:, :6]
    compare(report, "trial_energy", array(trial, "energy", (2, 6)), variational, STAT_TOL)
    e, exact = trial["energy"], ed["energy"]
    require(np.all(e >= exact - 2e-8), "registered upper bounds")
    require(np.all(e[1] <= e[0]+2e-8), "registered monotonicity")
    report["trial_positive"] = bool(np.all(trial_all[:, 6:13] > 0))
    require(np.all(variational >= exact - STAT_TOL*(1 + np.abs(exact))), "upper bound")
    require(np.all(variational[1] <= variational[0] +
                   STAT_TOL*(1 + np.abs(variational[0]))), "nested spaces")
    groups = (slice(None), slice(0, BLOCKS), slice(BLOCKS, TOTAL))
    stats = [jackknife(report, [b[sl] for b in blocks],
                       {j: a[sl] for j, a in links.items()}, masks) for sl in groups]
    nonpositive = 0
    for j, (full, _, _, _, deleted) in enumerate(stats):
        compare(report, f"deleted{j}", array(mc, f"deleted{j}", deleted.shape), deleted, STAT_TOL)
        y = np.vstack([full, deleted]).reshape(-1, WIDTH)
        nonpositive += int(np.any(y[:, 6:13] <= 0, axis=1).sum())
    identical(mc, "nonpositive", nonpositive)
    for key, estimates in zip(("value", "se", "bias", "cov"), zip(*stats)):
        ref = np.stack(estimates)
        compare(report, key, array(mc, key, ref.shape), ref, STAT_TOL)


def main():
    if len(sys.argv) != 6:
        return 2
    _, size, mc_path, ed_path, trial_path, output = sys.argv
    report = {"ok": False, "max_abs": {}, "max_over_tolerance": {},
              "min_metric_ratio": {"trial": 1., "mc": 1.}}
    try:
        with np.load(mc_path, allow_pickle=False) as mc, np.load(ed_path, allow_pickle=False) as ed, \
                np.load(trial_path, allow_pickle=False) as trial, np.errstate(all="raise"):
            audit(int(size), mc, ed, trial, report)
        report["ok"] = True
    except Exception as exc:
        report["failure"] = type(exc).__name__
        report["detail"] = str(exc)
    # All diagnostics remain inside the sealed job, including failure evidence.
    try:
        with open(output, "x", encoding="utf-8") as f:
            json.dump(report, f, allow_nan=False, sort_keys=True)
    except Exception:
        return 2
    return 0 if report["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
