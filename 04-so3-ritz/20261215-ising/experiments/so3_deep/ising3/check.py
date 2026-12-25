"""Post-lock audit for Ising v3. Run only inside the isolated comparison job.

Usage: python check.py N mc.npz ed.npz trial.npz audit.json
Rebuild all sampling matrices from independent reference rows. This program
checks implementation agreement. It does not accept or reject MC precision.
"""

import itertools
import json
import sys

import numpy as np


SEEDS = (3152710911, 904782613)
BLOCKS = 64  # per seed
DRAWS = 64   # per populated stratum per block
TOTAL = len(SEEDS) * BLOCKS
SECTORS = ((0, 1), (0, -1), (2, 1))
MATRIX_TOL = 2e-9
STAT_TOL = 2e-7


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
    # Spin-x eigenmodes have the same orbital weights as spin-z modes.
    # In that basis X = (-1)^n_minus. Subtract adjacent M multiplicities.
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


def columns(n, l, x):
    # Enumerate (k,p) in the fixed deep space. A retains its original order.
    depth = 2 if n >= 6 else 1
    cols = []
    for k in range(n//2 + 1):
        if (l == 2 and k == 0) or (2*k == n and (l == 2 or x == -1)):
            continue
        for p in range(depth + 1 if k >= 2 else 1):
            cols.append((k, p))
    return np.array([i for i, (_, p) in enumerate(cols) if p < depth]), np.arange(len(cols))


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
    return draws, np.array(weights)[:, None]


def rebuild(report, mc, trial, j, masks, draws, weights, nrows):
    tag = str(j)
    identical(mc, "mask"+tag, masks[0])
    width = len(masks[1])
    shape = (width, width)
    b, hb = [array(trial, key+tag, (nrows, width)) for key in ("B", "HB")]
    for key, mat in (("B", b), ("HB", hb)):
        witness = mat[draws[:, :, 0]]
        compare(report, key+tag, array(mc, key+tag, witness.shape), witness)
    g, k = b.T @ b, b.T @ hb
    compare(report, "HermitianK"+tag, k, k.T)
    blocks = np.empty((TOTAL, 2, width, width))
    for i, ids in enumerate(draws):
        rows = ids.ravel()
        left = (weights * b[rows]).T
        cross = left @ hb[rows]
        blocks[i, 0] = left @ b[rows]
        blocks[i, 1] = (cross + cross.T) / 2
    for key, ref, sample in (("G", g, blocks[:, 0]), ("K", k, blocks[:, 1])):
        compare(report, "trial"+key+tag, array(trial, key+tag, shape), ref)
        compare(report, "mc"+key+tag, array(mc, key+tag, sample.shape), sample)
    return np.stack((g, k)), blocks


def spectrum(report, label, matrices, masks):
    result = []
    for depth in (0, 1):
        roots = []
        for (g, k), pair in zip(matrices, masks):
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
            roots.append(np.linalg.eigvalsh((small + small.T) / 2))
        energies = np.array([roots[0][0], roots[1][0], roots[0][1], roots[2][0]])
        gaps = energies[1:] - energies[0]
        require(gaps[2] != 0, "zero tensor gap")
        result.extend(np.r_[energies, gaps, 3*gaps[:2]/gaps[2]])
    require(np.isfinite(result).all(), "spectrum")
    return np.array(result)


def jackknife(report, groups, masks):
    m = len(groups[0])
    total = [group.sum(axis=0) for group in groups]
    full = spectrum(report, "mc", [s/m for s in total], masks)
    deleted = np.array([
        spectrum(report, "mc", [(s-group[i])/(m-1) for s, group in zip(total, groups)], masks)
        for i in range(m)])
    center = deleted.mean(axis=0)
    fluctuations = deleted - center
    cov = ((m-1)/m) * (fluctuations.T @ fluctuations)
    return full, np.sqrt(np.diag(cov)), (m-1)*(center-full), cov, deleted


def audit(n, mc, ed, trial, report):
    require(4 <= n <= 8, "size")
    words, dims, strata = basis(n)
    identical(ed, "m0dim", len(words))
    identical(ed, "dims", dims)
    for key in ("ed_wall", "ed_cpu", "ed_rss_kb"):
        require(array(ed, key, (), "fiu") >= 0, key)
    exact = array(ed, "energy", (4,))
    require(np.all(exact[1:] > exact[0]), "ED gaps")
    identical(trial, "keys", words)
    masks = [columns(n, l, x) for l, x in SECTORS]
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
    report.update(n=n, m0dim=len(words), dims=dims, widths=widths.tolist(),
                  strata=len(strata), draws=draws.size, blocks=TOTAL)
    refs, blocks = zip(*(rebuild(report, mc, trial, j, pair, draws, weights, len(words))
                          for j, pair in enumerate(masks)))
    variational = spectrum(report, "trial", refs, masks).reshape(2, 9)[:, :4]
    compare(report, "trial_energy", array(trial, "energy", (2, 4)), variational, STAT_TOL)
    e = trial["energy"]
    require(np.all(e >= exact - 2e-8), "registered upper bounds")
    require(np.all(e[1] <= e[0]+2e-8), "registered monotonicity")
    report["trial_positive"] = bool(np.all(e[:, 1:] > e[:, :1]))
    require(np.all(variational >= exact - STAT_TOL*(1 + np.abs(exact))), "upper bound")
    require(np.all(variational[1] <= variational[0] +
                   STAT_TOL*(1 + np.abs(variational[0]))), "nested spaces")

    groups = (slice(None), slice(0, BLOCKS), slice(BLOCKS, TOTAL))
    stats = [jackknife(report, [b[sl] for b in blocks], masks) for sl in groups]
    nonpositive = 0
    for j, (full, _, _, _, deleted) in enumerate(stats):
        compare(report, f"deleted{j}", array(mc, f"deleted{j}", deleted.shape), deleted, STAT_TOL)
        x = np.vstack([full, deleted]).reshape(-1, 9)
        nonpositive += int(np.any(x[:, 4:7] <= 0, axis=1).sum())
    identical(mc, "nonpositive", nonpositive)
    for key, values in zip(("value", "se", "bias", "cov"), zip(*stats)):
        ref = np.stack(values)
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
    # Keep diagnostics in the sealed job. Never echo input or error details.
    try:
        with open(output, "x", encoding="utf-8") as f:
            json.dump(report, f, allow_nan=False, sort_keys=True)
    except Exception:
        return 2
    return 0 if report["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
