"""Ising 5, post-lock audit only. No solver or reference imports.

python -I -B check.py N mc.npz ed.npz trial.npz audit.json
"""
import itertools
import json
from math import comb, sqrt
from pathlib import Path
import sys

import numpy as np


SEEDS = (379205981, 2741138261)
BLOCKS = DRAWS = 64
TOTAL = len(SEEDS) * BLOCKS
SECTORS = ((0, 1), (0, -1), (2, 1), (1, -1), (1, 1), (3, 1), (2, -1))
SAME = (2, 3, 4)
LINKS = ((3, 1), (4, 0), (2, 4), (5, 2), (6, 3)) + tuple((i, i) for i in SAME)
MATRIX_TOL, STAT_TOL, NEAR = 2e-9, 2e-7, 1e-8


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
    require(np.isfinite(delta).all() and delta.size > 0, name)
    report["max_abs"][name] = float(delta.max())
    ratio = float((delta / (tol + tol * np.abs(expected))).max())
    report["max_over_tolerance"][name] = ratio
    require(ratio <= 1, name)


def basis(n):
    # In spin-x modes, X=(-1)^n_minus. Count all weights through M=4.
    counts = {(m, x): 0 for m in range(5) for x in (-1, 1)}
    rows = {0: [], 1: []}
    for occ in itertools.combinations(range(2*n), n):
        m = sum(i // 2 for i in occ) - n*(n-1)//2
        if 0 <= m <= 4:
            down = sum(i % 2 for i in occ)
            counts[m, (-1)**down] += 1
            if m in rows:
                word = sum(1 << i for i in occ)
                doubles = n - len({i // 2 for i in occ})
                rows[m].append((word, (down, doubles)))
    dims = [counts[l, x] - counts[l+1, x] for l, x in SECTORS]
    words, strata = {}, {0: {}, 1: {}}
    for m in rows:
        rows[m].sort()
        words[m] = np.array([w for w, _ in rows[m]])
        for i, (_, label) in enumerate(rows[m]):
            strata[m].setdefault(label, []).append(i)
    return words, dims, strata


def pair_channels(n):
    # Lower the symmetric and antisymmetric two-body highest weights.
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
    loc = {int(w): i for i, w in enumerate(words)}
    channels = pair_channels(n)
    v, h, az, vz, exchange = np.zeros((5, len(words), len(words)))
    s = (n-1)/2
    for col, word in enumerate(loc):
        occ = [i for i in range(2*n) if word & (1 << i)]
        swapped = sum(1 << (i ^ 1) for i in occ)
        doubles = sum((word >> (2*i)) & 3 == 3 for i in range(n))
        exchange[loc[swapped], col] = (-1)**doubles
        for p in occ:
            if not word & (1 << (p ^ 1)):
                row = loc[word ^ (3 << (2*(p//2)))]
                h[row, col] = -3.16
                az[row, col] = -3.16*(p//2-s)
        for pos, p in enumerate(occ):
            if p % 2:
                continue
            for qpos, q in enumerate(occ):
                if q % 2 == 0:
                    continue
                i, j = p//2, q//2
                spectators = word ^ (1 << p) ^ (1 << q)
                # Parity of moving the incoming pair past the spectators.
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
                    vz[row, col] += val*(i+j-2*s)/2
    h += v
    return v, h, {"A": az, "V": vz}, exchange


def rotation(n, words):
    # Independent species angular momenta on the M=0 subspace.
    loc = {int(w): i for i, w in enumerate(words[1])}
    up, down = np.zeros((2, len(words[1]), len(words[0])))
    twice_up_z = np.zeros(len(words[0]))
    for col, word in enumerate(map(int, words[0])):
        for p in range(2*n):
            if not word & (1 << p):
                continue
            i = p//2
            if not p % 2:
                twice_up_z[col] += 2*i-n+1
            if i+1 < n and not word & (1 << (p+2)):
                row = loc[word ^ (5 << p)]
                sign = -1 if word & (1 << (p+1)) else 1
                target = down if p % 2 else up
                target[row, col] = sign * sqrt((i+1)*(n-1-i))
    lift = up + down
    # L_up^2 - L_down^2 includes +2 L_up,z because L_down,z=-L_up,z here.
    diff = up.T @ up - down.T @ down + np.diag(twice_up_z)
    return lift, lift.T @ lift, diff


def sectors(report, dims, h, l2, x):
    # Split exchange orbits before resolving angular momentum.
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
            require(basis.shape[1] == dims[j] > 0, "ED dimension")
            e, z = np.linalg.eigh(basis.T @ h @ basis)
            wave = basis @ z
            hw = h @ wave
            compare(report, f"residual{j}", hw, wave*e)
            residual = float(np.linalg.norm(hw - wave*e, axis=0).max())
            require(residual <= 5e-10, "ED absolute residual")
            report[f"ed_abs_resid{j}"] = residual
            compare(report, f"angular{j}", l2 @ wave, ell*(ell+1)*wave)
            compare(report, f"parity{j}", x @ wave, parity*wave)
            compare(report, f"orthogonal{j}", wave.T @ wave, np.eye(len(e)))
            spectra[j], states[j] = e, wave
    return spectra, states


def cluster_norms(matrix, rows, cols):
    # Independent ED can rotate bases inside degenerate energy multiplets.
    def starts(e):
        return np.r_[0, np.flatnonzero(np.diff(e) > NEAR)+1]
    sums = np.add.reduceat(matrix**2, starts(rows), axis=0)
    return np.sqrt(np.add.reduceat(sums, starts(cols), axis=1))


def ed_check(report, ed, dims, h, moments, l2, x, lift):
    rebuilt, states = sectors(report, dims, h, l2, x)
    original, direct, raised = {}, {}, {}
    for j, size in enumerate(dims):
        original[j] = array(ed, f"E{j}", (size,))
        compare(report, f"E{j}", original[j], rebuilt[j])
        require(np.all(np.diff(original[j]) >= 0), "ED ordering")
        l = SECTORS[j][0]
        if l:
            raised[j] = (lift @ states[j])/sqrt(l*(l+1))
            compare(report, f"liftED{j}", raised[j].T @ raised[j], np.eye(size))
    for i, j in LINKS:
        sij = f"{i}{j}"
        pair = (original[i], original[j])
        l = SECTORS[j][0]
        recorded, reconstructed = [], []
        for op in ("A", "V"):
            key = op+sij
            a, b = moments[0][op], moments[1][op]
            # [L+,O_0] on a source with m=0. The m'=1 matrix element is
            # sqrt((l+2)/(l+1)) times the adjacent m=0 one, or
            # -sqrt(l(l+1)) times the same-l m=1 one.
            comm = lift @ (a @ states[j]) - b @ (lift @ states[j])
            factor = -1/sqrt(l*(l+1)) if i == j else sqrt((l+1)/(l+2))
            direct[key] = factor * (raised[i].T @ comm)
            z = raised[i].T @ b @ raised[j] if i == j else states[i].T @ a @ states[j]
            compare(report, "CG"+key, direct[key], z)
            measured = array(ed, key, (dims[i], dims[j]))
            if i == j:
                compare(report, "sym"+key, measured, measured.T)
            recorded.append(measured)
            reconstructed.append(direct[key])
        # Include the coherent sum to test relative signs between A and V.
        for op, a, b in zip(("A", "V", "sum"), recorded + [sum(recorded)],
                            reconstructed + [sum(reconstructed)]):
            compare(report, "ED"+op+sij, cluster_norms(a, *pair),
                    cluster_norms(b, *pair), STAT_TOL)
    return rebuilt, direct


def columns(n, c, words, v, l2, difference):
    ell, x = SECTORS[c]
    cells = words[:, None] >> (2*np.arange(n)) & 3
    single = ((cells == 1) | (cells == 2)).all(axis=1)
    down = (cells == 2).sum(axis=1)
    spin = (cells == 1).astype(float) - (cells == 2)
    s = (n-1)/2
    m = np.arange(n) - s
    d = spin @ m
    q = spin @ (3*m*m-s*(s+1))
    w = spin @ (5*m**3-(3*s*(s+1)-1)*m)
    factor = (1., d/n, q/n**2, w/n**3)[ell]

    def scalar(k, sign):
        vec = (single & (down == k)).astype(float)
        if 2*k < n:
            vec += sign * (single & (down == n-k))
        return vec / sqrt(comb(n, k) * (1 if 2*k == n else 2))

    cols, shallow = [], []
    parity = -x if ell else x
    for k in range(int(ell > 0), n//2+1):
        if 2*k == n and parity < 0:
            continue
        if k < 2:
            cap = 0
        elif c < 3:
            cap = 1 + int(n >= 6)
        elif c < 5:
            cap = int(n >= 5) + int(n >= 7)
        else:
            cap = int(n >= 5)
        vec = factor * scalar(k, parity)
        for p in range(cap+1):
            if p:
                vec = (v @ vec)/(2*n)
            if p == 0 or p < cap:
                shallow.append(len(cols))
            cols.append(vec)
    if c == 2:
        for k in range(2, n//2+1):
            f = scalar(k, 1)
            # D_z^2 f contains only l=0,2. Three times its l=2 part
            # equals (3 D_z^2 - D.D) f. Also, [L_±, Q_0] = ∓3 Q_±,
            # so (D_+ Q_- - D_- Q_+) f = 2 (L_up²-L_down²) Q_0 f / 3.
            shallow.extend((len(cols), len(cols)+1))
            cols.append((l2 @ ((d*d)*f))/(2*n**2))
            cols.append((difference @ (q*f))*(2/(3*n**3)))
    return np.column_stack(cols), np.array(shallow)


def replay(n, m, strata, words, mc, report):
    # Enumerate sorted integers here; the MC uses stratum counts and unranking.
    draws = np.empty((TOTAL, len(strata), DRAWS), dtype=np.int64)
    weights = []
    for j, ((down, doubles), rows) in enumerate(sorted(strata.items())):
        weights.extend([len(rows) / DRAWS] * DRAWS)
        rows = np.asarray(rows)
        for i, seed in enumerate(SEEDS):
            for b in range(BLOCKS):
                key = np.random.SeedSequence([seed, n, m, down, doubles, b])
                rng = np.random.Generator(np.random.PCG64DXSM(key))
                sample = rng.integers(len(rows), size=DRAWS, dtype=np.int64)
                draws[i*BLOCKS+b, j] = rows[sample]
    suffix = "1" if m else ""
    identical(mc, "words"+suffix, words[draws])
    identical(mc, "sizes"+suffix, [len(rows) for _, rows in sorted(strata.items())])
    report["observed_words"+suffix] = int(np.unique(draws).size)
    report["draws"+suffix] = draws.size
    report["strata"+suffix] = len(strata)
    freq = np.array([np.bincount(r.ravel(), weights=weights, minlength=len(words))
                     for r in draws])
    require(np.all(freq.sum(axis=1) == len(words)), "stratum weights")
    return draws[:, :, 0], freq


def weighted(left, right, frequencies):
    return np.array([(left.T * counts) @ right for counts in frequencies])


def rebuild(n, report, trial, mc, words, v, h, moments, x, lift, l2,
            difference, witnesses, frequencies):
    blocks = {}
    widths = np.zeros((2, len(SECTORS)), dtype=int)
    for j, (l, parity) in enumerate(SECTORS):
        b, mask = columns(n, j, words[0], v, l2, difference)
        widths[:, j] = len(mask), b.shape[1]
        tag = str(j)
        identical(mc, "mask"+tag, mask)
        identical(trial, "mask"+tag, mask)
        compare(report, "trialL2"+tag, l2 @ b, l*(l+1)*b)
        compare(report, "trialX"+tag, x @ b, parity*b)
        cols = {"B": b, "HB": h @ b}
        for m in ((0, 1) if j in SAME else (0,)):
            if m:
                cols = {"B": lift @ b / sqrt(l*(l+1))}
                compare(report, "trialLift"+tag, cols["B"].T @ cols["B"], b.T @ b)
            for op in ("A", "V"):
                cols[op+"B"] = moments[m][op] @ cols["B"]
            blocks[m, j] = cols
            for key, mat in cols.items():
                name = key+("1_" if m else "")+tag
                compare(report, "trial"+name, array(trial, name, mat.shape), mat)
                first = mat[witnesses[m]]
                compare(report, "mc"+name, array(mc, name, first.shape), first)
        hb = blocks[0, j]["HB"]
        for op, left, right in (("G", b, b), ("K", b, hb), ("R", hb, hb)):
            key = op+tag
            exact = left.T @ right
            compare(report, "sym"+key, exact, exact.T)
            if op != "R":
                compare(report, "trial"+key, array(trial, key, exact.shape), exact)
            estimate = weighted(left, right, frequencies[0])
            estimate = (estimate + estimate.transpose(0, 2, 1))/2
            compare(report, "mc"+key, array(mc, key, estimate.shape), estimate)

    identical(trial, "dims_trial", widths)
    require(np.all(widths <= report["dims"]), "trial dimensions")
    report["widths"] = widths.tolist()
    for i, j in LINKS:
        m = int(i == j)
        a, b = blocks[m, i], blocks[m, j]
        for op in ("A", "V"):
            key = f"{op}{i}{j}"
            src, out = b[op+"B"], a[op+"B"]
            compare(report, "adjoint"+key, a["B"].T @ src, out.T @ b["B"])
            estimate = (weighted(a["B"], src, frequencies[m]) +
                        weighted(out, b["B"], frequencies[m])) / 2
            compare(report, "mc"+key, array(mc, key, estimate.shape), estimate)


def cost_check(mc, n, words, report):
    # Recompute uncached recursion sizes by integer path counts. Even a zero
    # coefficient incurs a call. Cached hits depend on traversal order; test
    # bounds and the compulsory top-level requests without reusing C++ code.
    costs = array(mc, "costs", (2, TOTAL, 2, 2))
    calls = array(mc, "calls", (2, TOTAL, 2, 4), "u")
    require((costs > 0).all(), "invalid paired cost")
    require(costs[..., 0].sum() <= mc["sample_wall"] <= mc["mc_wall"], "wall budget")
    require(costs[..., 1].sum() <= mc["mc_cpu"], "cpu budget")
    require((calls[..., 1::2] <= calls[..., ::2]).all(), "hit count")
    require((calls[:, :, 0, 1::2] == 0).all(), "uncached hit")
    require((calls[:, :, 1, 0] <= calls[:, :, 0, 0]).all(), "recursive requests")
    for m, keys in words.items():
        loc = {int(w): i for i, w in enumerate(keys)}
        neighbors, flips, doubles, depth = [], [], [], []
        for w in loc:
            up = {i for i in range(n) if w & (1 << (2*i))}
            down = {i for i in range(n) if w & (2 << (2*i))}
            doubles.append(len(up & down))
            depth.append((1 + int(n >= 6)) if min(len(up), len(down)) >= 2 else 0)
            flips.append([loc[w ^ (3 << (2*i))] for i in up ^ down])
            next_rows = []
            for i, j in itertools.product(up, down):
                for a in range(n):
                    b = i+j-a
                    if 0 <= b < n and (a == i or a not in up) and (b == j or b not in down):
                        nxt = w ^ (1 << (2*i)) ^ (2 << (2*j)) ^ (1 << (2*a)) ^ (2 << (2*b))
                        next_rows.append(loc[nxt])
            neighbors.append(next_rows)

        work = [[1]*len(loc)]
        for r in range(1, max(depth)+2):
            work.append([1 + sum(work[r-1][j] for j in row if doubles[j] <= 2*(r-1)+m)
                         for row in neighbors])
        all_requests, extra, top = [], [], []
        for i, row in enumerate(flips):
            top.append(1+len(row))
            all_requests.append(work[depth[i]+1][i] + sum(work[depth[j]][j] for j in row))
            extra.append((1+len(neighbors[i]) if depth[i] else 0) + sum(depth[j] > 0 for j in row))
        draws = mc["words1" if m else "words"]
        indexes = np.searchsorted(keys, draws)
        expected = np.array([all_requests, extra, top], dtype=np.int64)[:, indexes].sum(axis=(2, 3))
        require(np.array_equal(calls[m, :, 0, 0], expected[0]), "uncached recursion count")
        for kernel in (0, 1):
            require(np.array_equal(calls[m, :, kernel, 2], expected[1]), "tensor calls")
        require((calls[m, :, 1, 0] >= expected[2]).all(), "missing top-level calls")
    report["paired_cost_sums"] = costs.sum(axis=1).tolist()
    report["paired_call_sums"] = calls.sum(axis=1).tolist()


def audit(n, mc, ed, trial, report):
    from audit_stats import verify

    require(4 <= n <= 8, "size")
    words, dims, strata = basis(n)
    report.update(n=n, ambiguous=False, m0dim=len(words[0]), m1dim=len(words[1]),
                  dims=dims, blocks=TOTAL)
    identical(ed, "m0dim", len(words[0]))
    identical(ed, "m1dim", len(words[1]))
    identical(ed, "dims", dims)
    identical(trial, "keys", words[0])
    identical(trial, "keys1", words[1])
    identical(mc, "completed", TOTAL)
    for key in ("ed_wall", "ed_cpu", "ed_rss_kb"):
        require(array(ed, key, (), "fiu") >= 0, key)
    for key in ("trial_wall", "trial_cpu", "trial_rss_kb"):
        require(array(trial, key, (), "fiu") >= 0, key)
    for key in ("mc_wall", "mc_cpu", "mc_rss_kb", "sample_wall", "dp_entries"):
        require(array(mc, key, (), "fiu") >= 0, key)
    for product, key in ((ed, "ed_abs_resid"), (trial, "trial_abs_resid")):
        require(0 <= array(product, key, ()) <= 5e-10, key)
    limits = array(mc, "limits", (3,))
    require(1e-10 < limits[0] <= 1 and 0 <= limits[1] <= 2e-8
            and 0 <= limits[2] <= 5e-10, "solver checks")

    lift, l2, difference = rotation(n, words)
    v, h, azero, x = operators(n, words[0])
    v1, h1, aone, x1 = operators(n, words[1])
    moments = {0: azero, 1: aone}
    for m, ham, interaction, swap in ((0, h, v, x), (1, h1, v1, x1)):
        for name, mat in (("H", ham), ("int", interaction), ("X", swap),
                          *moments[m].items()):
            compare(report, f"sym{name}{m}", mat, mat.T)
            if name != "X":
                compare(report, f"X{name}{m}", swap @ mat, mat @ swap)
        compare(report, f"XX{m}", swap @ swap, np.eye(len(swap)))
    compare(report, "intertwineH", lift @ h, h1 @ lift)
    compare(report, "intertwineV", lift @ v, v1 @ lift)
    compare(report, "intertwineX", lift @ x, x1 @ lift)
    rebuilt, direct = ed_check(report, ed, dims, h, moments, l2, x, lift)
    witnesses, frequencies = {}, {}
    for m in (0, 1):
        witnesses[m], frequencies[m] = replay(n, m, strata[m], words[m], mc, report)
    rebuild(n, report, trial, mc, words, v, h, moments, x, lift, l2,
            difference, witnesses, frequencies)
    cost_check(mc, n, words, report)
    verify(report, n, mc, ed, trial, rebuilt, direct)


def main():
    if len(sys.argv) != 6:
        return 2
    _, size, mc_path, ed_path, trial_path, output = sys.argv
    report = {"ok": False, "max_abs": {}, "max_over_tolerance": {},
              "min_metric_ratio": {"trial": 1., "mc": 1.}}
    try:
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        with np.load(mc_path, allow_pickle=False) as mc, np.load(ed_path, allow_pickle=False) as ed, \
                np.load(trial_path, allow_pickle=False) as trial, np.errstate(all="raise"):
            audit(int(size), mc, ed, trial, report)
        report["ok"] = True
    except Exception as exc:
        report["failure"] = type(exc).__name__
        report["detail"] = str(exc)
    # Never print diagnostics, including failures, outside the sealed job.
    try:
        with open(output, "x", encoding="utf-8") as f:
            json.dump(report, f, allow_nan=False, sort_keys=True)
    except Exception:
        return 2
    return 0 if report["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
