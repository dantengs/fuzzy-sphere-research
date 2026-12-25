"""Independent audit for the frozen Ising v2 plan, commit 7ba3712.

Read-only implementation review. No numerical workflow or tests were run.
尚未进行真实数据核验。
"""

import os

# The worker must establish these before its first NumPy/SciPy import.
os.environ["OPENBLAS_CORETYPE"] = "Haswell"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

import math

import numpy as np
from scipy.linalg.lapack import dsyev
from scipy.stats import t


_TOL = 2e-9
_WIDTH = (3, 2, 2)
_DEPTH = ("primary", "diagnostic")
_CHANNEL = ("even_scalar", "odd_scalar", "even_tensor")
_COORD = (
    "E0", "Esigma", "Eepsilon", "ET",
    "g_sigma", "g_epsilon", "g_T", "Delta_sigma", "Delta_epsilon",
)
_GROUPS = (("pool", 0, 256), ("first", 0, 128), ("second", 128, 256))


def _require(condition, code):
    if not condition:
        raise ValueError(code)


def _array(x, shape, code):
    a = np.asarray(x)
    _require(a.shape == shape and a.dtype.kind in "fiu", code)
    a = np.asarray(a, dtype=np.float64)
    _require(np.isfinite(a).all(), code)
    return a


def _compare(actual, expected, code):
    _require(actual.shape == expected.shape, code)
    _require(np.isfinite(actual).all() and np.isfinite(expected).all(), code)
    _require(np.all(np.abs(actual - expected) <= _TOL * (1 + np.abs(expected))), code)


def _dimensions(n):
    # Each occupied spin-x orbital contributes its exchange eigenvalue.
    # Use twice the magnetic weight throughout, including half-integer s.
    counts = {(0, 0, 1): 1}
    for i in range(n):
        weight = 2 * i - (n - 1)
        for parity in (1, -1):
            updated = counts.copy()
            for (k, m, x), multiplicity in counts.items():
                if k < n:
                    key = (k + 1, m + weight, x * parity)
                    updated[key] = updated.get(key, 0) + multiplicity
            counts = updated
    return [
        counts.get((n, 2 * ell, x), 0)
        - counts.get((n, 2 * ell + 2, x), 0)
        for ell, x in ((0, 1), (0, -1), (2, 1))
    ]


def _metadata(total, failures):
    n = total["n"]
    _require(type(n) is int and 4 <= n <= 8, "invalid_size")
    shift = 9.5 * (n * n // 4) + 6.32 * n + 1
    steps = [math.ceil(k * shift) for k in (1.5, 2.5)]
    dims = _dimensions(n)
    for key, shape in (
        ("steps", (2,)), ("dims", (3,)),
        ("ranks", (2, 3)), ("spans", (2, 3)),
    ):
        a = np.asarray(total[key])
        _require(a.shape == shape and a.dtype.kind in "iu", "invalid_" + key)
    _require(list(total["steps"]) == steps, "iteration_schedule")
    _require(list(total["dims"]) == dims, "sector_dimensions")
    for d, depth in enumerate(_DEPTH):
        for c, channel in enumerate(_CHANNEL):
            tag = f"{depth}.{channel}"
            rank = int(total["ranks"][d][c])
            span = int(total["spans"][d][c])
            if rank != _WIDTH[c]:
                failures.append("retained_rank." + tag)
            if n >= 7 and rank >= dims[c]:
                failures.append("retained_saturation." + tag)
            if n == 4 and c == 1 and rank != dims[c]:
                failures.append("control_saturation." + tag)
            _require(0 <= rank <= dims[c], "invalid_rank." + tag)
            _require(
                rank <= span <= min(dims[c], (steps[d] + 1) * _WIDTH[c]),
                "invalid_span." + tag,
            )
    # The relative SVD cutoff uses each concatenation's own largest
    # singular value. Its reported numerical rank need not be monotone.


def _moments(value, deleted):
    m = len(deleted)
    # Center shifts before summing to preserve small delete-group changes.
    shifts = deleted - value
    mean = np.array([math.fsum(column) / m for column in shifts.T])
    centered = shifts - mean
    covariance = (centered.T @ centered) * ((m - 1) / m)
    return {
        "bias": (m - 1) * mean,
        "covariance": covariance,
        "se": np.sqrt(np.diag(covariance)),
    }


def _read_mc(mc):
    result = {}
    for name, start, stop in _GROUPS:
        m = stop - start
        fields = {}
        for key, shape in (
            ("value", (18,)), ("se", (18,)), ("bias", (18,)),
            ("covariance", (18, 18)), ("deleted", (m, 18)),
        ):
            fields[key] = _array(mc[name][key], shape, f"invalid.{name}.{key}")
        _require(np.all(fields["se"] >= 0), "negative_se." + name)
        _require(np.all(np.diag(fields["covariance"]) >= 0),
                 "negative_variance." + name)
        for key, expected in _moments(fields["value"], fields["deleted"]).items():
            _compare(fields[key], expected, f"jackknife.{name}.{key}")
        result[name] = fields
    return result


def _check_coordinates(rows, tag, failures):
    # rows has one row per solve, with nine coordinates in frozen order.
    gaps = rows[:, 1:4] - rows[:, :1]
    _compare(rows[:, 4:7], gaps, "gap_identity." + tag)
    for i, j in np.argwhere((gaps <= 0) | (rows[:, 4:7] <= 0)):
        suffix = f".delete_{i}" if len(rows) > 1 else ""
        failures.append(f"positive_gap.{tag}{suffix}.{_COORD[4 + j]}")
    valid = gaps[:, 2] != 0
    _compare(rows[valid, 7:9], 3 * gaps[valid, :2] / gaps[valid, 2:3],
             "ratio_identity." + tag)


def _critical():
    return float(t.ppf(1 - 0.05 / 450, 127))


def _verdict(failures):
    return dict(passed=not failures, failures=list(dict.fromkeys(failures)),
                critical=_critical())


def decide(mc, total, ed):
    """Apply the per-size decision to full, unrounded table records."""
    failures = []
    _metadata(total, failures)
    stats = _read_mc(mc)
    exact = _array(total["values"], (2, 9), "invalid_trial_sum")
    reference = _array(ed, (9,), "invalid_ed")
    _check_coordinates(reference[None, :], "ed", failures)
    c = _critical()
    scale = np.abs(reference).copy()
    scale[:4] = reference[6]
    pool, first, second = (stats[k] for k in ("pool", "first", "second"))

    def check(ok, code):
        if not ok:
            failures.append(code)

    # The 225 contrasts are 5 sizes times (18 pooled sampling, 18
    # replica differences, 9 paired depth differences). The accuracy
    # budgets concern pooled estimates. Bias and tensor resolution
    # concern each reported jackknife, including the two replicas.
    for d, depth in enumerate(_DEPTH):
        sl = slice(9 * d, 9 * (d + 1))
        _check_coordinates(exact[d:d + 1], "sum." + depth, failures)
        for name, group in stats.items():
            tag = f"{name}.{depth}"
            _check_coordinates(group["value"][None, sl], tag, failures)
            _check_coordinates(group["deleted"][:, sl], tag, failures)
            k = 9 * d + 6
            check(group["value"][k] > 10 * group["se"][k],
                  "tensor_resolution." + tag + ".g_T")
            for j, coord in enumerate(_COORD):
                i = 9 * d + j
                check(abs(group["bias"][i]) < 0.5 * group["se"][i] + 1e-8,
                      f"jackknife_bias.{tag}.{coord}")

        for j, coord in enumerate(_COORD):
            i = 9 * d + j
            tag = f"{depth}.{coord}"
            r = scale[j]
            x, s, e = pool["value"][i], exact[d, j], reference[j]
            w = c * pool["se"][i] + 1e-8
            check(abs(x - s) <= w, "sampling." + tag)
            check(w <= 0.015 * r, "interval_width." + tag)
            check(abs(s - e) <= (0.020, 0.010)[d] * r, "trial_ed." + tag)
            check(abs(x - e) + w <= 0.050 * r, "mc_ed." + tag)
            combined = math.hypot(first["se"][i], second["se"][i])
            check(abs(first["value"][i] - second["value"][i])
                  <= c * combined + 1e-8, "replica." + tag)
            if j < 4:
                # The plan gives no additive allowance for deterministic
                # inequalities. The audit tolerance is confined to replay.
                check(s >= e, "variational." + tag)

    # Form paired contrasts before centering. This avoids subtracting
    # nearly equal marginal variances and keeps every nonzero error.
    change = pool["value"][9:] - pool["value"][:9]
    deleted = pool["deleted"][:, 9:] - pool["deleted"][:, :9]
    paired = _moments(change, deleted)
    cov = pool["covariance"]
    contrast_cov = cov[9:, 9:] + cov[:9, :9] - cov[9:, :9] - cov[:9, 9:]
    _compare(contrast_cov, paired["covariance"], "paired_covariance")
    _compare(pool["bias"][9:] - pool["bias"][:9], paired["bias"], "paired_bias")
    for j, coord in enumerate(_COORD):
        delta = exact[1, j] - exact[0, j]
        check(abs(delta) <= 0.015 * scale[j], "trial_depth." + coord)
        check(abs(change[j] - delta) <= c * paired["se"][j] + 1e-8,
              "paired_depth." + coord)
        if j < 4:
            check(delta <= 0, "nonincreasing." + coord)
    return _verdict(failures)


def _symmetric_qr(matrix, vectors):
    # DSYEV uses the classical symmetric QR route. Whitening uses the
    # metric eigenbasis, independently of the generalized GVD driver.
    values, basis, info = dsyev(
        np.asfortranarray(matrix), compute_v=int(vectors), lower=0,
    )
    _require(info == 0 and np.isfinite(values).all(), "symmetric_solver")
    if vectors:
        _require(np.isfinite(basis).all(), "metric_eigenvectors")
    return values, basis


def _solve(arrays, indices, tag, failures):
    roots = []
    for k, blocks in enumerate(arrays):
        d, channel = divmod(k, 3)
        g, a, v = np.mean(blocks[indices], axis=0)
        lam, basis = _symmetric_qr(g, True)
        if lam[-1] <= 0 or lam[0] <= 1e-10 * lam[-1]:
            failures.append(f"metric.{tag}.{_DEPTH[d]}.{_CHANNEL[channel]}")
        if lam[0] <= 0:
            roots.append(None)
            continue
        transform = basis / np.sqrt(lam)
        reduced = transform.T @ (a + v) @ transform
        _require(np.isfinite(reduced).all(), "invalid_whitening")
        energies, _ = _symmetric_qr((reduced + reduced.T) * 0.5, False)
        roots.append(energies)

    result = []
    for d, depth in enumerate(_DEPTH):
        even, odd, tensor = roots[3 * d:3 * d + 3]
        if any(x is None for x in (even, odd, tensor)):
            continue
        energy = np.array([even[0], odd[0], even[1], tensor[0]])
        gaps = energy[1:] - energy[0]
        for j in np.flatnonzero(gaps <= 0):
            failures.append(f"positive_gap.{tag}.{depth}.{_COORD[4 + j]}")
        if gaps[2] == 0:
            continue
        result.extend((*energy, *gaps, *(3 * gaps[:2] / gaps[2])))
    return np.array(result) if len(result) == 18 else None


def evaluate(blocks, mc, total, ed):
    """Recompute all spectra from sealed block means before acceptance."""
    with np.errstate(over="raise", invalid="raise", divide="raise"):
        arrays = []
        for d in range(2):
            for channel, width in enumerate(_WIDTH):
                key = f"b{d}{channel}"
                raw = np.asarray(blocks[key])
                _require(raw.dtype == np.float64, "block_dtype." + key)
                a = _array(raw, (256, 3, width, width), "invalid_block." + key)
                _compare(a, a.swapaxes(-1, -2), "block_symmetry." + key)
                arrays.append(a)

        stats = _read_mc(mc)
        reconstructed = {}
        failures = []
        for name, start, stop in _GROUPS:
            indices = np.arange(start, stop)
            value = _solve(arrays, indices, name, failures)
            # Re-average the actual retained blocks for every deletion.
            deleted = [
                _solve(arrays, np.delete(indices, j), f"{name}.delete_{j}", failures)
                for j in range(len(indices))
            ]
            if value is None or any(row is None for row in deleted):
                # Undefined ratios or indefinite metrics cannot be repaired.
                # Keep the failed solves and never construct substitute data.
                continue
            deleted = np.stack(deleted)
            expected = dict(value=value, deleted=deleted, **_moments(value, deleted))
            reconstructed[name] = expected
            for key, array in expected.items():
                _compare(stats[name][key], array, f"independent.{name}.{key}")

        verdict = decide(mc, total, ed)
        _require(not failures and len(reconstructed)==3, "independent_metric_or_gap")
        _require(decide(reconstructed, total, ed) == verdict, "independent_classification")
        return verdict
