"""Fixed-grid, reference-free gap extraction for the N=5 mirror experiment.

Inputs are real, reweighted means.  At each mirror pair the caller has already
subtracted the product of the two one-point means from the singlet two-point
mean, also separately for each deleted chain.  c[t,late,early] is ordered by
V0,V2,V4.  j[t] is the M-averaged current.  t=0,...,11 denotes tau=0.08*t.
The deleted arrays must be aligned by chain, with the same weights used for
all channels.  This module never reads a reference spectrum or a file.

The acceptance flags describe curve quality and jackknife precision only.
Projection depth, step-size effects and agreement with a separate reference
must be assessed externally.  Invalid inputs raise ValueError.  Failed fits
preserve their diagnostics, including meaningful rejected candidates.
"""

import numpy as np


TAU = 0.08 * np.arange(12)
WINDOW_START = {"S": (2, 4, 6), "J": (3, 5, 7)}
WINDOWS = ("early", "main", "late")
SIDES = ("early", "late")
MAX_DRIFT = 0.10
MAX_LOG_RESIDUAL = 0.03


def _real_array(x, shape, name):
    a = np.asarray(x)
    if a.shape != shape or a.dtype.kind not in "iuf":
        raise ValueError(f"{name} requires real numeric shape {shape}")
    a = a.astype(float, copy=False)
    if not np.isfinite(a).all():
        raise ValueError(f"{name} contains non-finite inputs")
    return a


def _singlet(c, reasons):
    # Keep the unsymmetrized residual for all three components.  The real
    # symmetric block is the quadratic form seen by any real trial operator.
    asym = np.max(np.abs(c - c.transpose(0, 2, 1)), axis=(1, 2)).tolist()
    b = c[:, 1:, 1:]
    b = (b + b.transpose(0, 2, 1)) * 0.5
    m, k = b[1], b[3]
    info = dict(basis=[2, 4], indices=[1, 3], condition=None, eigenvalues=None,
                relative_separation=None, residual=None, vector=None)
    diag = np.diag(m)
    if np.any(diag <= 0):
        reasons.append("metric_not_positive_definite")
        return None, info, asym
    scale = 1 / np.sqrt(diag)
    metric = scale[:, None] * m * scale[None, :]
    kernel = scale[:, None] * k * scale[None, :]
    metric = (metric + metric.T) * 0.5
    kernel = (kernel + kernel.T) * 0.5
    try:
        d = np.linalg.eigvalsh(metric)
        if d[0] <= 0:
            reasons.append("metric_not_positive_definite")
            return None, info, asym
        info["condition"] = float(d[1] / d[0])
        if info["condition"] > 1e6:
            reasons.append("metric_ill_conditioned")
        lower = np.linalg.cholesky(metric)
        # W = lower^{-1} kernel lower^{-T}.  No clipping or rank reduction.
        tmp = np.linalg.solve(lower, kernel)
        w = np.linalg.solve(lower, tmp.T).T
        vals, vecs = np.linalg.eigh((w + w.T) * 0.5)
        info["eigenvalues"] = vals.tolist()
        if vals[0] <= 0:
            reasons.append("kernel_not_positive_definite")
        if not 0 < vals[1] < 1:
            reasons.append("leading_root_not_decaying")
        if vals[1] <= 0 or vals[1] == vals[0]:
            reasons.append("no_unique_positive_leading_root")
            return None, info, asym
        info["relative_separation"] = float((vals[1] - vals[0]) / vals[1])
        if info["relative_separation"] < 1e-6:
            reasons.append("roots_unresolved")
        v = scale * np.linalg.solve(lower.T, vecs[:, 1])
    except np.linalg.LinAlgError:
        reasons.append("gevp_solve_failed")
        return None, info, asym
    v /= np.linalg.norm(v)
    if v[np.argmax(np.abs(v))] < 0:
        v = -v
    info["vector"] = v.tolist()
    denom = np.linalg.norm(k) + vals[1] * np.linalg.norm(m)
    info["residual"] = float(np.linalg.norm(k @ v - vals[1] * (m @ v)) / denom)
    if info["residual"] > 1e-10:
        reasons.append("gevp_residual")
    return np.einsum("i,tij,j->t", v, b, v), info, asym


def _fit(curve, start, label, reasons):
    ids = list(range(start, start + 5))
    fit = dict(indices=ids, gap=None, max_abs_log_residual=None)
    if curve is None:
        return fit
    if np.any(curve[ids] <= 0):
        reasons.append(f"{label}_nonpositive_point")
        return fit
    x = TAU[ids] - TAU[ids].mean()
    y = np.log(curve[ids])
    y -= y.mean()
    gap = -float((x @ y) / (x @ x))
    fit.update(gap=gap, max_abs_log_residual=float(np.max(np.abs(y + gap * x))))
    if gap <= 0:
        reasons.append(f"{label}_nonpositive_gap")
    return fit


def _channel(name, data):
    reasons = []
    out = dict(reasons=reasons, mc=None)
    if name == "S":
        curve, out["gevp"], out["asymmetry"] = _singlet(data, reasons)
        out["v0_diagonal"] = data[:, 0, 0].tolist()
    else:
        curve = data
    out["curve"] = None if curve is None else curve.tolist()
    fits = {w: _fit(curve, start, w, reasons)
            for w, start in zip(WINDOWS, WINDOW_START[name])}
    out["windows"] = fits
    gap = fits["main"]["gap"]
    out["candidate_gap"] = gap
    # Every deletion must admit all three positive fits and a valid GEVP.
    # Shape and uncertainty gates apply only to the full estimate.
    out["solvable"] = not reasons
    if gap is not None and fits["main"]["max_abs_log_residual"] > MAX_LOG_RESIDUAL:
        reasons.append("main_log_residual")
    drift = {}
    for w in SIDES:
        side = fits[w]["gap"]
        d = None if gap is None or gap <= 0 or side is None else side / gap - 1
        drift[w] = d
        if d is not None and abs(d) > MAX_DRIFT:
            reasons.append(f"{w}_drift")
    out["relative_drift"] = drift
    out["accepted"] = not reasons
    out["gap"] = gap if out["accepted"] else None
    return out


def _factors(samples):
    # Center relative to a common sample so identical replicates give exact
    # zero, even if the mean of repeated floating-point values rounds off.
    x = np.asarray(samples, dtype=float)
    delta = x - x[0]
    return (delta - delta.mean(axis=0)) * np.sqrt((len(x) - 1) / len(x))


def _se(samples):
    return np.linalg.norm(_factors(samples), axis=0)


def _mc_channel(name, full, inputs, reps):
    reasons = full["reasons"]
    invalid = [i for i, rep in enumerate(reps) if not rep["solvable"]]
    repeated = bool(np.all(inputs == inputs[0]))
    mc = dict(n_chains=len(reps), invalid_loo=invalid,
              invalid_loo_reasons={str(i): reps[i]["reasons"] for i in invalid},
              identical_loo_inputs=repeated, zero_variance_gap=None,
              zero_variance_curve_indices=None, curve_se=None, gap_se=None,
              relative_drift_se={}, drift_upper={})
    full["mc"] = mc
    if repeated:
        reasons.append("identical_loo_inputs")
    if invalid:
        reasons.append("invalid_loo")
    # When a particular quantity exists on every deletion it is reported,
    # even for a rejected channel.  Never calculate on a filtered subset.
    if all(r["curve"] is not None for r in reps):
        se = _se([r["curve"] for r in reps])
        mc["curve_se"] = se.tolist()
        mc["zero_variance_curve_indices"] = np.flatnonzero(se == 0).tolist()
        if full["curve"] is not None:
            lo, _, hi = WINDOW_START[name]
            idx = np.arange(lo, hi + 5)
            weak = idx[np.asarray(full["curve"])[idx] < 5 * se[idx]]
            mc["low_signal_indices"] = weak.tolist()
            if weak.size:
                reasons.append("point_signal_below_5se")
    if all(r["candidate_gap"] is not None for r in reps):
        err = float(_se([r["candidate_gap"] for r in reps]))
        mc["gap_se"] = err
        mc["zero_variance_gap"] = err == 0
        gap = full["candidate_gap"]
        if gap is not None and err > 0.10 * gap:
            reasons.append("gap_relative_se")
    for w in SIDES:
        drifts = [r["relative_drift"][w] for r in reps]
        err = None if None in drifts else float(_se(drifts))
        mc["relative_drift_se"][w] = err
        drift = full["relative_drift"][w]
        upper = None if drift is None or err is None else abs(drift) + 1.96 * err
        mc["drift_upper"][w] = upper
        if upper is not None and upper > MAX_DRIFT:
            reasons.append(f"{w}_paired_drift")
    full["accepted"] = not reasons
    full["gap"] = full["candidate_gap"] if full["accepted"] else None


def _ratio(s, j, loo=None):
    num = None if s["candidate_gap"] is None else 2 * s["candidate_gap"]
    den = j["candidate_gap"]
    candidate = None if num is None or den is None or den <= 0 else num / den
    reasons = [f"{key}_rejected" for key, r in (("S", s), ("J", j)) if not r["accepted"]]
    mc = None
    if loo is not None:
        invalid = sorted(set(s["mc"]["invalid_loo"] + j["mc"]["invalid_loo"]))
        mc = dict(invalid_loo=invalid, ratio_se=None, cov_S_J=None, cov_2S_J=None,
                  covariance_2S_J=None, zero_variance_ratio=None)
        pairs = [(a["candidate_gap"], b["candidate_gap"]) for a, b in loo]
        if all(x is not None and y is not None for x, y in pairs):
            x, y = np.asarray(pairs).T
            factors = _factors(np.column_stack([2 * x, y]))
            cov = factors.T @ factors
            mc.update(covariance_2S_J=cov.tolist(), cov_2S_J=float(cov[0, 1]),
                      cov_S_J=float(cov[0, 1] / 2))
            if np.all(y > 0):
                err = float(_se(2 * x / y))
                mc.update(ratio_se=err, zero_variance_ratio=err == 0)
    return dict(accepted=not reasons, reasons=reasons, candidate_ratio=candidate,
                ratio=candidate if not reasons else None, numerator=num, denominator=den,
                mc=mc)


def extract(c, j):
    """Return S, J and 2S/J diagnostics for a single deterministic curve set."""
    s = _channel("S", _real_array(c, (12, 3, 3), "c"))
    current = _channel("J", _real_array(j, (12,), "j"))
    return {"S": s, "J": current, "ratio": _ratio(s, current)}


def extract_mc(c, j, loo_c, loo_j):
    """Recompute the analysis on every aligned whole-chain deletion."""
    n = len(loo_c)
    if n < 3:
        raise ValueError("at least three independent chains are required")
    cs = _real_array(loo_c, (n, 12, 3, 3), "loo_c")
    js = _real_array(loo_j, (n, 12), "loo_j")
    full = extract(c, j)
    reps = [(_channel("S", a), _channel("J", b)) for a, b in zip(cs, js)]
    _mc_channel("S", full["S"], cs, [a for a, _ in reps])
    _mc_channel("J", full["J"], js, [b for _, b in reps])
    full["ratio"] = _ratio(full["S"], full["J"], reps)
    return full
