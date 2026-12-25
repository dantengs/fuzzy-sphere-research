"""Blind raw-domain analysis of the 12 mirror pairs, with no reference inputs.

Caller supplies the real connected S matrix (t, late, early), basis V0,V2,V4,
and the real M-averaged J correlator (t,).  Every leading row of loo_c and
loo_j must be an aligned, independently reweighted whole-chain deletion.
The supplied means, including their disconnected subtractions, are used as is.

For S the fitted matrix is u u^T exp(-a d) + w w^T exp(-(a+b) d).
For J it is A exp(-a d). d counts steps of 0.08 from each window's start.
Observed entries, including negative ones, are never log-transformed for fitting.
This finite-state ansatz is testable, not an assertion of exact saturation.
Acceptance here covers fit quality and precision.  Checks against independent
spectra, projection depth and time discretization belong to the external gate.
"""

import numpy as np
from scipy.optimize import least_squares
from scipy.special import gammaincc


# Public, JSON-serializable protocol. Endpoints are inclusive.
RULES = {
    "version": "raw-psd-2pole-v1",
    "dt_pair": 0.08,
    "S": {"main": [2, 10], "early": [2, 8], "late": [4, 10]},
    "J": {"main": [3, 11], "early": [3, 9], "late": [5, 11]},
    "diagonal_shrinkage": 0.5, "min_chains": 3,
    "max_condition": 1e6, "min_two_step_root_separation": 1e-6,
    "max_relative_se": 0.10, "max_relative_drift": 0.10, "se_multiplier": 1.96,
    "box_width": 5, "min_box_snr": 5.0, "max_box_log_residual": 0.03,
    "max_exact_center_log_residual": 0.03, "max_exact_raw_relative_norm": 0.03,
    "min_raw_residual_score": 0.01,
    "optimizer_tolerance": 1e-11, "max_evaluations": 250,
    "near_tie_cost_rtol": 1e-8,
}
SIDES = ("early", "late")
SQ2 = np.sqrt(2.0)


def _real(x, shape, label):
    a = np.asarray(x)
    if a.shape != shape or a.dtype.kind not in "iuf":
        raise ValueError(f"{label} must be real with shape {shape}")
    a = a.astype(float, copy=False)
    if not np.isfinite(a).all():
        raise ValueError(f"nonfinite {label}")
    return a


def _series(c, j):
    # isometry from real symmetric 2x2 matrices to R^3 in Frobenius norm.
    c = _real(c, (12, 3, 3), "c")
    j = _real(j, (12,), "j")
    s = np.column_stack((c[:, 1, 1], (c[:, 1, 2] + c[:, 2, 1]) / SQ2, c[:, 2, 2]))
    return s, j[:, None]


def _matrix(row):
    x, y, z = row
    return np.array([[x, y / SQ2], [y / SQ2, z]])


def _outer(v):
    x, y = v
    return np.array([x*x, SQ2*x*y, y*y])


def _douter(v):
    x, y = v
    return np.array([[2*x, 0.], [SQ2*y, SQ2*x], [0., 2*y]])


def _model(x, steps):
    """Return the model and its analytic Jacobian in time-major order."""
    d = steps[:, None]
    slow = np.exp(-x[0] * d)
    if len(x) == 2:
        y = x[1] * slow
        return y, np.column_stack((-d * y, slow))
    fast = np.exp(-(x[0] + x[1]) * d)
    tail = fast * _outer(x[4:6])
    y = slow * _outer(x[2:4]) + tail
    jac = np.column_stack(((-d*y).ravel(), (-d*tail).ravel(),
                           np.kron(slow, _douter(x[2:4])),
                           np.kron(fast, _douter(x[4:6]))))
    return y, jac


def _starts(data):
    """Fixed generic starts plus a moment-pencil start if mathematically defined."""
    h = np.log(2.)
    if data.shape[1] == 1:
        return [np.array([a, 1.]) for a in (h / (len(data)-1), h)]
    # Two half-life scales in grid units, with opposite mode assignments.
    starts = [np.array([h / (len(data)-1), h, 1., 0., 0., 1.]),
              np.array([h / 2, 1.5*h, 0., 1., 1., 0.])]
    # The same high-variance and low-variance directions need not be tied to
    # either axis. This third fixed start spans the diagonal and anti-diagonal.
    starts.append(np.array([h / 2, h, 1/SQ2, 1/SQ2, 1/SQ2, -1/SQ2]))
    try:
        lower = np.linalg.cholesky(_matrix(data[:3].sum(axis=0)))
        tmp = np.linalg.solve(lower, _matrix(data[2:5].sum(axis=0)))
        pencil = np.linalg.solve(lower, tmp.T).T
        lam, vec = np.linalg.eigh(0.5 * (pencil + pencil.T))
        if 0 < lam[0] < lam[1] < 1:
            q = np.sqrt(lam)
            modes = (lower @ vec) / np.sqrt(1 + q + lam)
            starts.append(np.r_[-np.log(q[1]), np.log(q[1]/q[0]), modes[:, 1], modes[:, 0]])
    except np.linalg.LinAlgError:
        pass  # This optional initialization has no bearing on sample inclusion.
    return starts


def _optimize(data, weight):
    steps = np.arange(len(data))
    starts = _starts(data)
    low = np.full(len(starts[0]), -np.inf)
    low[:2] = 0.
    tol = RULES["optimizer_tolerance"]

    def residual(x):
        return weight @ (_model(x, steps)[0] - data).ravel()

    def jac(x):
        return weight @ _model(x, steps)[1]

    fits = [least_squares(residual, s, jac=jac, bounds=(low, np.inf), method="trf",
                          ftol=tol, xtol=tol, gtol=tol, max_nfev=RULES["max_evaluations"])
            for s in starts]
    # The least objective always wins, even if it fails a downstream check.
    best = min(fits, key=lambda f: f.cost)
    why = []
    if not best.success:
        why.append("optimizer_failed")
    tied = [f for f in fits
            if f.cost - best.cost <= RULES["near_tie_cost_rtol"] * (1 + best.cost)]
    if any(abs(f.x[0] - best.x[0]) > RULES["max_relative_drift"] * best.x[0]
           for f in tied):
        why.append("ambiguous_best_minimum")
    return best, why, [{"cost": float(f.cost), "status": int(f.status),
                        "nfev": int(f.nfev), "gap": float(f.x[0]/RULES["dt_pair"])}
                       for f in fits]


def _covariance(deletions, drop=None):
    """Pseudovalue covariance of a mean. Recenter after each deletion.

    Full weights equal the usual jackknife covariance.  At a deletion the
    weights use the other n-1 original pseudovalues (linearized covariance
    update, no assumption that a second set of raw deletions was supplied).
    The fitted data themselves always come from the caller's exact deletion.
    """
    n = len(deletions)
    x = deletions.reshape(n, -1)
    if drop is not None:
        x = np.delete(x, drop, axis=0)
    d = (n - 1) * (x - x[0])
    d -= d.mean(axis=0)
    return (d.T @ d) / (len(x) * (len(x) - 1))


def _whiten(cov):
    if np.any(np.diag(cov) <= 0):
        raise ValueError("zero_variance_raw_input")
    sigma = np.sqrt(np.diag(cov))
    corr = cov / sigma[:, None] / sigma[None, :]
    shrink = RULES["diagonal_shrinkage"]
    lower = np.linalg.cholesky((1 - shrink) * corr + shrink * np.eye(len(cov)))
    return np.linalg.solve(lower, np.diag(1 / sigma))


def _residual_score(fit, weight, cov):
    # Moment-matched reference for the weighted sum of squared raw residuals.
    # Correlation shrinkage changes the spectrum of this quadratic form.
    # This is a diagnostic, not a calibrated finite-sample goodness-of-fit p.
    q, _ = np.linalg.qr(fit.jac, mode="reduced")
    projected = weight - q @ (q.T @ weight)
    v = projected @ cov @ projected.T
    tr = float(np.trace(v))
    tr2 = float(np.sum(v * v))
    if tr <= 0 or tr2 <= 0:
        return None
    df = tr * tr / tr2
    return float(gammaincc(0.5 * df, fit.cost * tr / tr2))


def _condition(matrix):
    norms = np.linalg.norm(matrix, axis=0)
    if np.any(norms == 0):
        return None
    cond = float(np.linalg.cond(matrix / norms))
    return cond if np.isfinite(cond) else None


def _window(series, bounds, cov, check_raw):
    start, end = bounds
    obs = series[start:end+1]
    flat = np.arange(start * series.shape[1], (end+1) * series.shape[1])
    out = dict(indices=list(range(start, end+1)), gap=None, reasons=[])
    why = out["reasons"]
    # Coordinate scaling by the largest observed absolute diagonal. In the
    # statistical fit this congruence is also applied to the covariance.
    if obs.shape[1] == 3:
        diag = np.max(np.abs(obs[:, [0, 2]]), axis=0)
        scale = np.array([diag[0], np.sqrt(diag[0] * diag[1]), diag[1]])
    else:
        scale = np.max(np.abs(obs), axis=0)
    if np.any(scale <= 0):
        why.append("zero_diagonal_scale")
        return out
    data = obs / scale
    if cov is None:
        weight = np.eye(data.size)
    else:
        divisor = np.tile(scale, len(data))
        cov = cov[np.ix_(flat, flat)] / divisor[:, None] / divisor[None, :]
        try:
            weight = _whiten(cov)
        except (ValueError, np.linalg.LinAlgError) as exc:
            why.append(str(exc))
            return out
    fit, problems, trials = _optimize(data, weight)
    why.extend(problems)
    x = fit.x
    out.update(gap=float(x[0]/RULES["dt_pair"]), trials=trials,
               weighted_ss=float(2 * fit.cost), jacobian_condition=_condition(fit.jac))
    if out["jacobian_condition"] is None or out["jacobian_condition"] > RULES["max_condition"]:
        why.append("unidentified_fit")
    if fit.active_mask[0] or x[0] <= 0:
        why.append("nonpositive_gap_boundary")
    if obs.shape[1] == 3:
        u, w = np.sqrt(diag) * x[2:4], np.sqrt(diag) * x[4:6]
        out.update(slow_vector=u.tolist(), fast_vector=w.tolist(),
                   fast_gap=float((x[0]+x[1])/RULES["dt_pair"]),
                   relative_separation=float(-np.expm1(-2*x[1])))
        if out["relative_separation"] < RULES["min_two_step_root_separation"]:
            why.append("unresolved_roots")
        # The projected observable annihilates the fitted fast mode.
        # Its direction has unit Euclidean norm in the original V2,V4 basis.
        if np.linalg.norm(w) == 0:
            why.append("missing_fast_mode")
            return out
        v = np.array([-w[1], w[0]]) / np.linalg.norm(w)
        if v[np.argmax(np.abs(v))] < 0:
            v *= -1
        out["direction"] = v.tolist()
        out["amplitude"] = float((v @ u)**2)
        # Normalized Gram condition equals the squared condition of the
        # amplitude matrix with normalized operator rows.
        cond = _condition(np.stack([u, w]))
        out["metric_condition"] = None if cond is None else float(cond * cond)
        if cond is None or cond > np.sqrt(RULES["max_condition"]):
            why.append("ill_conditioned_metric")
    else:
        out["amplitude"] = float(x[1] * scale[0])
        if fit.active_mask[1]:
            why.append("amplitude_boundary")
    if out["amplitude"] <= 0:
        why.append("nonpositive_amplitude")
    if check_raw:
        prediction = _model(x, np.arange(len(data)))[0]
        out["raw_prediction"] = (prediction * scale).tolist()
        out["relative_raw_norm"] = float(np.linalg.norm(data-prediction) / np.linalg.norm(data))
        if cov is None:
            if out["relative_raw_norm"] > RULES["max_exact_raw_relative_norm"]:
                why.append("exact_raw_residual")
        else:
            score = _residual_score(fit, weight, cov)
            out["raw_residual_score"] = score
            if score is None or score < RULES["min_raw_residual_score"]:
                why.append("raw_residual")
    return out


def _positive_log_error(observed, fitted):
    if np.any(observed <= 0) or np.any(fitted <= 0):
        return None
    return float(np.max(np.abs(np.log(observed) - np.log(fitted))))


def _estimate(name, series, cov, full):
    fits = {}
    reasons = []
    for label, bounds in RULES[name].items():
        fit = _window(series, bounds, cov, full and label == "main")
        fits[label] = fit
        reasons.extend(f"{label}_{r}" for r in fit["reasons"])
    main = fits["main"]
    gap = main["gap"]
    out = dict(windows=fits, candidate_gap=gap, reasons=reasons, curve=None,
               boxes=None, relative_drift={}, mc=None)
    for label in SIDES:
        other = fits[label]["gap"]
        drift = None if gap is None or gap <= 0 or other is None else other/gap - 1.
        out["relative_drift"][label] = drift
        if full and drift is not None and abs(drift) > RULES["max_relative_drift"]:
            reasons.append(f"{label}_drift")
    if "amplitude" not in main:
        return out
    if name == "S":
        curve = series @ _outer(main["direction"])
    else:
        curve = series[:, 0]
    out["curve"] = curve.tolist()
    first, last = RULES[name]["main"]
    observed = curve[first:last+1]
    predicted = main["amplitude"] * np.exp(-gap * RULES["dt_pair"] * np.arange(len(observed)))
    # A fixed positive sum of five shifts preserves each exponential slope.
    # All nine unsmoothed observations have already entered the raw objective.
    kernel = np.ones(RULES["box_width"])
    boxes = np.convolve(observed, kernel, mode="valid")
    targets = np.convolve(predicted, kernel, mode="valid")
    out.update(boxes=boxes.tolist(), box_prediction=targets.tolist(),
               box_centers=list(range(first+2, last-1)))
    if full:
        error = _positive_log_error(boxes, targets)
        main["max_abs_log_residual"] = error
        if error is None or error > RULES["max_box_log_residual"]:
            reasons.append("box_log_residual")
        raw_error = _positive_log_error(observed[2:-2], predicted[2:-2])
        main["center_raw_log_residual"] = raw_error
        if cov is None and (raw_error is None or raw_error > RULES["max_exact_center_log_residual"]):
            reasons.append("exact_center_log_residual")
    return out


def _factors(values):
    x = np.asarray(values, dtype=float)
    centered = x - x[0]
    return (centered - centered.mean(axis=0)) * np.sqrt((len(x)-1) / len(x))


def _se(values):
    return np.linalg.norm(_factors(values), axis=0)


def _statistics(out, reps, repeated):
    why = out["reasons"]
    invalid = [i for i, r in enumerate(reps) if r["reasons"]]
    mc = dict(n_chains=len(reps), invalid_loo=invalid,
              invalid_loo_reasons={str(i): reps[i]["reasons"] for i in invalid},
              identical_loo_inputs=repeated, zero_variance_gap=None,
              gap_se=None, curve_se=None, box_se=None,
              relative_drift_se={}, drift_upper={},
              deletion_weight_method="recenter_remaining_linearized_pseudovalues")
    out["mc"] = mc
    if repeated:
        why.append("identical_loo_inputs")
    if invalid:
        why.append("invalid_loo")
    # A statistic is evaluated only when that quantity exists on every
    # deletion. Errors survive as diagnostics even if a quality gate failed.
    if all(r["candidate_gap"] is not None for r in reps):
        err = float(_se([r["candidate_gap"] for r in reps]))
        mc.update(gap_se=err, zero_variance_gap=err == 0)
        if out["candidate_gap"] is not None and err > RULES["max_relative_se"] * out["candidate_gap"]:
            why.append("gap_relative_se")
    if all(r["boxes"] is not None for r in reps):
        curve_se = _se([r["curve"] for r in reps])
        box_se = _se([r["boxes"] for r in reps])
        mc.update(curve_se=curve_se.tolist(), box_se=box_se.tolist(),
                  zero_variance_curve_indices=np.flatnonzero(curve_se == 0).tolist())
        if out["boxes"] is not None:
            weak = np.asarray(out["boxes"]) < RULES["min_box_snr"] * box_se
            mc["weak_box_centers"] = np.asarray(out["box_centers"])[weak].tolist()
            if weak.any():
                why.append("box_signal_below_5se")
    for label in SIDES:
        values = [r["relative_drift"][label] for r in reps]
        err = None if None in values else float(_se(values))
        mc["relative_drift_se"][label] = err
        drift = out["relative_drift"][label]
        upper = None if err is None or drift is None else abs(drift) + RULES["se_multiplier"]*err
        mc["drift_upper"][label] = upper
        if upper is not None and upper > RULES["max_relative_drift"]:
            why.append(f"{label}_paired_drift")


def _channel(name, series, deletions):
    reps = None
    if deletions is None:
        out = _estimate(name, series, None, True)
    else:
        same = bool(np.all(deletions == deletions[0]))
        if same:
            # A repeated series cannot supply a covariance. Keep deterministic
            # diagnostics, explicitly reject the statistical interpretation.
            out = _estimate(name, series, None, True)
            reps = [_estimate(name, deletions[0], None, False)] * len(deletions)
        else:
            out = _estimate(name, series, _covariance(deletions), True)
            reps = [_estimate(name, data, _covariance(deletions, i), False)
                    for i, data in enumerate(deletions)]
        _statistics(out, reps, same)
    out["accepted"] = not out["reasons"]
    out["gap"] = out["candidate_gap"] if out["accepted"] else None
    return out, reps


def _ratio(s, j, sr, jr):
    x = s["candidate_gap"]
    num = None if x is None else 2*x
    den = j["candidate_gap"]
    candidate = None if num is None or den is None or den <= 0 else num/den
    reasons = [f"{key}_rejected" for key, r in (("S", s), ("J", j)) if not r["accepted"]]
    mc = None
    if sr is not None:
        invalid = sorted(set(s["mc"]["invalid_loo"] + j["mc"]["invalid_loo"]))
        mc = dict(invalid_loo=invalid, ratio_se=None, cov_S_J=None, cov_2S_J=None,
                  covariance_2S_J=None, zero_variance_ratio=None)
        pairs = [(a["candidate_gap"], b["candidate_gap"]) for a, b in zip(sr, jr)]
        if all(a is not None and b is not None for a, b in pairs):
            a, b = np.asarray(pairs).T
            f = _factors(np.column_stack([2*a, b]))
            cov = f.T @ f
            mc.update(covariance_2S_J=cov.tolist(), cov_2S_J=float(cov[0, 1]),
                      cov_S_J=float(cov[0, 1]/2))
            if np.all(b > 0):
                err = float(_se(2*a/b))
                mc.update(ratio_se=err, zero_variance_ratio=err == 0)
    return dict(accepted=not reasons, reasons=reasons, candidate_ratio=candidate,
                ratio=candidate if not reasons else None, numerator=num, denominator=den,
                mc=mc)


def _run(c, j, deleted_s=None, deleted_j=None):
    data_s, data_j = _series(c, j)
    s, sr = _channel("S", data_s, deleted_s)
    current, jr = _channel("J", data_j, deleted_j)
    c = np.asarray(c, dtype=float)
    s["asymmetry"] = np.max(np.abs(c - c.transpose(0, 2, 1)), axis=(1, 2)).tolist()
    s["v0_diagonal"] = c[:, 0, 0].tolist()
    return {"S": s, "J": current, "ratio": _ratio(s, current, sr, jr),
            "protocol": RULES["version"]}


def extract(c, j):
    """Deterministic fit, with raw-matrix and pointwise exact-curve checks."""
    return _run(c, j)


def extract_mc(c, j, loo_c, loo_j):
    """Joint statistical analysis. Every deletion row is retained in order."""
    n = len(loo_c)
    if n < RULES["min_chains"]:
        raise ValueError("at least three independent chains are required")
    cs = _real(loo_c, (n, 12, 3, 3), "loo_c")
    js = _real(loo_j, (n, 12), "loo_j")
    s, current = zip(*(_series(a, b) for a, b in zip(cs, js)))
    return _run(c, j, np.asarray(s), np.asarray(current))
