"""Frozen-bracket PQMC spectroscopy; no reference data or coupling retuning.

All spectral estimates come from the existing correlator reduction. Errors use
first-order propagation of measured gap covariance, or a Cauchy upper bound.
The existing alpha_qmc convention is a time scale (2/E_J); alpha_J here is its
inverse, an energy scale (E_J/2).
"""
from __future__ import annotations

import copy
import math

import numpy as np

from cluster.g_cal_analysis import theta_gate


PAIRS = (("dphi", "phi_perp", 1.), ("ddphi", "phi_perp", 2.),
         ("dJ", "current_J", 1.), ("dT", "tensor_T", 1.),
         ("dt3", "t3", 1.), ("dt4", "t4", 1.))
BRANCHES = ("minus", "center", "plus")


def _finite(x):
    return isinstance(x, (float, int, np.number)) and not isinstance(x, bool) and math.isfinite(x)


def _valid(row):
    return (_finite(row.get("value")) and _finite(row.get("se"))
            and row["se"] >= 0 and row.get("status", "ok") == "ok")


def _z(value, se):
    return abs(value) / se if se > 0 else (0. if abs(value) < 1e-12 else None)


def _json_safe(value):
    if isinstance(value, dict):
        return {k: _json_safe(v) for k,v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_safe(v) for v in value]
    if isinstance(value, np.generic):
        value = value.item()
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return value


def _covariance(corr, names, errors):
    record = corr.get("gap_covariance") or {}
    try:
        labels = record["channels"]
        if len(set(labels)) != len(labels) or not all(k in labels for k in names):
            return None
        whole = np.asarray(record["matrix"], dtype=float)
        if whole.shape != (len(labels), len(labels)):
            return None
        idx = [labels.index(k) for k in names]
        cov = whole[np.ix_(idx, idx)]
        scale = max(float(np.max(errors ** 2)), np.finfo(float).tiny)
        if (not np.all(np.isfinite(cov))
                or not np.allclose(cov, cov.T, rtol=1e-7, atol=scale * 1e-12)
                or not np.allclose(np.diag(cov), errors ** 2, rtol=1e-5, atol=scale * 1e-12)
                or np.min(np.linalg.eigvalsh(cov)) < -1e-10 * scale):
            return None
        return cov
    except (KeyError, ValueError, TypeError, IndexError):
        return None


def _error(gradient, covariance, errors):
    if covariance is not None:
        return float(np.sqrt(max(0., gradient @ covariance @ gradient)))
    return float(np.sum(abs(gradient) * errors))


def _dimension(gap, alpha, alpha_gradient, index, covariance, errors):
    gradient = -gap * alpha_gradient / alpha ** 2
    gradient[index] += 1. / alpha
    return {"value": float(gap / alpha), "se": _error(gradient, covariance, errors),
            "uncertainty": "measured_gap_covariance_delta_method" if covariance is not None else "covariance_free_upper_bound"}


def _free_scale(names, values, errors, cov, eligible):
    rows, pairs = [], []
    for high, low, level in PAIRS:
        if high not in names or low not in names or not (eligible.get(high) and eligible.get(low)):
            continue
        row = np.zeros(len(names))
        row[names.index(high)], row[names.index(low)] = 1. / level, -1. / level
        rows.append(row)
        pairs.append({"descendant": high, "parent": low, "level": level})
    if not rows:
        return {"status": "insufficient_eligible_descendants", "pairs": []}, None
    design = np.asarray(rows)
    spacings = design @ values
    # Even diagonal-gap fallback retains the shared-parent covariance between
    # dphi-phi and (ddphi-phi)/2. Unknown off-diagonal gap terms are not invented.
    work_cov = cov if cov is not None else np.diag(errors ** 2)
    spacing_cov = design @ work_cov @ design.T
    eigenvalues = np.linalg.eigvalsh(spacing_cov)
    scale = max(float(np.max(abs(eigenvalues))), np.finfo(float).tiny)
    if np.min(eigenvalues) <= 1e-12 * scale:
        return {"status": "singular_spacing_covariance", "pairs": pairs}, None
    precision = np.linalg.inv(spacing_cov)
    one = np.ones(len(rows))
    weights = (precision @ one) / float(one @ precision @ one)
    alpha_gradient = weights @ design
    alpha = float(alpha_gradient @ values)
    if not _finite(alpha) or alpha <= 0:
        return {"status": "nonpositive_alpha_eff", "pairs": pairs}, None
    residual = spacings - alpha
    chi2 = float(residual @ precision @ residual)
    for i, pair in enumerate(pairs):
        grad = design[i] - alpha_gradient
        se = _error(grad, cov, errors)
        pair.update(spacing=float(spacings[i]), residual=float(residual[i]),
                    residual_se=se, residual_z=_z(float(residual[i]), se), weight=float(weights[i]),
                    delta_energy=float(spacings[i]*pair['level']),
                    predicted_delta_energy=float(alpha*pair['level']),
                    energy_residual=float(residual[i]*pair['level']),
                    energy_residual_se=float(se*pair['level']),
                    spacing_convention='energy spacing divided by descendant level')
    return {"status": "ok", "alpha_eff": alpha,
            "alpha_eff_se": _error(alpha_gradient, cov, errors),
            "fit_se_diagonal_or_measured": float(np.sqrt(1. / (one @ precision @ one))),
            "pairs": pairs, "chi2": chi2, "dof": len(rows) - 1,
            "chi2_dof": chi2 / (len(rows) - 1) if len(rows) > 1 else None,
            "spacing_covariance_for_fit": spacing_cov.tolist(),
            "fit_covariance": "measured" if cov is not None else "diagonal_gap_fallback_with_shared_parent_terms",
            "chi2_interpretation": "conditional on measured covariance and fixed weights" if cov is not None else "working-model diagnostic only; unknown cross-channel covariance",
            "uncertainty": "delta_method" if cov is not None else "covariance_free_upper_bound_at_fixed_fit_weights"}, alpha_gradient


def _point(run, peers, source_summary, threshold):
    corr = run.get("correlators") or {}
    channels = corr.get("channels") or {}
    gaps = {name: {"value": ch.get("gap"), "se": ch.get("gap_se"),
                   "status": "ok" if _finite(ch.get("gap")) and ch["gap"] > 0 and _finite(ch.get("gap_se")) and ch["gap_se"] >= 0 else "invalid_or_missing_gap"}
            for name, ch in channels.items() if isinstance(ch, dict)}
    branch = run.get("branch", "")
    if branch == "central":
        branch = "center"
    bracket = source_summary.get("gc_bracket") or []
    if not branch and len(bracket) == 3 and _finite(run.get("g")):
        matches = [b for b, g in zip(BRANCHES, bracket) if _finite(g) and g == run["g"]]
        branch = matches[0] if len(matches) == 1 else "unknown"
    rel = (run.get("fss") or {}).get("so5_rel_anisotropy")
    gate = {"value": rel, "abs_threshold": threshold,
            "passed": _finite(rel) and abs(rel) < threshold,
            "status": ("ok" if abs(rel) < threshold else "failed_anisotropy_gate") if _finite(rel) else "missing_midpoint_fss_anisotropy"}
    names = sorted(k for k, v in gaps.items() if _valid(v))
    values = np.asarray([gaps[k]["value"] for k in names])
    errors = np.asarray([gaps[k]["se"] for k in names])
    cov = _covariance(corr, names, errors) if names else None
    diagnostics, eligible = {}, {}
    for name in gaps:
        diagnostics[name] = theta_gate(run, [name], peers=peers)
        eligible[name] = bool(_valid(gaps[name]) and gate["passed"] and diagnostics[name]["eligible"])
        gaps[name]["eligible"] = eligible[name]
    point = {"n": run.get("n"), "branch": branch, "g": run.get("g"),
             "theta": run.get("theta"), "dt": run.get("dt"), "gaps": gaps,
             "midpoint_anisotropy_gate": gate, "projection_diagnostics": diagnostics,
             "gap_covariance_status": "measured" if cov is not None else ("invalid_or_incomplete" if corr.get("gap_covariance") else "unavailable"),
             "covariance_mode": "measured_gap_covariance" if cov is not None else "diagonal_fit_with_conservative_reported_errors",
             "delta_J2": {}, "free_r": {}, "free_r_summary": {"status": "missing_current"}}
    if "current_J" not in names:
        return point
    j = names.index("current_J")
    aj = values[j] / 2.
    ajgrad = np.zeros(len(names)); ajgrad[j] = .5
    point.update(alpha_J=float(aj), alpha_J_se=float(errors[j] / 2.))
    for i, name in enumerate(names):
        row = _dimension(values[i], aj, ajgrad, i, cov, errors)
        if name == "current_J":
            row.update(value=2., se=0., uncertainty="exact_self_normalization_identity")
        row["eligible"] = bool(eligible[name] and eligible.get("current_J"))
        point["delta_J2"][name] = row
    fit, agrad = _free_scale(names, values, errors, cov, eligible)
    point["free_r_summary"] = fit
    if agrad is None:
        return point
    ae = fit["alpha_eff"]
    rgrad = agrad / aj - ae * ajgrad / aj ** 2
    fit.update(r=float(ae / aj), r_se=_error(rgrad, cov, errors),
               r_eligible=bool(eligible.get("current_J")),
               alpha_eff_alpha_J_covariance=float(agrad @ cov @ ajgrad) if cov is not None else None)
    for i, name in enumerate(names):
        row = _dimension(values[i], ae, agrad, i, cov, errors)
        row["eligible"] = eligible[name]
        point["free_r"][name] = row
    return point


def _wls(points):
    if len(points) < 2:
        return {"status": "insufficient_sizes", "n_sizes": len(points)}
    x = np.asarray([1. / math.sqrt(p["n"]) for p in points])
    y = np.asarray([p["value"] for p in points])
    e = np.asarray([p["se"] for p in points])
    if np.all(e == 0) and np.allclose(y, y[0], rtol=0, atol=1e-12):
        return {"status": "ok", "n_sizes": len(points), "intercept": float(y[0]), "intercept_se": 0.,
                "slope": 0., "slope_se": 0., "chi2": 0., "dof": len(points)-2,
                "chi2_dof": 0. if len(points)>2 else None, "exact_identity": True}
    if np.any(e <= 0):
        return {"status": "nonpositive_fit_errors", "n_sizes": len(points)}
    design = np.column_stack([np.ones(len(x)), x])
    precision = 1. / e ** 2
    normal = design.T @ (precision[:, None] * design)
    if np.linalg.matrix_rank(normal) < 2:
        return {"status": "singular_fit", "n_sizes": len(points)}
    cov = np.linalg.inv(normal)
    influence = cov @ (design.T * precision)
    beta = influence @ y
    if np.allclose(y, y[0], rtol=0, atol=8*np.finfo(float).eps*max(1.,abs(float(y[0])))):
        beta[0], beta[1] = y[0], 0.
    residuals = y - design @ beta
    chi2 = float(np.sum(precision * residuals ** 2))
    return {"status": "ok", "n_sizes": len(points), "intercept": float(beta[0]),
            "intercept_se": float(np.sqrt(max(0., cov[0, 0]))), "slope": float(beta[1]),
            "slope_se": float(np.sqrt(max(0., cov[1, 1]))), "parameter_covariance": cov.tolist(),
            "chi2": chi2, "dof": len(points)-2, "chi2_dof": chi2/(len(points)-2) if len(points)>2 else None,
            "intercept_weights": influence[0].tolist(), "sizes": [p["n"] for p in points],
            "uncertainty": "fixed WLS weights; independent size ensembles; no model-error inflation"}


def _shift(a, b):
    difference = b["value"] - a["value"]
    se = math.hypot(a["se"], b["se"])
    return {"n_from": a["n"], "n_to": b["n"], "shift": difference,
            "se": se, "z": _z(difference, se), "significant": abs(difference) > 2 * se,
            "direction": 1 if difference > 0 else -1 if difference < 0 else 0}


def _classify(branches):
    base = {"threshold_sigma": 2., "ambiguous": True,
            "interpretation": "finite-size diagnostic; convergence means unresolved drift, not proof of an RG fixed point"}
    fits = {branch: branches[branch]["fit"] for branch in BRANCHES}
    if not all(fit.get("status") == "ok" for fit in fits.values()):
        return dict(base, classification="insufficient_data", reason="fewer_than_two_eligible_sizes_or_failed_fit")
    slopes = {b: {"value": f["slope"], "se": f["slope_se"],
                   "z": _z(f["slope"], f["slope_se"]),
                   "significant": abs(f["slope"]) > 2*f["slope_se"]}
              for b,f in fits.items()}
    lo, mid, hi = [slopes[b] for b in BRANCHES]
    if not any(row["significant"] for row in slopes.values()):
        kind, ambiguous = "converged_within_errors", False
    elif all(row["significant"] for row in slopes.values()) and (all(row["value"]>0 for row in slopes.values()) or all(row["value"]<0 for row in slopes.values())):
        kind, ambiguous = "same_direction_drift", False
    elif lo["value"]*hi["value"] < 0 and (lo["significant"] or hi["significant"]):
        kind, ambiguous = "bracketed_fan_out", not (abs(mid["value"]) < max(abs(lo["value"]),abs(hi["value"])))
    else:
        kind, ambiguous = "insufficient_data", True
    return dict(base, classification=kind, ambiguous=ambiguous, slopes=slopes,
                center_drift_smaller=abs(mid["value"]) < max(abs(lo["value"]),abs(hi["value"])),
                reason="mixed_or_center_drift_not_smaller" if ambiguous else "WLS_slopes_in_inverse_sqrt_N")


def _g_dependence(points):
    out = []
    for n in sorted(set(p["n"] for p in points)):
        rows = {p["branch"]: p for p in points if p["n"] == n}
        if not all(b in rows for b in BRANCHES):
            continue
        a, b, c = [rows[k] for k in BRANCHES]
        h1, h2 = b["g"] - a["g"], c["g"] - b["g"]
        if h1 <= 0 or h2 <= 0:
            out.append({"n": n, "status": "unordered_couplings"}); continue
        gradients = np.array([2 / (h1 * (h1+h2)), -2 / (h1*h2), 2 / (h2 * (h1+h2))])
        vals = np.array([p["value"] for p in (a,b,c)])
        err = np.array([p["se"] for p in (a,b,c)])
        left, right = float(vals[1]-vals[0]), float(vals[2]-vals[1])
        sl, sr = math.hypot(err[0],err[1]), math.hypot(err[1],err[2])
        monotone = left*right >= 0
        out.append({"n": n, "status": "ok", "monotone": monotone,
                    "monotonicity_resolved": abs(left)>2*sl and abs(right)>2*sr,
                    "left_shift": left, "right_shift": right,
                    "curvature": float(gradients @ vals),
                    "curvature_se": float(np.sqrt(np.sum((gradients*err)**2))),
                    "formula": "2*((plus-center)/h2-(center-minus)/h1)/(h1+h2)"})
    return out


def _propagate(lo, mid, hi, gcstat, dg):
    if not lo or not mid or not hi or hi["g"] <= lo["g"]:
        return {"status": "missing_eligible_branches"}
    derivative = (hi["value"]-lo["value"])/(hi["g"]-lo["g"])
    dse = math.hypot(hi["se"],lo["se"])/(hi["g"]-lo["g"])
    stat = abs(derivative)*gcstat if _finite(gcstat) and gcstat >= 0 else None
    bracket = abs(derivative)*dg if _finite(dg) and dg >= 0 else None
    curvature = _g_dependence([dict(row, n=0, branch=b) for b,row in zip(BRANCHES,(lo,mid,hi))])[0]
    return {"status": "ok" if stat is not None and bracket is not None else "missing_calibration_uncertainty",
            "value": mid["value"], "statistical_se": mid["se"], "derivative": derivative,
            "derivative_se": dse, "cal_stat": stat, "cal_bracket": bracket,
            "curvature": curvature.get("curvature"), "curvature_se": curvature.get("curvature_se"),
            "monotone": curvature.get("monotone"), "monotonicity_resolved": curvature.get("monotonicity_resolved"),
            "total_with_cal_stat": math.hypot(mid["se"],stat) if stat is not None else None,
            "total_with_cal_bracket": math.hypot(mid["se"],bracket) if bracket is not None else None,
            "total_with_cal_stat_upper_bound": mid["se"]+stat if stat is not None else None,
            "total_with_cal_bracket_upper_bound": mid["se"]+bracket if bracket is not None else None,
            "uncertainty": "linear propagation; totals in quadrature assume independent frozen calibration and spectroscopy; bracket is systematic sensitivity, not a Gaussian SE; derivative uncertainty reported separately"}


def analyze_spectroscopy(results, frozen_fss_source, anisotropy_threshold=.01):
    """Analyze pre-reduced correlators at immutable minus/center/plus couplings.

    No source path is opened. Duplicate (N, branch) inputs are rejected rather
    than silently choosing a fit. Ineligible estimates remain visible but do
    not enter descendant fits, finite-size fits or calibration propagation.
    """
    if not _finite(anisotropy_threshold) or anisotropy_threshold <= 0:
        raise ValueError("anisotropy_threshold must be positive and finite")
    if not isinstance(frozen_fss_source, dict):
        raise ValueError("frozen_fss_source must be a metadata dictionary")
    source = copy.deepcopy(frozen_fss_source)
    if source.get("tuning_frozen") is not True or source.get("ed_used") is not False:
        raise ValueError("analyzer requires an explicitly frozen, ED-free FSS source")
    summary = source.get("summary") or {}
    if not isinstance(summary, dict):
        raise ValueError("frozen FSS summary must be a dictionary")
    bracket = summary.get("gc_bracket") or []
    if (not isinstance(bracket, (list, tuple)) or len(bracket) != 3 or not all(_finite(g) for g in bracket)
            or not 0 < bracket[0] < bracket[1] < bracket[2] <= 4):
        raise ValueError("frozen source requires three finite strictly increasing bracket couplings")
    if summary.get("status") != "ok":
        raise ValueError("frozen FSS summary status must be ok")
    if not _finite(summary.get("dg")) or summary["dg"] <= 0:
        raise ValueError("frozen FSS dg must be finite and positive")
    for key in ("gc_stat", "dg"):
        if summary.get(key) is not None and (not _finite(summary[key]) or summary[key] < 0):
            raise ValueError("invalid frozen calibration uncertainty: " + key)
    raw = []
    for original in results:
        run = copy.deepcopy(original)
        task = (run.get("provenance") or {}).get("task") or {}
        if task.get("frozen_fss_source") is not None and task["frozen_fss_source"] != source:
            raise ValueError("result frozen FSS source differs from analysis source")
        for key in ("n", "g", "branch", "dt", "theta", "propagator"):
            if key not in run and key in task:
                run[key] = task[key]
            elif key in run and key in task and run[key] != task[key]:
                raise ValueError("result metadata differs from task provenance: " + key)
        raw.append(run)
    for key in ("dt", "propagator"):
        if len(set(r[key] for r in raw if r.get(key) is not None)) > 1:
            raise ValueError("analyze different " + key + " ensembles separately")
    points = [_point(run, raw, summary, anisotropy_threshold) for run in raw]
    seen = set()
    bracket = summary.get("gc_bracket") or []
    for p in points:
        if type(p["n"]) is not int or p["n"] < 2 or p["branch"] not in BRANCHES or not _finite(p["g"]):
            raise ValueError("each result requires positive N, finite g, and minus/center/plus branch")
        key = (p["n"],p["branch"])
        if key in seen:
            raise ValueError("duplicate (N, branch): %r" % (key,))
        seen.add(key)
        if p["g"] != bracket[BRANCHES.index(p["branch"])]:
            raise ValueError("spectroscopy coupling differs from frozen bracket")
    points.sort(key=lambda p: (p["n"], BRANCHES.index(p["branch"])))
    flow, calibration = {}, {}
    for normalization in ("delta_J2", "free_r"):
        flow[normalization], calibration[normalization] = {}, {}
        names = sorted(set(k for p in points for k in p[normalization]))
        for name in names:
            rows = [{"n": p["n"], "g": p["g"], "branch": p["branch"], **p[normalization][name]}
                    for p in points if p[normalization].get(name,{}).get("eligible")]
            branches = {}
            for branch in BRANCHES:
                selected = [p for p in rows if p["branch"] == branch]
                branches[branch] = {"points": selected, "fit": _wls(selected),
                                    "adjacent_shifts": [_shift(a,b) for a,b in zip(selected,selected[1:])]}
            flow[normalization][name] = {"branches": branches, "classification": _classify(branches),
                                         "coupling_dependence": _g_dependence(rows)}
            per_n = []
            for n in sorted(set(p["n"] for p in points)):
                at_n = {p["branch"]:p for p in rows if p["n"]==n}
                record = _propagate(*(at_n.get(b) for b in BRANCHES), summary.get("gc_stat"), summary.get("dg"))
                per_n.append({"n": n, **record})
            fits = {}
            for branch in BRANCHES:
                fit = branches[branch]["fit"]
                if fit["status"] == "ok":
                    fits[branch] = {"value": fit["intercept"], "se": fit["intercept_se"],
                                    "g": branches[branch]["points"][0]["g"]}
            extrap = _propagate(*(fits.get(b) for b in BRANCHES), summary.get("gc_stat"), summary.get("dg"))
            supports = {b: [r["n"] for r in branches[b]["points"]] for b in BRANCHES}
            extrap["branch_size_support"] = supports
            extrap["common_size_support"] = supports["minus"] == supports["center"] == supports["plus"]
            calibration[normalization][name] = {"per_n": per_n, "extrapolated": extrap}
    stress = []
    for point in points:
        row = {"n": point["n"], "branch": point["branch"], "g": point["g"], "used_for_tuning": False}
        candidates = [k for k in ("stress_Tmn_gevp", "stress_Tmn") if _valid(point["gaps"].get(k, {}))]
        name = next((k for k in candidates if any(point[norm].get(k, {}).get('eligible')
                    for norm in ('delta_J2', 'free_r'))), candidates[0] if candidates else None)
        row["channel"] = name
        for normalization in ("delta_J2","free_r"):
            estimate = point[normalization].get(name,{})
            if not _valid(estimate):
                row[normalization] = {"status":"missing_stress_or_scale", "passed": False}
                continue
            diff = estimate["value"]-3.
            row[normalization] = {"status":"ok" if estimate.get("eligible") else "projection_ineligible",
                                   **estimate, "delta_minus_3":diff, "z":_z(diff,estimate["se"]),
                                   "within_2se":abs(diff)<2*estimate["se"],
                                   "consistent_2sigma":abs(diff)<2*estimate["se"],
                                   "passed":bool(estimate.get("eligible") and abs(diff)<2*estimate["se"])}
        stress.append(row)
    return _json_safe({"schema": 1, "tuning_frozen": True, "ed_used": False,
            "frozen_fss_source": source, "per_point": points,
            "free_r_summary": [{"n":p["n"],"branch":p["branch"],"g":p["g"],**p["free_r_summary"]} for p in points],
            "rg_flow": flow, "calibration_propagation": calibration,
            "stress_posthoc_check": stress,
            "limitations": ["No coupling is estimated or adjusted; stress is post-hoc only.",
                "All gap estimates and effective-mass diagnostics are reused from the existing correlator reduction.",
                "Missing or invalid gap covariance uses a diagonal working GLS model (including shared-parent terms), then Cauchy upper bounds for reported errors; chi2 has no calibrated significance in that case.",
                "Errors are first-order, conditional on fixed selected channels and fit weights; nonlinear ratio and selection bias are not included.",
                "Distinct N and branch ensembles are assumed independent for WLS, adjacent shifts, curvature and derivatives; supplied within-run covariance does not establish this.",
                "Theta diagnostic flags, including unavailable dual-Theta checks, are retained; no dual-Theta comparison means projection stability is not proven.",
                "Finite-size fits use intercept+slope/sqrt(N); two sizes give no goodness-of-fit test or control of omitted corrections.",
                "RG labels use WLS slopes in 1/sqrt(N), with unresolved drift taking precedence over nominal opposite signs; converged means unresolved drift only.",
                "Calibration bracket sensitivity is systematic and is kept separate from calibration statistical uncertainty; derivative uncertainty is not folded into first-order totals."]})

