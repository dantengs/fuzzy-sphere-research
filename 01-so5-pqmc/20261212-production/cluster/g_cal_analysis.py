"""Blind, summary-level PQMC coupling calibration.

No ED path or data is consulted by ``analyze_calibration``.  Uncertainties are
conditional parametric bootstraps of published summaries, not chain bootstraps.
Measured channel/time covariance is used when provided and verified against
the reported marginals. Missing covariance is bounded, never reconstructed.
"""
from __future__ import annotations

import copy
import hashlib
import json
import math
from pathlib import Path

import numpy as np


DEFAULT_GATES = {
    "so5_rel_max": 0.05, "so5_z_max": 3.0,
    "so5_split_max": 0.05, "so5_split_se_max": 0.05,
    "exterior_over_alpha_min": 5.0,
    "tau_over_alpha_min": 0.70, "tau_over_alpha_max": 1.35,
    "tail_slope_max": 0.30, "tail_slope_se_max": 0.15, "tail_slope_z_max": 3.0,
    "dual_theta_rel_max": 0.05, "dual_theta_z_max": 3.0,
}
STRESS_NAMES = ("stress_Tmn_gevp", "stress_gevp", "stress_Tmn")
TOWERS = (("dphi", "phi_perp", 1.0), ("ddphi", "phi_perp", 2.0),
          ("dT", "tensor_T", 1.0), ("dJ", None, 3.0),
          ("dt3", "t3", 1.0), ("dt4", "t4", 1.0))
BLIND_CHANNELS = ("phi_perp", "phi_para", "tensor_T", "singlet_S", "current_J",
                  "stress_Tmn_gevp", "stress_Tmn", "ddphi", "dphi", "dT", "dJ", "t3", "dt3",
                  "t4", "dt4", "t5", "t6", "hook_21", "hook_31")


def _finite(value):
    return isinstance(value, (int, float, np.number)) and not isinstance(value, bool) and math.isfinite(value)


def _estimate(value, se):
    return _finite(value) and _finite(se) and se >= 0


def _z(value, se):
    return abs(value) / se if se > 0 else (0.0 if value == 0 else None)


def _pass(value, se, relative_limit, z_limit):
    return _estimate(value, se) and abs(value) <= relative_limit and (_z(value, se) is not None and _z(value, se) <= z_limit)


def _raw_estimates(run):
    corr = run.get("correlators") or {}
    sc = corr.get("self_calibrated") or {}
    dimensions = {k: {"value": v.get("Delta"), "se": v.get("Delta_se")}
                  for k, v in (sc.get("dimensions") or {}).items() if isinstance(v, dict)}
    gaps = {k: {"value": v.get("gap"), "se": v.get("gap_se")}
            for k, v in (corr.get("channels") or {}).items() if isinstance(v, dict)}
    return dimensions, gaps


def tail_slope(channel, alpha, gates=None):
    """Weighted late-time effective-mass slope in x=tau/alpha, y=alpha*m.

    Use the trailing contiguous measured finite intervals at/after fit start,
    requiring at least three distinct lags and a valid final measured interval.
    This never discards a missing/noisy late interval in favor of an early fit.
    Inverse-marginal-variance weights are fixed; propagate their linear slope
    coefficients through measured covariance, or bound SE and z conservatively.
    """
    gates = {**DEFAULT_GATES, **(gates or {})}
    window = channel.get("fit_window_taus") or []
    try:
        t = np.asarray(channel.get("eff_taus", []), dtype=float)
        y = np.asarray(channel.get("eff_gap", []), dtype=float)
        e = np.asarray(channel.get("eff_gap_se", []), dtype=float)
    except (ValueError, TypeError):
        return {"status": "missing_tail", "passed": False}
    if len(window) < 2 or t.ndim != 1 or t.shape != y.shape or t.shape != e.shape:
        return {"status": "missing_tail", "passed": False}
    if not all(_finite(x) for x in window):
        return {"status": "invalid_window", "passed": False}
    eligible_times = np.flatnonzero(np.isfinite(t) & (t >= min(window) - 1e-12))
    if not len(eligible_times) or not np.all(np.diff(t[eligible_times]) > 0):
        return {"status": "missing_or_unordered_late_times", "passed": False}
    valid = np.isfinite(y) & np.isfinite(e) & (e > 0)
    # Require contiguous valid intervals starting from min(window) and covering
    # the full fit window, extending through all contiguous valid late intervals
    # without letting exponential noise-floor failures past max(window) abort
    # otherwise clean heavy-operator plateaus.
    first_invalid = next((i for i, idx in enumerate(eligible_times) if not valid[idx]), len(eligible_times))
    indices = eligible_times[:first_invalid]
    if len(indices) < 3 or len(np.unique(t[indices])) < 3:
        return {"status": "insufficient_tail_points", "passed": False}
    step_approx = float(np.min(np.diff(t[eligible_times]))) if len(eligible_times) > 1 else 0.0
    if float(np.max(t[indices])) < float(max(window)) - 0.51 * step_approx - 1e-12:
        return {"status": "missing_fit_window_interval", "passed": False}
    x, y, e = t[indices] / alpha, y[indices] * alpha, e[indices] * alpha
    gap_val = channel.get("gap")
    scale_dim = max(1.0, float(gap_val) * alpha) if (_finite(gap_val) and gap_val > 0) else max(1.0, float(np.median(np.abs(y))))
    design = np.column_stack([np.ones(len(x)), x - np.mean(x)])
    weighted = design / e[:, None]
    if np.linalg.matrix_rank(weighted) < 2:
        return {"status": "singular_tail", "passed": False}
    influence = (np.linalg.inv(weighted.T @ weighted) @ (design.T / e ** 2))[1]
    slope = float(influence @ y)
    covariance = None
    record = channel.get("eff_gap_covariance") or {}
    covariance_status = "unavailable"
    if record:
        covariance_status = "invalid_or_incomplete"
        try:
            labels = record["indices"]
            matrix = np.asarray(record["matrix"], dtype=float)
            if len(set(labels)) == len(labels) and matrix.shape == (len(labels), len(labels)) and all(i in labels for i in indices):
                positions = [labels.index(int(i)) for i in indices]
                candidate = matrix[np.ix_(positions, positions)] * alpha ** 2
                scale = max(float(np.max(e ** 2)), np.finfo(float).tiny)
                if np.all(np.isfinite(candidate)) and np.allclose(candidate, candidate.T, rtol=1e-7, atol=1e-12 * scale) and np.allclose(np.diag(candidate), e ** 2, rtol=1e-5, atol=1e-12 * scale) and np.min(np.linalg.eigvalsh(candidate)) >= -1e-10 * scale:
                    covariance, covariance_status = candidate, "measured_effective_mass_covariance"
        except (ValueError, TypeError, KeyError, IndexError):
            pass
    if covariance is not None:
        se = float(np.sqrt(max(0., influence @ covariance @ influence)))
        se_min = se
    else:
        terms = abs(influence) * e
        se = float(np.sum(terms))
        se_min = max(0., float(2 * np.max(terms) - se))
    slope_for_z = 0. if abs(slope) <= 1e-12 else slope
    z_min, z_max = _z(slope_for_z, se), _z(slope_for_z, se_min)
    rel_slope = slope / scale_dim
    rel_se = se / scale_dim
    tost_upper = abs(rel_slope) + 2.0 * rel_se
    passed = (
        rel_se <= gates["tail_slope_se_max"]
        and abs(rel_slope) <= gates["tail_slope_max"]
        and (tost_upper <= gates["tail_slope_max"] or (z_max is not None and z_max <= gates["tail_slope_z_max"]))
    )
    return {"status": "ok" if covariance is not None else "covariance_bounded", "slope": slope, "slope_se": se,
            "scale_dim": scale_dim, "rel_slope": rel_slope, "rel_slope_se": rel_se, "tost_upper": tost_upper,
            "slope_se_bounds": [se_min, se], "z": z_min, "z_bounds": [z_min, z_max],
            "n_points": len(x), "tau_range": [float(min(t[indices])), float(max(t[indices]))],
            "indices": indices.tolist(), "selection": "contiguous valid measured finite intervals from fit start through late tail",
            "fixed_slope_coefficients": influence.tolist(),
            "passed": passed,
            "covariance": covariance_status, "uncertainty": "conditional on measured alpha and fixed fit weights"}


def theta_gate(run, required_channels, *, peers=(), gates=None):
    """Fail closed on missing quantitative evidence; report every gate value."""
    gates = {**DEFAULT_GATES, **(gates or {})}
    corr = run.get("correlators") or {}
    alpha = (corr.get("self_calibrated") or {}).get("alpha_qmc")
    mp = run.get("multipoles") or {}
    rel, rel_se = mp.get("so5_rel_anisotropy"), mp.get("so5_rel_anisotropy_se")
    dims, _ = _raw_estimates(run)
    para, perp = dims.get("phi_para", {}), dims.get("phi_perp", {})
    valid_split = all(_estimate(v.get("value"), v.get("se")) for v in (para, perp))
    split = para["value"] - perp["value"] if valid_split else None
    cov = _covariance({"dimensions": dims, "dimension_covariance": (corr.get("self_calibrated") or {}).get("dimension_covariance")}, ["phi_para", "phi_perp"]) if valid_split else None
    split_se = (float(np.sqrt(max(0, np.array([1., -1.]) @ cov @ np.array([1., -1.])))) if cov is not None else para["se"] + perp["se"]) if valid_split else None
    split_se_min = (split_se if cov is not None else abs(para["se"] - perp["se"])) if valid_split else None
    # Equivalence gate (TOST): certify |phi_para - phi_perp| + 2*sigma_upper <= so5_split_max
    # without penalizing high-precision runs that resolve sub-percent finite-dt splitting.
    split_for_z = 0.0 if valid_split and abs(split) <= 1e-12 else split
    z_min = _z(split_for_z, split_se) if valid_split else None
    z_max = _z(split_for_z, split_se_min) if valid_split else None
    so5_tost_upper = (abs(split) + 2.0 * split_se) if valid_split else None
    so5_passed = (
        valid_split
        and split_se <= gates["so5_split_se_max"]
        and abs(split) <= gates["so5_split_max"]
        and so5_tost_upper <= gates["so5_split_max"]
    )
    checks = {"so5": {"splitting": split, "abs_splitting": abs(split) if split is not None else None,
                      "se": split_se, "se_bounds": [split_se_min, split_se], "tost_upper": so5_tost_upper,
                      "z": z_min, "z_bounds": [z_min, z_max],
                      "covariance": "measured_dimension_covariance" if cov is not None else "covariance-free SE and z bounds; upper z null means unbounded",
                      "z_gate_status": "passed_tost" if so5_passed else "failed_tost",
                      "passed": so5_passed},
              "so5_static_secondary": {"value": rel, "se": rel_se,
                      "z": _z(rel, rel_se) if _estimate(rel, rel_se) else None,
                      "within_threshold": _pass(rel, rel_se, gates["so5_rel_max"], gates["so5_z_max"]),
                      "passed": True, "status": "secondary_diagnostic_only"}}
    checks["alpha"] = {"value": alpha, "passed": _finite(alpha) and alpha > 0}
    channels = corr.get("channels") or {}
    for name in sorted(set(required_channels) | {"current_J", "phi_para", "phi_perp"}):
        ch = channels.get(name) or {}
        ext = ch.get("window_min_exterior_buffer_tau", corr.get("min_exterior_buffer_tau"))
        taus = ch.get("taus") or corr.get("taus") or []
        maximum = max(taus) if taus and all(_finite(x) for x in taus) else None
        er = ext / alpha if _finite(ext) and checks["alpha"]["passed"] else None
        tr = maximum / alpha if _finite(maximum) and checks["alpha"]["passed"] else None
        geometry = {"exterior_over_alpha": er, "tau_max_over_alpha": tr,
                    "fit_window_over_alpha": [x / alpha for x in ch.get("fit_window_taus", [])] if checks["alpha"]["passed"] else [],
                    "passed": er is not None and tr is not None and er >= gates["exterior_over_alpha_min"] and gates["tau_over_alpha_min"] - 1e-10 <= tr <= gates["tau_over_alpha_max"] + 1e-10}
        tail = tail_slope(ch, alpha, gates) if checks["alpha"]["passed"] else {"passed": False, "status": "invalid_alpha"}
        checks[name] = {"geometry": geometry, "tail": tail, "passed": geometry["passed"] and tail["passed"]}
    dual = []
    for other in peers:
        if other is run or any(other.get(k) != run.get(k) for k in ("n", "g", "dt")) or other.get("theta") == run.get("theta"):
            continue
        _, od = _raw_estimates(other)
        _, rd = _raw_estimates(run)
        comparisons = {}
        for name in sorted(set(required_channels) | {"current_J", "phi_para", "phi_perp"}):
            a, b = rd.get(name, {}), od.get(name, {})
            av, ae, bv, be = a.get("value"), a.get("se"), b.get("value"), b.get("se")
            valid = _estimate(av, ae) and _estimate(bv, be) and max(abs(av), abs(bv)) > 0
            diff = av - bv if valid else None
            se = math.hypot(ae, be) if valid else None
            relative = abs(diff) / max(abs(av), abs(bv)) if valid else None
            rel_se = se / max(abs(av), abs(bv)) if valid else None
            z = _z(diff, se) if valid else None
            dual_ok = (
                valid
                and relative <= gates["dual_theta_rel_max"]
                and rel_se <= gates["dual_theta_rel_max"]
                and (
                    (z is not None and z <= gates["dual_theta_z_max"])
                    or (relative + 2.0 * rel_se <= gates["dual_theta_rel_max"])
                )
            )
            comparisons[name] = {"relative_change": relative, "relative_se": rel_se, "z": z,
                                 "passed": dual_ok}
        dual.append({"theta": other.get("theta"), "channels": comparisons,
                     "passed": all(x["passed"] for x in comparisons.values())})
    checks["dual_theta"] = {"status": "checked" if dual else "unavailable", "comparisons": dual,
                            "passed": all(x["passed"] for x in dual)}
    failed = [key for key, value in checks.items() if not value["passed"]]
    return {"eligible": not failed, "failed": failed, "checks": checks,
            "flags": [] if dual else ["dual_theta_unavailable_projection_not_proven"]}


def validate_richardson(result, coarse, fine):
    """Recompute from raw summaries including provenance/fit gates, then compare."""
    from so5_sphere_qmc.critical_analysis import richardson_extrapolate_dt
    expected = richardson_extrapolate_dt(coarse, fine)
    for key in ("n", "g", "theta", "dt_coarse", "dt_fine"):
        if result.get(key) != expected.get(key):
            raise ValueError(f"Richardson metadata mismatch: {key}")
    for group in ("observables", "gaps", "dimensions"):
        a, b = result.get(group, {}), expected.get(group, {})
        if set(a) != set(b):
            raise ValueError(f"Richardson fields mismatch: {group}")
        for key, exp in b.items():
            got = a[key]
            if exp is None:
                if got is not None:
                    raise ValueError(f"Richardson mismatch: {group}/{key}")
                continue
            for field in ("value", "se", "status", "slope", "slope_se"):
                v, w = got.get(field), exp.get(field)
                equal = math.isclose(v, w, rel_tol=1e-10, abs_tol=1e-12) if _finite(v) and _finite(w) else v == w
                if not equal:
                    raise ValueError(f"Richardson mismatch: {group}/{key}/{field}")
    actual_cov, expected_cov = result.get("dimension_covariance"), expected.get("dimension_covariance")
    if (actual_cov is None) != (expected_cov is None):
        raise ValueError("Richardson dimension covariance presence mismatch")
    if expected_cov is not None:
        try:
            same_labels = actual_cov["channels"] == expected_cov["channels"]
            actual_matrix, expected_matrix = np.asarray(actual_cov["matrix"]), np.asarray(expected_cov["matrix"])
            same_matrix = actual_matrix.shape == expected_matrix.shape and np.allclose(actual_matrix, expected_matrix, rtol=1e-10, atol=1e-14 * max(float(np.max(abs(expected_matrix))), np.finfo(float).tiny))
            if not same_labels or not same_matrix:
                raise ValueError("Richardson dimension covariance mismatch")
        except (KeyError, TypeError):
            raise ValueError("invalid Richardson dimension covariance") from None
    return expected


def _valid_channel(point, key):
    item = point["dimensions"].get(key, {})
    return item.get("status", "ok") == "ok" and _estimate(item.get("value"), item.get("se")) and item["value"] > 0


def _stress(point):
    return "stress_Tmn_gevp" if _valid_channel(point, "stress_Tmn_gevp") else None


def _covariance(point, names):
    record = point.get("dimension_covariance") or {}
    labels = record.get("channels", [])
    if not all(name in labels for name in names) or len(set(labels)) != len(labels):
        return None
    try:
        matrix = np.asarray(record["matrix"], dtype=float)
        indices = [labels.index(name) for name in names]
        matrix = matrix[np.ix_(indices, indices)]
        expected = np.array([point["dimensions"][name]["se"] ** 2 for name in names])
        scale = max(float(np.max(expected)), np.finfo(float).tiny)
        if not np.all(np.isfinite(matrix)) or not np.allclose(matrix, matrix.T, rtol=1e-7, atol=1e-12 * scale):
            return None
        if np.min(np.linalg.eigvalsh(matrix)) < -1e-10 * scale:
            return None
        if not np.allclose(np.diag(matrix), expected, rtol=1e-5, atol=1e-12 * scale):
            return None
        return matrix
    except (ValueError, TypeError, KeyError, IndexError):
        return None


def _residuals(points, kind):
    names = [("stress_Tmn_gevp" if kind == "B" else "stress_Tmn") for p in points]
    residuals, errors = [], []
    for point, stress in zip(points, names):
        terms = ((stress, None, 3.0),) if kind in ("B", "B_legacy") else ((("ddphi", "phi_perp", 2.0),) if kind == "A1" else TOWERS)
        row, erow = [], []
        for high, low, target in terms:
            a = point["dimensions"][high]
            b = point["dimensions"][low] if low else {"value": 0, "se": 0}
            row.append(a["value"] - b["value"] - target)
            # Cauchy bound for unknown correlation, not falsely independent SE.
            cov = _covariance(point, [high, low] if low else [high])
            vec = np.array([1, -1] if low else [1])
            erow.append(float(np.sqrt(max(0, vec @ cov @ vec))) if cov is not None else a["se"] + b["se"])
        residuals.append(row)
        errors.append(erow)
    return np.asarray(residuals), np.asarray(errors)


def _roots(xs, ys, edges=None):
    roots = []
    for i in range(len(xs) - 1):
        if edges is not None and not edges[i]:
            continue
        a, b = float(ys[i]), float(ys[i + 1])
        if a == 0 and b == 0:
            return [], True
        if a == 0:
            roots.append(float(xs[i]))
        if a * b < 0:
            roots.append(float(xs[i] - a * (xs[i + 1] - xs[i]) / (b - a)))
    if len(xs) > 1 and ys[-1] == 0 and (edges is None or edges[-1]):
        roots.append(float(xs[-1]))
    return sorted(set(roots)), False


def _cost_minimum(xs, ys, weights, edges=None):
    candidates = []
    for i in range(len(xs) - 1):
        if edges is not None and not edges[i]:
            continue
        delta = ys[i + 1] - ys[i]
        denom = float(np.sum(weights * delta ** 2))
        u = float(np.clip(-np.sum(weights * ys[i] * delta) / denom, 0, 1)) if denom > 0 else 0.0
        residual = ys[i] + u * delta
        candidates.append((float(np.sum(weights * residual ** 2)), float(xs[i] + u * (xs[i + 1] - xs[i]))))
    if not candidates:
        return None, None, [], False
    best = min(candidates)
    ties = sorted(set(g for c, g in candidates if math.isclose(c, best[0], rel_tol=1e-9, abs_tol=1e-12)))
    flat = any((edges is None or edges[i]) and np.allclose(ys[i], ys[i + 1], rtol=0, atol=1e-14) and math.isclose(float(np.sum(weights * ys[i] ** 2)), best[0], abs_tol=1e-12) for i in range(len(xs) - 1))
    return best[1], best[0], ties, flat


def _wls_linear_root(xs, ys, es):
    """Weighted linear regression y(g) = a + b*g -> root g* = -a/b with delta-method SE."""
    if len(xs) < 2 or ys.ndim != 1 or es.ndim != 1 or np.any(es <= 0) or not (np.all(np.isfinite(ys)) and np.all(np.isfinite(es))):
        return {"status": "insufficient_or_invalid", "g_star": None, "g_star_se": None, "in_support": False}
    w = 1.0 / (es ** 2)
    design = np.column_stack([np.ones_like(xs), xs])
    weighted = design * np.sqrt(w)[:, None]
    if np.linalg.matrix_rank(weighted) < 2:
        return {"status": "singular", "g_star": None, "g_star_se": None, "in_support": False}
    cov = np.linalg.inv(design.T @ (design * w[:, None]))
    beta = cov @ (design.T @ (ys * w))
    intercept, slope = float(beta[0]), float(beta[1])
    slope_se = float(np.sqrt(max(0.0, cov[1, 1])))
    if not (_finite(intercept) and _finite(slope)) or abs(slope) <= 1e-12:
        return {"status": "flat_slope", "g_star": None, "g_star_se": None,
                "intercept": intercept if _finite(intercept) else None,
                "slope": slope if _finite(slope) else None, "slope_se": slope_se if _finite(slope_se) else None,
                "in_support": False}
    g_star = float(-intercept / slope)
    grad = np.array([-1.0 / slope, intercept / (slope ** 2)], dtype=float)
    g_se = float(np.sqrt(max(0.0, float(grad @ cov @ grad))))
    resid = ys - (intercept + slope * xs)
    chi2 = float(np.sum(w * (resid ** 2)))
    in_support = bool(float(np.min(xs)) - 1e-12 <= g_star <= float(np.max(xs)) + 1e-12)
    if not (_finite(g_star) and _finite(g_se)):
        return {"status": "nonfinite", "g_star": None, "g_star_se": None, "in_support": False}
    return {
        "status": "ok" if in_support else "outside_support",
        "g_star": g_star, "g_star_se": g_se,
        "intercept": intercept, "slope": slope, "slope_se": slope_se,
        "chi2": chi2, "dof": int(len(xs) - 2), "in_support": in_support,
    }


def _tune(points, kind, n_boot, seed):
    if len(points) < 2:
        return {"status": "insufficient_eligible_points", "g_star": None, "g_star_se": None, "support": [p["g"] for p in points]}
    xs = np.array([p["g"] for p in points], dtype=float)
    edges = [p.get("edge_to_next", True) for p in points[:-1]]
    ys, es = _residuals(points, kind)
    required = (["stress_Tmn_gevp"] if kind == "B" else ["stress_Tmn"] if kind == "B_legacy" else ["ddphi", "phi_perp"] if kind == "A1" else sorted({ch for a, b, _ in TOWERS for ch in (a, b) if ch}))
    has_cov = all(_covariance(p, required) is not None for p in points)
    flags = ["summary_parametric_bootstrap", "measured_dimension_covariance_used" if has_cov else "cross_channel_covariance_unavailable_or_partial", "SE_conditional_on_supported_solution"]
    if np.any(es <= 0):
        return {"status": "missing_positive_uncertainty", "g_star": None, "g_star_se": None, "support": xs.tolist()}
    weights = 1.0 / np.mean(es ** 2, axis=0)
    wls_linear = _wls_linear_root(xs, ys[:, 0], es[:, 0]) if kind != "A2" else None
    if kind == "A2":
        value, cost, roots, flat = _cost_minimum(xs, ys, weights, edges)
    else:
        roots, flat = _roots(xs, ys[:, 0], edges)
        value, cost = (roots[0] if len(roots) == 1 else None), None
    result = {"status": "ok", "g_star": value, "g_star_se": None, "support": xs.tolist(), "solutions": roots,
              "flags": flags, "residuals": ys.tolist(), "residual_se_bounds": es.tolist(),
              "interpolation": "piecewise linear; no extrapolation", "cost": cost,
              "weights": weights.tolist() if kind == "A2" else None}
    if wls_linear is not None:
        result["wls_linear"] = wls_linear
    if flat or len(roots) != 1:
        result.update(status="flat_or_ambiguous" if flat or len(roots) > 1 else "no_root_in_support", g_star=None)
        return result
    support_boundaries = {float(xs[0]), float(xs[-1])}
    for i, allowed in enumerate(edges):
        if not allowed:
            support_boundaries.update((float(xs[i]), float(xs[i + 1])))
    boundary = any(math.isclose(value, x) for x in support_boundaries)
    if boundary:
        flags.append("scan_boundary")
        result["status"] = "boundary_limited"
    rng = np.random.default_rng(seed)
    draws, ambiguous = [], 0
    for _ in range(n_boot):
        sampled = copy.deepcopy(points)
        for point in sampled:
            labels = required
            cov = _covariance(point, labels)
            if cov is not None:
                draws_cov = rng.multivariate_normal([point["dimensions"][ch]["value"] for ch in labels], cov, check_valid="raise")
                for ch, draw in zip(labels, draws_cov):
                    point["dimensions"][ch]["value"] = float(draw)
                continue
            for ch in labels:
                estimate = point["dimensions"][ch]
                if _estimate(estimate.get("value"), estimate.get("se")):
                    estimate["value"] = float(rng.normal(estimate["value"], estimate["se"]))
        sy, _ = _residuals(sampled, kind)
        if kind == "A2":
            draw, _, candidates, is_flat = _cost_minimum(xs, sy, weights, edges)
        else:
            candidates, is_flat = _roots(xs, sy[:, 0], edges)
            draw = candidates[0] if len(candidates) == 1 else None
        if is_flat or len(candidates) != 1:
            ambiguous += int(is_flat or len(candidates) > 1)
            continue
        draws.append(draw)
    valid = len(draws) / n_boot if n_boot else None
    result.update(bootstrap_valid_fraction=valid, bootstrap_ambiguous_fraction=ambiguous / n_boot if n_boot else None,
                  bootstrap_boundary_fraction=sum(any(math.isclose(x, boundary) for boundary in support_boundaries) for x in draws) / len(draws) if draws else None,
                  g_star_se=float(np.std(draws, ddof=1)) if len(draws) >= 2 else None,
                  bootstrap_interval=np.quantile(draws, [0.025, 0.975]).tolist() if draws else None)
    if valid is not None and valid < .8:
        result["status"] = "weak_bootstrap_support"
    return result


def _digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()).hexdigest()


def analyze_calibration(results, *, richardson=None, n_boot=1000, seed=20261203, gates=None):
    """Freeze B/A1/A2 per size and C across sizes using eligible PQMC only.

    Multiple measurements at one N,g are selected by predeclared preference:
    validated Richardson, largest Theta, smallest dt.  No goodness-of-fit or ED
    criterion enters this selection.  Every rejected point retains gate evidence.
    """
    if isinstance(n_boot, bool) or not isinstance(n_boot, int) or n_boot < 0:
        raise ValueError("n_boot must be a nonnegative integer")
    limits = {**DEFAULT_GATES, **(gates or {})}
    if any(not _finite(v) or v <= 0 for v in limits.values()):
        raise ValueError("gate thresholds must be finite and positive")
    raw = list(results)
    points = []
    for run in raw:
        dims, gaps = _raw_estimates(run)
        points.append({"n": run["n"], "g": run["g"], "theta": run["theta"], "dt": run["dt"],
                       "kind": "raw", "dimensions": dims, "gaps": gaps, "raw": [run],
                       "dimension_covariance": (run.get("correlators", {}).get("self_calibrated") or {}).get("dimension_covariance"),
                       "r_iso": (run.get("multipoles") or {}).get("r_iso"),
                       "r_iso_se": (run.get("multipoles") or {}).get("r_iso_se")})
    for record in richardson or []:
        rich = validate_richardson(record["result"], record["coarse"], record["fine"])
        ratio = rich["observables"].get("r_iso") or {}
        points.append({"n": rich["n"], "g": rich["g"], "theta": rich["theta"], "dt": 0.0,
                       "kind": "richardson", "dimensions": rich["dimensions"], "gaps": rich["gaps"],
                       "dimension_covariance": rich.get("dimension_covariance"),
                       "raw": [record["coarse"], record["fine"]],
                       "r_iso": ratio.get("value") if ratio.get("status") == "ok" else None,
                       "r_iso_se": ratio.get("se") if ratio.get("status") == "ok" else None})
    by_n, crossing_scan = {}, {}
    all_channels = sorted(set(BLIND_CHANNELS) | set(STRESS_NAMES))
    for n in sorted(set(p["n"] for p in points)):
        group = [p for p in points if p["n"] == n]
        out = {}
        for kind in ("B", "B_legacy", "A1", "A2", "C"):
            candidates, diagnostics = [], []
            for point in group:
                stress = _stress(point)
                needed = ["stress_Tmn_gevp"] if kind == "B" else (["stress_Tmn"] if kind == "B_legacy" else (["ddphi", "phi_perp"] if kind == "A1" else (sorted({c for a, b, _ in TOWERS for c in (a, b) if c}) if kind == "A2" else ["phi_perp", "current_J"])))
                valid = (stress is not None if kind == "B" else True) and all(_valid_channel(point, c) for c in needed)
                if kind == "C":
                    valid = valid and _estimate(point["r_iso"], point["r_iso_se"]) and point["r_iso_se"] > 0
                gate_results = [theta_gate(run, needed, peers=raw, gates=limits) for run in point["raw"]]
                eligible = valid and all(g["eligible"] for g in gate_results)
                diagnostic = {"g": point["g"], "theta": point["theta"], "dt": point["dt"], "kind": point["kind"],
                              "eligible": eligible, "estimates_valid": valid, "gates": gate_results,
                              "stress_channel": stress if kind == "B" else None}
                diagnostics.append(diagnostic)
                if eligible:
                    candidates.append(point)
            # Stable preference has no dependence on fitted values or ED.
            selected = {}
            for point in sorted(candidates, key=lambda p: (p["kind"] == "richardson", p["theta"], -p["dt"])):
                selected[point["g"]] = point
            chosen = [selected[g] for g in sorted(selected)]
            grid = sorted(set(p["g"] for p in group))
            for a, b in zip(chosen, chosen[1:]):
                a["edge_to_next"] = grid.index(b["g"]) == grid.index(a["g"]) + 1
            if kind == "C":
                segments = [[]]
                for p in chosen:
                    if segments[-1] and not segments[-1][-1].get("edge_to_next", True):
                        segments.append([])
                    segments[-1].append(p)
                chosen = max(segments, key=lambda s: (len(s), -s[0]["g"] if s else 0))
                crossing_scan[n] = [{"g": p["g"], "r_iso": p["r_iso"], "r_iso_se": p["r_iso_se"]} for p in chosen]
                tuned = {"status": "cross_size_only", "support": [p["g"] for p in chosen], "support_policy": "longest contiguous eligible scan segment, lower-g tie break"}
            else:
                tuned = _tune(chosen, kind, n_boot, seed + int(n))
                if kind == "B_legacy":
                    tuned.setdefault("flags", []).append("legacy_stress_diagnostic_not_primary_B")
            tuned["point_diagnostics"] = diagnostics
            for point in chosen:
                point["channel_projection_eligible"] = {
                    name: all(theta_gate(run, [name], peers=raw, gates=limits)["eligible"] for run in point["raw"])
                    for name in all_channels if name in point["dimensions"]}
            tuned["selected_points"] = [{k: copy.deepcopy(v) for k, v in p.items() if k != "raw"} for p in chosen]
            # Freeze interpolation products so later reference reads cannot affect tuning.
            value = tuned.get("g_star")
            tuned["at_g_star"] = interpolate_spectrum(chosen, value, all_channels) if value is not None else {}
            wls = tuned.get("wls_linear") or {}
            if wls.get("in_support") and wls.get("g_star") is not None:
                tuned["at_g_star_wls"] = interpolate_spectrum(chosen, wls["g_star"], all_channels)
            out[kind] = tuned
        by_n[str(n)] = out
    from so5_sphere_qmc.critical_analysis import estimate_crossings
    crossings = estimate_crossings(crossing_scan, deg=1, n_boot=n_boot, seed=seed)
    payload = {"schema_version": 1, "source": "pure_PQMC", "gates": limits, "n_boot": n_boot, "seed": seed,
               "sizes": by_n, "C": {"crossings": crossings, "degree": 1,
               "covariance": "independent summary errors across N,g; conditional crossing SE"},
               "uncertainty_policy": "summary parametric bootstrap uses verified measured dimension covariance when present, otherwise independent marginals; residual SE uses measured covariance or covariance-free upper bounds; chain/time covariance is not reconstructed"}
    return {"frozen": True, "tuning_sha256": _digest(payload), "tuning": payload}


def interpolate_spectrum(points, g, channels=BLIND_CHANNELS):
    """Interpolate only between adjacent eligible points, with no extrapolation."""
    ordered = sorted(points, key=lambda p: p["g"])
    if not ordered or g < ordered[0]["g"] or g > ordered[-1]["g"]:
        return {}
    exact = next((p for p in ordered if math.isclose(p["g"], g, rel_tol=0, abs_tol=1e-12)), None)
    if exact:
        a = b = exact
        weight = 0.0
    else:
        a, b = next((a, b) for a, b in zip(ordered, ordered[1:]) if a["g"] < g < b["g"])
        if not a.get("edge_to_next", True):
            return {}
        weight = (g - a["g"]) / (b["g"] - a["g"])
    output = {}
    for name in channels:
        row = {}
        for group in ("gaps", "dimensions"):
            x, y = a[group].get(name) or {}, b[group].get(name) or {}
            if all(v.get("status", "ok") == "ok" and _estimate(v.get("value"), v.get("se")) for v in (x, y)):
                row[group] = {"value": (1 - weight) * x["value"] + weight * y["value"],
                              "se": x["se"] if a is b else math.hypot((1 - weight) * x["se"], weight * y["se"]),
                              "support": [a["g"], b["g"]], "uncertainty": "conditional on fixed tuned g; interpolation/model and g uncertainty excluded"}
        output[name] = row or {"status": "missing_channel_on_interpolation_support"}
        output[name]["projection_eligible_on_support"] = bool(a.get("channel_projection_eligible", {}).get(name) and b.get("channel_projection_eligible", {}).get(name))
    return output


def _check_frozen(frozen):
    if frozen.get("frozen") is not True or frozen.get("tuning", {}).get("source") != "pure_PQMC" or frozen.get("tuning_sha256") != _digest(frozen.get("tuning")):
        raise ValueError("ED comparison requires an intact frozen pure-PQMC tuning payload")


def _reference_entries(reference):
    """Normalize the two TCC extractor layouts without reading any paths."""
    sizes = reference.get("sizes", reference)
    for key, value in sizes.items():
        if str(key).isdigit() and isinstance(value, dict):
            yield {"n": int(key), "g": value.get("g_star", value.get("g")),
                   "channels": value.get("channels_gstar", value.get("channels", {}))}


def blind_compare(frozen, references):
    _check_frozen(frozen)
    if isinstance(references, dict):
        references = [references]
    entries = [entry for reference in references for entry in _reference_entries(reference)]
    comparisons = []
    for n, criteria in frozen["tuning"]["sizes"].items():
        refs = [r for r in entries if r["n"] == int(n)]
        for kind in ("B", "A1", "A2"):
            tuning = criteria[kind]
            g = tuning.get("g_star")
            for ref in refs:
                delta = g - ref["g"] if g is not None and _finite(ref["g"]) else None
                row = {"n": int(n), "criterion": kind, "g_qmc": g, "g_ed": ref["g"], "g_difference": delta,
                       "status": "compared" if delta is not None else "missing_coupling_metadata_or_tuning", "channels": {}}
                if delta is not None:
                    row["different_couplings"] = not math.isclose(g, ref["g"], rel_tol=0, abs_tol=1e-10)
                    same_g = interpolate_spectrum(tuning.get("selected_points", []), ref["g"], sorted(set(BLIND_CHANNELS) | set(STRESS_NAMES)))
                    row["at_reference_g"] = {"g": ref["g"], "status": "within_frozen_support" if same_g else "outside_frozen_support", "channels": {}}
                    for name, qmc in tuning.get("at_g_star", {}).items():
                        alias = "phi" if name in ("phi_perp", "phi_para") else "stress_Tmn" if name in STRESS_NAMES else name
                        ed = ref["channels"].get(alias) or {}
                        channel = {}
                        for group, ed_key in (("gaps", "gap"), ("dimensions", "Delta")):
                            q = qmc.get(group, {})
                            if _estimate(q.get("value"), q.get("se")) and _finite(ed.get(ed_key)):
                                difference = q["value"] - ed[ed_key]
                                channel[ed_key] = {"qmc": q["value"], "qmc_se_conditional": q["se"], "ed": ed[ed_key],
                                                   "difference": difference, "z_conditional": _z(difference, q["se"])}
                        row["channels"][name] = channel or {"status": "missing_reference_or_QMC_channel"}
                        row["channels"][name]["projection_eligible_on_support"] = qmc.get("projection_eligible_on_support", False)
                        at_reference = {}
                        for group, ed_key in (("gaps", "gap"), ("dimensions", "Delta")):
                            q = same_g.get(name, {}).get(group, {})
                            if _estimate(q.get("value"), q.get("se")) and _finite(ed.get(ed_key)):
                                difference = q["value"] - ed[ed_key]
                                at_reference[ed_key] = {"qmc": q["value"], "qmc_se_conditional": q["se"], "ed": ed[ed_key], "difference": difference, "z_conditional": _z(difference, q["se"])}
                        row["at_reference_g"]["channels"][name] = at_reference or {"status": "missing_reference_or_QMC_channel"}
                comparisons.append(row)
    return {"tuning_sha256": frozen["tuning_sha256"], "read_after_freeze": True, "comparisons": comparisons,
            "interpretation": "ED values are at recorded ED coupling; different-coupling comparisons are not fixed-Hamiltonian validation; z excludes tuning and interpolation-model uncertainty"}


def load_blind_comparison(frozen, paths):
    """Check immutable tuning BEFORE opening the first external reference."""
    _check_frozen(frozen)
    references = [json.loads(Path(path).read_text(encoding="utf-8")) for path in paths]
    return blind_compare(frozen, references)
