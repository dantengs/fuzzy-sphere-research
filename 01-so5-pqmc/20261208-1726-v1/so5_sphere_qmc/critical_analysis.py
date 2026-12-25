"""Continuous-time Richardson extrapolation, R_iso crossing finder, and scaling drift fits."""

import math

import numpy as np

from ._xfloat import (
    xf_add, xf_div, xf_from_float, xf_mul, xf_norm_vec, xf_sub, xf_to_float,
)


def _line_through_pair(v1, dt1, v2, dt2):
    """Intercept and slope of a two-point line, keeping differences in extended range."""
    dx = xf_sub(xf_from_float(dt1), xf_from_float(dt2))
    dy = xf_sub(xf_from_float(v1), xf_from_float(v2))
    slope = xf_div(dy, dx)
    intercept = xf_sub(xf_from_float(v2), xf_mul(xf_from_float(dt2), slope))
    return xf_to_float(intercept), xf_to_float(slope)


def _extrap_pair(v1, se1, dt1, v2, se2, dt2):
    """Two-point linear O(dt) Richardson extrapolation to dt -> 0 for signed observables.

    Assumes coarse and fine runs are statistically independent.
    """
    if v1 is None or v2 is None or se1 is None or se2 is None:
        return None
    if not (np.isfinite(v1) and np.isfinite(v2) and np.isfinite(se1) and np.isfinite(se2)):
        return None
    if se1 < 0.0 or se2 < 0.0:
        raise ValueError("standard errors must be nonnegative")
    if not (np.isfinite(dt1) and np.isfinite(dt2) and dt1 > 0.0 and dt2 > 0.0):
        raise ValueError("dt1 and dt2 must be positive and finite")
    denom = dt1 - dt2
    if abs(denom) < 1e-15:
        raise ValueError("dt1 and dt2 must be distinct")
    w2 = dt1 / denom
    w1 = -dt2 / denom
    val, slope = _line_through_pair(v1, dt1, v2, dt2)
    se = float(np.hypot(w2 * se2, w1 * se1))
    slope_se = float(np.hypot(se1, se2) / abs(denom))
    return {"value": val, "se": se, "slope": slope, "slope_se": slope_se, "status": "ok"}


def _extrap_bounded_ratio(
    v1, se1, dt1, v2, se2, dt2, *, max_abs_se=0.25, max_out_abs_se=0.35, upper_bound=1.0
):
    """SNR- and bound-gated linear O(dt) Richardson extrapolation for dimensionless ratios."""
    if v1 is None or v2 is None or se1 is None or se2 is None:
        return None
    if not (np.isfinite(v1) and np.isfinite(v2) and np.isfinite(se1) and np.isfinite(se2)):
        return None
    if se1 < 0.0 or se2 < 0.0:
        raise ValueError("standard errors must be nonnegative")
    if not (np.isfinite(dt1) and np.isfinite(dt2) and dt1 > 0.0 and dt2 > 0.0):
        raise ValueError("dt1 and dt2 must be positive and finite")
    denom = dt1 - dt2
    if abs(denom) < 1e-15:
        raise ValueError("dt1 and dt2 must be distinct")
    if max(se1, se2) > max_abs_se:
        return {"value": None, "se": None, "slope": None, "slope_se": None, "status": "insufficient_snr"}
    res = _extrap_pair(v1, se1, dt1, v2, se2, dt2)
    if upper_bound is not None and res["value"] > upper_bound + 1e-12:
        return {
            "value": None,
            "se": None,
            "slope": res["slope"],
            "slope_se": res["slope_se"],
            "status": "out_of_physical_bounds",
        }
    if res["se"] > max_out_abs_se:
        return {
            "value": None,
            "se": None,
            "slope": res["slope"],
            "slope_se": res["slope_se"],
            "status": "insufficient_snr",
        }
    return res


def _extrap_gated_positive(
    v1, se1, dt1, v2, se2, dt2, *, max_rel_se=0.30, max_out_rel_se=0.75, allow_exact_zero=False
):
    """SNR- and positivity-gated linear O(dt) Richardson extrapolation for positive quantities."""
    if v1 is None or v2 is None or se1 is None or se2 is None:
        return None
    if not (np.isfinite(v1) and np.isfinite(v2) and np.isfinite(se1) and np.isfinite(se2)):
        return None
    if se1 < 0.0 or se2 < 0.0:
        raise ValueError("standard errors must be nonnegative")
    if not (np.isfinite(dt1) and np.isfinite(dt2) and dt1 > 0.0 and dt2 > 0.0):
        raise ValueError("dt1 and dt2 must be positive and finite")
    denom = dt1 - dt2
    if abs(denom) < 1e-15:
        raise ValueError("dt1 and dt2 must be distinct")
    if allow_exact_zero and v1 == 0.0 and v2 == 0.0 and se1 == 0.0 and se2 == 0.0:
        return {"value": 0.0, "se": 0.0, "slope": 0.0, "slope_se": 0.0, "status": "ok"}
    if v1 <= 0.0 or v2 <= 0.0:
        return {"value": None, "se": None, "slope": None, "slope_se": None, "status": "non_positive_input"}
    if max(se1 / v1, se2 / v2) > max_rel_se:
        return {"value": None, "se": None, "slope": None, "slope_se": None, "status": "insufficient_snr"}
    res = _extrap_pair(v1, se1, dt1, v2, se2, dt2)
    if res["value"] <= 0.0:
        return {
            "value": None,
            "se": None,
            "slope": res["slope"],
            "slope_se": res["slope_se"],
            "status": "non_positive_extrap",
        }
    if res["se"] > max_out_rel_se * res["value"]:
        return {
            "value": None,
            "se": None,
            "slope": res["slope"],
            "slope_se": res["slope_se"],
            "status": "insufficient_snr",
        }
    return res


def _scalar_tau_match(t1, t2):
    """Pure relative comparison for physical lag/shift scalars (rejects mismatched tiny lags)."""
    if t1 is None or t2 is None:
        return False
    f1, f2 = float(t1), float(t2)
    if not (math.isfinite(f1) and math.isfinite(f2)):
        return False
    return math.isclose(f1, f2, rel_tol=1e-9, abs_tol=0.0)


def _windows_match(w1, w2):
    if w1 is None or w2 is None or len(w1) == 0 or len(w2) == 0:
        return False
    a1 = np.asarray(w1, dtype=float)
    a2 = np.asarray(w2, dtype=float)
    if a1.shape != a2.shape or not (np.all(np.isfinite(a1)) and np.all(np.isfinite(a2))):
        return False
    return bool(np.allclose(a1, a2, rtol=1e-9, atol=0.0))


def _weights_match(wt1, wt2, n_expected):
    """Compare normalized positive log-linear fit weights; fail closed if either side omits them."""
    if wt1 is None or wt2 is None:
        return False
    a1 = np.asarray(wt1, dtype=float)
    a2 = np.asarray(wt2, dtype=float)
    if a1.shape != (n_expected,) or a2.shape != (n_expected,):
        return False
    if not (np.all(np.isfinite(a1)) and np.all(np.isfinite(a2)) and np.all(a1 > 0.0) and np.all(a2 > 0.0)):
        return False
    # Scale by max weight before summing so large finite weights (e.g. [1.7e308, 1e308]) cannot overflow.
    u1 = a1 / float(np.max(a1))
    u2 = a2 / float(np.max(a2))
    p1 = u1 / float(np.sum(u1))
    p2 = u2 / float(np.sum(u2))
    return bool(np.allclose(p1, p2, rtol=1e-6, atol=1e-9))


def _physical_insertion_geometry(corr, theta, dt, required_taus):
    """Read actual slice pairs, or reconstruct legacy deterministic geometry.

    Pair counts alone are insufficient: three adjacent anchors span different
    physical times on different dt meshes. Reject incomplete/off-grid metadata.
    """
    from .correlators import build_time_pairs

    def grid_index(value):
        ratio = float(value) / dt
        if not math.isfinite(ratio):
            raise ValueError("nonfinite physical time")
        index = int(round(ratio))
        if not math.isclose(index * dt, float(value), rel_tol=1e-12, abs_tol=0.0):
            raise ValueError("physical time is off the dt grid")
        return index

    slices = grid_index(theta)
    if corr.get("slices") is not None and corr["slices"] != slices:
        raise ValueError("inconsistent slice count")
    if corr.get("dt") is not None and not _scalar_tau_match(corr["dt"], dt):
        raise ValueError("inconsistent dt")
    if corr.get("theta") is not None and not _scalar_tau_match(corr["theta"], theta):
        raise ValueError("inconsistent theta")
    lags = corr.get("taus")
    if lags is None:
        lags = required_taus
    steps = [grid_index(tau) for tau in lags]
    if any(grid_index(tau) not in steps for tau in required_taus):
        raise ValueError("fit or shifted lag absent from geometry")
    _, generated = build_time_pairs(
        slices, steps, n_anchors=corr["n_anchors"], min_buffer=corr["min_buffer"],
        anchor_grid_step=corr.get("anchor_grid_step"),
    )
    raw_map = corr.get("step_map")
    if raw_map is None:
        pair_map = generated
    else:
        if not isinstance(raw_map, dict):
            raise ValueError("step_map must be a dictionary")
        pair_map = {}
        for key, value in raw_map.items():
            if isinstance(key, str):
                parsed_key = int(key)
                if str(parsed_key) != key:
                    raise ValueError("step_map keys must be integer indices")
            elif isinstance(key, (int, np.integer)) and not isinstance(key, (bool, np.bool_)):
                parsed_key = int(key)
            else:
                raise ValueError("step_map keys must be integer indices")
            if parsed_key in pair_map:
                raise ValueError("duplicate lag in step_map")
            pair_map[parsed_key] = value
    geometry = []
    for step in steps:
        raw_pairs = pair_map[step]
        pairs = []
        for pair in raw_pairs:
            if len(pair) != 2 or any(
                isinstance(t, (bool, np.bool_)) or not isinstance(t, (int, np.integer)) for t in pair
            ):
                raise ValueError("insertion indices must be exact integers")
            t1, t2 = map(int, pair)
            if t2 - t1 != step or t1 < corr["min_buffer"] or t2 > slices - corr["min_buffer"]:
                raise ValueError("invalid insertion pair")
            pairs.append((t1, t2))
        pair_set = set(pairs)
        if corr.get("anchor_grid_step") is not None and pair_set != set(generated[step]):
            raise ValueError("stored insertion pairs differ from the specified common anchor grid")
        if not pairs or len(pair_set) != len(pairs) or any(
            (slices - t2, slices - t1) not in pair_set for t1, t2 in pairs
        ):
            raise ValueError("insertion pairs must be unique and reflection symmetric")
        geometry.append((step * dt, np.asarray(sorted(pairs), dtype=float) * dt))
    return geometry


def _check_insertion_geometry(ch_name, entry1, entry2, corr1, corr2, theta, dt1, dt2):
    def required(entry):
        key = "v2_pair_diff_fit_window_taus" if ch_name == "singlet_V2_diff" else "fit_window_taus"
        lags = list(entry.get(key) or [])
        if str(entry.get("gap_method", "")).startswith("gevp_") and ch_name != "singlet_V2_diff":
            lags += [entry["gevp_ref_t0_tau"], entry["gevp_ref_td_tau"]]
        if ch_name == "singlet_V2_diff" or str(entry.get("gap_method", "")).endswith("_diff"):
            shift = entry.get("diff_shift_tau")
            if shift is None:
                raise ValueError("missing differencing shift")
            lags += [float(tau) + float(shift) for tau in lags]
        return sorted(set(lags))

    try:
        geom1 = _physical_insertion_geometry(corr1, theta, dt1, required(entry1))
        geom2 = _physical_insertion_geometry(corr2, theta, dt2, required(entry2))
    except (ValueError, TypeError, KeyError, OverflowError):
        status = "invalid_insertion_geometry"
    else:
        if len(geom1) == len(geom2) and all(
            _scalar_tau_match(t1, t2) and p1.shape == p2.shape
            and np.allclose(p1, p2, rtol=1e-12, atol=0.0)
            for (t1, p1), (t2, p2) in zip(geom1, geom2)
        ):
            return None
        status = "insertion_geometry_mismatch"
    return {"value": None, "se": None, "slope": None, "slope_se": None, "status": status}


def _check_channel_compat(ch_name, ch1_entry, ch2_entry):
    """Verify two meshes extracted the same physical spectral estimand (window/weights/method/shift)."""
    if ch1_entry is None or ch2_entry is None:
        return {
            "value": None, "se": None, "slope": None, "slope_se": None,
            "status": "missing_provenance",
        }
    def stress_definition(entry):
        meta = entry if entry.get("kind") == "PairStressGEVP" else entry.get("stress_tensor_provenance")
        if meta is None:
            return None
        fields = ("kind", "L", "labels", "pair_J", "magnetic_components", "spatial_average",
                  "normalization", "coefficient_convention", "convention_version", "component",
                  "late_operator", "one_point_policy")
        return tuple(meta.get(k) for k in fields) + (entry.get("stress_basis"),)

    if stress_definition(ch1_entry) != stress_definition(ch2_entry):
        return {"value": None, "se": None, "slope": None, "slope_se": None,
                "status": "stress_tensor_definition_mismatch"}
    if ch_name == "singlet_V2_diff":
        ds1 = ch1_entry.get("diff_shift_tau")
        ds2 = ch2_entry.get("diff_shift_tau")
        if not _scalar_tau_match(ds1, ds2):
            return {
                "value": None, "se": None, "slope": None, "slope_se": None,
                "status": "shift_mismatch", "coarse_diff_shift_tau": ds1, "fine_diff_shift_tau": ds2,
            }
        w1 = ch1_entry.get("v2_pair_diff_fit_window_taus")
        w2 = ch2_entry.get("v2_pair_diff_fit_window_taus")
        if not _windows_match(w1, w2):
            return {
                "value": None, "se": None, "slope": None, "slope_se": None,
                "status": "window_mismatch",
                "coarse_fit_window_taus": w1, "fine_fit_window_taus": w2,
            }
        wt1 = ch1_entry.get("v2_pair_diff_fit_weights")
        wt2 = ch2_entry.get("v2_pair_diff_fit_weights")
        if not _weights_match(wt1, wt2, len(w1)):
            return {
                "value": None, "se": None, "slope": None, "slope_se": None,
                "status": "fit_weights_mismatch",
            }
        return None
    if ch_name == "singlet_S" or ch1_entry.get("kind") == "PairStressGEVP":
        m1 = ch1_entry.get("gap_method")
        m2 = ch2_entry.get("gap_method")
        if m1 is None or m2 is None or m1 != m2:
            return {
                "value": None, "se": None, "slope": None, "slope_se": None,
                "status": "method_mismatch", "coarse_method": m1, "fine_method": m2,
            }
        if str(m1).endswith("_diff"):
            ds1 = ch1_entry.get("diff_shift_tau")
            ds2 = ch2_entry.get("diff_shift_tau")
            if not _scalar_tau_match(ds1, ds2):
                return {
                    "value": None, "se": None, "slope": None, "slope_se": None,
                    "status": "shift_mismatch", "coarse_diff_shift_tau": ds1, "fine_diff_shift_tau": ds2,
                }
        if str(m1).startswith("gevp_"):
            t01, t02 = ch1_entry.get("gevp_ref_t0_tau"), ch2_entry.get("gevp_ref_t0_tau")
            td1, td2 = ch1_entry.get("gevp_ref_td_tau"), ch2_entry.get("gevp_ref_td_tau")
            if not (_scalar_tau_match(t01, t02) and _scalar_tau_match(td1, td2)):
                return {
                    "value": None, "se": None, "slope": None, "slope_se": None,
                    "status": "gevp_ref_mismatch",
                }
    w1 = ch1_entry.get("fit_window_taus")
    w2 = ch2_entry.get("fit_window_taus")
    if not _windows_match(w1, w2):
        return {
            "value": None, "se": None, "slope": None, "slope_se": None,
            "status": "window_mismatch",
            "coarse_fit_window_taus": w1,
            "fine_fit_window_taus": w2,
        }
    wt1 = ch1_entry.get("fit_weights")
    wt2 = ch2_entry.get("fit_weights")
    if not _weights_match(wt1, wt2, len(w1)):
        return {
            "value": None, "se": None, "slope": None, "slope_se": None,
            "status": "fit_weights_mismatch",
        }
    return None


def richardson_extrapolate_dt(coarse_res, fine_res):
    """Linearly extrapolate all common observables and jackknife spectral gaps to dt -> 0.

    Requires matching integer (n) and finite (g, theta), plus distinct positive finite
    time steps (dt_coarse, dt_fine). Spectral gaps and derived dimensions are extrapolated
    directly from each mesh's delete-one-chain jackknife estimates only when both meshes
    share the same physical fit window, anchor/buffer setup, and (for singlets) method/shift/GEVP
    reference lags. Assumes independent coarse and fine runs.
    """
    for field in ("n", "g", "theta", "dt"):
        if field not in coarse_res or field not in fine_res:
            raise ValueError(f"both runs must contain '{field}'")

    raw_n1, raw_n2 = coarse_res["n"], fine_res["n"]
    if (
        not isinstance(raw_n1, (int, np.integer)) or isinstance(raw_n1, bool)
        or not isinstance(raw_n2, (int, np.integer)) or isinstance(raw_n2, bool)
        or int(raw_n1) < 1 or int(raw_n2) < 1
    ):
        raise ValueError("run metadata n must be a positive integer")
    n1, n2 = int(raw_n1), int(raw_n2)
    g1, g2 = float(coarse_res["g"]), float(fine_res["g"])
    th1, th2 = float(coarse_res["theta"]), float(fine_res["theta"])
    dt1, dt2 = float(coarse_res["dt"]), float(fine_res["dt"])

    if not (np.isfinite(g1) and np.isfinite(g2) and np.isfinite(th1) and np.isfinite(th2)):
        raise ValueError("run metadata g and theta must be finite")
    if n1 != n2 or abs(g1 - g2) > 1e-12 or abs(th1 - th2) > 1e-12:
        raise ValueError(
            f"incompatible runs for Richardson extrapolation: "
            f"(n={n1}, g={g1}, theta={th1}) vs (n={n2}, g={g2}, theta={th2})"
        )
    if not (np.isfinite(dt1) and np.isfinite(dt2) and dt1 > 0.0 and dt2 > 0.0):
        raise ValueError("dt must be positive and finite for both runs")
    if abs(dt1 - dt2) < 1e-15:
        raise ValueError("dt1 and dt2 must be distinct")

    if dt1 < dt2:
        coarse_res, fine_res = fine_res, coarse_res
        dt1, dt2 = dt2, dt1

    out = {
        "n": n2,
        "g": g2,
        "theta": th2,
        "dt_coarse": dt1,
        "dt_fine": dt2,
        "observables": {},
        "gaps": {},
        "dimensions": {},
    }

    out["observables"]["energy"] = _extrap_pair(
        coarse_res.get("energy"), coarse_res.get("energy_se"), dt1,
        fine_res.get("energy"), fine_res.get("energy_se"), dt2,
    )
    out["observables"]["m2"] = _extrap_gated_positive(
        coarse_res.get("m2"), coarse_res.get("m2_se"), dt1,
        fine_res.get("m2"), fine_res.get("m2_se"), dt2,
    )
    for key in ("s0", "s1"):
        if key in coarse_res and key in fine_res:
            out["observables"][key] = _extrap_gated_positive(
                coarse_res.get(key), coarse_res.get(key + "_se"), dt1,
                fine_res.get(key), fine_res.get(key + "_se"), dt2,
                allow_exact_zero=(key != "s0"),
            )
    if "correlation_ratio" in coarse_res and "correlation_ratio" in fine_res:
        out["observables"]["correlation_ratio"] = _extrap_bounded_ratio(
            coarse_res.get("correlation_ratio"), coarse_res.get("correlation_ratio_se"), dt1,
            fine_res.get("correlation_ratio"), fine_res.get("correlation_ratio_se"), dt2,
            upper_bound=1.0,
        )

    mp1 = coarse_res.get("multipoles") or {}
    mp2 = fine_res.get("multipoles") or {}
    for key in (
        "s0_iso", "s1_iso", "s2_iso",
        "s0_para", "s1_para", "s2_para",
        "s0_perp", "s1_perp", "s2_perp",
    ):
        if key in mp1 and key in mp2:
            out["observables"][key] = _extrap_gated_positive(
                mp1.get(key), mp1.get(key + "_se"), dt1,
                mp2.get(key), mp2.get(key + "_se"), dt2,
                allow_exact_zero=not key.startswith("s0_"),
            )
    for key in ("r_iso", "r20_iso", "r_para", "r_perp"):
        if key in mp1 and key in mp2:
            out["observables"][key] = _extrap_bounded_ratio(
                mp1.get(key), mp1.get(key + "_se"), dt1,
                mp2.get(key), mp2.get(key + "_se"), dt2,
                upper_bound=1.0,
            )
    for key in ("so5_anisotropy", "so5_rel_anisotropy"):
        if key in mp1 and key in mp2:
            out["observables"][key] = _extrap_pair(
                mp1.get(key), mp1.get(key + "_se"), dt1,
                mp2.get(key), mp2.get(key + "_se"), dt2,
            )

    c1 = coarse_res.get("correlators") or {}
    c2 = fine_res.get("correlators") or {}
    corr_meta_err = None
    if c1 and c2:
        for meta_k in ("n_anchors", "min_buffer"):
            v1_m, v2_m = c1.get(meta_k), c2.get(meta_k)
            if v1_m is None or v2_m is None:
                corr_meta_err = {
                    "value": None, "se": None, "slope": None, "slope_se": None,
                    "status": "missing_correlator_meta",
                    "field": meta_k, "coarse": v1_m, "fine": v2_m,
                }
                break
            valid_meta = all(
                isinstance(v, (int, np.integer)) and not isinstance(v, (bool, np.bool_))
                and v >= (1 if meta_k == "n_anchors" else 0)
                for v in (v1_m, v2_m)
            )
            same_meta = (
                v1_m == v2_m if meta_k == "n_anchors"
                else valid_meta and _scalar_tau_match(v1_m * dt1, v2_m * dt2)
            )
            if not valid_meta or not same_meta:
                corr_meta_err = {
                    "value": None, "se": None, "slope": None, "slope_se": None,
                    "status": "correlator_meta_mismatch",
                    "field": meta_k, "coarse": v1_m, "fine": v2_m,
                }
                break

    sc1 = c1.get("self_calibrated") or {}
    sc2 = c2.get("self_calibrated") or {}
    ch1 = c1.get("channels") or {}
    ch2 = c2.get("channels") or {}

    def channel_compat(name, entry1, entry2):
        if corr_meta_err is not None:
            return corr_meta_err
        bad = _check_channel_compat(name, entry1, entry2)
        if bad is not None:
            return bad
        return _check_insertion_geometry(name, entry1, entry2, c1, c2, th1, dt1, dt2)

    # Fail-closed provenance: derived quantities require their source channel(s) to be present and compatible
    cj_compat = (
        corr_meta_err if corr_meta_err is not None
        else channel_compat("current_J", ch1.get("current_J"), ch2.get("current_J"))
    )
    if sc1.get("alpha_qmc") is not None and sc2.get("alpha_qmc") is not None:
        if cj_compat is not None:
            out["observables"]["alpha_qmc"] = cj_compat
        else:
            out["observables"]["alpha_qmc"] = _extrap_gated_positive(
                sc1["alpha_qmc"], sc1["alpha_qmc_se"], dt1,
                sc2["alpha_qmc"], sc2["alpha_qmc_se"], dt2,
            )

    phi_compat = (
        corr_meta_err if corr_meta_err is not None
        else channel_compat("phi_perp", ch1.get("phi_perp"), ch2.get("phi_perp"))
    )
    if c1.get("A_phi") is not None and c2.get("A_phi") is not None:
        if phi_compat is not None:
            out["observables"]["A_phi"] = phi_compat
        else:
            out["observables"]["A_phi"] = _extrap_gated_positive(
                c1["A_phi"], c1["A_phi_se"], dt1,
                c2["A_phi"], c2["A_phi_se"], dt2,
            )

    compat_by_ch = {}
    for ch_name in sorted(set(ch1.keys()) & set(ch2.keys())):
        bad = (
            corr_meta_err if corr_meta_err is not None
            else channel_compat(ch_name, ch1[ch_name], ch2[ch_name])
        )
        compat_by_ch[ch_name] = bad
        if bad is not None:
            out["gaps"][ch_name] = bad
            continue
        out["gaps"][ch_name] = _extrap_gated_positive(
            ch1[ch_name].get("gap"), ch1[ch_name].get("gap_se"), dt1,
            ch2[ch_name].get("gap"), ch2[ch_name].get("gap_se"), dt2,
        )

    d1 = sc1.get("dimensions") or {}
    d2 = sc2.get("dimensions") or {}
    for ch_name in sorted(set(d1.keys()) & set(d2.keys())):
        if cj_compat is not None:
            out["dimensions"][ch_name] = cj_compat
            continue
        if ch_name == "singlet_V2_diff":
            ch_bad = (
                corr_meta_err if corr_meta_err is not None
                else channel_compat("singlet_V2_diff", ch1.get("singlet_S"), ch2.get("singlet_S"))
            )
        elif ch_name in compat_by_ch:
            ch_bad = compat_by_ch[ch_name]
        else:
            ch_bad = {
                "value": None, "se": None, "slope": None, "slope_se": None,
                "status": "missing_provenance",
            }
        if ch_bad is not None:
            out["dimensions"][ch_name] = ch_bad
            continue
        out["dimensions"][ch_name] = _extrap_gated_positive(
            d1[ch_name].get("Delta"), d1[ch_name].get("Delta_se"), dt1,
            d2[ch_name].get("Delta"), d2[ch_name].get("Delta_se"), dt2,
        )
    # Independent meshes, with joint delete-one covariances within each mesh.
    cov1, cov2 = (sc.get("dimension_covariance") for sc in (sc1, sc2))
    if cov1 and cov2:
        labels1, labels2 = cov1["channels"], cov2["channels"]
        names = [key for key, entry in out["dimensions"].items() if entry and entry["status"] == "ok"
                 and key in labels1 and key in labels2]
        if names:
            def subset(cov, labels):
                idx = [labels.index(key) for key in names]
                matrix = np.asarray(cov["matrix"], dtype=float)
                if matrix.shape != (len(labels), len(labels)) or not np.isfinite(matrix).all():
                    raise ValueError("invalid jackknife dimension covariance")
                return matrix[np.ix_(idx, idx)]
            a, b = dt2 / (dt1 - dt2), dt1 / (dt1 - dt2)
            covariance = a*a*subset(cov1, labels1) + b*b*subset(cov2, labels2)
            out["dimension_covariance"] = {"channels": names, "matrix": covariance.tolist(),
                                           "method": "independent_mesh_delete_one_chain_jackknife"}
    return out


def _weighted_poly_fit(x, y, se, deg):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    se = np.asarray(se, dtype=float)
    if not (np.all(np.isfinite(x)) and np.all(np.isfinite(y)) and np.all(np.isfinite(se)) and np.all(se > 0.0)):
        raise ValueError("polynomial fit inputs must be finite with strictly positive SE")
    if len(np.unique(x)) < deg + 1:
        raise ValueError("insufficient distinct abscissae for polynomial degree")
    w = 1.0 / se
    design = np.column_stack([x ** p for p in range(deg + 1)])
    a = design * w[:, None]
    b = y * w
    coeffs, _, rank, _ = np.linalg.lstsq(a, b, rcond=None)
    if rank < deg + 1:
        raise ValueError("rank-deficient polynomial design matrix")
    return coeffs


def _poly_deriv_eval(coeffs, x):
    """Evaluate d/dx sum_p coeffs[p] * x**p."""
    val = 0.0
    for p in range(1, len(coeffs)):
        val += float(p) * float(coeffs[p]) * (float(x) ** (p - 1))
    return val


def _find_poly_crossing(
    c1, c2, g_lo, g_hi, *, anchor=None, return_count=False, return_all=False, return_landscape=False
):
    """Find real distinct root(s) of (P1(g) - P2(g)) = 0 inside [g_lo, g_hi] (and optionally all real roots)."""
    diff = np.asarray(c1, dtype=float) - np.asarray(c2, dtype=float)
    if np.all(np.abs(diff) <= 1e-15):
        if return_landscape:
            return None, [], []
        if return_all:
            return None, []
        return (None, 0) if return_count else None
    roots = np.roots(diff[::-1])
    width = abs(float(g_hi) - float(g_lo))
    tol_x = 1e-12 * width
    # Deduplicate ALL real roots using scan-relative clustering tolerance (never max(1, width))
    all_raw = sorted(
        float(r.real) for r in roots
        if abs(r.imag) <= 1e-9 * max(width, abs(float(r.real)))
    )
    cluster_tol = 1e-6 * width
    all_distinct = []
    for rv in all_raw:
        if not all_distinct or abs(rv - all_distinct[-1]) > cluster_tol:
            all_distinct.append(rv)
    distinct_roots = [
        rv for rv in all_distinct if (g_lo - tol_x) <= rv <= (g_hi + tol_x)
    ]
    if not distinct_roots:
        if return_landscape:
            return None, [], all_distinct
        if return_all:
            return None, []
        return (None, 0) if return_count else None
    ref = float(anchor) if anchor is not None else 0.5 * (g_lo + g_hi)
    chosen = min(distinct_roots, key=lambda r: abs(r - ref))
    if return_landscape:
        return chosen, distinct_roots, all_distinct
    if return_all:
        return chosen, distinct_roots
    return (chosen, len(distinct_roots)) if return_count else chosen


def estimate_crossings(scan_by_n, *, value_key="r_iso", se_key="r_iso_se", deg=2, n_boot=2000, seed=202611):
    """Estimate pairwise crossings g_c(N1, N2) and R_c(N1, N2) strictly inside the shared scan window.

    Bootstrap standard errors are conditional on draws producing an in-window crossing;
    boot_valid_fraction and boot_multi_root_fraction report missing-root and multi-branch rates.
    """
    if not isinstance(n_boot, (int, np.integer)) or isinstance(n_boot, bool) or n_boot < 0:
        raise ValueError("n_boot must be an integer >= 0")
    if not isinstance(deg, (int, np.integer)) or isinstance(deg, bool) or deg < 1:
        raise ValueError("deg must be an integer >= 1")
    n_boot = int(n_boot)
    deg = int(deg)

    norm_scan = {}
    for k, v in scan_by_n.items():
        norm_scan[int(k)] = v
    sizes = sorted(norm_scan.keys())
    rng = np.random.default_rng(seed)
    crossings = []

    def _extract_valid(rows):
        valid = []
        for r in rows:
            if not isinstance(r, dict):
                continue
            gv, yv, ev = r.get("g"), r.get(value_key), r.get(se_key)
            if gv is None or yv is None or ev is None:
                continue
            gv, yv, ev = float(gv), float(yv), float(ev)
            if np.isfinite(gv) and np.isfinite(yv) and np.isfinite(ev) and ev > 0.0:
                valid.append((gv, yv, ev))
        valid.sort(key=lambda t: t[0])
        if not valid:
            empty = np.array([], dtype=float)
            return empty, empty, empty
        arr = np.array(valid, dtype=float)
        return arr[:, 0], arr[:, 1], arr[:, 2]

    for i in range(len(sizes) - 1):
        n1, n2 = sizes[i], sizes[i + 1]
        g1, y1, e1 = _extract_valid(norm_scan[n1])
        g2, y2, e2 = _extract_valid(norm_scan[n2])
        n_u1 = len(np.unique(g1))
        n_u2 = len(np.unique(g2))
        d_eff = min(deg, n_u1 - 1, n_u2 - 1)
        if d_eff < 1:
            continue
        g_lo = max(float(g1.min()), float(g2.min()))
        g_hi = min(float(g1.max()), float(g2.max()))
        if g_hi <= g_lo:
            crossings.append({
                "n1": n1, "n2": n2, "status": "no_shared_window",
                "g_c": None, "g_c_se": None, "r_c": None, "r_c_se": None,
            })
            continue
        c1 = _weighted_poly_fit(g1, y1, e1, d_eff)
        c2 = _weighted_poly_fit(g2, y2, e2, d_eff)
        gc, pt_roots, pt_all_roots = _find_poly_crossing(
            c1, c2, g_lo, g_hi, return_landscape=True
        )
        n_roots_pt = len(pt_roots)
        if gc is None:
            crossings.append({
                "n1": n1, "n2": n2, "status": "no_crossing_in_window",
                "g_c": None, "g_c_se": None, "r_c": None, "r_c_se": None,
            })
            continue

        rc = float(sum(c1[p] * (gc ** p) for p in range(d_eff + 1)))
        if n_boot == 0:
            crossings.append({
                "n1": n1,
                "n2": n2,
                "status": "ok",
                "n_roots_in_window": int(n_roots_pt),
                "boot_valid_fraction": None,
                "boot_multi_root_fraction": None,
                "boot_branch_switch_fraction": None,
                "boot_se_conditional": True,
                "g_c": gc,
                "g_c_se": None,
                "r_c": rc,
                "r_c_se": None,
                "poly_deg": int(d_eff),
            })
            continue

        # Among roots with the same crossing direction, continuous simple
        # branches preserve their order. Include roots outside the scan window.
        diff_pt = c1 - c2
        pt_slope = _poly_deriv_eval(diff_pt, gc)
        check_slope = abs(pt_slope) > 1e-12 * float(np.max(np.abs(diff_pt)))

        def compatible_roots(roots, coeffs):
            if not check_slope:
                return roots
            direction = np.sign(pt_slope)
            return [r for r in roots if np.sign(_poly_deriv_eval(coeffs, r)) == direction]

        point_peers = compatible_roots(pt_all_roots, diff_pt)
        branch_index = point_peers.index(gc)
        gc_boots = []
        rc_boots = []
        multi_root_draws = 0
        branch_switch_draws = 0
        for _ in range(n_boot):
            yb1 = y1 + rng.normal(scale=e1)
            yb2 = y2 + rng.normal(scale=e2)
            cb1 = _weighted_poly_fit(g1, yb1, e1, d_eff)
            cb2 = _weighted_poly_fit(g2, yb2, e2, d_eff)
            _, draw_in_roots, draw_all_roots = _find_poly_crossing(
                cb1, cb2, g_lo, g_hi, anchor=gc, return_landscape=True
            )
            if len(draw_in_roots) > 1:
                multi_root_draws += 1
            if not draw_in_roots:
                continue
            peers = compatible_roots(draw_all_roots, cb1 - cb2)
            if len(peers) == len(point_peers):
                gcb = peers[branch_index]
            else:
                # Root births or mergers change the ranks. Keep only candidates
                # whose nearest compatible point root was the selected branch.
                candidates = [r for r in peers if min(point_peers, key=lambda p: abs(r - p)) == gc]
                gcb = min(candidates, key=lambda r: abs(r - gc)) if candidates else None
            if gcb not in draw_in_roots:
                branch_switch_draws += 1
                continue
            gc_boots.append(gcb)
            rc_boots.append(float(sum(cb1[p] * (gcb ** p) for p in range(d_eff + 1))))

        ok_frac = len(gc_boots) / float(n_boot)
        multi_frac = multi_root_draws / float(n_boot)
        switch_frac = branch_switch_draws / float(n_boot)
        crossings.append({
            "n1": n1,
            "n2": n2,
            "status": "ok" if ok_frac >= 0.8 else "noisy_crossing",
            "n_roots_in_window": int(n_roots_pt),
            "boot_valid_fraction": round(ok_frac, 4),
            "boot_multi_root_fraction": round(multi_frac, 4),
            "boot_branch_switch_fraction": round(switch_frac, 4),
            "boot_se_conditional": True,
            "g_c": gc,
            "g_c_se": float(np.std(gc_boots, ddof=1)) if len(gc_boots) >= 2 else None,
            "r_c": rc,
            "r_c_se": float(np.std(rc_boots, ddof=1)) if len(rc_boots) >= 2 else None,
            "poly_deg": int(d_eff),
        })
    return crossings


def _weighted_line_fit(design, ys, es):
    """Fit intercept and slope by SVD and return their SEs and chi-squared."""
    min_se = float(np.min(es))
    scale = xf_from_float(min_se)
    weights = min_se / es
    weighted = design * weights[:, None]
    u, s, vt = np.linalg.svd(weighted, full_matrices=False)
    if len(s) < 2 or s[-1] <= 1e-12 * s[0]:
        return None

    # Center at a measured value to preserve an exactly constant response.
    # Weight each difference before choosing the power-of-two projection scale.
    center = xf_from_float(ys[np.argmin(es)])
    changes = [
        xf_mul(xf_sub(xf_from_float(y), center), xf_div(scale, xf_from_float(e)))
        for y, e in zip(ys, es)
    ]
    exponent = max((e for m, e in changes if m), default=0)
    rhs = np.array([math.ldexp(m, e - exponent) for m, e in changes])
    scaled_beta = vt.T @ ((u.T @ rhs) / s)
    beta = [xf_mul(xf_from_float(b), (0.5, exponent + 1)) for b in scaled_beta]
    estimate = [xf_to_float(xf_add(center, beta[0])), xf_to_float(beta[1])]

    # Two independent points determine a line exactly. For overdetermined
    # fits, evaluate residuals in the same centered, weighted units as the RHS.
    chi2 = 0.0
    if len(ys) > 2:
        m, e = xf_norm_vec(rhs - weighted @ scaled_beta)
        resid_norm = xf_div((m, e + exponent), scale)
        chi2 = xf_to_float(xf_mul(resid_norm, resid_norm))
    # cov(beta) = min_se**2 V diag(1/s**2) V.T. Take row norms before
    # restoring units, so even SEs near the limits of float64 remain usable.
    se_beta = [min_se * math.hypot(*(row / s)) for row in vt.T]
    return estimate, se_beta, chi2


def fit_scaling_drift(ns, values, ses):
    """Fit finite-size drift y(N) = y_inf + c * N^(-p) for p=1 (1/N) and p=0.5 (1/sqrt(N))."""
    ns = np.asarray(ns, dtype=float)
    ys = np.asarray(values, dtype=float)
    es = np.asarray(ses, dtype=float)
    mask = np.isfinite(ns) & np.isfinite(ys) & np.isfinite(es) & (es > 0) & (ns > 0)
    ns, ys, es = ns[mask], ys[mask], es[mask]
    if len(ns) < 2 or len(np.unique(ns)) < 2:
        return None
    out = {"n_points": int(len(ns)), "ns": ns.tolist(), "models": {}}
    for label, power in (("inv_N", 1.0), ("inv_sqrt_N", 0.5)):
        x = ns ** (-power)
        design = np.column_stack([np.ones(len(x)), x])
        fit = _weighted_line_fit(design, ys, es)
        if fit is None:
            return None
        beta, se_beta, chi2 = fit
        dof = max(0, len(ns) - 2)
        out["models"][label] = {
            "extrapolated": float(beta[0]),
            "extrapolated_se": float(se_beta[0]),
            "slope": float(beta[1]),
            "slope_se": float(se_beta[1]),
            "chi2": chi2,
            "dof": int(dof),
            "chi2_per_dof": float(chi2 / dof) if dof > 0 else None,
        }
    return out
