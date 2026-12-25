"""Continuous-time Richardson extrapolation, R_iso crossing finder, and scaling drift fits."""

import numpy as np


def _extrap_pair(v1, se1, dt1, v2, se2, dt2):
    """Two-point linear O(dt) Richardson extrapolation to dt -> 0."""
    if v1 is None or v2 is None or se1 is None or se2 is None:
        return None
    if not (np.isfinite(v1) and np.isfinite(v2) and np.isfinite(se1) and np.isfinite(se2)):
        return None
    denom = dt1 - dt2
    if abs(denom) < 1e-15:
        raise ValueError("dt1 and dt2 must be distinct")
    w2 = dt1 / denom
    w1 = -dt2 / denom
    val = float(w2 * v2 + w1 * v1)
    se = float(np.hypot(w2 * se2, w1 * se1))
    slope = float((v1 - v2) / denom)
    slope_se = float(np.hypot(se1, se2) / abs(denom))
    return {"value": val, "se": se, "slope": slope, "slope_se": slope_se}


def richardson_extrapolate_dt(coarse_res, fine_res):
    """Linearly extrapolate all common observables and spectral channels to dt -> 0."""
    dt1 = float(coarse_res["dt"])
    dt2 = float(fine_res["dt"])
    if dt1 <= dt2:
        coarse_res, fine_res = fine_res, coarse_res
        dt1, dt2 = dt2, dt1

    out = {
        "n": int(fine_res["n"]),
        "g": float(fine_res["g"]),
        "theta": float(fine_res["theta"]),
        "dt_coarse": dt1,
        "dt_fine": dt2,
        "observables": {},
        "gaps": {},
        "dimensions": {},
    }

    for key in ("energy", "m2"):
        out["observables"][key] = _extrap_pair(
            coarse_res.get(key), coarse_res.get(key + "_se"), dt1,
            fine_res.get(key), fine_res.get(key + "_se"), dt2,
        )

    mp1 = coarse_res.get("multipoles") or {}
    mp2 = fine_res.get("multipoles") or {}
    for key in ("s0_iso", "s1_iso", "s2_iso", "r_iso", "r20_iso", "s0_para", "s0_perp", "so5_anisotropy"):
        if key in mp1 and key in mp2:
            out["observables"][key] = _extrap_pair(
                mp1.get(key), mp1.get(key + "_se"), dt1,
                mp2.get(key), mp2.get(key + "_se"), dt2,
            )

    c1 = coarse_res.get("correlators") or {}
    c2 = fine_res.get("correlators") or {}
    sc1 = c1.get("self_calibrated") or {}
    sc2 = c2.get("self_calibrated") or {}
    if sc1.get("alpha_qmc") is not None and sc2.get("alpha_qmc") is not None:
        out["observables"]["alpha_qmc"] = _extrap_pair(
            sc1["alpha_qmc"], sc1["alpha_qmc_se"], dt1,
            sc2["alpha_qmc"], sc2["alpha_qmc_se"], dt2,
        )
    if c1.get("A_phi") is not None and c2.get("A_phi") is not None:
        out["observables"]["A_phi"] = _extrap_pair(
            c1["A_phi"], c1["A_phi_se"], dt1,
            c2["A_phi"], c2["A_phi_se"], dt2,
        )

    ch1 = c1.get("channels") or {}
    ch2 = c2.get("channels") or {}
    for ch_name in sorted(set(ch1.keys()) & set(ch2.keys())):
        out["gaps"][ch_name] = _extrap_pair(
            ch1[ch_name].get("gap"), ch1[ch_name].get("gap_se"), dt1,
            ch2[ch_name].get("gap"), ch2[ch_name].get("gap_se"), dt2,
        )

    d1 = sc1.get("dimensions") or {}
    d2 = sc2.get("dimensions") or {}
    for ch_name in sorted(set(d1.keys()) & set(d2.keys())):
        out["dimensions"][ch_name] = _extrap_pair(
            d1[ch_name].get("Delta"), d1[ch_name].get("Delta_se"), dt1,
            d2[ch_name].get("Delta"), d2[ch_name].get("Delta_se"), dt2,
        )
    return out


def _weighted_poly_fit(x, y, se, deg):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    w = 1.0 / np.maximum(np.asarray(se, dtype=float), 1e-12)
    design = np.column_stack([x ** p for p in range(deg + 1)])
    a = design * w[:, None]
    b = y * w
    coeffs, _, _, _ = np.linalg.lstsq(a, b, rcond=None)
    return coeffs


def _find_poly_crossing(c1, c2, g_lo, g_hi):
    """Find real root of (P1(g) - P2(g)) = 0 inside [g_lo, g_hi] closest to midpoint."""
    diff = np.asarray(c1, dtype=float) - np.asarray(c2, dtype=float)
    # numpy.roots expects highest power first
    roots = np.roots(diff[::-1])
    real_roots = [
        float(r.real) for r in roots
        if abs(r.imag) < 1e-9 and (g_lo - 0.15 * (g_hi - g_lo)) <= r.real <= (g_hi + 0.15 * (g_hi - g_lo))
    ]
    if not real_roots:
        return None
    mid = 0.5 * (g_lo + g_hi)
    return min(real_roots, key=lambda r: abs(r - mid))


def estimate_crossings(scan_by_n, *, value_key="r_iso", se_key="r_iso_se", deg=2, n_boot=2000, seed=202611):
    """Estimate pairwise crossings g_c(N1, N2) and R_c(N1, N2) with parametric bootstrap SE."""
    sizes = sorted(int(k) for k in scan_by_n.keys())
    rng = np.random.default_rng(seed)
    crossings = []

    for i in range(len(sizes) - 1):
        n1, n2 = sizes[i], sizes[i + 1]
        rows1 = sorted(scan_by_n[n1], key=lambda r: r["g"])
        rows2 = sorted(scan_by_n[n2], key=lambda r: r["g"])
        g1 = np.array([r["g"] for r in rows1], dtype=float)
        y1 = np.array([r[value_key] for r in rows1], dtype=float)
        e1 = np.array([r[se_key] for r in rows1], dtype=float)
        g2 = np.array([r["g"] for r in rows2], dtype=float)
        y2 = np.array([r[value_key] for r in rows2], dtype=float)
        e2 = np.array([r[se_key] for r in rows2], dtype=float)

        d_eff = min(deg, len(g1) - 1, len(g2) - 1)
        if d_eff < 1:
            continue
        g_lo = max(float(g1.min()), float(g2.min()))
        g_hi = min(float(g1.max()), float(g2.max()))
        c1 = _weighted_poly_fit(g1, y1, e1, d_eff)
        c2 = _weighted_poly_fit(g2, y2, e2, d_eff)
        gc = _find_poly_crossing(c1, c2, g_lo, g_hi)
        if gc is None:
            crossings.append({
                "n1": n1, "n2": n2, "status": "no_crossing_in_window",
                "g_c": None, "g_c_se": None, "r_c": None, "r_c_se": None,
            })
            continue

        rc = float(sum(c1[p] * (gc ** p) for p in range(d_eff + 1)))
        gc_boots = []
        rc_boots = []
        for _ in range(n_boot):
            yb1 = y1 + rng.normal(scale=e1)
            yb2 = y2 + rng.normal(scale=e2)
            cb1 = _weighted_poly_fit(g1, yb1, e1, d_eff)
            cb2 = _weighted_poly_fit(g2, yb2, e2, d_eff)
            gcb = _find_poly_crossing(cb1, cb2, g_lo, g_hi)
            if gcb is not None:
                gc_boots.append(gcb)
                rc_boots.append(float(sum(cb1[p] * (gcb ** p) for p in range(d_eff + 1))))

        ok_frac = len(gc_boots) / float(n_boot)
        crossings.append({
            "n1": n1,
            "n2": n2,
            "status": "ok" if ok_frac >= 0.8 else "noisy_crossing",
            "boot_valid_fraction": round(ok_frac, 4),
            "g_c": gc,
            "g_c_se": float(np.std(gc_boots, ddof=1)) if len(gc_boots) >= 2 else None,
            "r_c": rc,
            "r_c_se": float(np.std(rc_boots, ddof=1)) if len(rc_boots) >= 2 else None,
            "poly_deg": int(d_eff),
        })
    return crossings


def fit_scaling_drift(ns, values, ses):
    """Fit finite-size drift y(N) = y_inf + c * N^(-p) for p=1 (1/N) and p=0.5 (1/sqrt(N))."""
    ns = np.asarray(ns, dtype=float)
    ys = np.asarray(values, dtype=float)
    es = np.asarray(ses, dtype=float)
    mask = np.isfinite(ns) & np.isfinite(ys) & np.isfinite(es) & (es > 0) & (ns > 0)
    ns, ys, es = ns[mask], ys[mask], es[mask]
    if len(ns) < 2:
        return None
    out = {"n_points": int(len(ns)), "ns": ns.tolist(), "models": {}}
    for label, power in (("inv_N", 1.0), ("inv_sqrt_N", 0.5)):
        x = ns ** (-power)
        design = np.column_stack([np.ones(len(x)), x])
        w = design / es[:, None]
        cov = np.linalg.inv(w.T @ w)
        beta = cov @ (w.T @ (ys / es))
        res = (ys - design @ beta) / es
        dof = max(0, len(ns) - 2)
        chi2 = float(res @ res)
        out["models"][label] = {
            "extrapolated": float(beta[0]),
            "extrapolated_se": float(np.sqrt(cov[0, 0])),
            "slope": float(beta[1]),
            "slope_se": float(np.sqrt(cov[1, 1])),
            "chi2": chi2,
            "dof": int(dof),
            "chi2_per_dof": float(chi2 / dof) if dof > 0 else None,
        }
    return out
