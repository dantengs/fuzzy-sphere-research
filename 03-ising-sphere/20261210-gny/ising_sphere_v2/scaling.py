"""Finite-size scaling, crossing analysis, and spline collapse (arXiv:2611.37075).

Implements:
1. Global inverse-variance B-spline scaling collapse for r_mass(g, R) = F((g - g_c) R^{1/nu}),
   S_0 / N_0^2 = R^{-(1 + eta_phi)} F_phi(x), and Z_1 = R^{-eta_psi} F_Z(x) [Table I, Figs. 1 & 3],
   with whole-chain bootstrap uncertainties [SM Sec. G].
2. Pairwise local quadratic crossing couplings g_c^* and slope quotients
   1/nu_eff = ln(s_2 / s_1) / ln(R_2 / R_1) [Eq. (9), Fig. 2, SM Sec. F].
3. Fixed-angle real-space power-law fits ln C_R(theta) vs ln R [Fig. 4].
"""

import numpy as np
from scipy.interpolate import BSpline
from scipy.optimize import least_squares, minimize


def _normalized_quantile_fractions(x, n_internal_knots=4):
    x = np.asarray(x, dtype=np.float64)
    xmin, xmax = float(np.min(x)), float(np.max(x))
    span = max(xmax - xmin, 1e-8)
    xmin_pad = xmin - 1e-6 * span
    xmax_pad = xmax + 1e-6 * span
    q = np.quantile(x, np.linspace(0.0, 1.0, n_internal_knots + 2)[1:-1])
    fracs = (q - xmin_pad) / (xmax_pad - xmin_pad)
    return np.clip(fracs, 1e-5, 1.0 - 1e-5)


def _bspline_design_matrix(x, n_internal_knots=4, degree=3, knot_fractions=None):
    """Build clamped cubic B-spline basis matrix B(x) for linear weighted least squares."""
    x = np.asarray(x, dtype=np.float64)
    xmin, xmax = float(np.min(x)), float(np.max(x))
    span = max(xmax - xmin, 1e-8)
    xmin -= 1e-6 * span
    xmax += 1e-6 * span
    if knot_fractions is None:
        internal = np.quantile(x, np.linspace(0.0, 1.0, n_internal_knots + 2)[1:-1])
    else:
        fracs = np.asarray(knot_fractions, dtype=np.float64)
        internal = xmin + fracs * (xmax - xmin)
    knots = np.concatenate([np.repeat(xmin, degree + 1), internal, np.repeat(xmax, degree + 1)])
    n_basis = len(knots) - degree - 1
    design = np.empty((len(x), n_basis), dtype=np.float64)
    coeffs = np.zeros(n_basis, dtype=np.float64)
    for j in range(n_basis):
        coeffs[:] = 0.0
        coeffs[j] = 1.0
        design[:, j] = BSpline(knots, coeffs, degree)(x)
    return design, knots, degree


def _solve_weighted_spline(
    x, y, sigma, *, n_internal_knots=4, degree=3, ridge=1e-10, knot_fractions=None
):
    w = 1.0 / np.maximum(np.asarray(sigma, dtype=np.float64), 1e-12)
    design, knots, deg = _bspline_design_matrix(
        x, n_internal_knots=n_internal_knots, degree=degree, knot_fractions=knot_fractions
    )
    aw = design * w[:, None]
    yw = np.asarray(y, dtype=np.float64) * w
    ata = aw.T @ aw + ridge * np.eye(design.shape[1])
    coeffs = np.linalg.solve(ata, aw.T @ yw)
    pred = design @ coeffs
    resid = (y - pred) * w
    chi2 = float(np.dot(resid, resid))
    return chi2, coeffs, knots, deg, pred


def fit_mass_ratio_collapse(
    points,
    *,
    fixed_inv_nu=None,
    n_internal_knots=4,
    gc_bounds=(13.5, 16.8),
    inv_nu_bounds=(0.3, 2.5),
):
    """Inverse-variance spline collapse of r_mass(g, R) = F((g - g_c) R^{1/nu}).

    Freezes normalized internal knot fractions during L-BFGS-B optimization (with
    one outer fixed-point knot refresh) so the objective is smooth wrt (g_c, 1/nu).
    """
    g_arr = np.array([p["g"] for p in points], dtype=np.float64)
    r_arr = np.array([np.sqrt(p["N0"] / 2.0) for p in points], dtype=np.float64)
    y_arr = np.array([p["r_mass"] for p in points], dtype=np.float64)
    s_arr = np.array([p["r_mass_se"] for p in points], dtype=np.float64)

    n_basis = n_internal_knots + 4
    if fixed_inv_nu is not None:
        inv_nu_val = float(fixed_inv_nu)

        def obj_gc_grid(gc):
            x = (g_arr - float(gc)) * (r_arr ** inv_nu_val)
            chi2, _, _, _, _ = _solve_weighted_spline(
                x, y_arr, s_arr, n_internal_knots=n_internal_knots
            )
            return chi2

        grid_gc = np.linspace(gc_bounds[0], gc_bounds[1], 41)
        gc_curr = float(min(grid_gc, key=obj_gc_grid))
        for _ in range(2):
            x_ref = (g_arr - gc_curr) * (r_arr ** inv_nu_val)
            fracs = _normalized_quantile_fractions(x_ref, n_internal_knots=n_internal_knots)
            res = minimize(
                lambda p: _solve_weighted_spline(
                    (g_arr - float(p[0])) * (r_arr ** inv_nu_val),
                    y_arr,
                    s_arr,
                    n_internal_knots=n_internal_knots,
                    knot_fractions=fracs,
                )[0],
                [gc_curr],
                bounds=[gc_bounds],
                method="L-BFGS-B",
            )
            gc_curr = float(res.x[0])
        gc_opt = gc_curr
        inv_nu_opt = inv_nu_val
        dof = max(1, len(points) - n_basis - 1)
    else:
        def obj_both_grid(params):
            gc, inv_nu = float(params[0]), float(params[1])
            x = (g_arr - gc) * (r_arr ** inv_nu)
            chi2, _, _, _, _ = _solve_weighted_spline(
                x, y_arr, s_arr, n_internal_knots=n_internal_knots
            )
            return chi2

        best_p = None
        best_v = np.inf
        for gc0 in np.linspace(14.5, 15.7, 9):
            for inu0 in np.linspace(0.7, 1.7, 9):
                val = obj_both_grid((gc0, inu0))
                if val < best_v:
                    best_v = val
                    best_p = (float(gc0), float(inu0))
        gc_curr, inu_curr = best_p
        for _ in range(2):
            x_ref = (g_arr - gc_curr) * (r_arr ** inu_curr)
            fracs = _normalized_quantile_fractions(x_ref, n_internal_knots=n_internal_knots)
            res = minimize(
                lambda p: _solve_weighted_spline(
                    (g_arr - float(p[0])) * (r_arr ** float(p[1])),
                    y_arr,
                    s_arr,
                    n_internal_knots=n_internal_knots,
                    knot_fractions=fracs,
                )[0],
                [gc_curr, inu_curr],
                bounds=[gc_bounds, inv_nu_bounds],
                method="L-BFGS-B",
            )
            gc_curr, inu_curr = float(res.x[0]), float(res.x[1])
        gc_opt, inv_nu_opt = gc_curr, inu_curr
        dof = max(1, len(points) - n_basis - 2)

    x_opt = (g_arr - gc_opt) * (r_arr ** inv_nu_opt)
    fracs_opt = _normalized_quantile_fractions(x_opt, n_internal_knots=n_internal_knots)
    chi2, coeffs, knots, deg, pred = _solve_weighted_spline(
        x_opt, y_arr, s_arr, n_internal_knots=n_internal_knots, knot_fractions=fracs_opt
    )
    return {
        "g_c": gc_opt,
        "inv_nu": inv_nu_opt,
        "chi2": chi2,
        "dof": int(dof),
        "chi2_per_dof": float(chi2 / dof),
        "x": x_opt,
        "predicted": pred,
        "spline_knots": knots,
        "spline_coeffs": coeffs,
        "spline_degree": deg,
    }


def fit_anomalous_collapse(points, g_c, inv_nu, *, observable="S0", n_internal_knots=4):
    """Fit eta_phi from S_0/N_0^2 = R^{-(1+eta_phi)} F_phi(x) or eta_psi from Z_1 = R^{-eta_psi} F_Z(x)."""
    g_arr = np.array([p["g"] for p in points], dtype=np.float64)
    n0_arr = np.array([float(p["N0"]) for p in points], dtype=np.float64)
    r_arr = np.sqrt(n0_arr / 2.0)
    x_arr = (g_arr - float(g_c)) * (r_arr ** float(inv_nu))

    if observable == "S0":
        raw_y = np.array([p["S0"] for p in points], dtype=np.float64) / (n0_arr ** 2)
        raw_s = np.array([p["S0_se"] for p in points], dtype=np.float64) / (n0_arr ** 2)
        power_offset = 1.0  # R^{-(1 + eta_phi)}
    elif observable == "Z1":
        raw_y = np.array([p["Z1"] for p in points], dtype=np.float64)
        raw_s = np.array([p["Z1_se"] for p in points], dtype=np.float64)
        power_offset = 0.0  # R^{-eta_psi}
    else:
        raise ValueError("observable must be 'S0' or 'Z1'")

    # Note: minimize chi^2 of (y_i - R_i^{-(offset + eta)} F(x_i)) / s_i in original data space
    # so rescaling R^{offset + eta} cannot artificially shrink chi^2!
    design_base, knots, deg = _bspline_design_matrix(x_arr, n_internal_knots=n_internal_knots)
    w = 1.0 / np.maximum(raw_s, 1e-14)
    yw = raw_y * w

    def obj_eta(params):
        eta = float(params[0])
        scale = r_arr ** (-(power_offset + eta))
        aw = (design_base * scale[:, None]) * w[:, None]
        ata = aw.T @ aw + 1e-12 * np.eye(design_base.shape[1])
        c = np.linalg.solve(ata, aw.T @ yw)
        resid = yw - aw @ c
        return float(np.dot(resid, resid))

    grid = np.linspace(-0.2, 1.2, 29)
    best_e = min(grid, key=lambda e: obj_eta([e]))
    res = minimize(obj_eta, [best_e], bounds=[(-0.5, 2.0)], method="L-BFGS-B")
    eta_opt = float(res.x[0])

    scale_opt = r_arr ** (-(power_offset + eta_opt))
    aw = (design_base * scale_opt[:, None]) * w[:, None]
    ata = aw.T @ aw + 1e-12 * np.eye(design_base.shape[1])
    coeffs = np.linalg.solve(ata, aw.T @ yw)
    chi2 = float(np.sum((yw - aw @ coeffs) ** 2))
    dof = max(1, len(points) - design_base.shape[1] - 1)
    rescaled_y = raw_y * (r_arr ** (power_offset + eta_opt))
    rescaled_se = raw_s * (r_arr ** (power_offset + eta_opt))
    return {
        "eta": eta_opt,
        "chi2": chi2,
        "dof": int(dof),
        "chi2_per_dof": float(chi2 / dof),
        "x": x_arr,
        "rescaled_y": rescaled_y,
        "rescaled_se": rescaled_se,
        "spline_knots": knots,
        "spline_coeffs": coeffs,
        "spline_degree": deg,
    }


def bootstrap_global_exponents(run_results, *, n_boot=400, seed=202611, n_internal_knots=4):
    """Whole-chain bootstrap of (g_c, 1/nu, eta_phi, eta_psi) following SM Sec. G."""
    points0 = []
    for r in run_results:
        c = r["summary"]["central"]
        se = r["summary"]["se"]
        points0.append({
            "N0": r["N0"],
            "g": r["g"],
            "r_mass": c["r_mass"],
            "r_mass_se": se["r_mass"],
            "S0": c["S0"],
            "S0_se": se["S0"],
            "Z1": c["Z1"],
            "Z1_se": se["Z1"],
        })

    base_rm = fit_mass_ratio_collapse(points0, n_internal_knots=n_internal_knots)
    base_phi = fit_anomalous_collapse(
        points0, base_rm["g_c"], base_rm["inv_nu"], observable="S0", n_internal_knots=n_internal_knots
    )
    base_psi = fit_anomalous_collapse(
        points0, base_rm["g_c"], base_rm["inv_nu"], observable="Z1", n_internal_knots=n_internal_knots
    )

    rng = np.random.default_rng(seed)
    gc_reps, inu_reps, phi_reps, psi_reps = [], [], [], []
    for _ in range(int(n_boot)):
        pts = []
        for idx, r in enumerate(run_results):
            chains = r["chains"]
            nc = len(chains)
            draw = rng.integers(0, nc, size=nc)
            ph = sum(chains[i]["phase_sum"] for i in draw)
            s_sum = sum(chains[i]["S_ell_sum"] for i in draw)
            z_sum = sum(chains[i]["Z_k_sum"] for i in draw)
            if abs(ph) <= 1e-14:
                continue
            s_re = (s_sum / ph).real
            z_re = (z_sum / ph).real
            if s_re[0] <= 0:
                continue
            pts.append({
                "N0": r["N0"],
                "g": r["g"],
                "r_mass": float(1.0 - s_re[1] / s_re[0]),
                "r_mass_se": points0[idx]["r_mass_se"],  # point weights held fixed per SM Sec. G
                "S0": float(s_re[0]),
                "S0_se": points0[idx]["S0_se"],
                "Z1": float(z_re[0]),
                "Z1_se": points0[idx]["Z1_se"],
            })
        if len(pts) != len(points0):
            continue
        rm_b = fit_mass_ratio_collapse(pts, n_internal_knots=n_internal_knots)
        phi_b = fit_anomalous_collapse(
            pts, rm_b["g_c"], rm_b["inv_nu"], observable="S0", n_internal_knots=n_internal_knots
        )
        psi_b = fit_anomalous_collapse(
            pts, rm_b["g_c"], rm_b["inv_nu"], observable="Z1", n_internal_knots=n_internal_knots
        )
        gc_reps.append(rm_b["g_c"])
        inu_reps.append(rm_b["inv_nu"])
        phi_reps.append(phi_b["eta"])
        psi_reps.append(psi_b["eta"])

    return {
        "g_c": base_rm["g_c"],
        "g_c_se": float(np.std(gc_reps, ddof=1)),
        "inv_nu": base_rm["inv_nu"],
        "inv_nu_se": float(np.std(inu_reps, ddof=1)),
        "eta_phi": base_phi["eta"],
        "eta_phi_se": float(np.std(phi_reps, ddof=1)),
        "eta_psi": base_psi["eta"],
        "eta_psi_se": float(np.std(psi_reps, ddof=1)),
        "chi2_per_dof_rmass": base_rm["chi2_per_dof"],
        "chi2_per_dof_S0": base_phi["chi2_per_dof"],
        "chi2_per_dof_Z1": base_psi["chi2_per_dof"],
        "n_valid_bootstrap": len(gc_reps),
        "collapse_rmass": base_rm,
        "collapse_S0": base_phi,
        "collapse_Z1": base_psi,
    }


def _quadratic_crossing(g1, y1, r1, g2, y2, r2, g_window):
    """Equal-weight quadratic fits to r_mass(g, R_1), r_mass(g, R_2) and unique crossing in g_window."""
    c1 = np.polyfit(g1, y1, 2)
    c2 = np.polyfit(g2, y2, 2)
    diff = c2 - c1
    roots = np.roots(diff)
    real_roots = roots[np.abs(roots.imag) < 1e-10].real
    lo, hi = g_window
    in_win = [float(rt) for rt in real_roots if lo <= rt <= hi]
    if len(in_win) != 1:
        return None
    gc_star = in_win[0]
    s1 = float(2.0 * c1[0] * gc_star + c1[1])
    s2 = float(2.0 * c2[0] * gc_star + c2[1])
    if s1 <= 0 or s2 <= 0:
        return None
    inv_nu_eff = float(np.log(s2 / s1) / np.log(r2 / r1))
    return {"g_c_star": gc_star, "s1": s1, "s2": s2, "inv_nu_eff": inv_nu_eff}


def pairwise_local_crossings(run_results, *, g_window=(14.0, 16.0), n_boot=400, seed=202612):
    """Pairwise quadratic crossings and slope ratios [Eq. (9), Fig. 2, SM Sec. F]."""
    lo, hi = g_window
    by_n0 = {}
    for r in run_results:
        if lo - 1e-9 <= r["g"] <= hi + 1e-9:
            by_n0.setdefault(r["N0"], []).append(r)
    sizes = sorted(k for k, v in by_n0.items() if len(v) >= 3)
    for k in sizes:
        by_n0[k].sort(key=lambda item: item["g"])

    rng = np.random.default_rng(seed)
    pair_summaries = []
    for n0_1, n0_2 in zip(sizes[:-1], sizes[1:]):
        runs1, runs2 = by_n0[n0_1], by_n0[n0_2]
        r1, r2 = np.sqrt(n0_1 / 2.0), np.sqrt(n0_2 / 2.0)
        g1 = np.array([x["g"] for x in runs1])
        y1 = np.array([x["summary"]["central"]["r_mass"] for x in runs1])
        g2 = np.array([x["g"] for x in runs2])
        y2 = np.array([x["summary"]["central"]["r_mass"] for x in runs2])
        central = _quadratic_crossing(g1, y1, r1, g2, y2, r2, g_window)

        gc_b, inu_b = [], []
        for _ in range(int(n_boot)):
            yb1, yb2 = [], []
            for x in runs1:
                ch = x["chains"]
                dr = rng.integers(0, len(ch), size=len(ch))
                ph = sum(ch[i]["phase_sum"] for i in dr)
                ss = sum(ch[i]["S_ell_sum"] for i in dr)
                s_re = (ss / ph).real
                yb1.append(1.0 - s_re[1] / s_re[0])
            for x in runs2:
                ch = x["chains"]
                dr = rng.integers(0, len(ch), size=len(ch))
                ph = sum(ch[i]["phase_sum"] for i in dr)
                ss = sum(ch[i]["S_ell_sum"] for i in dr)
                s_re = (ss / ph).real
                yb2.append(1.0 - s_re[1] / s_re[0])
            rep = _quadratic_crossing(g1, np.asarray(yb1), r1, g2, np.asarray(yb2), r2, g_window)
            if rep is not None:
                gc_b.append(rep["g_c_star"])
                inu_b.append(rep["inv_nu_eff"])

        pair_summaries.append({
            "pair": f"{n0_1}/{n0_2}",
            "N0_1": n0_1,
            "N0_2": n0_2,
            "central": central,
            "g_c_star_se": float(np.std(gc_b, ddof=1)) if len(gc_b) >= 3 else float("nan"),
            "inv_nu_eff_se": float(np.std(inu_b, ddof=1)) if len(inu_b) >= 3 else float("nan"),
            "n_unique_replicates": len(gc_b),
        })
    return pair_summaries


def fit_realspace_eta_phi_angles(
    critical_runs,
    *,
    n0_min_list=(20, 42, 56, 72),
    theta_deg_grid=None,
):
    """Fit ln C_R(theta) vs ln R with slope -(1 + eta_phi^{eff}(theta)) [Fig. 4]."""
    from .observables import realspace_correlator

    if theta_deg_grid is None:
        theta_deg_grid = np.linspace(5.0, 355.0, 71)
    th_deg = np.asarray(theta_deg_grid, dtype=np.float64)
    th_rad = np.deg2rad(th_deg)
    runs_sorted = sorted(critical_runs, key=lambda r: r["N0"])

    results = {}
    for n0_min in n0_min_list:
        sub = [r for r in runs_sorted if r["N0"] >= n0_min]
        if len(sub) < 3:
            continue
        radii = np.array([r["R"] for r in sub], dtype=np.float64)
        ln_r = np.log(radii)
        ln_r_centered = ln_r - np.mean(ln_r)
        denom = float(np.dot(ln_r_centered, ln_r_centered))

        c_mat = np.array(
            [realspace_correlator(r["summary"]["central"]["S_ell"], r["R"], th_rad) for r in sub]
        )
        loo_c_by_size = [
            np.array([realspace_correlator(rep["S_ell"], r["R"], th_rad) for rep in r["summary"]["loo"]])
            for r in sub
        ]

        # Per-angle independent positivity mask across central curves AND all LOO replicates
        # (never skips other valid angles when one angle dips <= 0 near theta -> 0)
        valid_angle = np.all(c_mat > 0.0, axis=0)
        for loo_c in loo_c_by_size:
            valid_angle = valid_angle & np.all(loo_c > 0.0, axis=0)

        eta_eff = np.full(len(th_deg), np.nan)
        eta_se = np.full(len(th_deg), np.nan)
        mid_mask = (th_deg >= 90.0) & (th_deg <= 270.0) & valid_angle
        mean_90_270 = float("nan")
        mean_90_270_se = float("nan")
        mean_90_270_se_pointwise_avg = float("nan")

        if np.any(valid_angle):
            ln_c = np.log(c_mat[:, valid_angle])
            slopes = (ln_r_centered @ ln_c) / denom
            eta_valid = -slopes - 1.0
            eta_eff[valid_angle] = eta_valid

            mid_on_valid = (th_deg[valid_angle] >= 90.0) & (th_deg[valid_angle] <= 270.0)
            jk_var = np.zeros(np.count_nonzero(valid_angle), dtype=np.float64)
            jk_var_mean_90_270 = 0.0

            for s_idx, loo_c in enumerate(loo_c_by_size):
                nc = len(loo_c)
                # Vectorized LOO slope shift for independent sphere `s_idx`:
                # delta_slope_k = (ln_r_centered[s_idx] / denom) * (ln(c_rep_k) - ln_c[s_idx])
                w_s = ln_r_centered[s_idx] / denom
                delta_ln_c = np.log(loo_c[:, valid_angle]) - ln_c[None, s_idx, :]
                arr_rep = eta_valid[None, :] - w_s * delta_ln_c
                jk_var += ((nc - 1.0) / nc) * np.sum(
                    (arr_rep - np.mean(arr_rep, axis=0, keepdims=True)) ** 2, axis=0
                )
                if np.any(mid_on_valid):
                    mean_reps = np.mean(arr_rep[:, mid_on_valid], axis=1)
                    jk_var_mean_90_270 += ((nc - 1.0) / nc) * float(
                        np.sum((mean_reps - np.mean(mean_reps)) ** 2)
                    )

            eta_se[valid_angle] = np.sqrt(jk_var)
            if np.any(mid_mask):
                mean_90_270 = float(np.mean(eta_eff[mid_mask]))
                mean_90_270_se = float(np.sqrt(jk_var_mean_90_270))
                mean_90_270_se_pointwise_avg = float(np.mean(eta_se[mid_mask]))

        results[int(n0_min)] = {
            "sizes": [r["N0"] for r in sub],
            "theta_deg": th_deg,
            "eta_phi_eff": eta_eff,
            "eta_phi_se": eta_se,
            "mean_90_270": mean_90_270,
            "mean_90_270_se": mean_90_270_se,
            "mean_90_270_se_pointwise_avg": mean_90_270_se_pointwise_avg,
        }
    return results
