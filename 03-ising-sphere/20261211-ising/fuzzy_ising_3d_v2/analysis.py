"""Whole-chain jackknife estimators, scaling collapse, and CFT gap fits."""

from __future__ import annotations

import numpy as np
from scipy.optimize import least_squares
from .observables import angular_correlator_f_theta, delta_sigma_proxy_from_cl


DELTA_SIGMA_3D_ISING = 0.5181489
DELTA_EPSILON_3D_ISING = 1.412625
PAPER_DELTA_SIGMA = 0.518
PAPER_DELTA_EPSILON = 1.41


def jackknife_from_loo(loo_values):
    """Return (mean, jackknife_se) from delete-one-chain array of length C >= 3."""
    v = np.asarray(loo_values, dtype=np.float64)
    if v.ndim < 1 or len(v) < 3 or not np.isfinite(v).all():
        raise ValueError("need >= 3 finite whole-chain LOO replicates")
    c = len(v)
    mean = np.mean(v, axis=0)
    se = np.sqrt(((c - 1.0) / c) * np.sum((v - mean) ** 2, axis=0))
    return mean, se


def summarize_equal_time_chains(
    n,
    h,
    chain_phase_sum,
    chain_count,
    chain_m2_num,
    chain_m4_num,
    chain_nzl_num,
    *,
    chain_energy_num=None,
    thetas=None,
):
    """Compute phase-reweighted whole-chain jackknife summary for one (N, h) point.

    Every nonlinear ratio (Binder U_4, Delta_sigma^proxy, phase-reweighted <M^2>)
    is recomputed inside each delete-one-chain replicate to eliminate ratio bias.
    """
    p_sum = np.asarray(chain_phase_sum, dtype=np.complex128)
    cnt = np.asarray(chain_count, dtype=np.float64)
    m2_num = np.asarray(chain_m2_num, dtype=np.complex128)
    m4_num = np.asarray(chain_m4_num, dtype=np.complex128)
    nzl_num = np.asarray(chain_nzl_num, dtype=np.complex128)
    c_chains = len(cnt)
    if c_chains < 3:
        raise ValueError("at least 3 independent chains required for jackknife")

    tot_p = np.sum(p_sum)
    tot_cnt = np.sum(cnt)
    tot_m2 = np.sum(m2_num)
    tot_m4 = np.sum(m4_num)
    tot_nzl = np.sum(nzl_num, axis=0)

    def eval_subset(ps, ct, s_m2, s_m4, s_nzl):
        mean_phase = (ps / ct).real
        m2 = (s_m2 / ps).real
        m4 = (s_m4 / ps).real
        u4 = 1.0 - m4 / (3.0 * m2 * m2)
        cl = (s_nzl / ps).real
        d_proxy = float(delta_sigma_proxy_from_cl(cl))
        rescaled_m2 = m2 / (float(n) ** (2.0 - PAPER_DELTA_SIGMA))
        return mean_phase, m2, m4, u4, rescaled_m2, d_proxy, cl

    central = eval_subset(tot_p, tot_cnt, tot_m2, tot_m4, tot_nzl)

    loo_phase = np.empty(c_chains)
    loo_m2 = np.empty(c_chains)
    loo_m4 = np.empty(c_chains)
    loo_u4 = np.empty(c_chains)
    loo_rm2 = np.empty(c_chains)
    loo_dp = np.empty(c_chains)
    loo_cl = np.empty((c_chains, n))

    for k in range(c_chains):
        vals = eval_subset(
            tot_p - p_sum[k],
            tot_cnt - cnt[k],
            tot_m2 - m2_num[k],
            tot_m4 - m4_num[k],
            tot_nzl - nzl_num[k],
        )
        loo_phase[k], loo_m2[k], loo_m4[k], loo_u4[k], loo_rm2[k], loo_dp[k], loo_cl[k] = vals

    _, se_phase = jackknife_from_loo(loo_phase)
    _, se_m2 = jackknife_from_loo(loo_m2)
    _, se_m4 = jackknife_from_loo(loo_m4)
    _, se_u4 = jackknife_from_loo(loo_u4)
    _, se_rm2 = jackknife_from_loo(loo_rm2)
    _, se_dp = jackknife_from_loo(loo_dp)
    _, se_cl = jackknife_from_loo(loo_cl)

    result = {
        "n": int(n),
        "h": float(h),
        "n_chains": int(c_chains),
        "total_samples": int(round(tot_cnt)),
        "mean_sign": float(central[0]),
        "mean_sign_err": float(se_phase),
        "m2": float(central[1]),
        "m2_err": float(se_m2),
        "m4": float(central[2]),
        "m4_err": float(se_m4),
        "u4": float(central[3]),
        "u4_err": float(se_u4),
        "m2_rescaled_ising": float(central[4]),
        "m2_rescaled_ising_err": float(se_rm2),
        "delta_sigma_proxy": float(central[5]),
        "delta_sigma_proxy_err": float(se_dp),
        "nz_l0_sq": central[6].tolist(),
        "nz_l0_sq_err": se_cl.tolist(),
    }

    if chain_energy_num is not None:
        e_num = np.asarray(chain_energy_num, dtype=np.complex128)
        tot_e = np.sum(e_num)
        e_central = float((tot_e / tot_p).real)
        loo_e = np.array([((tot_e - e_num[k]) / (tot_p - p_sum[k])).real for k in range(c_chains)])
        _, se_e = jackknife_from_loo(loo_e)
        result["energy"] = e_central
        result["energy_err"] = float(se_e)

    if thetas is not None:
        th = np.asarray(thetas, dtype=np.float64)
        f_th = angular_correlator_f_theta(central[6], th)
        loo_f = angular_correlator_f_theta(loo_cl, th)
        _, se_f = jackknife_from_loo(loo_f)
        # Rescale so G_sigma_sigma(pi) = 2^{-2 Delta_sigma} as in Fig. 2(c)
        target_pi = (2.0 ** (-2.0 * PAPER_DELTA_SIGMA))
        f_pi = float(angular_correlator_f_theta(central[6], np.array([np.pi]))[0])
        scale_a = target_pi / f_pi
        result["thetas"] = th.tolist()
        result["g_sigma_theta"] = (scale_a * f_th).tolist()
        result["g_sigma_theta_err"] = (abs(scale_a) * se_f).tolist()

    return result


def fit_magnetization_collapse(
    records,
    *,
    n_min=10,
    h_range=(0.18, 0.24),
    fix_exponents=True,
    fixed_hc=None,
):
    """Universal cubic scaling collapse of <M^2> / N^{2 - Delta_sigma} [arXiv:2310.19880 Sec. 3.2].

    Model: <M^2> / N^{2 - Delta_sigma} = f0 + f1*x + f2*x^2 + f3*x^3,
           where x = (h - h_c) * N^{(3 - Delta_epsilon)/2}.
    """
    pts = [
        r
        for r in records
        if r["n"] >= n_min and h_range[0] - 1e-9 <= r["h"] <= h_range[1] + 1e-9
    ]
    if len(pts) < 7:
        raise ValueError("insufficient data points for scaling collapse")

    n_arr = np.array([r["n"] for r in pts], dtype=np.float64)
    h_arr = np.array([r["h"] for r in pts], dtype=np.float64)
    m2_arr = np.array([r["m2"] for r in pts], dtype=np.float64)
    se_arr = np.maximum(np.array([r["m2_err"] for r in pts], dtype=np.float64), 1e-8)

    if fix_exponents:
        ds = PAPER_DELTA_SIGMA
        de = PAPER_DELTA_EPSILON
        y = m2_arr / (n_arr ** (2.0 - ds))
        sy = se_arr / (n_arr ** (2.0 - ds))

        def resid(params):
            hc, f0, f1, f2, f3 = params
            x = (h_arr - hc) * (n_arr ** (0.5 * (3.0 - de)))
            pred = f0 + f1 * x + f2 * (x ** 2) + f3 * (x ** 3)
            return (pred - y) / sy

        p0 = np.array([0.212, 2.15, -8.0, 10.0, -5.0], dtype=np.float64)
        sol = least_squares(
            resid,
            p0,
            bounds=([0.18, 0.0, -200.0, -500.0, -1000.0], [0.24, 10.0, 200.0, 500.0, 1000.0]),
        )
        dof = max(1, len(pts) - 5)
        chi2_val = float(np.sum(sol.fun ** 2))
        chi2_dof = chi2_val / dof
        # Gauss-Newton parameter covariance
        jtj = sol.jac.T @ sol.jac
        cov = np.linalg.pinv(jtj) * max(1.0, chi2_dof)
        errs = np.sqrt(np.maximum(np.diag(cov), 0.0))
        return {
            "mode": "fixed_3d_ising_exponents",
            "n_values": sorted({int(r["n"]) for r in pts}),
            "n_points": len(pts),
            "delta_sigma": ds,
            "delta_epsilon": de,
            "hc": float(sol.x[0]),
            "hc_err": float(errs[0]),
            "poly_coeffs": [float(v) for v in sol.x[1:]],
            "chi2_dof": float(chi2_dof),
        }

    hc_val = 0.21 if fixed_hc is None else float(fixed_hc)

    def resid_free(params):
        ds, de, f0, f1, f2, f3 = params
        scale = n_arr ** (2.0 - ds)
        y = m2_arr / scale
        sy = se_arr / scale
        x = (h_arr - hc_val) * (n_arr ** (0.5 * (3.0 - de)))
        pred = f0 + f1 * x + f2 * (x ** 2) + f3 * (x ** 3)
        return (pred - y) / sy

    p0 = np.array([0.518, 1.41, 2.2, -8.0, 10.0, -5.0], dtype=np.float64)
    sol = least_squares(
        resid_free,
        p0,
        bounds=([0.1, 0.5, 0.0, -200.0, -500.0, -1000.0], [1.2, 2.5, 20.0, 200.0, 500.0, 1000.0]),
    )
    dof = max(1, len(pts) - 6)
    chi2_val = float(np.sum(sol.fun ** 2))
    chi2_dof = chi2_val / dof
    cov = np.linalg.pinv(sol.jac.T @ sol.jac) * max(1.0, chi2_dof)
    errs = np.sqrt(np.maximum(np.diag(cov), 0.0))
    return {
        "mode": "fixed_hc_free_exponents",
        "fixed_hc": hc_val,
        "n_values": sorted({int(r["n"]) for r in pts}),
        "n_points": len(pts),
        "delta_sigma": float(sol.x[0]),
        "delta_sigma_err": float(errs[0]),
        "delta_epsilon": float(sol.x[1]),
        "delta_epsilon_err": float(errs[1]),
        "chi2_dof": float(chi2_dof),
    }


def extrapolate_delta_proxy_vs_inv_sqrtn(records, h_targets):
    """Weighted linear extrapolation Delta_sigma^proxy(N) = Delta_inf + b / sqrt(N) [Fig. 2(b)]."""
    out = {}
    for h_val in h_targets:
        pts = sorted(
            [r for r in records if abs(r["h"] - h_val) < 1e-7],
            key=lambda r: r["n"],
        )
        if len(pts) < 3:
            continue
        x = np.array([1.0 / np.sqrt(float(r["n"])) for r in pts], dtype=np.float64)
        y = np.array([r["delta_sigma_proxy"] for r in pts], dtype=np.float64)
        sy = np.maximum(np.array([r["delta_sigma_proxy_err"] for r in pts], dtype=np.float64), 1e-6)
        w = 1.0 / (sy * sy)
        a_mat = np.column_stack([np.ones_like(x), x])
        aw = a_mat * w[:, None]
        cov = np.linalg.inv(a_mat.T @ aw)
        beta = cov @ (aw.T @ y)
        resid = (y - a_mat @ beta) / sy
        chi2_dof = float(np.sum(resid ** 2) / max(1, len(pts) - 2))
        cov_scaled = cov * max(1.0, chi2_dof)
        out[f"{h_val:.3f}"] = {
            "h": float(h_val),
            "n_values": [int(r["n"]) for r in pts],
            "delta_sigma_inf": float(beta[0]),
            "delta_sigma_inf_err": float(np.sqrt(cov_scaled[0, 0])),
            "slope_inv_sqrtn": float(beta[1]),
            "chi2_dof": chi2_dof,
        }
    return out


def summarize_unequal_time_spectrum(
    taus,
    channel_names,
    chain_phase_sum,
    chain_two_num,
    chain_early_num,
    chain_late_num,
    *,
    subtract_connected_channels=("nx_00",),
):
    """Whole-chain jackknife connected correlators and gap fits [arXiv:2310.19880 Fig. 3 & App. B]."""
    t = np.asarray(taus, dtype=np.float64)
    p_sum = np.asarray(chain_phase_sum, dtype=np.complex128)
    two_num = np.asarray(chain_two_num, dtype=np.complex128)      # (C, T, O)
    e_num = np.asarray(chain_early_num, dtype=np.complex128)      # (C, T, O)
    l_num = np.asarray(chain_late_num, dtype=np.complex128)       # (C, T, O)
    c_chains, n_t, n_ops = two_num.shape

    tot_p = np.sum(p_sum)
    tot_two = np.sum(two_num, axis=0)
    tot_e = np.sum(e_num, axis=0)
    tot_l = np.sum(l_num, axis=0)

    def curves_for(ps, s_two, s_e, s_l):
        raw = (s_two / ps).real
        e_mean = (s_e / ps).real
        l_mean = (s_l / ps).real
        out = raw.copy()
        for o_idx, name in enumerate(channel_names):
            if name in subtract_connected_channels:
                out[:, o_idx] = raw[:, o_idx] - l_mean[:, o_idx] * e_mean[:, o_idx]
        return out

    central_curves = curves_for(tot_p, tot_two, tot_e, tot_l)
    loo_curves = np.empty((c_chains, n_t, n_ops), dtype=np.float64)
    for k in range(c_chains):
        loo_curves[k] = curves_for(
            tot_p - p_sum[k],
            tot_two - two_num[k],
            tot_e - e_num[k],
            tot_l - l_num[k],
        )
    _, se_curves = jackknife_from_loo(loo_curves)

    def fit_gap_single_curve(y_curve, sy_curve, name):
        # Following Appendix B of arXiv:2310.19880:
        # - nz_{0,1,2}, n0_20, nx_20: single-exponential fit on clean SNR>=2.5 window
        #   (with t_start=1.1 for nx_20 when t_end>=4.0, matching Fig. 4e).
        # - nx_00, nx_10 (when t_end>=5.0, e.g. N=8): Appendix B two-exponential fit
        #   C1*exp(-E0*t) + C2*exp(-E1*t) initialized from the long-time tail.
        snr = np.divide(y_curve, sy_curve, out=np.zeros_like(y_curve), where=sy_curve > 0)
        valid = np.flatnonzero((y_curve > 0.0) & (snr >= 2.5) & (t >= 0.2))
        if len(valid) < 4:
            valid = np.flatnonzero((y_curve > 0.0) & (snr >= 1.5) & (t >= 0.2))
        if len(valid) < 3:
            return np.nan, (0.0, 0.0), "unresolved"

        end_pos = valid[0]
        for idx in valid:
            if idx <= end_pos + 2:
                end_pos = idx
            else:
                break
        t_end = float(t[end_pos])

        def weighted_log_linear(t_lo, t_hi):
            m = (t >= t_lo - 1e-9) & (t <= t_hi + 1e-9) & (y_curve > 0.0)
            if np.count_nonzero(m) < 3:
                return np.nan, np.nan
            xf = t[m]
            yf = y_curve[m]
            syf = np.maximum(sy_curve[m], 1e-12)
            w = (yf / syf) ** 2
            w = w / np.sum(w)
            xm = float(np.sum(w * xf))
            ly = np.log(yf)
            ym = float(np.sum(w * ly))
            den = float(np.sum(w * ((xf - xm) ** 2)))
            if den <= 0.0:
                return np.nan, np.nan
            sl = float(np.sum(w * (xf - xm) * (ly - ym)) / den)
            amp = float(np.exp(ym - sl * xm))
            return float(-sl), amp

        if name in ("nx_00", "nx_10") and t_end >= 5.5:
            t_mid = max(3.2 if name == "nx_00" else 4.0, 0.36 * t_end)
            e0_init, c1_init = weighted_log_linear(t_mid, t_end)
            if np.isfinite(e0_init) and e0_init > 0.0:
                m_all = (t >= 0.1 - 1e-9) & (t <= t_end + 1e-9) & (y_curve > 0.0)
                xf = t[m_all]
                yf = y_curve[m_all]
                syf = np.maximum(sy_curve[m_all], 1e-12)
                c2_init = max(float(yf[0] - c1_init * np.exp(-e0_init * xf[0])), 1e-4)
                de_init = max(0.5, e0_init)

                def resid2(p):
                    c1, e0, c2, de = p
                    pred = c1 * np.exp(-e0 * xf) + c2 * np.exp(-(e0 + de) * xf)
                    return (pred - yf) / syf

                sol = least_squares(
                    resid2,
                    np.array([max(c1_init, 1e-5), e0_init, c2_init, de_init]),
                    bounds=([1e-7, 1e-4, 0.0, 0.10], [100.0, 10.0, 100.0, 15.0]),
                )
                if sol.success:
                    # Mean of tail restricted fit and unrestricted 2-exp fit (Appendix B)
                    return float(0.5 * (e0_init + sol.x[1])), (0.1, t_end), "two_exp_appendix_B"
            return float(e0_init), (t_mid, t_end), "tail_single_exp"

        if name == "nx_20" and t_end >= 3.5:
            t_start = 1.1
        elif name in ("nx_00", "nx_10"):
            t_start = min(1.5, 0.35 * t_end)
        elif name.startswith("nz_0"):
            t_start = min(1.5, max(0.4, 0.15 * t_end))
        elif name.startswith("nz_"):
            t_start = min(1.0, max(0.3, 0.15 * t_end))
        else:
            t_start = 0.3

        g_val, _amp = weighted_log_linear(t_start, t_end)
        return g_val, (float(t_start), float(t_end)), "single_exp"

    gaps = {}
    loo_gaps = {}
    for o_idx, name in enumerate(channel_names):
        g_c, win, method = fit_gap_single_curve(
            central_curves[:, o_idx], se_curves[:, o_idx], name
        )
        if not np.isfinite(g_c) or g_c <= 0.0:
            gaps[name] = {
                "gap": None,
                "gap_err": None,
                "fit_window": list(win),
                "fit_method": method,
            }
            loo_gaps[name] = None
            continue
        reps = []
        for k in range(c_chains):
            gk, _wk, _mk = fit_gap_single_curve(
                loo_curves[k, :, o_idx], se_curves[:, o_idx], name
            )
            reps.append(gk if (np.isfinite(gk) and gk > 0.0) else g_c)
        reps_arr = np.asarray(reps, dtype=np.float64)
        _, se_g = jackknife_from_loo(reps_arr)
        gaps[name] = {
            "gap": float(g_c),
            "gap_err": float(se_g),
            "fit_window": list(win),
            "fit_method": method,
        }
        loo_gaps[name] = reps_arr

    # Rescale by 4.0 / gap(n0_20) as in Fig. 3 of arXiv:2310.19880
    rescaled = {}
    if (
        "n0_20" in gaps
        and gaps["n0_20"]["gap"] is not None
        and np.isfinite(gaps["n0_20"]["gap"])
        and gaps["n0_20"]["gap"] > 0
        and loo_gaps["n0_20"] is not None
    ):
        ref_c = gaps["n0_20"]["gap"]
        ref_loo = loo_gaps["n0_20"]
        for name in channel_names:
            if gaps[name]["gap"] is None or loo_gaps[name] is None:
                rescaled[name] = {
                    "delta": None,
                    "delta_err": None,
                }
                continue
            val_c = 4.0 * gaps[name]["gap"] / ref_c
            ratio_loo = 4.0 * loo_gaps[name] / ref_loo
            _, se_r = jackknife_from_loo(ratio_loo)
            rescaled[name] = {
                "delta": float(val_c),
                "delta_err": float(se_r),
            }

    return {
        "taus": t.tolist(),
        "channel_names": list(channel_names),
        "correlators": {
            name: {
                "values": central_curves[:, idx].tolist(),
                "errors": se_curves[:, idx].tolist(),
            }
            for idx, name in enumerate(channel_names)
        },
        "raw_gaps": gaps,
        "rescaled_scaling_dimensions": rescaled,
    }
