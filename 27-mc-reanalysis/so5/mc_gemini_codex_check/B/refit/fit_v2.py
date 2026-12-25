#!/usr/bin/env python3
"""Revised Step 2 (fit_v2.py): Fixes all three peer-review findings:
1) Explicit mode config fixing 'nofs' substring bug in joint S1 fits;
2) Unbiased per-Norb (Norb>=25) Chebyshev noise estimator + Ledoit-Wolf shrinkage for 4x4 GLS correlation;
3) Matched cubic/quartic global ODE degrees, strict complex-FP bounds (no real-root or omega=0.2 collapse),
   and explicit separation of in-range vs out-of-range real bootstrap fixed points."""

import json
import math
import re
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares
from scipy.stats import chi2 as chi2_dist

NORBS = np.array([7, 13, 25, 49, 69, 97, 137, 193], dtype=float)
ELLS = np.sqrt(NORBS)
ELL_REF = math.sqrt(193.0)
T_ALL = np.log(ELLS / ELL_REF)
THETAS = np.array([k * math.pi / 32.0 for k in range(1, 16)] + [255.0 * math.pi / 512.0])

DELTA_PHI_BOOT = 0.613735
DELTA_S_BOOT = 2.258388
YS_BOOT = 3.0 - DELTA_S_BOOT  # +0.741612

PANEL_SPECS = {
    "fig2_a_Q_7/8_3/8": (7.0 / 8.0, 3.0 / 8.0),
    "figs1_r0_Q_1_1/2": (1.0, 0.5),
    "figs1_r1_Q_1_7/12": (1.0, 7.0 / 12.0),
    "figs1_r2_Q_7/8_1/2": (7.0 / 8.0, 0.5),
    "figs1_r3_Q_7/8_3/8": (7.0 / 8.0, 3.0 / 8.0),
}
S1_LABELS = [
    "figs1_r0_Q_1_1/2",
    "figs1_r1_Q_1_7/12",
    "figs1_r2_Q_7/8_1/2",
    "figs1_r3_Q_7/8_3/8",
]


def r0_ratio(gamma, gamma_p):
    return math.sin(gamma_p * math.pi / 2.0) / math.sin(gamma * math.pi / 2.0)


def q_star_of(gamma, gamma_p, delta_phi=DELTA_PHI_BOOT):
    return r0_ratio(gamma, gamma_p) ** (2.0 * delta_phi)


def parse_b2(path="B2.txt"):
    txt = Path(path).read_text(encoding="utf-8")
    datasets = {}
    cur_lbl = None
    q_rows, s_rows = {}, {}
    for line in txt.splitlines():
        line = line.strip()
        if line.startswith("DATA_START "):
            cur_lbl = line.split("DATA_START ", 1)[1].strip()
            q_rows, s_rows = {}, {}
        elif line.startswith("DATA_END "):
            lbl = line.split("DATA_END ", 1)[1].strip()
            datasets[lbl] = {
                "Q": np.array([q_rows[int(n)] for n in NORBS], dtype=float),
                "S": np.array([s_rows[int(n)] for n in NORBS], dtype=float),
            }
            cur_lbl = None
        elif cur_lbl and line.startswith("N="):
            m = re.match(r"N=(\d+):\s*Q=(\[[^\]]+\])\s*S=(\[[^\]]+\])", line)
            if m:
                n = int(m.group(1))
                q_rows[n] = json.loads(m.group(2))
                s_rows[n] = json.loads(m.group(3))
    return datasets


def metrics_compact(chi2_val, n_pts, n_params, par=None):
    dof = int(n_pts - n_params)
    red = chi2_val / dof if dof > 0 else float("nan")
    pval = float(chi2_dist.sf(chi2_val, dof)) if dof > 0 else float("nan")
    aic = chi2_val + 2.0 * n_params
    bic = chi2_val + n_params * math.log(max(n_pts, 1))
    out = {
        "c2": round(float(chi2_val), 2),
        "dof": dof,
        "rc2": round(float(red), 3),
        "p": float(f"{pval:.2e}"),
        "aic": round(float(aic), 2),
        "bic": round(float(bic), 2),
    }
    if par:
        out["par"] = par
    return out


# ============================================================================
# 1. Unbiased Per-Norb Correlation Estimator + Ledoit-Wolf Shrinkage
# ============================================================================
def estimate_s1_corr_v2(datasets):
    mask = NORBS >= 25  # 6 sizes x 16 angles = 96 runs, free of N=7,13 UV jump
    th_norm = 2.0 * (THETAS - THETAS.min()) / (THETAS.max() - THETAS.min()) - 1.0
    T_th = np.polynomial.chebyshev.chebvander(th_norm, 4)  # deg 4 -> 5 params per 16-pt curve (11 dof/curve)
    dof_per_panel = int(np.sum(mask)) * (len(THETAS) - 5)  # 6 * 11 = 66

    z_rows = []
    smooth_rc2 = {}
    for lbl in S1_LABELS:
        Q_sub = datasets[lbl]["Q"][mask]
        S_sub = datasets[lbl]["S"][mask]
        z_list = []
        for i in range(Q_sub.shape[0]):
            Xw = T_th / S_sub[i][:, None]
            yw = Q_sub[i] / S_sub[i]
            coef, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
            z_list.append((Q_sub[i] - T_th @ coef) / S_sub[i])
        z_vec = np.concatenate(z_list)
        z_rows.append(z_vec)
        smooth_rc2[lbl] = round(float(np.sum(z_vec ** 2)) / dof_per_panel, 3)

    Z = np.array(z_rows)  # (4, 96)
    n_obs = Z.shape[1]
    X = (Z - np.mean(Z, axis=1, keepdims=True)) / np.std(Z, axis=1, keepdims=True)
    S_corr = (X @ X.T) / float(n_obs)
    np.fill_diagonal(S_corr, 1.0)

    # Analytical Ledoit-Wolf shrinkage toward I_4 adjusted for effective dof
    d2 = float(np.sum((S_corr - np.eye(4)) ** 2))
    b2_sum = 0.0
    for n in range(n_obs):
        outer_n = np.outer(X[:, n], X[:, n])
        b2_sum += float(np.sum((outer_n - S_corr) ** 2))
    b2 = min(d2, b2_sum / (float(n_obs) * float(dof_per_panel)))
    lam_lw = float(np.clip(b2 / max(d2, 1e-12), 0.05, 1.0))
    R_lw = (1.0 - lam_lw) * S_corr + lam_lw * np.eye(4)
    np.fill_diagonal(R_lw, 1.0)
    return R_lw, S_corr, lam_lw, smooth_rc2


# ============================================================================
# 2. Local Riccati RG Window Fits (Strict Non-Collapse Bounds)
# ============================================================================
def tau_alpha(alpha, t):
    if alpha > 1e-6:
        at_safe = np.clip(alpha * t, -1.48, 1.48)
        return np.tan(at_safe) / alpha
    return t + (alpha * alpha) * (t ** 3) / 3.0


def riccati_boot_y(u_th, t, ys, b2):
    ey = np.exp(ys * t)[:, None]
    u = u_th[None, :]
    denom = 1.0 - (b2 / max(ys, 1e-5)) * u * (ey - 1.0)
    denom_safe = np.where(denom > 0.05, denom, 0.05)
    pen = np.where(denom > 0.05, 0.0, (0.05 - denom) * 60.0)
    return (u * ey) / denom_safe, pen


def riccati_cfp_y(u_th, t, beta0, kappa):
    alpha = math.sqrt(max(beta0 * kappa, 0.0))
    tau = tau_alpha(alpha, t)[:, None]
    u = u_th[None, :]
    denom = 1.0 + kappa * u * tau
    denom_safe = np.where(denom > 0.05, denom, 0.05)
    pen = np.where(denom > 0.05, 0.0, (0.05 - denom) * 60.0)
    return (u - beta0 * tau) / denom_safe, pen


LOCAL_SPECS = {
    "boot_nofs": {"is_boot": True, "has_fs": False, "u0_b": (-0.45, 0.35)},
    "cfp_nofs_6p": {"is_boot": False, "has_fs": False, "kap_lo": 0.05, "full10": True},
    "nordic_nofs_6p": {"is_boot": False, "has_fs": False, "kap_lo": 0.0, "full10": True},
    "boot_fs_any": {"is_boot": True, "has_fs": True, "u0_b": (-0.45, 0.35)},
    "boot_fs_in": {"is_boot": True, "has_fs": True, "u0_b": (0.0, 0.35)},
    "boot_fs_out": {"is_boot": True, "has_fs": True, "u0_b": (-0.45, -0.002)},
    "cfp_fs_8p": {"is_boot": False, "has_fs": True, "kap_lo": 0.05, "full10": False},
    "cfp_fs_10p": {"is_boot": False, "has_fs": True, "kap_lo": 0.05, "full10": True},
    "nordic_fs_8p": {"is_boot": False, "has_fs": True, "kap_lo": 0.0, "full10": False},
}


def fit_local_v2(Q_sub, S_sub, t_sub, dth, g_star, mode, rng):
    cfg = LOCAL_SPECS[mode]
    n_pts = Q_sub.size
    gbar_obs = 1.0 - Q_sub
    g_mid = float(np.clip(np.mean(gbar_obs[-1, -3:]), 0.16, 0.62))

    if cfg["is_boot"] and not cfg["has_fs"]:
        u0_lo, u0_hi = cfg["u0_b"]
        lb = np.array([u0_lo, -1.5, -2.5, -3.0])
        ub = np.array([u0_hi, 0.5, 2.5, 3.0])

        def res(p):
            u = p[0] + p[1] * dth + p[2] * (dth ** 2)
            y, pen = riccati_boot_y(u, t_sub, YS_BOOT, p[3])
            return (((1.0 - (g_star + y) - Q_sub) / S_sub) + pen).ravel()

        seeds = [np.array([np.clip(-0.01, u0_lo + 1e-4, u0_hi - 1e-4), -0.25, 0.0, 0.0])]
        for _ in range(10):
            seeds.append(rng.uniform(lb * 0.5, ub * 0.5))

    elif (not cfg["is_boot"]) and not cfg["has_fs"]:
        # p = [g0, beta0, kappa, u0, u1, u2] with strict beta0 >= 0.008 and physical g0 in [0.15, 0.65]
        k_lo = cfg["kap_lo"]
        lb = np.array([0.15, 0.008, k_lo, -0.35, -1.5, -2.5])
        ub = np.array([0.65, 0.40, 25.0, 0.35, 0.5, 2.5])

        def res(p):
            u = p[3] + p[4] * dth + p[5] * (dth ** 2)
            y, pen = riccati_cfp_y(u, t_sub, p[1], p[2])
            return (((1.0 - (p[0] + y) - Q_sub) / S_sub) + pen).ravel()

        seeds = [np.array([g_mid, 0.04, max(1.0, k_lo + 0.05), 0.0, -0.25, 0.0])]
        for _ in range(12):
            seeds.append(np.array([rng.uniform(0.2, 0.6), rng.uniform(0.01, 0.1), rng.uniform(k_lo, 6.0), rng.uniform(-0.1, 0.1), rng.uniform(-0.5, -0.05), rng.uniform(-0.3, 0.3)]))

    elif cfg["is_boot"] and cfg["has_fs"]:
        u0_lo, u0_hi = cfg["u0_b"]
        # p = [u0, u1, u2, b2, omega, c0, c1, c2], strict omega in [1.0, 4.0]
        lb = np.array([u0_lo, -1.5, -2.5, -3.0, 1.0, -0.5, -1.5, -2.0])
        ub = np.array([u0_hi, 0.5, 2.5, 3.0, 4.0, 0.5, 1.5, 2.0])

        def res(p):
            u = p[0] + p[1] * dth + p[2] * (dth ** 2)
            y, pen = riccati_boot_y(u, t_sub, YS_BOOT, p[3])
            fs = np.exp(-p[4] * t_sub)[:, None] * (p[5] + p[6] * dth + p[7] * u)[None, :]
            return (((1.0 - (g_star + y + fs) - Q_sub) / S_sub) + pen).ravel()

        u0_s = float(np.clip(0.005 if u0_lo >= 0 else -0.01, u0_lo + 1e-4, u0_hi - 1e-4))
        seeds = [np.array([u0_s, -0.25, 0.0, 0.0, 1.3, 0.02, 0.0, 0.0])]
        for _ in range(14):
            seeds.append(np.array([rng.uniform(max(u0_lo, -0.12), min(u0_hi, 0.08)), rng.uniform(-0.5, -0.05), rng.uniform(-0.4, 0.4), rng.uniform(-1.0, 1.0), rng.uniform(1.0, 2.6), rng.uniform(-0.05, 0.1), rng.uniform(-0.2, 0.2), rng.uniform(-0.3, 0.3)]))

    elif (not cfg["is_boot"]) and cfg["has_fs"] and (not cfg["full10"]):
        k_lo = cfg["kap_lo"]
        # 8p matched: [g0, beta0, kappa, u1, u2, omega, c0, c1]
        lb = np.array([0.15, 0.008, k_lo, -1.5, -2.5, 1.0, -0.5, -1.5])
        ub = np.array([0.65, 0.40, 25.0, 0.5, 2.5, 4.0, 0.5, 1.5])

        def res(p):
            u = p[3] * dth + p[4] * (dth ** 2)
            y, pen = riccati_cfp_y(u, t_sub, p[1], p[2])
            fs = np.exp(-p[5] * t_sub)[:, None] * (p[6] + p[7] * dth)[None, :]
            return (((1.0 - (p[0] + y + fs) - Q_sub) / S_sub) + pen).ravel()

        seeds = [np.array([g_mid, 0.03, max(0.8, k_lo + 0.02), -0.25, 0.0, 1.5, 0.02, 0.0])]
        for _ in range(14):
            seeds.append(np.array([rng.uniform(0.2, 0.6), rng.uniform(0.01, 0.1), rng.uniform(k_lo, 6.0), rng.uniform(-0.6, -0.05), rng.uniform(-0.4, 0.4), rng.uniform(1.0, 2.8), rng.uniform(-0.05, 0.1), rng.uniform(-0.2, 0.2)]))

    else:
        k_lo = cfg["kap_lo"]
        # 10p: [g0, beta0, kappa, u0, u1, u2, omega, c0, c1, c2]
        lb = np.array([0.15, 0.008, k_lo, -0.35, -1.5, -2.5, 1.0, -0.5, -1.5, -2.0])
        ub = np.array([0.65, 0.40, 25.0, 0.35, 0.5, 2.5, 4.0, 0.5, 1.5, 2.0])

        def res(p):
            u = p[3] + p[4] * dth + p[5] * (dth ** 2)
            y, pen = riccati_cfp_y(u, t_sub, p[1], p[2])
            fs = np.exp(-p[6] * t_sub)[:, None] * (p[7] + p[8] * dth + p[9] * u)[None, :]
            return (((1.0 - (p[0] + y + fs) - Q_sub) / S_sub) + pen).ravel()

        seeds = [np.array([g_mid, 0.03, max(0.8, k_lo + 0.02), 0.0, -0.25, 0.0, 1.5, 0.02, 0.0, 0.0])]
        for _ in range(14):
            seeds.append(np.array([rng.uniform(0.2, 0.6), rng.uniform(0.01, 0.1), rng.uniform(k_lo, 6.0), rng.uniform(-0.1, 0.1), rng.uniform(-0.6, -0.05), rng.uniform(-0.4, 0.4), rng.uniform(1.0, 2.8), rng.uniform(-0.05, 0.1), rng.uniform(-0.2, 0.2), rng.uniform(-0.2, 0.2)]))

    best_sol, best_c2 = None, float("inf")
    for s in seeds:
        s_cl = np.clip(s, lb + 1e-7, ub - 1e-7)
        sol = least_squares(res, s_cl, bounds=(lb, ub), method="trf", ftol=1e-11, xtol=1e-11, gtol=1e-11, max_nfev=2500)
        c2 = float(np.sum(sol.fun ** 2))
        if c2 < best_c2:
            best_c2, best_sol = c2, sol

    p = best_sol.x
    if cfg["is_boot"]:
        par = {"u_max": round(float(p[0]), 4)}
        if cfg["has_fs"]:
            par["om"] = round(float(p[4]), 3)
    else:
        par = {"g0": round(float(p[0]), 3), "b0": round(float(p[1]), 4), "kap": round(float(p[2]), 3)}
        if cfg["has_fs"]:
            par["om"] = round(float(p[5 if not cfg["full10"] else 6]), 3)
    return metrics_compact(best_c2, n_pts, len(p), par)


# ============================================================================
# 3. Global All-16-theta RG ODE Fits (Matched Cubic & Quartic Degrees!)
# ============================================================================
def rk4_integrate(beta_fn, g_init_1d, t_targets, n_steps=24):
    g = np.broadcast_to(g_init_1d[None, :], (len(t_targets), len(g_init_1d))).copy()
    dt = (t_targets / float(n_steps))[:, None]
    for _ in range(n_steps):
        k1 = beta_fn(g)
        k2 = beta_fn(np.clip(g + 0.5 * dt * k1, -0.4, 1.8))
        k3 = beta_fn(np.clip(g + 0.5 * dt * k2, -0.4, 1.8))
        k4 = beta_fn(np.clip(g + dt * k3, -0.4, 1.8))
        g = np.clip(g + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4), -0.4, 1.8)
    return g


def best_g_grid(beta_fn, t_sub, Q_sub, S_sub, g_lo=0.002, g_hi=0.88, fs_vec=None):
    g_grid = np.linspace(g_lo, g_hi, 100)
    gt = rk4_integrate(beta_fn, g_grid, t_sub)
    if fs_vec is not None:
        om, c0, c1, c2 = fs_vec
        gt = gt + np.exp(-om * t_sub)[:, None] * (c0 + c1 * g_grid + c2 * (g_grid ** 2))[None, :]
    diff = ((1.0 - gt)[:, :, None] - Q_sub[:, None, :]) / S_sub[:, None, :]
    c2_mat = np.sum(diff ** 2, axis=0)
    idx = np.argmin(c2_mat, axis=0)
    return g_grid[idx], float(np.sum(c2_mat[idx, np.arange(Q_sub.shape[1])]))


ODE_SPECS = {
    "ode_nofs_boot4": {"is_boot": True, "deg": 4, "has_fs": False, "g_mode": "any"},
    "ode_nofs_cfp4": {"is_boot": False, "deg": 4, "has_fs": False},
    "ode_fs_cub_boot": {"is_boot": True, "deg": 3, "has_fs": True, "g_mode": "any"},
    "ode_fs_cub_cfp": {"is_boot": False, "deg": 3, "has_fs": True},
    "ode_fs_qrt_boot_any": {"is_boot": True, "deg": 4, "has_fs": True, "g_mode": "any"},
    "ode_fs_qrt_boot_in": {"is_boot": True, "deg": 4, "has_fs": True, "g_mode": "in"},
    "ode_fs_qrt_boot_out": {"is_boot": True, "deg": 4, "has_fs": True, "g_mode": "out"},
    "ode_fs_qrt_cfp": {"is_boot": False, "deg": 4, "has_fs": True},
}


def fit_ode_v2(Q_sub, S_sub, t_sub, g_star, mode, rng):
    cfg = ODE_SPECS[mode]
    M, K = Q_sub.shape
    n_pts = M * K

    def beta_boot(b1, b2):
        s0 = YS_BOOT / g_star
        return lambda g: g * (g - g_star) * (s0 + b1 * (g - g_star) + b2 * ((g - g_star) ** 2))

    def beta_cfp(g0, gi, k0, s_eta):
        # 1 + eta*(g - g0) >= 0.15 across all g in [0, 0.90] -> strictly zero real roots on (0, 0.90]!
        eta = s_eta / max(g0, 0.90 - g0)
        return lambda g: -g * (((g - g0) ** 2) + gi * gi) * k0 * (1.0 + eta * (g - g0))

    gk_lb = np.full(K, 0.001)
    gk_ub = np.full(K, 0.90)
    grid_hi = 0.88
    if cfg["is_boot"] and cfg["g_mode"] == "out":
        gk_ub[:] = g_star - 0.001
        grid_hi = g_star - 0.0015
    elif cfg["is_boot"] and cfg["g_mode"] == "in":
        gk_lb[-1] = g_star + 0.0005

    cands = []
    if cfg["is_boot"]:
        nb = 1 if cfg["deg"] == 3 else 2
        b_lb = [-8.0] if nb == 1 else [-8.0, -15.0]
        b_ub = [8.0] if nb == 1 else [8.0, 15.0]
        fs_lb = [1.0, -0.4, -1.5, -2.0] if cfg["has_fs"] else []
        fs_ub = [4.0, 0.4, 1.5, 2.0] if cfg["has_fs"] else []
        lb = np.concatenate([b_lb, fs_lb, gk_lb])
        ub = np.concatenate([b_ub, fs_ub, gk_ub])
        n_hdr = nb + len(fs_lb)

        def res(p):
            b1 = p[0]
            b2 = p[1] if nb == 2 else 0.0
            bfn = beta_boot(b1, b2)
            gk = p[n_hdr:]
            gt = rk4_integrate(bfn, gk, t_sub)
            if cfg["has_fs"]:
                om, c0, c1, c2 = p[nb], p[nb + 1], p[nb + 2], p[nb + 3]
                gt = gt + np.exp(-om * t_sub)[:, None] * (c0 + c1 * gk + c2 * (gk ** 2))[None, :]
            return ((1.0 - gt - Q_sub) / S_sub).ravel()

        for _ in range(130):
            b1 = rng.uniform(-3.5, 3.5)
            b2 = rng.uniform(-5.0, 5.0) if nb == 2 else 0.0
            bfn = beta_boot(b1, b2)
            gk0, c2v = best_g_grid(bfn, t_sub, Q_sub, S_sub, 0.002, grid_hi)
            if cfg["g_mode"] == "in" and gk0[-1] < gk_lb[-1]:
                gk0[-1] = gk_lb[-1] + 0.005
            if not cfg["has_fs"]:
                hdr = [b1] if nb == 1 else [b1, b2]
                cands.append((c2v, np.concatenate([hdr, gk0])))
            else:
                om = rng.uniform(1.0, 2.8)
                gt0 = rk4_integrate(bfn, gk0, t_sub)
                rem = ((1.0 - Q_sub) - gt0) / S_sub
                ef = np.exp(-om * t_sub)[:, None] / S_sub
                X = np.stack([ef.ravel(), (ef * gk0[None, :]).ravel(), (ef * (gk0[None, :] ** 2)).ravel()], axis=1)
                c_est = np.clip(np.linalg.lstsq(X, rem.ravel(), rcond=None)[0], [-0.35, -1.4, -1.9], [0.35, 1.4, 1.9])
                gk1, c2v1 = best_g_grid(bfn, t_sub, Q_sub, S_sub, 0.002, grid_hi, (om, c_est[0], c_est[1], c_est[2]))
                if cfg["g_mode"] == "in" and gk1[-1] < gk_lb[-1]:
                    gk1[-1] = gk_lb[-1] + 0.005
                hdr = ([b1] if nb == 1 else [b1, b2]) + [om, c_est[0], c_est[1], c_est[2]]
                cands.append((c2v1, np.concatenate([hdr, gk1])))

    else:
        # Strict CFP: g0 in [0.15, 0.65], gi in [0.04, 0.60], k0 in [0.05, 40.0], [s_eta in [-0.85, 0.85] if deg==4]
        is_q = cfg["deg"] == 4
        c_lb = [0.15, 0.04, 0.05, -0.85] if is_q else [0.15, 0.04, 0.05]
        c_ub = [0.65, 0.60, 40.0, 0.85] if is_q else [0.65, 0.60, 40.0]
        fs_lb = [1.0, -0.4, -1.5, -2.0] if cfg["has_fs"] else []
        fs_ub = [4.0, 0.4, 1.5, 2.0] if cfg["has_fs"] else []
        lb = np.concatenate([c_lb, fs_lb, gk_lb])
        ub = np.concatenate([c_ub, fs_ub, gk_ub])
        nc = len(c_lb)
        n_hdr = nc + len(fs_lb)

        def res(p):
            s_eta = p[3] if is_q else 0.0
            bfn = beta_cfp(p[0], p[1], p[2], s_eta)
            gk = p[n_hdr:]
            gt = rk4_integrate(bfn, gk, t_sub)
            if cfg["has_fs"]:
                om, c0, c1, c2 = p[nc], p[nc + 1], p[nc + 2], p[nc + 3]
                gt = gt + np.exp(-om * t_sub)[:, None] * (c0 + c1 * gk + c2 * (gk ** 2))[None, :]
            return ((1.0 - gt - Q_sub) / S_sub).ravel()

        for _ in range(160):
            g0 = rng.uniform(0.18, 0.62)
            gi = rng.uniform(0.045, 0.35)
            k0 = math.exp(rng.uniform(math.log(0.2), math.log(18.0)))
            s_eta = rng.uniform(-0.8, 0.8) if is_q else 0.0
            bfn = beta_cfp(g0, gi, k0, s_eta)
            gk0, c2v = best_g_grid(bfn, t_sub, Q_sub, S_sub, 0.002, 0.88)
            chdr = [g0, gi, k0, s_eta] if is_q else [g0, gi, k0]
            if not cfg["has_fs"]:
                cands.append((c2v, np.concatenate([chdr, gk0])))
            else:
                om = rng.uniform(1.0, 2.8)
                gt0 = rk4_integrate(bfn, gk0, t_sub)
                rem = ((1.0 - Q_sub) - gt0) / S_sub
                ef = np.exp(-om * t_sub)[:, None] / S_sub
                X = np.stack([ef.ravel(), (ef * gk0[None, :]).ravel(), (ef * (gk0[None, :] ** 2)).ravel()], axis=1)
                c_est = np.clip(np.linalg.lstsq(X, rem.ravel(), rcond=None)[0], [-0.35, -1.4, -1.9], [0.35, 1.4, 1.9])
                gk1, c2v1 = best_g_grid(bfn, t_sub, Q_sub, S_sub, 0.002, 0.88, (om, c_est[0], c_est[1], c_est[2]))
                cands.append((c2v1, np.concatenate([chdr, [om, c_est[0], c_est[1], c_est[2]], gk1])))

    cands.sort(key=lambda item: item[0])
    best_sol, best_c2 = None, float("inf")
    for _, s in cands[:7]:
        s_cl = np.clip(s, lb + 1e-7, ub - 1e-7)
        sol = least_squares(res, s_cl, bounds=(lb, ub), method="trf", ftol=1e-11, xtol=1e-11, gtol=1e-11, max_nfev=2500)
        c2 = float(np.sum(sol.fun ** 2))
        if c2 < best_c2:
            best_c2, best_sol = c2, sol

    p = best_sol.x
    gk = p[-K:]
    if cfg["is_boot"]:
        nb = 1 if cfg["deg"] == 3 else 2
        par = {"gmax": round(float(np.max(gk)), 4), "gs": round(g_star, 4), "nabv": int(np.sum(gk > g_star))}
        if cfg["has_fs"]:
            par["om"] = round(float(p[nb]), 3)
    else:
        nc = 4 if cfg["deg"] == 4 else 3
        par = {"g0": round(float(p[0]), 3), "gi": round(float(p[1]), 3), "b_g0": round(float(-p[0] * (p[1] ** 2) * p[2]), 4)}
        if cfg["deg"] == 4:
            par["seta"] = round(float(p[3]), 3)
        if cfg["has_fs"]:
            par["om"] = round(float(p[nc]), 3)
    return metrics_compact(best_c2, n_pts, len(p), par)


# ============================================================================
# 4. Joint 4-Panel GLS Fit on Fig. S1 (Bug-Fixed + Ledoit-Wolf + Stage-2 Polish)
# ============================================================================
JOINT_SPECS = {
    "j_boot_nofs": {"is_boot": True, "has_fs": False, "u0_b": (-0.45, 0.35)},
    "j_cfp_nofs": {"is_boot": False, "has_fs": False, "kap_lo": 0.05},
    "j_boot_fs_any": {"is_boot": True, "has_fs": True, "u0_b": (-0.45, 0.35)},
    "j_boot_fs_in": {"is_boot": True, "has_fs": True, "u0_b": (0.0, 0.35)},
    "j_boot_fs_out": {"is_boot": True, "has_fs": True, "u0_b": (-0.45, -0.002)},
    "j_cfp_fs_strict": {"is_boot": False, "has_fs": True, "kap_lo": 0.05},
    "j_nordic_fs": {"is_boot": False, "has_fs": True, "kap_lo": 0.0},
}


def fit_joint_s1_v2(Q4, S4, L_inv4, t_sub, dth, q_stars4, mode, rng):
    cfg = JOINT_SPECS[mode]
    is_boot = cfg["is_boot"]
    has_fs = cfg["has_fs"]
    _, M, K = Q4.shape
    n_pts = 4 * M * K
    Q_mk4 = np.transpose(Q4, (1, 2, 0))
    S_mk4 = np.transpose(S4, (1, 2, 0))

    # Stage 1: Variable projection over nonlinear latent parameters (fixing a_3 = 1.0 in BOTH boot and cfp!)
    def build_design_and_solve(nl_p):
        if is_boot:
            u0, u1, u2, b2 = nl_p[0], nl_p[1], nl_p[2], nl_p[3]
            om = nl_p[4] if has_fs else None
            u = u0 + u1 * dth + u2 * (dth ** 2)
            xi, pen = riccati_boot_y(u, t_sub, YS_BOOT, b2)
            y_adj = Q_mk4 - q_stars4[None, None, :]
            y_adj = y_adj.copy()
            y_adj[:, :, 3] -= (-xi)  # a_3 == 1.0
        else:
            b0, kap, u0, u1, u2 = nl_p[0], nl_p[1], nl_p[2], nl_p[3], nl_p[4]
            om = nl_p[5] if has_fs else None
            u = u0 + u1 * dth + u2 * (dth ** 2)
            xi, pen = riccati_cfp_y(u, t_sub, b0, kap)
            y_adj = Q_mk4.copy()
            y_adj[:, :, 3] -= (-xi)  # a_3 == 1.0 in Q_{7/8,3/8} units!

        cols = []
        if not is_boot:
            # Free Q0_m for m=0..3 (4 cols)
            for m in range(4):
                c = np.zeros((M, K, 4))
                c[:, :, m] = 1.0
                cols.append(c)
        # Free a_m for m=0,1,2 (3 cols; m=3 fixed to 1.0)
        for m in range(3):
            c = np.zeros((M, K, 4))
            c[:, :, m] = -xi
            cols.append(c)
        # Free d_m * xi^2 for m=0..3 (4 cols)
        xi2 = xi ** 2
        for m in range(4):
            c = np.zeros((M, K, 4))
            c[:, :, m] = xi2
            cols.append(c)
        if has_fs:
            ef = np.exp(-om * t_sub)[:, None]
            ef_th = ef * dth[None, :]
            for m in range(4):
                c = np.zeros((M, K, 4))
                c[:, :, m] = ef
                cols.append(c)
            for m in range(4):
                c = np.zeros((M, K, 4))
                c[:, :, m] = ef_th
                cols.append(c)

        A = np.stack(cols, axis=-1)
        Aw = np.einsum("mkij,mkjl->mkil", L_inv4, A).reshape(n_pts, len(cols))
        yw = np.einsum("mkij,mkj->mki", L_inv4, y_adj).reshape(n_pts)
        lin_p = np.linalg.lstsq(Aw, yw, rcond=None)[0]
        rw = yw - Aw @ lin_p
        pen_s = float(np.sum(pen ** 2))
        if pen_s > 0:
            rw = rw + math.sqrt(pen_s / n_pts)
        return rw, lin_p

    if is_boot:
        u0_lo, u0_hi = cfg["u0_b"]
        nl_lb = [u0_lo, -1.5, -2.5, -3.0] + ([1.0] if has_fs else [])
        nl_ub = [u0_hi, 0.5, 2.5, 3.0] + ([4.0] if has_fs else [])
    else:
        k_lo = cfg["kap_lo"]
        nl_lb = [0.008, k_lo, -0.35, -1.5, -2.5] + ([1.0] if has_fs else [])
        nl_ub = [0.35, 25.0, 0.35, 0.5, 2.5] + ([4.0] if has_fs else [])
    nl_lb, nl_ub = np.array(nl_lb, dtype=float), np.array(nl_ub, dtype=float)

    best_nl, best_c2 = None, float("inf")
    for _ in range(16):
        if is_boot:
            s = [rng.uniform(max(nl_lb[0], -0.12), min(nl_ub[0], 0.08)), rng.uniform(-0.5, -0.05), rng.uniform(-0.4, 0.4), rng.uniform(-1.0, 1.0)]
            if has_fs:
                s.append(rng.uniform(1.0, 2.5))
        else:
            s = [rng.uniform(0.012, 0.08), rng.uniform(nl_lb[1], 5.0), rng.uniform(-0.1, 0.1), rng.uniform(-0.5, -0.05), rng.uniform(-0.4, 0.4)]
            if has_fs:
                s.append(rng.uniform(1.0, 2.5))
        s_cl = np.clip(np.array(s, dtype=float), nl_lb + 1e-6, nl_ub - 1e-6)
        sol1 = least_squares(lambda p: build_design_and_solve(p)[0], s_cl, bounds=(nl_lb, nl_ub), method="trf", diff_step=1e-4, ftol=1e-9, xtol=1e-9, max_nfev=800)
        c2 = float(np.sum(sol1.fun ** 2))
        if c2 < best_c2:
            best_c2, best_nl = c2, sol1.x

    _, lin_init = build_design_and_solve(best_nl)

    # Stage 2: Simultaneous full-parameter polish enforcing physical sign a_m >= 0.10 > 0
    n_nl = len(nl_lb)
    lin_lb, lin_ub = [], []
    if not is_boot:
        lin_lb.extend([0.20] * 4)  # Q0_m
        lin_ub.extend([0.95] * 4)
    lin_lb.extend([0.10] * 3)  # a_0, a_1, a_2 > 0
    lin_ub.extend([3.00] * 3)
    lin_lb.extend([-8.0] * 4)  # d_0..3
    lin_ub.extend([8.0] * 4)
    if has_fs:
        lin_lb.extend([-0.6] * 4 + [-2.0] * 4)
        lin_ub.extend([0.6] * 4 + [2.0] * 4)

    full_lb = np.concatenate([nl_lb, np.array(lin_lb, dtype=float)])
    full_ub = np.concatenate([nl_ub, np.array(lin_ub, dtype=float)])
    full_init = np.clip(np.concatenate([best_nl, lin_init]), full_lb + 1e-6, full_ub - 1e-6)

    def eval_full(fp, return_diag=False):
        nl_p, lp = fp[:n_nl], fp[n_nl:]
        pos = 0
        if is_boot:
            u0, u1, u2, b2 = nl_p[0], nl_p[1], nl_p[2], nl_p[3]
            om = nl_p[4] if has_fs else None
            u = u0 + u1 * dth + u2 * (dth ** 2)
            xi, pen = riccati_boot_y(u, t_sub, YS_BOOT, b2)
            q0 = q_stars4
        else:
            b0, kap, u0, u1, u2 = nl_p[0], nl_p[1], nl_p[2], nl_p[3], nl_p[4]
            om = nl_p[5] if has_fs else None
            u = u0 + u1 * dth + u2 * (dth ** 2)
            xi, pen = riccati_cfp_y(u, t_sub, b0, kap)
            q0 = lp[pos : pos + 4]
            pos += 4
        a_vec = np.array([lp[pos], lp[pos + 1], lp[pos + 2], 1.0])
        pos += 3
        d_vec = lp[pos : pos + 4]
        pos += 4
        pred = q0[None, None, :] - xi[:, :, None] * a_vec[None, None, :] + (xi ** 2)[:, :, None] * d_vec[None, None, :]
        if has_fs:
            c0_v = lp[pos : pos + 4]
            c1_v = lp[pos + 4 : pos + 8]
            ef = np.exp(-om * t_sub)[:, None, None]
            pred = pred + ef * (c0_v[None, None, :] + dth[None, :, None] * c1_v[None, None, :])
        diff = Q_mk4 - pred
        rw = np.einsum("mkij,mkj->mki", L_inv4, diff).ravel()
        pen_s = float(np.sum(pen ** 2))
        if pen_s > 0:
            rw = rw + math.sqrt(pen_s / n_pts)
        if return_diag:
            return rw, ((diff / S_mk4).ravel())
        return rw

    sol2 = least_squares(eval_full, full_init, bounds=(full_lb, full_ub), method="trf", ftol=1e-11, xtol=1e-11, gtol=1e-11, max_nfev=3000)
    rw, r_diag = eval_full(sol2.x, return_diag=True)
    fp = sol2.x
    if is_boot:
        par = {"u_max": round(float(fp[0]), 4)}
        if has_fs:
            par["om"] = round(float(fp[4]), 3)
    else:
        par = {"b0": round(float(fp[0]), 4), "kap": round(float(fp[1]), 3), "Q0_r3": round(float(fp[n_nl + 3]), 4)}
        if has_fs:
            par["om"] = round(float(fp[5]), 3)
    res = metrics_compact(float(np.sum(rw ** 2)), n_pts, len(fp), par)
    res["c2_diag"] = round(float(np.sum(r_diag ** 2)), 2)
    res["rc2_diag"] = round(float(np.sum(r_diag ** 2)) / res["dof"], 3)
    return res


def main():
    rng = np.random.default_rng(20261220)
    datasets = parse_b2("B2.txt")

    R_lw, S_raw, lam_lw, smooth_rc2 = estimate_s1_corr_v2(datasets)
    print("S1_CORR_V2:", json.dumps({
        "per_Norb_deg4_rc2": smooth_rc2,
        "lam_LW": round(lam_lw, 4),
        "eigs_raw": [round(float(x), 4) for x in np.linalg.eigvalsh(S_raw)],
        "eigs_LW": [round(float(x), 4) for x in np.linalg.eigvalsh(R_lw)],
        "R_LW": [[round(float(x), 4) for x in row] for row in R_lw],
    }))

    print("\n=== 1. LOCAL_W8 (theta>=pi/4, k=7..15) ===")
    k_sl = slice(7, 16)
    dth_w8 = THETAS[k_sl] - THETAS[15]
    for lbl in ["fig2_a_Q_7/8_3/8"] + S1_LABELS:
        gs = 1.0 - q_star_of(*PANEL_SPECS[lbl], DELTA_PHI_BOOT)
        for n_min in (25, 49):
            mask = NORBS >= n_min
            out = {md: fit_local_v2(datasets[lbl]["Q"][mask, k_sl], datasets[lbl]["S"][mask, k_sl], T_ALL[mask], dth_w8, gs, md, rng) for md in LOCAL_SPECS}
            print(f"LOC_W8 {lbl} N>={n_min}:", json.dumps(out))

    print("\n=== 2. GLOBAL_ALL16_ODE (Matched Cubic & Quartic, Strict Non-Collapse) ===")
    for lbl in ["fig2_a_Q_7/8_3/8"] + S1_LABELS:
        gs = 1.0 - q_star_of(*PANEL_SPECS[lbl], DELTA_PHI_BOOT)
        for n_min in (25, 49):
            mask = NORBS >= n_min
            out = {md: fit_ode_v2(datasets[lbl]["Q"][mask], datasets[lbl]["S"][mask], T_ALL[mask], gs, md, rng) for md in ODE_SPECS}
            print(f"GLOB_ODE {lbl} N>={n_min}:", json.dumps(out))

    print("\n=== 3. JOINT_FIGS1_4PANEL_GLS_V2 (Bug-Fixed + Ledoit-Wolf) ===")
    Q4_all = np.array([datasets[lbl]["Q"] for lbl in S1_LABELS])
    S4_all = np.array([datasets[lbl]["S"] for lbl in S1_LABELS])
    L_R_inv = np.linalg.inv(np.linalg.cholesky(R_lw))
    L_inv4_all = L_R_inv[None, None, :, :] / S4_all.transpose(1, 2, 0)[:, :, None, :]
    q_stars4 = np.array([q_star_of(*PANEL_SPECS[lbl], DELTA_PHI_BOOT) for lbl in S1_LABELS])

    for w_name, sl in [("W8_th>=pi/4", slice(7, 16)), ("W6_th>=11pi/32", slice(10, 16))]:
        dth_w = THETAS[sl] - THETAS[15]
        for n_min in (25, 49):
            mask = NORBS >= n_min
            out = {md: fit_joint_s1_v2(Q4_all[:, mask, sl], S4_all[:, mask, sl], L_inv4_all[mask, sl], T_ALL[mask], dth_w, q_stars4, md, rng) for md in JOINT_SPECS}
            print(f"J_S1 {w_name} N>={n_min}:", json.dumps(out))


if __name__ == "__main__":
    main()
