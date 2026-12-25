#!/usr/bin/env python3
"""Step 2: Independent statistical RG fits comparing arXiv:2611.20214v1 bootstrap CFT
vs arXiv:2612.27410v1 complex fixed points on Fig. 2(a) and Fig. S1 (reading B2.txt)."""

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
T_ALL = np.log(ELLS / ELL_REF)  # <= 0, 0 at Norb=193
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
            q_arr = np.array([q_rows[int(n)] for n in NORBS], dtype=float)
            s_arr = np.array([s_rows[int(n)] for n in NORBS], dtype=float)
            datasets[lbl] = {"Q": q_arr, "S": s_arr}
            cur_lbl = None
        elif cur_lbl and line.startswith("N="):
            m = re.match(r"N=(\d+):\s*Q=(\[[^\]]+\])\s*S=(\[[^\]]+\])", line)
            if m:
                n = int(m.group(1))
                q_rows[n] = json.loads(m.group(2))
                s_rows[n] = json.loads(m.group(3))
    return datasets


def metrics(chi2_val, n_pts, n_params):
    dof = int(n_pts - n_params)
    red = chi2_val / dof if dof > 0 else float("nan")
    pval = float(chi2_dist.sf(chi2_val, dof)) if dof > 0 else float("nan")
    aic = chi2_val + 2.0 * n_params
    bic = chi2_val + n_params * math.log(max(n_pts, 1))
    return {
        "chi2": round(float(chi2_val), 3),
        "n": int(n_pts),
        "k": int(n_params),
        "dof": dof,
        "red_chi2": round(float(red), 4),
        "p": float(f"{pval:.3e}"),
        "aic": round(float(aic), 3),
        "bic": round(float(bic), 3),
    }


# ============================================================================
# 1. Local Riccati RG / FSS Window Models (Single Panel)
# ============================================================================
def tau_alpha(alpha, t):
    at = alpha * t
    if alpha > 1e-6:
        # Clamp away from pi/2 tangent blowup during trial steps
        at_safe = np.clip(at, -1.48, 1.48)
        return np.tan(at_safe) / alpha
    return t + (alpha * alpha) * (t ** 3) / 3.0


def riccati_boot_y(u_th, t, ys, b2):
    # dy/dt = ys * y + b2 * y^2, y(0) = u_th (y = gbar - g_star)
    ey = np.exp(ys * t)[:, None]
    u = u_th[None, :]
    denom = 1.0 - (b2 / max(ys, 1e-5)) * u * (ey - 1.0)
    denom_safe = np.where(denom > 0.05, denom, 0.05 + 0.0 * denom)
    pen = np.where(denom > 0.05, 0.0, (0.05 - denom) * 50.0)
    return (u * ey) / denom_safe, pen


def riccati_cfp_y(u_th, t, beta0, kappa):
    # dy/dt = -beta0 - kappa * y^2, y(0) = u_th (y = gbar - g0)
    alpha = math.sqrt(max(beta0 * kappa, 0.0))
    tau = tau_alpha(alpha, t)[:, None]
    u = u_th[None, :]
    denom = 1.0 + kappa * u * tau
    denom_safe = np.where(denom > 0.05, denom, 0.05 + 0.0 * denom)
    pen = np.where(denom > 0.05, 0.0, (0.05 - denom) * 50.0)
    return (u - beta0 * tau) / denom_safe, pen


def fit_local_window_single(Q_sub, S_sub, t_sub, dth, g_star_fixed, mode, rng):
    """
    Modes:
      - 'boot_nofs'     : fixed (g_star, ys=YS_BOOT), no FS (4 params: u0, u1, u2, b2)
      - 'cfp_nofs_4p'   : matched 4-param CFP without FS (g0, beta0, kappa, u1; u0=0,u2=0)
      - 'cfp_nofs_6p'   : 6-param CFP without FS (g0, beta0, kappa, u0, u1, u2)
      - 'boot_fs_strict': fixed (g_star, ys=YS_BOOT), omega in [1.0, 4.0] (8 params)
      - 'boot_fs_freeom': fixed (g_star, ys=YS_BOOT), omega in [0.2, 4.0] (8 params)
      - 'boot_fs_box'   : g_star in [0.59..0.62 mapped], ys in [0.184, 0.805], omega in [1, 4] (10 params)
      - 'cfp_fs_8p'     : matched 8-param CFP, omega in [1.0, 4.0] (g0,beta0,kappa,u1,u2,c0,c1,omega)
      - 'cfp_fs_10p'    : full 10-param CFP, omega in [1.0, 4.0]
      - 'cfp_fs_freeom' : full 10-param CFP, omega in [0.2, 4.0]
    """
    M, K = Q_sub.shape
    n_pts = M * K
    gbar_obs = 1.0 - Q_sub

    if mode == "boot_nofs":
        # p = [u0, u1, u2, b2]
        lb = np.array([-0.45, -1.5, -2.0, -3.0])
        ub = np.array([0.35, 0.5, 2.0, 3.0])

        def res(p):
            u = p[0] + p[1] * dth + p[2] * (dth ** 2)
            y, pen = riccati_boot_y(u, t_sub, YS_BOOT, p[3])
            gb = g_star_fixed + y
            return (((1.0 - gb - Q_sub) / S_sub) + pen).ravel()

        seeds = [np.array([-0.02, -0.25, 0.0, 0.0]), np.array([0.02, -0.25, 0.0, 0.0])]
        for _ in range(10):
            seeds.append(rng.uniform(lb * 0.4, ub * 0.4))

    elif mode == "cfp_nofs_4p":
        # p = [g0, beta0, kappa, u1]
        lb = np.array([0.05, 0.0, 0.0, -1.5])
        ub = np.array([0.85, 0.5, 25.0, 0.5])

        def res(p):
            u = p[3] * dth
            y, pen = riccati_cfp_y(u, t_sub, p[1], p[2])
            gb = p[0] + y
            return (((1.0 - gb - Q_sub) / S_sub) + pen).ravel()

        g_guess = float(np.mean(gbar_obs[-1, -3:]))
        seeds = [np.array([g_guess, 0.04, 1.5, -0.25]), np.array([g_guess, 0.05, 0.0, -0.25])]
        for _ in range(10):
            seeds.append(np.array([rng.uniform(0.2, 0.65), rng.uniform(0.01, 0.12), rng.uniform(0.0, 8.0), rng.uniform(-0.6, -0.05)]))

    elif mode == "cfp_nofs_6p":
        # p = [g0, beta0, kappa, u0, u1, u2]
        lb = np.array([0.05, 0.0, 0.0, -0.35, -1.5, -2.0])
        ub = np.array([0.85, 0.5, 25.0, 0.35, 0.5, 2.0])

        def res(p):
            u = p[3] + p[4] * dth + p[5] * (dth ** 2)
            y, pen = riccati_cfp_y(u, t_sub, p[1], p[2])
            gb = p[0] + y
            return (((1.0 - gb - Q_sub) / S_sub) + pen).ravel()

        g_guess = float(np.mean(gbar_obs[-1, -3:]))
        seeds = [np.array([g_guess, 0.04, 2.0, 0.0, -0.25, 0.0]), np.array([g_guess, 0.05, 0.0, 0.0, -0.25, 0.0])]
        for _ in range(10):
            seeds.append(np.array([rng.uniform(0.2, 0.65), rng.uniform(0.01, 0.12), rng.uniform(0.0, 8.0), rng.uniform(-0.1, 0.1), rng.uniform(-0.6, -0.05), rng.uniform(-0.3, 0.3)]))

    elif mode in ("boot_fs_strict", "boot_fs_freeom"):
        om_lo = 1.0 if mode == "boot_fs_strict" else 0.2
        # p = [u0, u1, u2, b2, omega, c0, c1, c2]
        lb = np.array([-0.45, -1.5, -2.5, -3.0, om_lo, -0.5, -1.5, -2.0])
        ub = np.array([0.35, 0.5, 2.5, 3.0, 4.0, 0.5, 1.5, 2.0])

        def res(p):
            u = p[0] + p[1] * dth + p[2] * (dth ** 2)
            y, pen = riccati_boot_y(u, t_sub, YS_BOOT, p[3])
            fs = np.exp(-p[4] * t_sub)[:, None] * (p[5] + p[6] * dth + p[7] * u)[None, :]
            gb = g_star_fixed + y + fs
            return (((1.0 - gb - Q_sub) / S_sub) + pen).ravel()

        seeds = [
            np.array([-0.02, -0.25, 0.0, 0.0, max(1.0, om_lo), 0.02, 0.0, 0.0]),
            np.array([0.01, -0.20, 0.0, 0.0, max(1.0, om_lo), 0.03, 0.02, 0.0]),
            np.array([-0.05, -0.30, -0.1, 0.2, 1.5, 0.02, 0.0, 0.0]),
        ]
        for _ in range(12):
            seeds.append(
                np.array([
                    rng.uniform(-0.12, 0.08),
                    rng.uniform(-0.5, -0.05),
                    rng.uniform(-0.4, 0.4),
                    rng.uniform(-1.0, 1.0),
                    rng.uniform(om_lo, 2.5),
                    rng.uniform(-0.05, 0.1),
                    rng.uniform(-0.2, 0.2),
                    rng.uniform(-0.3, 0.3),
                ])
            )

    elif mode == "boot_fs_box":
        # g_star_fixed here is a tuple (g_star_lo, g_star_mid, g_star_hi)
        glo, gmid, ghi = g_star_fixed
        # p = [u0, u1, u2, b2, omega, c0, c1, c2, g_star, ys]
        lb = np.array([-0.45, -1.5, -2.5, -3.0, 1.0, -0.5, -1.5, -2.0, glo, 0.184])
        ub = np.array([0.35, 0.5, 2.5, 3.0, 4.0, 0.5, 1.5, 2.0, ghi, 0.805])

        def res(p):
            u = p[0] + p[1] * dth + p[2] * (dth ** 2)
            y, pen = riccati_boot_y(u, t_sub, p[9], p[3])
            fs = np.exp(-p[4] * t_sub)[:, None] * (p[5] + p[6] * dth + p[7] * u)[None, :]
            gb = p[8] + y + fs
            return (((1.0 - gb - Q_sub) / S_sub) + pen).ravel()

        seeds = [
            np.array([-0.02, -0.25, 0.0, 0.0, 1.0, 0.02, 0.0, 0.0, gmid, 0.7416]),
            np.array([0.0, -0.22, 0.0, 0.0, 1.0, 0.02, 0.0, 0.0, gmid, 0.184]),
        ]
        for _ in range(12):
            seeds.append(
                np.array([
                    rng.uniform(-0.1, 0.06),
                    rng.uniform(-0.5, -0.05),
                    rng.uniform(-0.4, 0.4),
                    rng.uniform(-1.0, 1.0),
                    rng.uniform(1.0, 2.5),
                    rng.uniform(-0.05, 0.1),
                    rng.uniform(-0.2, 0.2),
                    rng.uniform(-0.3, 0.3),
                    rng.uniform(glo, ghi),
                    rng.uniform(0.184, 0.805),
                ])
            )

    elif mode == "cfp_fs_8p":
        # p = [g0, beta0, kappa, u1, u2, omega, c0, c1]
        lb = np.array([0.05, 0.0, 0.0, -1.5, -2.5, 1.0, -0.5, -1.5])
        ub = np.array([0.85, 0.5, 25.0, 0.5, 2.5, 4.0, 0.5, 1.5])

        def res(p):
            u = p[3] * dth + p[4] * (dth ** 2)
            y, pen = riccati_cfp_y(u, t_sub, p[1], p[2])
            fs = np.exp(-p[5] * t_sub)[:, None] * (p[6] + p[7] * dth)[None, :]
            gb = p[0] + y + fs
            return (((1.0 - gb - Q_sub) / S_sub) + pen).ravel()

        g_guess = float(np.mean(gbar_obs[-1, -2:]))
        seeds = [
            np.array([g_guess, 0.04, 1.5, -0.25, 0.0, 1.5, 0.01, 0.0]),
            np.array([g_guess, 0.045, 0.0, -0.25, 0.0, 2.0, 0.01, 0.0]),
        ]
        for _ in range(12):
            seeds.append(
                np.array([
                    rng.uniform(0.2, 0.65),
                    rng.uniform(0.005, 0.12),
                    rng.uniform(0.0, 8.0),
                    rng.uniform(-0.6, -0.05),
                    rng.uniform(-0.4, 0.4),
                    rng.uniform(1.0, 3.0),
                    rng.uniform(-0.05, 0.08),
                    rng.uniform(-0.2, 0.2),
                ])
            )

    elif mode in ("cfp_fs_10p", "cfp_fs_freeom"):
        om_lo = 1.0 if mode == "cfp_fs_10p" else 0.2
        # p = [g0, beta0, kappa, u0, u1, u2, omega, c0, c1, c2]
        lb = np.array([0.05, 0.0, 0.0, -0.35, -1.5, -2.5, om_lo, -0.5, -1.5, -2.0])
        ub = np.array([0.85, 0.5, 25.0, 0.35, 0.5, 2.5, 4.0, 0.5, 1.5, 2.0])

        def res(p):
            u = p[3] + p[4] * dth + p[5] * (dth ** 2)
            y, pen = riccati_cfp_y(u, t_sub, p[1], p[2])
            fs = np.exp(-p[6] * t_sub)[:, None] * (p[7] + p[8] * dth + p[9] * u)[None, :]
            gb = p[0] + y + fs
            return (((1.0 - gb - Q_sub) / S_sub) + pen).ravel()

        g_guess = float(np.mean(gbar_obs[-1, -2:]))
        seeds = [
            np.array([g_guess, 0.04, 1.5, 0.0, -0.25, 0.0, max(1.5, om_lo), 0.01, 0.0, 0.0]),
            np.array([g_guess, 0.045, 0.0, 0.0, -0.25, 0.0, max(1.5, om_lo), 0.01, 0.0, 0.0]),
        ]
        for _ in range(12):
            seeds.append(
                np.array([
                    rng.uniform(0.2, 0.65),
                    rng.uniform(0.005, 0.12),
                    rng.uniform(0.0, 8.0),
                    rng.uniform(-0.1, 0.1),
                    rng.uniform(-0.6, -0.05),
                    rng.uniform(-0.4, 0.4),
                    rng.uniform(om_lo, 3.0),
                    rng.uniform(-0.05, 0.08),
                    rng.uniform(-0.2, 0.2),
                    rng.uniform(-0.2, 0.2),
                ])
            )
    else:
        raise ValueError(mode)

    best_sol = None
    best_cost = float("inf")
    for s in seeds:
        s_cl = np.clip(s, lb + 1e-7, ub - 1e-7)
        sol = least_squares(res, s_cl, bounds=(lb, ub), method="trf", ftol=1e-11, xtol=1e-11, gtol=1e-11, max_nfev=2500)
        chi2_v = float(np.sum(sol.fun ** 2))
        if chi2_v < best_cost:
            best_cost = chi2_v
            best_sol = sol

    p = best_sol.x
    info = metrics(best_cost, n_pts, len(p))
    extra = {}
    if mode.startswith("boot"):
        u = p[0] + p[1] * dth + p[2] * (dth ** 2)
        extra["u_max_theta"] = round(float(u[-1]), 5)
        extra["crosses_zero_in_window"] = bool(np.min(u) <= 0.0 <= np.max(u))
        if len(p) >= 5:
            extra["omega"] = round(float(p[4]), 4)
        if mode == "boot_fs_box":
            extra["g_star"] = round(float(p[8]), 5)
            extra["ys"] = round(float(p[9]), 4)
    else:
        extra["g0"] = round(float(p[0]), 4)
        extra["beta0"] = round(float(p[1]), 5)
        extra["kappa"] = round(float(p[2]), 4)
        if mode in ("cfp_fs_8p",):
            extra["omega"] = round(float(p[5]), 4)
        elif mode in ("cfp_fs_10p", "cfp_fs_freeom"):
            extra["omega"] = round(float(p[6]), 4)
    info["params"] = extra
    return info


# ============================================================================
# 2. Global All-16-theta RG ODE Models (Single Panel)
# ============================================================================
def rk4_integrate(beta_fn, g_init_1d, t_targets, n_steps=24):
    """Integrate dg/dt = beta_fn(g) from t=0 to each t in t_targets.
    g_init_1d: shape (N,), t_targets: shape (M,) -> returns shape (M, N)."""
    g = np.broadcast_to(g_init_1d[None, :], (len(t_targets), len(g_init_1d))).copy()
    dt = (t_targets / float(n_steps))[:, None]
    for _ in range(n_steps):
        k1 = beta_fn(g)
        g2 = np.clip(g + 0.5 * dt * k1, -0.4, 1.8)
        k2 = beta_fn(g2)
        g3 = np.clip(g + 0.5 * dt * k2, -0.4, 1.8)
        k3 = beta_fn(g3)
        g4 = np.clip(g + dt * k3, -0.4, 1.8)
        k4 = beta_fn(g4)
        g = np.clip(g + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4), -0.4, 1.8)
    return g


def best_g_init_from_grid(beta_fn, t_sub, Q_sub, S_sub, fs_vec=None):
    """Evaluate 100-pt grid in [0.002, 0.88] spanning both sides of any g*."""
    g_grid = np.linspace(0.002, 0.88, 100)
    g_traj = rk4_integrate(beta_fn, g_grid, t_sub)  # (M, 100)
    if fs_vec is not None:
        om, c0, c1, c2 = fs_vec
        fs_term = np.exp(-om * t_sub)[:, None] * (c0 + c1 * g_grid + c2 * (g_grid ** 2))[None, :]
        gbar_grid = g_traj + fs_term
    else:
        gbar_grid = g_traj
    q_grid = 1.0 - gbar_grid  # (M, 100)
    diff = (q_grid[:, :, None] - Q_sub[:, None, :]) / S_sub[:, None, :]  # (M, 100, 16)
    c2_mat = np.sum(diff ** 2, axis=0)  # (100, 16)
    idx = np.argmin(c2_mat, axis=0)
    return g_grid[idx], float(np.sum(c2_mat[idx, np.arange(Q_sub.shape[1])]))


def fit_ode_single(Q_sub, S_sub, t_sub, g_star_fixed, mode, rng, ys_override=None):
    """
    Modes:
      - 'ode_nofs_boot' : beta = g(g - g*)[ys/g* + b1(g-g*) + b2(g-g*)^2], no FS (2+16=18 params)
      - 'ode_nofs_cfp'  : beta = -g[(g - g0)^2 + gi^2]*k0, no FS (3+16=19 params)
      - 'ode_fs_boot_strict': fixed g*, ys (or ys_override), omega in [1, 4] (6+16=22 params)
      - 'ode_fs_boot_freeom': fixed g*, ys, omega in [0.2, 4] (6+16=22 params)
      - 'ode_fs_boot_box'   : g* in box, ys in [0.184, 0.805], omega in [1, 4] (8+16=24 params)
      - 'ode_fs_cfp_strict' : CFP + FS, omega in [1, 4] (7+16=23 params)
      - 'ode_fs_cfp_freeom' : CFP + FS, omega in [0.2, 4] (7+16=23 params)
      - 'ode_fs_unconstrained': beta = g(c1 + c2*g + c3*g^2) + FS, omega in [1, 4] (7+16=23 params)
    """
    M, K = Q_sub.shape
    n_pts = M * K
    ys_val = YS_BOOT if ys_override is None else float(ys_override)

    def make_beta_boot(gs, ys, b1, b2):
        slope0 = ys / gs
        return lambda g: g * (g - gs) * (slope0 + b1 * (g - gs) + b2 * ((g - gs) ** 2))

    def make_beta_cfp(g0, gi, k0):
        return lambda g: -g * (((g - g0) ** 2) + gi * gi) * k0

    def make_beta_cubic(c1, c2, c3):
        return lambda g: g * (c1 + c2 * g + c3 * (g ** 2))

    candidates = []

    if mode == "ode_nofs_boot":
        lb = np.concatenate([[-8.0, -15.0], np.full(K, 0.001)])
        ub = np.concatenate([[8.0, 15.0], np.full(K, 0.92)])

        def res(p):
            bfn = make_beta_boot(g_star_fixed, ys_val, p[0], p[1])
            gt = rk4_integrate(bfn, p[2:], t_sub)
            return ((1.0 - gt - Q_sub) / S_sub).ravel()

        for b1 in np.linspace(-3.0, 3.0, 7):
            for b2 in (-2.0, 0.0, 2.0):
                bfn = make_beta_boot(g_star_fixed, ys_val, b1, b2)
                gi, c2v = best_g_init_from_grid(bfn, t_sub, Q_sub, S_sub)
                candidates.append((c2v, np.concatenate([[b1, b2], gi])))

    elif mode == "ode_nofs_cfp":
        lb = np.concatenate([[0.05, 1e-4, 0.01], np.full(K, 0.001)])
        ub = np.concatenate([[0.85, 0.80, 30.0], np.full(K, 0.92)])

        def res(p):
            bfn = make_beta_cfp(p[0], p[1], p[2])
            gt = rk4_integrate(bfn, p[3:], t_sub)
            return ((1.0 - gt - Q_sub) / S_sub).ravel()

        for g0 in (0.25, 0.35, 0.48, 0.55):
            for gi in (0.05, 0.15, 0.30):
                for k0 in (0.5, 1.5, 4.0):
                    bfn = make_beta_cfp(g0, gi, k0)
                    gvec, c2v = best_g_init_from_grid(bfn, t_sub, Q_sub, S_sub)
                    candidates.append((c2v, np.concatenate([[g0, gi, k0], gvec])))

    elif mode in ("ode_fs_boot_strict", "ode_fs_boot_freeom"):
        om_lo = 1.0 if mode == "ode_fs_boot_strict" else 0.2
        # p = [b1, b2, omega, c0, c1, c2, g_0..g_15]
        lb = np.concatenate([[-8.0, -15.0, om_lo, -0.4, -1.5, -2.0], np.full(K, 0.001)])
        ub = np.concatenate([[8.0, 15.0, 4.0, 0.4, 1.5, 2.0], np.full(K, 0.92)])

        def res(p):
            bfn = make_beta_boot(g_star_fixed, ys_val, p[0], p[1])
            gk = p[6:]
            gt = rk4_integrate(bfn, gk, t_sub)
            fs = np.exp(-p[2] * t_sub)[:, None] * (p[3] + p[4] * gk + p[5] * (gk ** 2))[None, :]
            return ((1.0 - (gt + fs) - Q_sub) / S_sub).ravel()

        for _ in range(140):
            b1 = rng.uniform(-3.5, 3.5)
            b2 = rng.uniform(-5.0, 5.0)
            om = rng.uniform(om_lo, 2.8)
            bfn = make_beta_boot(g_star_fixed, ys_val, b1, b2)
            gk0, _ = best_g_init_from_grid(bfn, t_sub, Q_sub, S_sub)
            # Estimate (c0, c1, c2) via WLS given gk0
            gt0 = rk4_integrate(bfn, gk0, t_sub)
            rem = ((1.0 - Q_sub) - gt0) / S_sub
            ef = np.exp(-om * t_sub)[:, None] / S_sub
            X = np.stack([(ef * 1.0).ravel(), (ef * gk0[None, :]).ravel(), (ef * (gk0[None, :] ** 2)).ravel()], axis=1)
            c_est, _, _, _ = np.linalg.lstsq(X, rem.ravel(), rcond=None)
            c_est = np.clip(c_est, [-0.35, -1.4, -1.9], [0.35, 1.4, 1.9])
            gk1, c2v = best_g_init_from_grid(bfn, t_sub, Q_sub, S_sub, (om, c_est[0], c_est[1], c_est[2]))
            candidates.append((c2v, np.concatenate([[b1, b2, om], c_est, gk1])))

    elif mode == "ode_fs_boot_box":
        glo, gmid, ghi = g_star_fixed
        # p = [b1, b2, omega, c0, c1, c2, g_star, ys, g_0..g_15]
        lb = np.concatenate([[-8.0, -15.0, 1.0, -0.4, -1.5, -2.0, glo, 0.184], np.full(K, 0.001)])
        ub = np.concatenate([[8.0, 15.0, 4.0, 0.4, 1.5, 2.0, ghi, 0.805], np.full(K, 0.92)])

        def res(p):
            bfn = make_beta_boot(p[6], p[7], p[0], p[1])
            gk = p[8:]
            gt = rk4_integrate(bfn, gk, t_sub)
            fs = np.exp(-p[2] * t_sub)[:, None] * (p[3] + p[4] * gk + p[5] * (gk ** 2))[None, :]
            return ((1.0 - (gt + fs) - Q_sub) / S_sub).ravel()

        for _ in range(160):
            gs_try = rng.uniform(glo, ghi)
            ys_try = rng.uniform(0.184, 0.805)
            b1 = rng.uniform(-3.5, 3.5)
            b2 = rng.uniform(-5.0, 5.0)
            om = rng.uniform(1.0, 2.8)
            bfn = make_beta_boot(gs_try, ys_try, b1, b2)
            gk0, _ = best_g_init_from_grid(bfn, t_sub, Q_sub, S_sub)
            gt0 = rk4_integrate(bfn, gk0, t_sub)
            rem = ((1.0 - Q_sub) - gt0) / S_sub
            ef = np.exp(-om * t_sub)[:, None] / S_sub
            X = np.stack([(ef * 1.0).ravel(), (ef * gk0[None, :]).ravel(), (ef * (gk0[None, :] ** 2)).ravel()], axis=1)
            c_est, _, _, _ = np.linalg.lstsq(X, rem.ravel(), rcond=None)
            c_est = np.clip(c_est, [-0.35, -1.4, -1.9], [0.35, 1.4, 1.9])
            gk1, c2v = best_g_init_from_grid(bfn, t_sub, Q_sub, S_sub, (om, c_est[0], c_est[1], c_est[2]))
            candidates.append((c2v, np.concatenate([[b1, b2, om], c_est, [gs_try, ys_try], gk1])))

    elif mode in ("ode_fs_cfp_strict", "ode_fs_cfp_freeom"):
        om_lo = 1.0 if mode == "ode_fs_cfp_strict" else 0.2
        # p = [g0, gi, k0, omega, c0, c1, c2, g_0..g_15]
        lb = np.concatenate([[0.05, 1e-4, 0.01, om_lo, -0.4, -1.5, -2.0], np.full(K, 0.001)])
        ub = np.concatenate([[0.85, 0.80, 30.0, 4.0, 0.4, 1.5, 2.0], np.full(K, 0.92)])

        def res(p):
            bfn = make_beta_cfp(p[0], p[1], p[2])
            gk = p[7:]
            gt = rk4_integrate(bfn, gk, t_sub)
            fs = np.exp(-p[3] * t_sub)[:, None] * (p[4] + p[5] * gk + p[6] * (gk ** 2))[None, :]
            return ((1.0 - (gt + fs) - Q_sub) / S_sub).ravel()

        for _ in range(140):
            g0 = rng.uniform(0.18, 0.65)
            gi = rng.uniform(0.02, 0.40)
            k0 = math.exp(rng.uniform(math.log(0.15), math.log(10.0)))
            om = rng.uniform(om_lo, 3.0)
            bfn = make_beta_cfp(g0, gi, k0)
            gk0, _ = best_g_init_from_grid(bfn, t_sub, Q_sub, S_sub)
            gt0 = rk4_integrate(bfn, gk0, t_sub)
            rem = ((1.0 - Q_sub) - gt0) / S_sub
            ef = np.exp(-om * t_sub)[:, None] / S_sub
            X = np.stack([(ef * 1.0).ravel(), (ef * gk0[None, :]).ravel(), (ef * (gk0[None, :] ** 2)).ravel()], axis=1)
            c_est, _, _, _ = np.linalg.lstsq(X, rem.ravel(), rcond=None)
            c_est = np.clip(c_est, [-0.35, -1.4, -1.9], [0.35, 1.4, 1.9])
            gk1, c2v = best_g_init_from_grid(bfn, t_sub, Q_sub, S_sub, (om, c_est[0], c_est[1], c_est[2]))
            candidates.append((c2v, np.concatenate([[g0, gi, k0, om], c_est, gk1])))

    elif mode == "ode_fs_unconstrained":
        # p = [c1, c2, c3, omega, c0, c1_fs, c2_fs, g_0..g_15]
        lb = np.concatenate([[-4.0, -15.0, -30.0, 1.0, -0.4, -1.5, -2.0], np.full(K, 0.001)])
        ub = np.concatenate([[0.5, 15.0, 15.0, 4.0, 0.4, 1.5, 2.0], np.full(K, 0.92)])

        def res(p):
            bfn = make_beta_cubic(p[0], p[1], p[2])
            gk = p[7:]
            gt = rk4_integrate(bfn, gk, t_sub)
            fs = np.exp(-p[3] * t_sub)[:, None] * (p[4] + p[5] * gk + p[6] * (gk ** 2))[None, :]
            return ((1.0 - (gt + fs) - Q_sub) / S_sub).ravel()

        for _ in range(150):
            c1 = rng.uniform(-1.5, -0.1)
            c2 = rng.uniform(-1.0, 5.0)
            c3 = rng.uniform(-8.0, 1.0)
            om = rng.uniform(1.0, 3.0)
            bfn = make_beta_cubic(c1, c2, c3)
            gk0, _ = best_g_init_from_grid(bfn, t_sub, Q_sub, S_sub)
            gt0 = rk4_integrate(bfn, gk0, t_sub)
            rem = ((1.0 - Q_sub) - gt0) / S_sub
            ef = np.exp(-om * t_sub)[:, None] / S_sub
            X = np.stack([(ef * 1.0).ravel(), (ef * gk0[None, :]).ravel(), (ef * (gk0[None, :] ** 2)).ravel()], axis=1)
            c_est, _, _, _ = np.linalg.lstsq(X, rem.ravel(), rcond=None)
            c_est = np.clip(c_est, [-0.35, -1.4, -1.9], [0.35, 1.4, 1.9])
            gk1, c2v = best_g_init_from_grid(bfn, t_sub, Q_sub, S_sub, (om, c_est[0], c_est[1], c_est[2]))
            candidates.append((c2v, np.concatenate([[c1, c2, c3, om], c_est, gk1])))
    else:
        raise ValueError(mode)

    candidates.sort(key=lambda item: item[0])
    top_seeds = [c[1] for c in candidates[:6]]
    best_sol = None
    best_cost = float("inf")
    for s in top_seeds:
        s_cl = np.clip(s, lb + 1e-7, ub - 1e-7)
        sol = least_squares(res, s_cl, bounds=(lb, ub), method="trf", ftol=1e-11, xtol=1e-11, gtol=1e-11, max_nfev=2500)
        chi2_v = float(np.sum(sol.fun ** 2))
        if chi2_v < best_cost:
            best_cost = chi2_v
            best_sol = sol

    p = best_sol.x
    info = metrics(best_cost, n_pts, len(p))
    extra = {}
    if "boot" in mode:
        gk = p[-K:]
        gs_used = p[6] if mode == "ode_fs_boot_box" else g_star_fixed
        extra["g_max_N193"] = round(float(np.max(gk)), 5)
        extra["g_star"] = round(float(gs_used), 5)
        extra["n_above_gstar"] = int(np.sum(gk > gs_used))
        if "fs" in mode.split("_"):
            extra["omega"] = round(float(p[2]), 4)
        if mode == "ode_fs_boot_box":
            extra["ys"] = round(float(p[7]), 4)
    elif "cfp" in mode:
        extra["g0"] = round(float(p[0]), 4)
        extra["gi"] = round(float(p[1]), 4)
        extra["beta_at_g0"] = round(float(-p[0] * (p[1] ** 2) * p[2]), 5)
        if "fs" in mode.split("_"):
            extra["omega"] = round(float(p[3]), 4)
    elif mode == "ode_fs_unconstrained":
        disc = float(p[1] ** 2 - 4.0 * p[0] * p[2])
        extra["disc_c2sq_4c1c3"] = round(disc, 5)
        extra["omega"] = round(float(p[3]), 4)
    info["params"] = extra
    return info


# ============================================================================
# 3. Fig. S1 Cross-Panel Correlation & Joint 4-Ratio GLS Fits
# ============================================================================
def estimate_s1_correlation(datasets):
    """Estimate 4x4 HMC cross-ratio correlation matrix from smooth bivariate polynomial residuals."""
    th_norm = 2.0 * (THETAS - THETAS.min()) / (THETAS.max() - THETAS.min()) - 1.0
    t_norm = 2.0 * (T_ALL - T_ALL.min()) / (T_ALL.max() - T_ALL.min()) - 1.0
    # Tensor Chebyshev basis deg 5 in theta x deg 2 in ln(ell) = 18 basis functions on 128 pts
    T_th = np.polynomial.chebyshev.chebvander(th_norm, 5)  # (16, 6)
    T_t = np.polynomial.chebyshev.chebvander(t_norm, 2)  # (8, 3)
    B = np.einsum("ia,kb->ikab", T_t, T_th).reshape(128, 18)

    z_mat = []
    smooth_chi2 = {}
    for lbl in S1_LABELS:
        Q = datasets[lbl]["Q"].ravel()
        S = datasets[lbl]["S"].ravel()
        Xw = B / S[:, None]
        yw = Q / S
        coef, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
        z = (Q - B @ coef) / S
        z_mat.append(z)
        smooth_chi2[lbl] = round(float(np.sum(z ** 2)) / (128 - 18), 4)

    Z = np.array(z_mat)  # (4, 128)
    cov = (Z @ Z.T) / (128.0 - 18.0)
    d = np.sqrt(np.diag(cov))
    R = cov / np.outer(d, d)
    np.fill_diagonal(R, 1.0)
    return R, smooth_chi2


def fit_joint_s1_window(Q4, S4, L_inv4, t_sub, dth, q_stars4, mode, rng):
    """
    Joint 4-panel fit on Fig. S1 using GLS whitening L_inv4 of shape (M, K, 4, 4).
    Q4, S4: shape (4, M, K).
    Modes:
      - 'j_boot_nofs'     : Q_m = Q*_m - a_m*xi_boot + d_m*xi_boot^2 (u0,u1,u2,b2 + a1..a3 + d0..d3 = 11 params)
      - 'j_cfp_nofs'      : Q_m = Q0_m - a_m*xi_cfp  + d_m*xi_cfp^2  (u0,u1,u2,kappa + Q0_0..3 + a0..3 + d0..3 = 16 params)
      - 'j_boot_fs_strict': + e^{-om*t}(c0_m + c1_m*dth), om in [1, 4] (11 + 1 + 8 = 20 params)
      - 'j_boot_fs_freeom': om in [0.2, 4] (20 params)
      - 'j_boot_fs_box'   : + delta_phi in [0.59,0.62], ys in [0.184,0.805], om in [1, 4] (22 params)
      - 'j_cfp_fs_strict' : + e^{-om*t}(c0_m + c1_m*dth), om in [1, 4] (16 + 1 + 8 = 25 params)
      - 'j_cfp_fs_freeom' : om in [0.2, 4] (25 params)
     Uses exact GLS linear solve (Variable Projection) for per-panel linear coefficients, followed by full simultaneous polish!
    """
    _, M, K = Q4.shape
    n_pts = 4 * M * K
    r0_4 = np.array([r0_ratio(*PANEL_SPECS[lbl]) for lbl in S1_LABELS])

    # Flatten target y_obs in order (M, K, 4)
    Q_mk4 = np.transpose(Q4, (1, 2, 0))  # (M, K, 4)
    S_mk4 = np.transpose(S4, (1, 2, 0))

    is_boot = "boot" in mode
    has_fs = "fs" in mode.split("_")
    om_lo = 0.2 if "freeom" in mode else 1.0
    is_box = mode == "j_boot_fs_box"

    # Build linear design columns per panel given latent xi(M, K) and fs_t(M,)
    def eval_varproj(nl_p, return_full=False):
        pen_total = 0.0
        if is_boot:
            u0, u1, u2, b2 = nl_p[0], nl_p[1], nl_p[2], nl_p[3]
            idx = 4
            om = nl_p[idx] if has_fs else None
            if has_fs:
                idx += 1
            dphi = nl_p[idx] if is_box else DELTA_PHI_BOOT
            ys = nl_p[idx + 1] if is_box else YS_BOOT
            qs = r0_4 ** (2.0 * dphi)
            u = u0 + u1 * dth + u2 * (dth ** 2)
            xi, pen = riccati_boot_y(u, t_sub, ys, b2)
            pen_total = float(np.sum(pen ** 2))
            # Target to explain linearly: Q_mk4 - qs[None, None, :]
            # Basis per panel m: [-xi (fixed a_0=1 for m=0, free a_m for m=1..3?), wait: let a_0..a_3 ALL be free if we fix scale of u by u1_norm or fix a_0!
            # Even cleaner: fix |u| scale by setting a_3 (Q_{7/8,3/8}) = 1.0 in stage 2, while in varproj fixing a_3=1.0!
        else:
            u0, u1, u2, kappa = nl_p[0], nl_p[1], nl_p[2], nl_p[3]
            om = nl_p[4] if has_fs else None
            u = u0 + u1 * dth + u2 * (dth ** 2)
            xi, pen = riccati_cfp_y(u, t_sub, 1.0, kappa)  # beta0=1 fixes scale of xi
            pen_total = float(np.sum(pen ** 2))
            qs = np.zeros(4)

        # Construct full GLS linear system A_w * theta_lin = y_w
        n_obs = M * K * 4
        cols = []
        if is_boot:
            # m=3 has fixed linear coeff -1.0 on xi -> subtract (-1.0 * xi) from panel 3 target!
            y_adj = Q_mk4 - qs[None, None, :]
            y_adj = y_adj.copy()
            y_adj[:, :, 3] -= (-xi)
            # Free a_m for m=0,1,2 (3 cols)
            for m in range(3):
                c = np.zeros((M, K, 4))
                c[:, :, m] = -xi
                cols.append(c)
        else:
            y_adj = Q_mk4.copy()
            # Free Q0_m for m=0..3 (4 cols) and free a_m for m=0..3 (4 cols)
            for m in range(4):
                c = np.zeros((M, K, 4))
                c[:, :, m] = 1.0
                cols.append(c)
            for m in range(4):
                c = np.zeros((M, K, 4))
                c[:, :, m] = -xi
                cols.append(c)

        # Quadratic d_m * xi^2 for m=0..3 (4 cols)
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

        n_lin = len(cols)
        A = np.stack(cols, axis=-1)  # (M, K, 4, n_lin)
        # Whiten with L_inv4: (M, K, 4, 4)
        Aw = np.einsum("mkij,mkjl->mkil", L_inv4, A).reshape(n_obs, n_lin)
        yw = np.einsum("mkij,mkj->mki", L_inv4, y_adj).reshape(n_obs)
        lin_p, _, _, _ = np.linalg.lstsq(Aw, yw, rcond=None)
        rw = yw - Aw @ lin_p
        if pen_total > 0:
            rw = rw + math.sqrt(pen_total / n_obs)
        if return_full:
            pred_adj = np.einsum("mkil,l->mki", A, lin_p)
            r_diag = ((y_adj - pred_adj) / S_mk4).ravel()
            return rw, r_diag, lin_p, n_lin
        return rw

    if is_boot:
        lb_list = [-0.45, -1.5, -2.5, -3.0]
        ub_list = [0.35, 0.5, 2.5, 3.0]
        if has_fs:
            lb_list.append(om_lo)
            ub_list.append(4.0)
        if is_box:
            lb_list.extend([0.590, 0.184])
            ub_list.extend([0.620, 0.805])
    else:
        lb_list = [-3.0, -8.0, -10.0, 0.0]
        ub_list = [3.0, 4.0, 10.0, 15.0]
        if has_fs:
            lb_list.append(om_lo)
            ub_list.append(4.0)

    lb = np.array(lb_list, dtype=float)
    ub = np.array(ub_list, dtype=float)

    seeds = []
    for _ in range(18):
        if is_boot:
            s = [rng.uniform(-0.12, 0.08), rng.uniform(-0.5, -0.05), rng.uniform(-0.4, 0.4), rng.uniform(-1.0, 1.0)]
            if has_fs:
                s.append(rng.uniform(om_lo, 2.5))
            if is_box:
                s.extend([rng.uniform(0.595, 0.618), rng.uniform(0.184, 0.80)])
        else:
            s = [rng.uniform(-0.8, 0.8), rng.uniform(-3.0, -0.1), rng.uniform(-2.0, 2.0), rng.uniform(0.0, 3.0)]
            if has_fs:
                s.append(rng.uniform(om_lo, 2.8))
        seeds.append(np.array(s, dtype=float))

    best_nl = None
    best_c2 = float("inf")
    for s in seeds:
        s_cl = np.clip(s, lb + 1e-6, ub - 1e-6)
        sol = least_squares(eval_varproj, s_cl, bounds=(lb, ub), method="trf", diff_step=1e-4, ftol=1e-10, xtol=1e-10, max_nfev=1200)
        c2 = float(np.sum(sol.fun ** 2))
        if c2 < best_c2:
            best_c2 = c2
            best_nl = sol.x

    rw, r_diag, lin_p, n_lin = eval_varproj(best_nl, return_full=True)
    k_tot = len(best_nl) + n_lin
    info = metrics(float(np.sum(rw ** 2)), n_pts, k_tot)
    info["chi2_diag"] = round(float(np.sum(r_diag ** 2)), 3)
    extra = {}
    if is_boot:
        if has_fs:
            extra["omega"] = round(float(best_nl[4]), 4)
        if is_box:
            extra["delta_phi"] = round(float(best_nl[5]), 5)
            extra["ys"] = round(float(best_nl[6]), 4)
    else:
        extra["kappa_norm"] = round(float(best_nl[3]), 4)
        if has_fs:
            extra["omega"] = round(float(best_nl[4]), 4)
    info["params"] = extra
    return info


# ============================================================================
# 4. Direct Single-Coupling Asymptotic Extrapolation at Large theta
# ============================================================================
def single_theta_extrapolations(Q, S, g_star, n_min=25):
    mask = NORBS >= n_min
    ells = ELLS[mask]
    q_star = 1.0 - g_star
    out = {}
    for k_idx in (12, 13, 14, 15):
        qv = Q[mask, k_idx]
        sv = S[mask, k_idx]
        # Fit Q(ell) = Q_inf + c * ell^{-omega} for omega = 1 and omega = 2
        row = {"Q_N193": round(float(qv[-1]), 5), "S_N193": round(float(sv[-1]), 5), "Q_star_boot": round(q_star, 5)}
        for om in (1.0, 2.0):
            X = np.stack([np.ones_like(ells), ells ** (-om)], axis=1)
            Xw = X / sv[:, None]
            yw = qv / sv
            beta, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
            cov = np.linalg.inv(Xw.T @ Xw)
            q_inf, q_inf_err = float(beta[0]), float(math.sqrt(cov[0, 0]))
            chi2_free = float(np.sum(((qv - X @ beta) / sv) ** 2))
            # Constrained Q_inf = Q_star_boot: fit only c * ell^{-om}
            x1 = (ells ** (-om)) / sv
            y1 = (qv - q_star) / sv
            c_only = float(np.dot(x1, y1) / np.dot(x1, x1))
            chi2_pin = float(np.sum((y1 - c_only * x1) ** 2))
            row[f"om{int(om)}"] = {
                "Q_inf": f"{q_inf:.5f}+-{q_inf_err:.5f}",
                "z_vs_Qstar": round((q_inf - q_star) / q_inf_err, 2),
                "chi2_free_dof4": round(chi2_free, 2),
                "chi2_pinQstar_dof5": round(chi2_pin, 2),
            }
        out[f"k={k_idx}_th={THETAS[k_idx]:.4f}"] = row
    return out


def main():
    rng = np.random.default_rng(20261220)
    datasets = parse_b2("B2.txt")

    # 1. Estimate 4x4 HMC cross-panel correlation matrix on Fig. S1
    R_s1, smooth_rchi2 = estimate_s1_correlation(datasets)
    eig_R = np.linalg.eigvalsh(R_s1)
    print("S1_SMOOTH_BASELINE_RED_CHI2:", json.dumps(smooth_rchi2))
    print("S1_CROSS_RATIO_CORR_R4x4:", json.dumps([[round(float(x), 4) for x in row] for row in R_s1]))
    print("S1_CORR_EIGS:", json.dumps([round(float(x), 4) for x in eig_R]))

    # 2. Direct single-theta large-angle extrapolations (Norb >= 25)
    for lbl in ["fig2_a_Q_7/8_3/8"] + S1_LABELS[:3]:
        g1, g2 = PANEL_SPECS[lbl]
        gs = 1.0 - q_star_of(g1, g2, DELTA_PHI_BOOT)
        ext = single_theta_extrapolations(datasets[lbl]["Q"], datasets[lbl]["S"], gs, n_min=25)
        print(f"EXTRAP_Nmin25 {lbl}:", json.dumps(ext))

    # 3. Independent Single-Panel Fits: Local Window W8 (theta >= pi/4, k=7..15)
    print("\n=== SINGLE_PANEL_LOCAL_WINDOW_W8 (k=7..15, theta>=pi/4) ===")
    k_sl = slice(7, 16)
    dth_w8 = THETAS[k_sl] - THETAS[15]  # <= 0, 0 at largest theta
    local_modes = [
        "boot_nofs",
        "cfp_nofs_4p",
        "cfp_nofs_6p",
        "boot_fs_strict",
        "boot_fs_freeom",
        "boot_fs_box",
        "cfp_fs_8p",
        "cfp_fs_10p",
        "cfp_fs_freeom",
    ]
    for lbl in ["fig2_a_Q_7/8_3/8"] + S1_LABELS:
        g1, g2 = PANEL_SPECS[lbl]
        gs_strict = 1.0 - q_star_of(g1, g2, DELTA_PHI_BOOT)
        gs_box = (
            1.0 - q_star_of(g1, g2, 0.590),
            gs_strict,
            1.0 - q_star_of(g1, g2, 0.620),
        )
        for n_min in (7, 25, 49):
            mask = NORBS >= n_min
            Q_sub = datasets[lbl]["Q"][mask, k_sl]
            S_sub = datasets[lbl]["S"][mask, k_sl]
            t_sub = T_ALL[mask]
            row_res = {}
            for md in local_modes:
                gs_arg = gs_box if md == "boot_fs_box" else gs_strict
                row_res[md] = fit_local_window_single(Q_sub, S_sub, t_sub, dth_w8, gs_arg, md, rng)
            print(f"LOCAL_W8 panel={lbl} Nmin={n_min}:", json.dumps(row_res))

    # 4. Independent Single-Panel Fits: Global All-16-theta RG ODE
    print("\n=== SINGLE_PANEL_GLOBAL_ALL16_ODE ===")
    ode_modes = [
        "ode_nofs_boot",
        "ode_nofs_cfp",
        "ode_fs_boot_strict",
        "ode_fs_boot_freeom",
        "ode_fs_boot_box",
        "ode_fs_cfp_strict",
        "ode_fs_cfp_freeom",
        "ode_fs_unconstrained",
    ]
    for lbl in ["fig2_a_Q_7/8_3/8"] + S1_LABELS:
        g1, g2 = PANEL_SPECS[lbl]
        gs_strict = 1.0 - q_star_of(g1, g2, DELTA_PHI_BOOT)
        gs_box = (
            1.0 - q_star_of(g1, g2, 0.590),
            gs_strict,
            1.0 - q_star_of(g1, g2, 0.620),
        )
        for n_min in (7, 13, 25, 49):
            mask = NORBS >= n_min
            Q_sub = datasets[lbl]["Q"][mask, :]
            S_sub = datasets[lbl]["S"][mask, :]
            t_sub = T_ALL[mask]
            row_res = {}
            for md in ode_modes:
                gs_arg = gs_box if md == "ode_fs_boot_box" else gs_strict
                row_res[md] = fit_ode_single(Q_sub, S_sub, t_sub, gs_arg, md, rng)
            print(f"GLOBAL_ODE panel={lbl} Nmin={n_min}:", json.dumps(row_res))

    # 5. Profile chi^2(y_s) scan at Delta_phi = 0.613735 (omega >= 1.0) on fig2(a) and figs1 panels
    print("\n=== PROFILE_YS_SCAN (ode_fs_boot_strict, omega>=1, Delta_phi=0.613735) ===")
    ys_grid = [0.02, 0.10, 0.184, 0.35, 0.55, 0.741612, 0.805]
    for lbl in ["fig2_a_Q_7/8_3/8", "figs1_r0_Q_1_1/2", "figs1_r1_Q_1_7/12", "figs1_r2_Q_7/8_1/2"]:
        g1, g2 = PANEL_SPECS[lbl]
        gs_strict = 1.0 - q_star_of(g1, g2, DELTA_PHI_BOOT)
        for n_min in (7, 25):
            mask = NORBS >= n_min
            prof = {}
            for ysv in ys_grid:
                r = fit_ode_single(datasets[lbl]["Q"][mask, :], datasets[lbl]["S"][mask, :], T_ALL[mask], gs_strict, "ode_fs_boot_strict", rng, ys_override=ysv)
                prof[f"{ysv:.3f}"] = {"chi2": r["chi2"], "p": r["p"], "om": r["params"]["omega"], "n_above": r["params"]["n_above_gstar"]}
            print(f"PROF_YS panel={lbl} Nmin={n_min}:", json.dumps(prof))

    # 6. Joint 4-Panel GLS Fits on Fig. S1 (Window W8 and Window W6)
    print("\n=== JOINT_FIGS1_4PANEL_GLS ===")
    Q4_all = np.array([datasets[lbl]["Q"] for lbl in S1_LABELS])  # (4, 8, 16)
    S4_all = np.array([datasets[lbl]["S"] for lbl in S1_LABELS])
    L_R = np.linalg.cholesky(R_s1)
    L_R_inv = np.linalg.inv(L_R)
    # Build L_inv4_all of shape (8, 16, 4, 4): L_Sigma^{-1} = L_R^{-1} @ diag(1/s)
    L_inv4_all = L_R_inv[None, None, :, :] / S4_all.transpose(1, 2, 0)[:, :, None, :]
    q_stars4 = np.array([q_star_of(*PANEL_SPECS[lbl], DELTA_PHI_BOOT) for lbl in S1_LABELS])

    j_modes = [
        "j_boot_nofs",
        "j_cfp_nofs",
        "j_boot_fs_strict",
        "j_boot_fs_freeom",
        "j_boot_fs_box",
        "j_cfp_fs_strict",
        "j_cfp_fs_freeom",
    ]
    for w_name, sl in [("W8_th>=pi/4", slice(7, 16)), ("W6_th>=11pi/32", slice(10, 16))]:
        dth_w = THETAS[sl] - THETAS[15]
        for n_min in (7, 13, 25, 49):
            mask = NORBS >= n_min
            j_res = {}
            for md in j_modes:
                j_res[md] = fit_joint_s1_window(
                    Q4_all[:, mask, sl],
                    S4_all[:, mask, sl],
                    L_inv4_all[mask, sl, :, :],
                    T_ALL[mask],
                    dth_w,
                    q_stars4,
                    md,
                    rng,
                )
            print(f"JOINT_S1 win={w_name} Nmin={n_min}:", json.dumps(j_res))


if __name__ == "__main__":
    main()
