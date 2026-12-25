#!/usr/bin/env python3
"""Revised fit_v2.py:
Fixes local multi-start seeding (data-driven positive/negative u1, full-range log-kappa,
bounded linear variable-projection initialization for FS terms), continuous-branch Riccati
pole protection, analytic Jacobian with x_scale='jac', basin clustering, and DOP853/FD audit.
Default run audits the 4 target cfp_fs_10p (Nmin=49) items + full LOCAL_W8 table; pass --full
to also run GLOBAL_ALL16_ODE and JOINT_FIGS1_4PANEL_GLS_V2."""

import argparse
import json
import math
import re
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares, lsq_linear
from scipy.stats import chi2 as chi2_dist

NORBS = np.array([7, 13, 25, 49, 69, 97, 137, 193], dtype=float)
ELLS = np.sqrt(NORBS)
ELL_REF = math.sqrt(193.0)
T_ALL = np.log(ELLS / ELL_REF)
T_ALL[-1] = 0.0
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
AUDIT_4_PANELS = [
    "fig2_a_Q_7/8_3/8",
    "figs1_r0_Q_1_1/2",
    "figs1_r2_Q_7/8_1/2",
    "figs1_r3_Q_7/8_3/8",
]


def r0_ratio(gamma, gamma_p):
    return math.sin(gamma_p * math.pi / 2.0) / math.sin(gamma * math.pi / 2.0)


def q_star_of(gamma, gamma_p, delta_phi=DELTA_PHI_BOOT):
    return r0_ratio(gamma, gamma_p) ** (2.0 * delta_phi)


def parse_b2(path="B2.txt"):
    here = Path(__file__).resolve().parent
    cands = [Path(path), here.parent / "B2.txt", here / "B2.txt"]
    target = next((c for c in cands if c.is_file()), Path(path))
    txt = target.read_text(encoding="utf-8")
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
        "p": float(f"{pval:.3e}"),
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
    mask = NORBS >= 25
    th_norm = 2.0 * (THETAS - THETAS.min()) / (THETAS.max() - THETAS.min()) - 1.0
    T_th = np.polynomial.chebyshev.chebvander(th_norm, 4)
    dof_per_panel = int(np.sum(mask)) * (len(THETAS) - 5)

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

    Z = np.array(z_rows)
    n_obs = Z.shape[1]
    X = (Z - np.mean(Z, axis=1, keepdims=True)) / np.std(Z, axis=1, keepdims=True)
    S_corr = (X @ X.T) / float(n_obs)
    np.fill_diagonal(S_corr, 1.0)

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
# 2. Local Riccati RG Window Fits (Pole-Safe Analytic Value + Jacobian)
# ============================================================================
LOCAL_SPECS = {
    "boot_nofs": {"is_boot": True, "has_fs": False, "u0_b": (-0.45, 0.35)},
    "boot_fs_in": {"is_boot": True, "has_fs": True, "u0_b": (0.0, 0.35)},
    "boot_fs_out": {"is_boot": True, "has_fs": True, "u0_b": (-0.45, -0.002)},
    "boot_fs_any": {"is_boot": True, "has_fs": True, "u0_b": (-0.45, 0.35)},
    "cfp_nofs_6p": {"is_boot": False, "has_fs": False, "kap_lo": 0.05, "full10": True},
    "nordic_nofs_6p": {"is_boot": False, "has_fs": False, "kap_lo": 0.0, "full10": True},
    "cfp_fs_8p": {"is_boot": False, "has_fs": True, "kap_lo": 0.05, "full10": False},
    "nordic_fs_8p": {"is_boot": False, "has_fs": True, "kap_lo": 0.0, "full10": False},
    "cfp_fs_10p": {"is_boot": False, "has_fs": True, "kap_lo": 0.05, "full10": True},
}
LOCAL_ORDER = list(LOCAL_SPECS.keys())


def local_bounds_and_meta(cfg):
    if cfg["is_boot"] and not cfg["has_fs"]:
        u0_lo, u0_hi = cfg["u0_b"]
        names = ["u0", "u1", "u2", "b2"]
        lb = np.array([u0_lo, -1.5, -2.5, -3.0], dtype=float)
        ub = np.array([u0_hi, 0.5, 2.5, 3.0], dtype=float)
        lin_sl = None
    elif cfg["is_boot"] and cfg["has_fs"]:
        u0_lo, u0_hi = cfg["u0_b"]
        names = ["u0", "u1", "u2", "b2", "om", "c0", "c1", "c2"]
        lb = np.array([u0_lo, -1.5, -2.5, -3.0, 1.0, -0.5, -1.5, -2.0], dtype=float)
        ub = np.array([u0_hi, 0.5, 2.5, 3.0, 4.0, 0.5, 1.5, 2.0], dtype=float)
        lin_sl = slice(5, 8)
    elif (not cfg["is_boot"]) and (not cfg["has_fs"]):
        k_lo = cfg["kap_lo"]
        names = ["g0", "b0", "kap", "u0", "u1", "u2"]
        lb = np.array([0.15, 0.008, k_lo, -0.35, -1.5, -2.5], dtype=float)
        ub = np.array([0.65, 0.40, 25.0, 0.35, 0.5, 2.5], dtype=float)
        lin_sl = None
    elif (not cfg["is_boot"]) and cfg["has_fs"] and (not cfg["full10"]):
        k_lo = cfg["kap_lo"]
        names = ["g0", "b0", "kap", "u1", "u2", "om", "c0", "c1"]
        lb = np.array([0.15, 0.008, k_lo, -1.5, -2.5, 1.0, -0.5, -1.5], dtype=float)
        ub = np.array([0.65, 0.40, 25.0, 0.5, 2.5, 4.0, 0.5, 1.5], dtype=float)
        lin_sl = slice(6, 8)
    else:
        k_lo = cfg["kap_lo"]
        names = ["g0", "b0", "kap", "u0", "u1", "u2", "om", "c0", "c1", "c2"]
        lb = np.array([0.15, 0.008, k_lo, -0.35, -1.5, -2.5, 1.0, -0.5, -1.5, -2.0], dtype=float)
        ub = np.array([0.65, 0.40, 25.0, 0.35, 0.5, 2.5, 4.0, 0.5, 1.5, 2.0], dtype=float)
        lin_sl = slice(7, 10)
    return names, lb, ub, lin_sl


def eval_local_core(p, Q_sub, S_sub, t_sub, dth, g_star, cfg):
    M, K = Q_sub.shape
    k = len(p)
    T = t_sub[:, None]
    X = dth[None, :]
    X2 = X * X
    J_g = np.zeros((M, K, k), dtype=float)

    if cfg["is_boot"]:
        u = p[0] + p[1] * dth + p[2] * (dth ** 2)
        U = u[None, :]
        E = np.exp(YS_BOOT * T)
        A = np.expm1(YS_BOOT * T) / YS_BOOT
        H = 1.0 - p[3] * U * A
        min_H = float(np.min(H))
        if min_H <= 1e-9:
            return None
        y = (U * E) / H
        dy_du = E / (H * H)
        dy_db2 = y * U * A / H
        fs = np.zeros_like(y)
        dg_du = dy_du
        if cfg["has_fs"]:
            Me = np.exp(-p[4] * T)
            fs = Me * (p[5] + p[6] * X + p[7] * U)
            dg_du = dy_du + p[7] * Me
            J_g[:, :, 4] = -T * fs
            J_g[:, :, 5] = Me
            J_g[:, :, 6] = Me * X
            J_g[:, :, 7] = Me * U
        J_g[:, :, 0] = dg_du
        J_g[:, :, 1] = dg_du * X
        J_g[:, :, 2] = dg_du * X2
        J_g[:, :, 3] = dy_db2
        gbar = g_star + y + fs
    else:
        g0, b0, kap = float(p[0]), float(p[1]), float(p[2])
        if b0 <= 0.0 or kap < 0.0:
            return None
        if cfg["has_fs"] and (not cfg["full10"]):
            u = p[3] * dth + p[4] * (dth ** 2)
        else:
            u = p[3] + p[4] * dth + p[5] * (dth ** 2)
        U = u[None, :]
        w2 = b0 * kap
        alpha = math.sqrt(w2)
        if kap > 0.0:
            phi_max = math.atan(float(np.max(u)) * math.sqrt(kap / b0)) - alpha * float(t_sub[0])
            if phi_max >= 0.5 * math.pi - 1e-9:
                return None
        C = np.cos(alpha * T)
        if alpha > 1e-5:
            F = np.sin(alpha * T) / alpha
        else:
            F = T * (1.0 - w2 * (T ** 2) / 6.0 + (w2 ** 2) * (T ** 4) / 120.0)
        H = C + kap * U * F
        min_H = float(np.min(H))
        if min_H <= 1e-9:
            return None
        y = (U * C - b0 * F) / H
        dC = -0.5 * T * F
        if w2 > 1e-7:
            dF = (T * C - F) / (2.0 * w2)
        else:
            dF = -(T ** 3) / 6.0 + w2 * (T ** 5) / 60.0 - (w2 ** 2) * (T ** 7) / 1680.0
        dy_dw2 = ((U * dC - b0 * dF) - y * (dC + kap * U * dF)) / H
        dy_db0 = kap * dy_dw2 - F / H
        dy_dkap = b0 * dy_dw2 - (y * U * F) / H
        dy_du = 1.0 / (H * H)

        J_g[:, :, 0] = 1.0
        J_g[:, :, 1] = dy_db0
        J_g[:, :, 2] = dy_dkap
        fs = np.zeros_like(y)
        if not cfg["has_fs"]:
            J_g[:, :, 3] = dy_du
            J_g[:, :, 4] = dy_du * X
            J_g[:, :, 5] = dy_du * X2
        elif not cfg["full10"]:
            Me = np.exp(-p[5] * T)
            fs = Me * (p[6] + p[7] * X)
            J_g[:, :, 3] = dy_du * X
            J_g[:, :, 4] = dy_du * X2
            J_g[:, :, 5] = -T * fs
            J_g[:, :, 6] = Me
            J_g[:, :, 7] = Me * X
        else:
            Me = np.exp(-p[6] * T)
            fs = Me * (p[7] + p[8] * X + p[9] * U)
            dg_du = dy_du + p[9] * Me
            J_g[:, :, 3] = dg_du
            J_g[:, :, 4] = dg_du * X
            J_g[:, :, 5] = dg_du * X2
            J_g[:, :, 6] = -T * fs
            J_g[:, :, 7] = Me
            J_g[:, :, 8] = Me * X
            J_g[:, :, 9] = Me * U
        gbar = g0 + y + fs

    r = ((1.0 - gbar - Q_sub) / S_sub).ravel()
    J = (-J_g / S_sub[:, :, None]).reshape(M * K, k)
    return {"r": r, "J": J, "y": y, "fs": fs, "gbar": gbar, "min_H": min_H}


def project_regular_and_fs(w, Q_sub, S_sub, t_sub, dth, g_star, cfg, lb, ub, lin_sl):
    w = np.clip(np.array(w, dtype=float), lb, ub)
    if lin_sl is not None:
        w[lin_sl] = 0.0
    out = None
    for _ in range(28):
        out = eval_local_core(w, Q_sub, S_sub, t_sub, dth, g_star, cfg)
        if out is not None and float(np.max(np.abs(out["y"]))) < 2.0:
            break
        if cfg["is_boot"]:
            w[0:3] *= 0.7
            w[3] *= 0.6
        else:
            u_end = 5 if (cfg["has_fs"] and not cfg["full10"]) else 6
            w[3:u_end] *= 0.7
            w[1] *= 0.6
            w[2] *= 0.6
        w = np.clip(w, lb, ub)
    if out is None:
        return None
    if lin_sl is not None:
        A_fs = -out["J"][:, lin_sl]
        c_est = lsq_linear(A_fs, out["r"], bounds=(lb[lin_sl], ub[lin_sl]), method="bvls", tol=1e-10).x
        w[lin_sl] = c_est
    return np.clip(w, lb + 1e-10, ub - 1e-10)


def build_local_starts(Q_sub, S_sub, t_sub, dth, g_star, mode, cfg, lb, ub, lin_sl, rng, prior_x):
    gbar_end = 1.0 - Q_sub[-1]
    w_end = 1.0 / S_sub[-1]
    g_last = float(gbar_end[-1])
    is_8p_cfp = (not cfg["is_boot"]) and cfg["has_fs"] and (not cfg["full10"])
    D_u = np.column_stack([dth, dth ** 2]) if is_8p_cfp else np.column_stack([np.ones_like(dth), dth, dth ** 2])

    def wls_u(center):
        Aw = D_u * w_end[:, None]
        bw = (gbar_end - center) * w_end
        return np.linalg.lstsq(Aw, bw, rcond=None)[0]

    raw_starts = []
    if cfg["is_boot"]:
        u_emp = wls_u(g_star)
        for i in range(28):
            w = np.zeros(len(lb), dtype=float)
            if i < 4:
                u_cur = u_emp.copy()
                w[3] = [0.0, 1.2, -1.5, 2.5][i]
                if cfg["has_fs"]:
                    w[4] = [1.1, 1.6, 2.3, 3.5][i]
            else:
                scale = math.exp(rng.uniform(-0.7, 0.7))
                u_cur = u_emp * scale + rng.normal(size=3) * np.array([0.08, 0.22, 0.25])
                if i % 5 == 0:
                    u_cur[0] = rng.uniform(lb[0], ub[0])
                if i % 6 == 0:
                    u_cur[1] = rng.uniform(-0.6, 0.45)
                w[3] = rng.uniform(-2.9, 2.9)
                if cfg["has_fs"]:
                    w[4] = rng.uniform(1.0, 3.95)
            w[0:3] = u_cur
            raw_starts.append(w)

        if mode == "boot_fs_any":
            for p_md in ("boot_fs_in", "boot_fs_out", "boot_nofs"):
                if p_md in prior_x:
                    px = prior_x[p_md]
                    if len(px) == 8:
                        raw_starts.append(px.copy())
                    else:
                        for om_s in (1.2, 1.8, 2.6):
                            raw_starts.append(np.array([px[0], px[1], px[2], px[3], om_s, 0.0, 0.0, 0.0]))
    else:
        k_lo = cfg["kap_lo"]
        k_min_log = max(k_lo, 0.05)
        n_rand = 56 if (cfg["has_fs"] and cfg["full10"]) else 30

        # Structured grid across (g0 - g_last), kappa, and omega (zero hardcoded panel optima)
        for dg in (-0.20, -0.10, -0.05, 0.0, 0.05):
            g0_s = float(np.clip(g_last + dg, 0.155, 0.645))
            u_emp = wls_u(g0_s)
            for kap_s, b0_s in ((0.12, 0.025), (1.6, 0.015), (6.5, 0.025), (13.5, 0.012)):
                om_list = (1.08, 2.05, 2.85) if cfg["has_fs"] else (None,)
                for om_s in om_list:
                    w = np.zeros(len(lb), dtype=float)
                    w[0], w[1], w[2] = g0_s, b0_s, max(kap_s, k_lo + 1e-3)
                    if is_8p_cfp:
                        w[3:5] = u_emp
                        if cfg["has_fs"]:
                            w[5] = om_s
                    else:
                        w[3:6] = u_emp
                        if cfg["has_fs"]:
                            w[6] = om_s
                    raw_starts.append(w)

        # Stratified random exploration covering full [lb, ub] & FS rescaling
        for i in range(n_rand):
            w = np.zeros(len(lb), dtype=float)
            if i % 3 == 0:
                g0_s = float(np.clip(g_last + rng.uniform(-0.24, 0.14), 0.15, 0.65))
            elif i % 3 == 1:
                g0_s = float(np.clip(0.5 * (g_last + rng.uniform(0.12, 0.75)), 0.15, 0.65))
            else:
                g0_s = float(rng.uniform(0.15, 0.65))
            b0_s = math.exp(rng.uniform(math.log(0.008), math.log(0.32)))
            kap_s = k_lo if (k_lo == 0.0 and i % 8 == 0) else math.exp(rng.uniform(math.log(k_min_log), math.log(23.0)))
            u_emp = wls_u(g0_s)
            scale = math.exp(rng.uniform(-0.8, 0.75))
            noise = rng.normal(size=D_u.shape[1]) * (np.array([0.22, 0.26]) if is_8p_cfp else np.array([0.09, 0.22, 0.26]))
            u_cur = u_emp * scale + noise
            if (not is_8p_cfp) and (i % 4 == 0):
                u_cur[0] = rng.uniform(-0.33, 0.33)
            if i % 7 == 0:
                u_cur[-2] = rng.uniform(-0.6, 0.48)

            w[0], w[1], w[2] = g0_s, b0_s, kap_s
            if is_8p_cfp:
                w[3:5] = u_cur
                if cfg["has_fs"]:
                    w[5] = rng.uniform(1.0, 3.95)
            else:
                w[3:6] = u_cur
                if cfg["has_fs"]:
                    w[6] = rng.uniform(1.0, 3.95)
            raw_starts.append(w)

        # Parent warm-starts
        if mode == "nordic_nofs_6p" and "cfp_nofs_6p" in prior_x:
            raw_starts.append(prior_x["cfp_nofs_6p"].copy())
        elif mode == "cfp_fs_8p" and "cfp_nofs_6p" in prior_x:
            px = prior_x["cfp_nofs_6p"]
            for om_s in (1.2, 2.0, 3.0):
                raw_starts.append(np.array([px[0], px[1], px[2], px[4], px[5], om_s, 0.0, 0.0]))
        elif mode == "nordic_fs_8p" and "cfp_fs_8p" in prior_x:
            raw_starts.append(prior_x["cfp_fs_8p"].copy())
        elif mode == "cfp_fs_10p":
            if "cfp_nofs_6p" in prior_x:
                px = prior_x["cfp_nofs_6p"]
                for om_s in (1.2, 2.0, 2.8):
                    raw_starts.append(np.array([px[0], px[1], px[2], px[3], px[4], px[5], om_s, 0.0, 0.0, 0.0]))
            if "cfp_fs_8p" in prior_x:
                px8 = prior_x["cfp_fs_8p"]
                raw_starts.append(np.array([px8[0], px8[1], px8[2], 0.0, px8[3], px8[4], px8[5], px8[6], px8[7], 0.0]))

    starts = []
    for idx, w in enumerate(raw_starts):
        # Preserve already-fitted FS coefficients on direct same-dimension warm-starts
        if lin_sl is not None and np.any(np.abs(w[lin_sl]) > 1e-12):
            out_chk = eval_local_core(np.clip(w, lb, ub), Q_sub, S_sub, t_sub, dth, g_star, cfg)
            if out_chk is not None:
                starts.append(np.clip(w, lb + 1e-10, ub - 1e-10))
                continue
        proj = project_regular_and_fs(w, Q_sub, S_sub, t_sub, dth, g_star, cfg, lb, ub, lin_sl)
        if proj is not None:
            starts.append(proj)
    return starts


def active_bound_tags(p, lb, ub, names, tol=1e-5):
    rel = (p - lb) / (ub - lb)
    tags = []
    for i, nm in enumerate(names):
        if rel[i] < tol:
            tags.append(f"{nm}-")
        elif 1.0 - rel[i] < tol:
            tags.append(f"{nm}+")
    return tags


def verify_local_dop853_and_fd(p, Q_sub, S_sub, t_sub, dth, g_star, cfg, lb, ub):
    ana = eval_local_core(p, Q_sub, S_sub, t_sub, dth, g_star, cfg)
    c2_ana = float(np.sum(ana["r"] ** 2))
    M, K = Q_sub.shape

    if cfg["is_boot"]:
        u = p[0] + p[1] * dth + p[2] * (dth ** 2)
        g_center = g_star
        rhs = lambda _t, yv: [YS_BOOT * yv[0] + float(p[3]) * (yv[0] ** 2)]
    else:
        u = (p[3] * dth + p[4] * (dth ** 2)) if (cfg["has_fs"] and not cfg["full10"]) else (p[3] + p[4] * dth + p[5] * (dth ** 2))
        g_center = float(p[0])
        rhs = lambda _t, yv: [-float(p[1]) - float(p[2]) * (yv[0] ** 2)]

    y_ode = np.zeros((M, K), dtype=float)
    t_rev = t_sub[::-1]
    for j in range(K):
        sol_ivp = solve_ivp(rhs, (float(t_sub[-1]), float(t_sub[0])), [float(u[j])], method="DOP853", t_eval=t_rev, rtol=1e-12, atol=1e-14)
        y_ode[:, j] = sol_ivp.y[0, ::-1]
    r_ode = ((1.0 - (g_center + y_ode + ana["fs"]) - Q_sub) / S_sub).ravel()
    c2_ode = float(np.sum(r_ode ** 2))

    # 2nd-order central / one-sided finite-difference Jacobian check
    J_ana = ana["J"]
    J_fd = np.zeros_like(J_ana)
    r0 = ana["r"]
    for j in range(len(p)):
        h = 1e-7 * max(1.0, abs(float(p[j])))
        ej = np.zeros_like(p)
        ej[j] = 1.0
        if p[j] - h >= lb[j] and p[j] + h <= ub[j]:
            ep = eval_local_core(p + h * ej, Q_sub, S_sub, t_sub, dth, g_star, cfg)
            em = eval_local_core(p - h * ej, Q_sub, S_sub, t_sub, dth, g_star, cfg)
            if ep is not None and em is not None:
                J_fd[:, j] = (ep["r"] - em["r"]) / (2.0 * h)
                continue
        sgn = 1.0 if (p[j] + 2.0 * h <= ub[j]) else -1.0
        e1 = eval_local_core(p + sgn * h * ej, Q_sub, S_sub, t_sub, dth, g_star, cfg)
        e2 = eval_local_core(p + 2.0 * sgn * h * ej, Q_sub, S_sub, t_sub, dth, g_star, cfg)
        J_fd[:, j] = sgn * (-3.0 * r0 + 4.0 * e1["r"] - e2["r"]) / (2.0 * h)

    jac_rel_err = float(np.max(np.abs(J_ana - J_fd) / (1.0 + np.abs(J_ana))))
    sv = np.linalg.svd(J_ana, compute_uv=False)
    rank = int(np.sum(sv > max(J_ana.shape) * np.finfo(float).eps * sv[0]))
    return {
        "ode_c2_diff": float(f"{abs(c2_ana - c2_ode):.3e}"),
        "ode_max_sig": float(f"{float(np.max(np.abs(ana['r'] - r_ode))):.3e}"),
        "jac_fd_err": float(f"{jac_rel_err:.3e}"),
        "jac_rank": f"{rank}/{len(p)}",
    }


def fit_local_v2(Q_sub, S_sub, t_sub, dth, g_star, mode, rng, prior_x=None, return_audit=False):
    if prior_x is None:
        prior_x = {}
    cfg = LOCAL_SPECS[mode]
    names, lb, ub, lin_sl = local_bounds_and_meta(cfg)
    n_pts = Q_sub.size
    k = len(lb)
    bad_r = np.full(n_pts, 1e8, dtype=float)
    bad_J = np.zeros((n_pts, k), dtype=float)
    cache = {"p": None, "res": None}

    def eval_cached(p):
        if cache["p"] is not None and np.array_equal(p, cache["p"]):
            return cache["res"]
        cache["p"] = p.copy()
        out = eval_local_core(p, Q_sub, S_sub, t_sub, dth, g_star, cfg)
        cache["res"] = (bad_r, bad_J) if out is None else (out["r"], out["J"])
        return cache["res"]

    def fun(p):
        return eval_cached(p)[0]

    def jac(p):
        return eval_cached(p)[1]

    starts = build_local_starts(Q_sub, S_sub, t_sub, dth, g_star, mode, cfg, lb, ub, lin_sl, rng, prior_x)

    trials = []
    for s in starts:
        try:
            sol = least_squares(fun, s, jac=jac, bounds=(lb, ub), method="trf", x_scale="jac", ftol=1e-10, xtol=1e-10, gtol=1e-10, max_nfev=2000)
            c2 = float(2.0 * sol.cost)
            if np.isfinite(c2) and c2 < 1e14 and eval_local_core(sol.x, Q_sub, S_sub, t_sub, dth, g_star, cfg) is not None:
                trials.append((c2, sol.x.copy()))
        except (ValueError, ArithmeticError, np.linalg.LinAlgError):
            continue

    trials.sort(key=lambda it: it[0])
    basins = []
    for c2, x in trials:
        matched = False
        for b in basins:
            if abs(c2 - b["c2"]) < 0.05 and float(np.max(np.abs(x - b["x"]))) < 0.08:
                b["hits"] += 1
                matched = True
                break
        if not matched:
            basins.append({"c2": c2, "x": x, "hits": 1})

    # High-precision 1e-12 polish on top 3 distinct basins
    for b in basins[:3]:
        x_in = np.clip(b["x"], lb + 1e-12, ub - 1e-12)
        try:
            sol_p = least_squares(fun, x_in, jac=jac, bounds=(lb, ub), method="trf", x_scale="jac", ftol=1e-12, xtol=1e-12, gtol=1e-12, max_nfev=4000)
            c2_p = float(2.0 * sol_p.cost)
            if np.isfinite(c2_p) and c2_p <= b["c2"] + 1e-6 and eval_local_core(sol_p.x, Q_sub, S_sub, t_sub, dth, g_star, cfg) is not None:
                b["c2"] = c2_p
                b["x"] = sol_p.x.copy()
        except (ValueError, ArithmeticError, np.linalg.LinAlgError):
            pass

    basins.sort(key=lambda b: b["c2"])
    best_c2 = basins[0]["c2"]
    p = basins[0]["x"]
    prior_x[mode] = p.copy()

    if cfg["is_boot"]:
        par = {"u_max": round(float(p[0]), 4)}
        if cfg["has_fs"]:
            par["om"] = round(float(p[4]), 3)
    else:
        par = {"g0": round(float(p[0]), 3), "b0": round(float(p[1]), 4), "kap": round(float(p[2]), 3)}
        if cfg["has_fs"]:
            par["om"] = round(float(p[5 if not cfg["full10"] else 6]), 3)

    res = metrics_compact(best_c2, n_pts, len(p), par)
    if not return_audit:
        return res

    ana_best = eval_local_core(p, Q_sub, S_sub, t_sub, dth, g_star, cfg)
    ver = verify_local_dop853_and_fd(p, Q_sub, S_sub, t_sub, dth, g_star, cfg, lb, ub)
    basin_summary = []
    for b in basins[:4]:
        xb = b["x"]
        b_item = {"c2": round(float(b["c2"]), 4), "hits": b["hits"], "bounds": active_bound_tags(xb, lb, ub, names)}
        if not cfg["is_boot"] and cfg["has_fs"] and cfg["full10"]:
            b_item.update({
                "g0": round(float(xb[0]), 4),
                "kap": round(float(xb[2]), 3),
                "u1": round(float(xb[4]), 4),
                "om": round(float(xb[6]), 3),
                "c2_fs": round(float(xb[9]), 3),
            })
        basin_summary.append(b_item)

    audit = {
        "c2_exact": round(float(best_c2), 6),
        "dof": res["dof"],
        "rc2": res["rc2"],
        "p": res["p"],
        "aic": res["aic"],
        "params": {nm: round(float(p[i]), 6) for i, nm in enumerate(names)},
        "active_bounds": active_bound_tags(p, lb, ub, names),
        "min_H": round(float(ana_best["min_H"]), 4),
        "max_abs_fs": round(float(np.max(np.abs(ana_best["fs"]))), 4),
        "fs_193_max": round(float(np.max(np.abs(ana_best["fs"][-1]))), 4),
        "n_valid_starts": f"{sum(b['hits'] for b in basins)}/{len(starts)}",
        **ver,
        "basins": basin_summary,
    }
    return res, audit


# ============================================================================
# 3. Global All-16-theta RG ODE Fits & Joint Fig. S1 GLS Fits (--full mode)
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
            bfn = beta_boot(p[0], p[1] if nb == 2 else 0.0)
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
                cands.append((c2v, np.concatenate(([b1] if nb == 1 else [b1, b2]), gk0) if False else np.concatenate([([b1] if nb == 1 else [b1, b2]), gk0])))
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
            bfn = beta_cfp(p[0], p[1], p[2], p[3] if is_q else 0.0)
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


def riccati_boot_safe(u_th, t, ys, b2):
    T = t[:, None]
    U = u_th[None, :]
    E = np.exp(ys * T)
    A = np.expm1(ys * T) / ys
    H = 1.0 - b2 * U * A
    if float(np.min(H)) <= 1e-9:
        return None
    return (U * E) / H


def riccati_cfp_safe(u_th, t, beta0, kappa):
    if beta0 <= 0.0 or kappa < 0.0:
        return None
    T = t[:, None]
    U = u_th[None, :]
    w2 = beta0 * kappa
    alpha = math.sqrt(w2)
    if kappa > 0.0:
        if math.atan(float(np.max(u_th)) * math.sqrt(kappa / beta0)) - alpha * float(t[0]) >= 0.5 * math.pi - 1e-9:
            return None
    C = np.cos(alpha * T)
    F = (np.sin(alpha * T) / alpha) if alpha > 1e-5 else (T * (1.0 - w2 * (T ** 2) / 6.0))
    H = C + kappa * U * F
    if float(np.min(H)) <= 1e-9:
        return None
    return (U * C - beta0 * F) / H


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
    is_boot, has_fs = cfg["is_boot"], cfg["has_fs"]
    _, M, K = Q4.shape
    n_pts = 4 * M * K
    Q_mk4 = np.transpose(Q4, (1, 2, 0))
    S_mk4 = np.transpose(S4, (1, 2, 0))
    bad_rw = np.full(n_pts, 1e8, dtype=float)

    def build_design_and_solve(nl_p):
        if is_boot:
            u0, u1, u2, b2 = nl_p[0], nl_p[1], nl_p[2], nl_p[3]
            om = nl_p[4] if has_fs else None
            xi = riccati_boot_safe(u0 + u1 * dth + u2 * (dth ** 2), t_sub, YS_BOOT, b2)
            if xi is None:
                return bad_rw, None
            y_adj = (Q_mk4 - q_stars4[None, None, :]).copy()
            y_adj[:, :, 3] -= (-xi)
        else:
            b0, kap, u0, u1, u2 = nl_p[0], nl_p[1], nl_p[2], nl_p[3], nl_p[4]
            om = nl_p[5] if has_fs else None
            xi = riccati_cfp_safe(u0 + u1 * dth + u2 * (dth ** 2), t_sub, b0, kap)
            if xi is None:
                return bad_rw, None
            y_adj = Q_mk4.copy()
            y_adj[:, :, 3] -= (-xi)

        cols = []
        if not is_boot:
            for m in range(4):
                c = np.zeros((M, K, 4))
                c[:, :, m] = 1.0
                cols.append(c)
        for m in range(3):
            c = np.zeros((M, K, 4))
            c[:, :, m] = -xi
            cols.append(c)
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
        return yw - Aw @ lin_p, lin_p

    if is_boot:
        u0_lo, u0_hi = cfg["u0_b"]
        nl_lb = np.array([u0_lo, -1.5, -2.5, -3.0] + ([1.0] if has_fs else []), dtype=float)
        nl_ub = np.array([u0_hi, 0.5, 2.5, 3.0] + ([4.0] if has_fs else []), dtype=float)
    else:
        k_lo = cfg["kap_lo"]
        nl_lb = np.array([0.008, k_lo, -0.35, -1.5, -2.5] + ([1.0] if has_fs else []), dtype=float)
        nl_ub = np.array([0.35, 25.0, 0.35, 0.5, 2.5] + ([4.0] if has_fs else []), dtype=float)

    best_nl, best_c2 = None, float("inf")
    for _ in range(20):
        if is_boot:
            s = [rng.uniform(max(nl_lb[0], -0.12), min(nl_ub[0], 0.08)), rng.uniform(-0.5, 0.45), rng.uniform(-0.4, 0.4), rng.uniform(-1.0, 1.0)]
        else:
            s = [rng.uniform(0.012, 0.08), rng.uniform(nl_lb[1], 8.0), rng.uniform(-0.1, 0.1), rng.uniform(-0.5, 0.45), rng.uniform(-0.4, 0.4)]
        if has_fs:
            s.append(rng.uniform(1.0, 2.6))
        s_cl = np.clip(np.array(s, dtype=float), nl_lb + 1e-6, nl_ub - 1e-6)
        if build_design_and_solve(s_cl)[1] is None:
            continue
        sol1 = least_squares(lambda p: build_design_and_solve(p)[0], s_cl, bounds=(nl_lb, nl_ub), method="trf", diff_step=1e-4, ftol=1e-9, xtol=1e-9, max_nfev=800)
        c2 = float(np.sum(sol1.fun ** 2))
        if c2 < best_c2 and build_design_and_solve(sol1.x)[1] is not None:
            best_c2, best_nl = c2, sol1.x

    _, lin_init = build_design_and_solve(best_nl)
    n_nl = len(nl_lb)
    lin_lb, lin_ub = [], []
    if not is_boot:
        lin_lb.extend([0.20] * 4)
        lin_ub.extend([0.95] * 4)
    lin_lb.extend([0.10] * 3 + [-8.0] * 4)
    lin_ub.extend([3.00] * 3 + [8.0] * 4)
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
            xi = riccati_boot_safe(nl_p[0] + nl_p[1] * dth + nl_p[2] * (dth ** 2), t_sub, YS_BOOT, nl_p[3])
            om = nl_p[4] if has_fs else None
            q0 = q_stars4
        else:
            xi = riccati_cfp_safe(nl_p[2] + nl_p[3] * dth + nl_p[4] * (dth ** 2), t_sub, nl_p[0], nl_p[1])
            om = nl_p[5] if has_fs else None
            q0 = lp[pos : pos + 4]
            pos += 4
        if xi is None:
            return (bad_rw, bad_rw) if return_diag else bad_rw
        a_vec = np.array([lp[pos], lp[pos + 1], lp[pos + 2], 1.0])
        pos += 3
        d_vec = lp[pos : pos + 4]
        pos += 4
        pred = q0[None, None, :] - xi[:, :, None] * a_vec[None, None, :] + (xi ** 2)[:, :, None] * d_vec[None, None, :]
        if has_fs:
            c0_v, c1_v = lp[pos : pos + 4], lp[pos + 4 : pos + 8]
            ef = np.exp(-om * t_sub)[:, None, None]
            pred = pred + ef * (c0_v[None, None, :] + dth[None, :, None] * c1_v[None, None, :])
        diff = Q_mk4 - pred
        rw = np.einsum("mkij,mkj->mki", L_inv4, diff).ravel()
        return (rw, (diff / S_mk4).ravel()) if return_diag else rw

    sol2 = least_squares(eval_full, full_init, bounds=(full_lb, full_ub), method="trf", x_scale="jac", ftol=1e-11, xtol=1e-11, gtol=1e-11, max_nfev=3000)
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
    ap = argparse.ArgumentParser()
    ap.add_argument("--full", action="store_true", help="Also run global 16-angle ODE and joint Fig. S1 GLS fits")
    args = ap.parse_args()

    rng = np.random.default_rng(20261221)
    datasets = parse_b2("B2.txt")

    k_sl = slice(7, 16)
    dth_w8 = THETAS[k_sl] - THETAS[15]

    print("=== A. FOUR TARGET DISCREPANCY ITEMS (cfp_fs_10p, Nmin=49) ===")
    all_local = {}
    for lbl in ["fig2_a_Q_7/8_3/8"] + S1_LABELS:
        gs = 1.0 - q_star_of(*PANEL_SPECS[lbl], DELTA_PHI_BOOT)
        for n_min in (25, 49):
            mask = NORBS >= n_min
            prior_x = {}
            out = {}
            for md in LOCAL_ORDER:
                need_audit = (n_min == 49) and (md == "cfp_fs_10p") and (lbl in AUDIT_4_PANELS)
                ret = fit_local_v2(datasets[lbl]["Q"][mask, k_sl], datasets[lbl]["S"][mask, k_sl], T_ALL[mask], dth_w8, gs, md, rng, prior_x=prior_x, return_audit=need_audit)
                if need_audit:
                    res_md, aud_md = ret
                    out[md] = res_md
                    print(f"AUDIT4 {lbl} N>=49 cfp_fs_10p:", json.dumps(aud_md))
                else:
                    out[md] = ret
            out["dAIC_10_vs_boot"] = round(out["cfp_fs_10p"]["aic"] - out["boot_fs_any"]["aic"], 2)
            out["dAIC_8_vs_boot"] = round(out["cfp_fs_8p"]["aic"] - out["boot_fs_any"]["aic"], 2)
            all_local[(lbl, n_min)] = out

    print("\n=== B. FULL LOCAL_W8 REFIT SUMMARY (theta>=pi/4, k=7..15) ===")
    for (lbl, n_min), out in all_local.items():
        summary = {
            "boot_nofs": out["boot_nofs"]["c2"],
            "cfp_nofs_6p": out["cfp_nofs_6p"]["c2"],
            "boot_fs_any": out["boot_fs_any"],
            "boot_fs_in": out["boot_fs_in"]["c2"],
            "boot_fs_out": out["boot_fs_out"]["c2"],
            "cfp_fs_8p": out["cfp_fs_8p"],
            "cfp_fs_10p": out["cfp_fs_10p"],
            "dAIC_10_vs_boot": out["dAIC_10_vs_boot"],
            "dAIC_8_vs_boot": out["dAIC_8_vs_boot"],
        }
        print(f"LOC_W8 {lbl} N>={n_min}:", json.dumps(summary))

    if args.full:
        R_lw, S_raw, lam_lw, smooth_rc2 = estimate_s1_corr_v2(datasets)
        print("\nS1_CORR_V2:", json.dumps({"per_Norb_deg4_rc2": smooth_rc2, "lam_LW": round(lam_lw, 4)}))
        print("\n=== C. GLOBAL_ALL16_ODE ===")
        for lbl in ["fig2_a_Q_7/8_3/8"] + S1_LABELS:
            gs = 1.0 - q_star_of(*PANEL_SPECS[lbl], DELTA_PHI_BOOT)
            for n_min in (25, 49):
                mask = NORBS >= n_min
                out = {md: fit_ode_v2(datasets[lbl]["Q"][mask], datasets[lbl]["S"][mask], T_ALL[mask], gs, md, rng) for md in ODE_SPECS}
                print(f"GLOB_ODE {lbl} N>={n_min}:", json.dumps(out))

        print("\n=== D. JOINT_FIGS1_4PANEL_GLS_V2 ===")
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

