1. **概要**：已给出两点均值与误差棒正交消融及 $\omega$ 自由联合 GLS 并行代码。
2. **最关键的细节**：
   - 基于 [so5_fig2a_Q78_38_table.csv](../../gemini_carbon_fuzzy_mc/so5_fig2a_Q78_38_table.csv) 与 [patch_so5_auxiliary_ratios.csv](../../gemini_carbon_fuzzy_mc/patch_so5_auxiliary_ratios.csv#L386-L513) 构造 10 组全因子数据，把 $(25,\theta_{\max})$ 与 $(49,\theta_{\max})$ 拆分为纯中心值移动、纯误差棒收缩、单点均值×权重交叉项及跨点耦合项。
   - 在 5 对（$N\ge 13,\mathrm{dof}=7$）、4 对（$N\ge 25,\mathrm{dof}=5$）和 3 对（$N\ge 49,\mathrm{dof}=3$）差分尺度上实现连续 $\omega$ 自由优化的 $(\beta_\infty=0,\beta'_\infty=+0.741612)$ 联合 GLS，同时给出 $\omega$ 的 95% 剖面置信区间、$\omega\ge 1.0$ 约束解、双指数 $(\omega_0,\omega_1)$ 解及相对自由 $(\beta_\infty,\beta'_\infty)$ 与慢流（$\beta_\infty\le 0$）的似然比检验。
   - 复用 [phase2_bootstrap_vs_slowflow_and_singlet.py](../../gemini_carbon_fuzzy_mc/phase2_bootstrap_vs_slowflow_and_singlet.py) 与 [phase1_incremental_fixes.py](../../gemini_carbon_fuzzy_mc/phase1_incremental_fixes.py) 多进程并行计算，另存为 `ablation_2pts_and_free_omega_gls.json`、`ablation_2pts_factorial_table.csv` 和 `ablation_2pts_and_free_omega_summary.txt`。
3. **可能会出问题的细节**：
   - 原版局部二次插值未按误差棒加权，使纯 $\Delta\sigma$ 仅改变自助法协方差而不改变中心斜率；新脚本同时输出无权 `ols_quad` 与加权 `wls_quad` 以完整分离两条通道。
   - 当前环境无法直接运行命令，待代跑输出后立即据实给出各项效应分解与 $\omega$ 自由联合检验结论。

```python
#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ablation_2pts_and_free_omega_gls.py
1. Full 10-way factorial ablation of (N_orb=25, 49 at theta=255pi/512) x (central value vs error bar)
   across Phase-2A (locked bootstrap vs complex-FP walking) and Phase-1 (prior-free real vs complex FP).
2. Continuous free-omega joint GLS test of (beta_inf(g*_BS)=0, beta'_inf(g*_BS)=+0.741612) across
   5-pair (N>=13), 4-pair (N>=25), and 3-pair (N>=49) windows under both OLS and WLS local quadratics,
   including profile 95% CI, dual-omega (omega_val, omega_slp), and 2-dof profile LR test vs free/walking.
"""

from __future__ import annotations

import json
import math
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.stats import chi2 as chi2_dist

from phase1_incremental_fixes import run_anchored_rg_models
from phase2_bootstrap_vs_slowflow_and_singlet import (
    configure_utf8,
    gbar_star_from_delta_phi,
    run_task2a_global_and_holdout,
)


def build_factorial_datasets(cwd: Path) -> Tuple[Dict[str, pd.DataFrame], Dict[str, Any]]:
    df_2a = pd.read_csv(cwd / "so5_fig2a_Q78_38_table.csv").sort_values(["N_orb", "theta_idx"]).reset_index(drop=True)
    aux = pd.read_csv(cwd / "patch_so5_auxiliary_ratios.csv")
    s1 = (
        aux[(aux["source_file"] == "figs1.pdf") & (aux["observable"] == "Q_7/8_3/8_S1")]
        .sort_values(["N_orb", "theta_idx"])
        .reset_index(drop=True)
    )
    df_s1 = df_2a.copy()
    df_s1["Q_78_38"] = s1["value"].to_numpy(dtype=float)
    df_s1["sigma_Q"] = s1["sigma"].to_numpy(dtype=float)
    df_s1["gbar"] = 1.0 - df_s1["Q_78_38"]
    df_s1["sigma_gbar"] = df_s1["sigma_Q"]

    idx25 = int(df_2a.index[(df_2a["N_orb"] == 25) & (df_2a["theta_idx"] == 15)][0])
    idx49 = int(df_2a.index[(df_2a["N_orb"] == 49) & (df_2a["theta_idx"] == 15)][0])

    def make_variant(mu25_s1: bool, sig25_s1: bool, mu49_s1: bool, sig49_s1: bool, full_s1: bool = False) -> pd.DataFrame:
        d = df_s1.copy() if full_s1 else df_2a.copy()
        for idx, m_flag, s_flag in ((idx25, mu25_s1, sig25_s1), (idx49, mu49_s1, sig49_s1)):
            q_val = float(df_s1.loc[idx, "Q_78_38"] if m_flag else df_2a.loc[idx, "Q_78_38"])
            s_val = float(df_s1.loc[idx, "sigma_Q"] if s_flag else df_2a.loc[idx, "sigma_Q"])
            d.loc[idx, "Q_78_38"] = q_val
            d.loc[idx, "gbar"] = 1.0 - q_val
            d.loc[idx, "sigma_Q"] = s_val
            d.loc[idx, "sigma_gbar"] = s_val
        return d

    datasets = {
        "0_fig2a_base": make_variant(False, False, False, False),
        "1_N25_mean_only": make_variant(True, False, False, False),
        "2_N25_sigma_only": make_variant(False, True, False, False),
        "3_N25_both": make_variant(True, True, False, False),
        "4_N49_mean_only": make_variant(False, False, True, False),
        "5_N49_sigma_only": make_variant(False, False, False, True),
        "6_N49_both": make_variant(False, False, True, True),
        "7_both_means_only": make_variant(True, False, True, False),
        "8_both_sigmas_only": make_variant(False, True, False, True),
        "9_figs1_full": make_variant(True, True, True, True, full_s1=True),
    }
    meta = {
        "N25_theta15": {
            "fig2a_gbar": round(float(df_2a.loc[idx25, "gbar"]), 6),
            "figs1_gbar": round(float(df_s1.loc[idx25, "gbar"]), 6),
            "fig2a_sigma": round(float(df_2a.loc[idx25, "sigma_gbar"]), 6),
            "figs1_sigma": round(float(df_s1.loc[idx25, "sigma_gbar"]), 6),
        },
        "N49_theta15": {
            "fig2a_gbar": round(float(df_2a.loc[idx49, "gbar"]), 6),
            "figs1_gbar": round(float(df_s1.loc[idx49, "gbar"]), 6),
            "fig2a_sigma": round(float(df_2a.loc[idx49, "sigma_gbar"]), 6),
            "figs1_sigma": round(float(df_s1.loc[idx49, "sigma_gbar"]), 6),
        },
    }
    return datasets, meta


def run_free_omega_joint_gls(
    df: pd.DataFrame,
    dphi_bs: float,
    ds_bs: float,
    n_boot: int = 800,
    seed: int = 20261225,
) -> Dict[str, Any]:
    g_star, _ = gbar_star_from_delta_phi(dphi_bs)
    y_s = 3.0 - ds_bs

    piv_g = df.pivot(index="theta_idx", columns="N_orb", values="gbar")
    piv_s = df.pivot(index="theta_idx", columns="N_orb", values="sigma_gbar")
    sizes = sorted(piv_g.columns)
    s_idx = {n: i for i, n in enumerate(sizes)}
    all_pairs = [(13, 25), (25, 49), (49, 97), (69, 137), (97, 193)]
    all_ells = np.array([(n1 * n2) ** 0.25 for (n1, n2) in all_pairs], dtype=float)

    g_raw = piv_g.to_numpy(dtype=float)
    s_raw = piv_s.to_numpy(dtype=float)
    rng = np.random.default_rng(seed)
    draws = g_raw[None, :, :] + rng.normal(0.0, s_raw[None, :, :], size=(n_boot, g_raw.shape[0], g_raw.shape[1]))

    out_modes: Dict[str, Any] = {}
    for mode in ("ols_quad", "wls_quad"):
        def eval_pairs(g_mat: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
            vals = np.zeros(len(all_pairs), dtype=float)
            slps = np.zeros(len(all_pairs), dtype=float)
            for pi, (n1, n2) in enumerate(all_pairs):
                i1, i2 = s_idx[n1], s_idx[n2]
                g1, g2 = g_mat[:, i1], g_mat[:, i2]
                dln = 0.5 * math.log(n2 / n1)
                gav = 0.5 * (g1 + g2)
                bfd = (g2 - g1) / dln
                msk = gav >= 0.34
                if mode == "wls_quad":
                    w = dln / np.maximum(np.hypot(s_raw[msk, i1], s_raw[msk, i2]), 1e-9)
                    cf = np.polyfit(gav[msk] - g_star, bfd[msk], 2, w=w)
                else:
                    cf = np.polyfit(gav[msk] - g_star, bfd[msk], 2)
                vals[pi], slps[pi] = float(cf[2]), float(cf[1])
            return vals, slps

        v0, sl0 = eval_pairs(g_raw)
        bv = np.zeros((n_boot, len(all_pairs)), dtype=float)
        bsl = np.zeros((n_boot, len(all_pairs)), dtype=float)
        for b in range(n_boot):
            bv[b], bsl[b] = eval_pairs(draws[b])

        emp = [
            {
                "pair": f"({all_pairs[i][0]},{all_pairs[i][1]})",
                "beta_hat": round(float(v0[i]), 5),
                "se_beta": round(float(np.std(bv[:, i])), 5),
                "slope_hat": round(float(sl0[i]), 5),
                "se_slope": round(float(np.std(bsl[:, i])), 5),
            }
            for i in range(len(all_pairs))
        ]

        subsets = {}
        for sub_name, idxs in (("5pairs_N_ge_13", [0, 1, 2, 3, 4]), ("4pairs_N_ge_25", [1, 2, 3, 4]), ("3pairs_N_ge_49", [2, 3, 4])):
            m = len(idxs)
            ells = all_ells[idxs]
            y_obs = np.concatenate([v0[idxs], sl0[idxs]])
            boot_sub = np.hstack([bv[:, idxs], bsl[:, idxs]])
            cov = np.cov(boot_sub, rowvar=False) + 1e-10 * np.eye(2 * m)
            cinv = np.linalg.inv(cov)
            dy_bs = y_obs - np.concatenate([np.zeros(m), np.full(m, y_s)])

            def bs_chi2(om: float) -> Tuple[float, np.ndarray]:
                dec = (ells / 7.0) ** (-om)
                X = np.zeros((2 * m, 2), dtype=float)
                X[:m, 0] = dec
                X[m:, 1] = dec
                ph = np.linalg.solve(X.T @ cinv @ X, X.T @ cinv @ dy_bs)
                r = dy_bs - X @ ph
                return float(r.T @ cinv @ r), ph

            grid = np.linspace(0.05, 4.00, 400)
            c_grid = np.array([bs_chi2(float(om))[0] for om in grid])
            ib = int(np.argmin(c_grid))
            res_opt = minimize_scalar(
                lambda om: bs_chi2(float(om))[0],
                bounds=(max(0.05, float(grid[ib]) - 0.04), min(4.00, float(grid[ib]) + 0.04)),
                method="bounded",
            )
            om_hat = float(res_opt.x)
            c2_min, c_hat = bs_chi2(om_hat)
            dof_free = 2 * m - 3
            ci_mask = c_grid <= c2_min + 3.8414588
            ci95 = [round(float(grid[ci_mask][0]), 4), round(float(grid[ci_mask][-1]), 4)] if np.any(ci_mask) else None

            # Constrained omega >= 1.0 (bootstrap singlet gap Delta_s' >= 4)
            g_ge1 = grid[grid >= 1.0]
            c_ge1 = c_grid[grid >= 1.0]
            ib1 = int(np.argmin(c_ge1))
            res_ge1 = minimize_scalar(
                lambda om: bs_chi2(float(om))[0],
                bounds=(max(1.00, float(g_ge1[ib1]) - 0.04), min(4.00, float(g_ge1[ib1]) + 0.04)),
                method="bounded",
            )
            c2_ge1, _ = bs_chi2(float(res_ge1.x))

            # Dual-exponent (omega_val, omega_slp) free in [0.05, 4.00]^2
            g2 = np.linspace(0.05, 4.00, 80)
            best_2om = (1e18, 0.0, 0.0)
            for ov in g2:
                dv = (ells / 7.0) ** (-ov)
                for os_ in g2:
                    ds_ = (ells / 7.0) ** (-os_)
                    X2 = np.zeros((2 * m, 2), dtype=float)
                    X2[:m, 0] = dv
                    X2[m:, 1] = ds_
                    ph2 = np.linalg.solve(X2.T @ cinv @ X2, X2.T @ cinv @ dy_bs)
                    r2 = dy_bs - X2 @ ph2
                    c22 = float(r2.T @ cinv @ r2)
                    if c22 < best_2om[0]:
                        best_2om = (c22, float(ov), float(os_))
            dof_2om = 2 * m - 4

            # Unconstrained (beta_inf, slope_inf, c0, c1, omega) & Walking (beta_inf <= 0) on omega in [0.15, 4.00]
            g_lr = grid[grid >= 0.15]
            c2_bs_lr = float(np.min([bs_chi2(float(om))[0] for om in g_lr]))
            best_unc = (1e18, 0.0, None)
            best_walk = (1e18, 0.0, None)
            for om in g_lr:
                dec = (ells / 7.0) ** (-float(om))
                Xu = np.zeros((2 * m, 4), dtype=float)
                Xu[:m, 0] = 1.0
                Xu[m:, 1] = 1.0
                Xu[:m, 2] = dec
                Xu[m:, 3] = dec
                pu = np.linalg.solve(Xu.T @ cinv @ Xu, Xu.T @ cinv @ y_obs)
                ru = y_obs - Xu @ pu
                cu = float(ru.T @ cinv @ ru)
                if cu < best_unc[0]:
                    best_unc = (cu, float(om), pu)
                if pu[0] <= 0.0:
                    cw, pw = cu, pu
                else:
                    Xw = Xu[:, 1:]  # active KKT boundary beta_inf = 0
                    pw3 = np.linalg.solve(Xw.T @ cinv @ Xw, Xw.T @ cinv @ y_obs)
                    rw = y_obs - Xw @ pw3
                    cw = float(rw.T @ cinv @ rw)
                    pw = np.concatenate([[0.0], pw3])
                if cw < best_walk[0]:
                    best_walk = (cw, float(om), pw)

            lr_stat = max(0.0, c2_bs_lr - best_unc[0])
            subsets[sub_name] = {
                "BS_1omega_free": {
                    "dof": dof_free,
                    "omega_hat": round(om_hat, 4),
                    "omega_95CI_profile": ci95,
                    "chi2_min": round(c2_min, 3),
                    "chi2_dof": round(c2_min / dof_free, 4),
                    "p_value": float(chi2_dist.sf(c2_min, dof_free)),
                    "AIC": round(c2_min + 6.0, 2),
                    "c0_c1": [round(float(c_hat[0]), 5), round(float(c_hat[1]), 5)],
                },
                "BS_1omega_ge1.0": {
                    "dof": dof_free,
                    "omega_hat": round(float(res_ge1.x), 4),
                    "chi2_min": round(c2_ge1, 3),
                    "p_value": float(chi2_dist.sf(c2_ge1, dof_free)),
                    "AIC": round(c2_ge1 + 6.0, 2),
                },
                "BS_2omega_free": {
                    "dof": dof_2om,
                    "omega_val_hat": round(best_2om[1], 4),
                    "omega_slp_hat": round(best_2om[2], 4),
                    "chi2_min": round(best_2om[0], 3),
                    "p_value": float(chi2_dist.sf(best_2om[0], dof_2om)),
                    "AIC": round(best_2om[0] + 8.0, 2),
                },
                "Unconstrained_beta_slope_1omega": {
                    "dof": 2 * m - 5,
                    "omega_hat": round(best_unc[1], 4),
                    "beta_inf_hat": round(float(best_unc[2][0]), 5),
                    "slope_inf_hat": round(float(best_unc[2][1]), 5),
                    "chi2_min": round(best_unc[0], 3),
                    "AIC": round(best_unc[0] + 10.0, 2),
                    "LR_chi2_dof2_for_BS_zero_slope": round(lr_stat, 3),
                    "LR_p_value_dof2": float(chi2_dist.sf(lr_stat, 2)),
                },
                "Walking_betaNeg_freeSlope_1omega": {
                    "omega_hat": round(best_walk[1], 4),
                    "beta_inf_hat": round(float(best_walk[2][0]), 5),
                    "slope_inf_hat": round(float(best_walk[2][1]), 5),
                    "chi2_min": round(best_walk[0], 3),
                    "AIC": round(best_walk[0] + 10.0, 2),
                },
            }
        out_modes[mode] = {"empirical_pairs": emp, "subsets": subsets}
    return out_modes


def _worker(job: Tuple[str, str, pd.DataFrame, float, float]) -> Tuple[str, str, Any]:
    kind, ds_name, df, dphi_bs, ds_bs = job
    if kind == "p2_N25_all":
        return kind, ds_name, run_task2a_global_and_holdout(df, dphi_bs, ds_bs, n_min=25)
    if kind == "p2_N25_high_theta":
        return kind, ds_name, run_task2a_global_and_holdout(df, dphi_bs, ds_bs, n_min=25, theta_min_idx=7)
    if kind == "p2_N49_all":
        return kind, ds_name, run_task2a_global_and_holdout(df, dphi_bs, ds_bs, n_min=49)
    if kind == "p1_N25_high_theta":
        res = run_anchored_rg_models(df, n_min=25, theta_min_idx=7)
        for m in res["models"]:
            m.pop("_raw_x", None)
        return kind, ds_name, res
    if kind == "free_omega_gls":
        return kind, ds_name, run_free_omega_joint_gls(df, dphi_bs, ds_bs, n_boot=800, seed=20261225)
    raise ValueError(kind)


def main() -> None:
    configure_utf8()
    cwd = Path.cwd()
    datasets, meta = build_factorial_datasets(cwd)

    p2_json = json.loads((cwd / "phase2_results.json").read_text(encoding="utf-8"))
    prim = p2_json["paper2_extracted_inputs"]["bootstrap_candidates"]["Lambda23_gt4_eq18_primary"]
    dphi_bs, ds_bs = float(prim["Delta_phi"]), float(prim["Delta_s"])

    # Deduplicate N>=49 runs (N=25 perturbations do not touch N>=49)
    n49_unique = ["0_fig2a_base", "4_N49_mean_only", "5_N49_sigma_only", "6_N49_both", "9_figs1_full"]
    n49_alias = {
        "0_fig2a_base": "0_fig2a_base", "1_N25_mean_only": "0_fig2a_base", "2_N25_sigma_only": "0_fig2a_base", "3_N25_both": "0_fig2a_base",
        "4_N49_mean_only": "4_N49_mean_only", "7_both_means_only": "4_N49_mean_only",
        "5_N49_sigma_only": "5_N49_sigma_only", "8_both_sigmas_only": "5_N49_sigma_only",
        "6_N49_both": "6_N49_both", "9_figs1_full": "9_figs1_full",
    }

    jobs: List[Tuple[str, str, pd.DataFrame, float, float]] = []
    for ds_name, df_obj in datasets.items():
        for kind in ("p2_N25_all", "p2_N25_high_theta", "p1_N25_high_theta", "free_omega_gls"):
            jobs.append((kind, ds_name, df_obj, dphi_bs, ds_bs))
        if ds_name in n49_unique:
            jobs.append(("p2_N49_all", ds_name, df_obj, dphi_bs, ds_bs))

    raw_res: Dict[str, Dict[str, Any]] = {k: {} for k in ("p2_N25_all", "p2_N25_high_theta", "p2_N49_all", "p1_N25_high_theta", "free_omega_gls")}
    max_w = min(len(jobs), max(1, os.cpu_count() or 4))
    with ProcessPoolExecutor(max_workers=max_w) as ex:
        for kind, ds_name, out in ex.map(_worker, jobs):
            raw_res[kind][ds_name] = out
    for ds_name, ref_name in n49_alias.items():
        raw_res["p2_N49_all"][ds_name] = raw_res["p2_N49_all"][ref_name]

    rows: List[Dict[str, Any]] = []
    for ds_name in datasets:
        m_n25 = {m["model"]: m for m in raw_res["p2_N25_all"][ds_name]["models"]}
        m_hth = {m["model"]: m for m in raw_res["p2_N25_high_theta"][ds_name]["models"]}
        m_n49 = {m["model"]: m for m in raw_res["p2_N49_all"][ds_name]["models"]}
        m_p1 = {(m["model"], m["with_fse"]): m for m in raw_res["p1_N25_high_theta"][ds_name]["models"]}
        gls_ols = raw_res["free_omega_gls"][ds_name]["ols_quad"]["subsets"]
        gls_wls = raw_res["free_omega_gls"][ds_name]["wls_quad"]["subsets"]

        p1_real = min(m_p1[("Anchored_H1a_Unitary_InRange_RealFP", True)]["AIC"], m_p1[("Anchored_H1b_Unitary_OutOfRange_RealFP", True)]["AIC"])
        p1_cfp = m_p1[("Anchored_H2_ComplexFP_Walking", True)]["AIC"]

        rows.append({
            "variant": ds_name,
            "N25all_BSlin_AIC": m_n25["BS_Fixed_1curv_FSE_lin_omegaFree"]["AIC"],
            "N25all_CFPlin_AIC": m_n25["CFP_Walking_FSE_lin_omegaFree"]["AIC"],
            "N25all_dAIC_BS_minus_CFP": round(m_n25["BS_Fixed_1curv_FSE_lin_omegaFree"]["AIC"] - m_n25["CFP_Walking_FSE_lin_omegaFree"]["AIC"], 2),
            "HighTh_BSlin_AIC": m_hth["BS_Fixed_1curv_FSE_lin_omegaFree"]["AIC"],
            "HighTh_BSlin_p": round(m_hth["BS_Fixed_1curv_FSE_lin_omegaFree"]["p_value"], 4),
            "HighTh_CFPlin_AIC": m_hth["CFP_Walking_FSE_lin_omegaFree"]["AIC"],
            "HighTh_CFPlin_p": round(m_hth["CFP_Walking_FSE_lin_omegaFree"]["p_value"], 4),
            "HighTh_dAIC_BS_minus_CFP": round(m_hth["BS_Fixed_1curv_FSE_lin_omegaFree"]["AIC"] - m_hth["CFP_Walking_FSE_lin_omegaFree"]["AIC"], 2),
            "N49all_BSlin_AIC": m_n49["BS_Fixed_1curv_FSE_lin_omegaFree"]["AIC"],
            "N49all_BSquad_p": round(m_n49["BS_Fixed_2curv_FSE_quad_omegaFree"]["p_value"], 4),
            "N49all_dAIC_BSlin_minus_CFP": round(m_n49["BS_Fixed_1curv_FSE_lin_omegaFree"]["AIC"] - m_n49["CFP_Walking_FSE_lin_omegaFree"]["AIC"], 2),
            "P1_HighTh_dAIC_Real_minus_CFP": round(p1_real - p1_cfp, 2),
            "GLS_OLS_5p_om": gls_ols["5pairs_N_ge_13"]["BS_1omega_free"]["omega_hat"],
            "GLS_OLS_5p_chi2_dof7": gls_ols["5pairs_N_ge_13"]["BS_1omega_free"]["chi2_min"],
            "GLS_OLS_5p_p": round(gls_ols["5pairs_N_ge_13"]["BS_1omega_free"]["p_value"], 4),
            "GLS_WLS_5p_om": gls_wls["5pairs_N_ge_13"]["BS_1omega_free"]["omega_hat"],
            "GLS_WLS_5p_chi2_dof7": gls_wls["5pairs_N_ge_13"]["BS_1omega_free"]["chi2_min"],
            "GLS_WLS_5p_p": round(gls_wls["5pairs_N_ge_13"]["BS_1omega_free"]["p_value"], 4),
            "GLS_WLS_4pN25_om": gls_wls["4pairs_N_ge_25"]["BS_1omega_free"]["omega_hat"],
            "GLS_WLS_4pN25_chi2_dof5": gls_wls["4pairs_N_ge_25"]["BS_1omega_free"]["chi2_min"],
            "GLS_WLS_4pN25_p": round(gls_wls["4pairs_N_ge_25"]["BS_1omega_free"]["p_value"], 4),
        })

    df_tab = pd.DataFrame(rows)
    df_tab.to_csv(cwd / "ablation_2pts_factorial_table.csv", index=False, encoding="utf-8")

    # Compute exact factorial effect decomposition for key metrics
    rmap = {r["variant"]: r for r in rows}
    decomp = {}
    for col in ("N25all_BSlin_AIC", "N25all_dAIC_BS_minus_CFP", "HighTh_BSlin_AIC", "HighTh_dAIC_BS_minus_CFP", "N49all_BSlin_AIC", "GLS_OLS_5p_chi2_dof7", "GLS_WLS_5p_chi2_dof7", "GLS_WLS_4pN25_chi2_dof5"):
        b0 = rmap["0_fig2a_base"][col]
        e_25m = rmap["1_N25_mean_only"][col] - b0
        e_25s = rmap["2_N25_sigma_only"][col] - b0
        e_25b = rmap["3_N25_both"][col] - b0
        e_49m = rmap["4_N49_mean_only"][col] - b0
        e_49s = rmap["5_N49_sigma_only"][col] - b0
        e_49b = rmap["6_N49_both"][col] - b0
        e_tot = rmap["9_figs1_full"][col] - b0
        decomp[col] = {
            "base_fig2a": round(b0, 4),
            "full_figs1": round(rmap["9_figs1_full"][col], 4),
            "total_shift": round(e_tot, 4),
            "N25_mean_main": round(e_25m, 4),
            "N25_sigma_main": round(e_25s, 4),
            "N25_mean_x_sigma_interaction": round(e_25b - e_25m - e_25s, 4),
            "N25_combined": round(e_25b, 4),
            "N49_mean_main": round(e_49m, 4),
            "N49_sigma_main": round(e_49s, 4),
            "N49_mean_x_sigma_interaction": round(e_49b - e_49m - e_49s, 4),
            "N49_combined": round(e_49b, 4),
            "N25_x_N49_cross_interaction": round(e_tot - e_25b - e_49b, 4),
        }

    payload = {
        "two_points_meta": meta,
        "factorial_decomposition": decomp,
        "factorial_rows": rows,
        "free_omega_gls_fig2a_detail": raw_res["free_omega_gls"]["0_fig2a_base"],
        "free_omega_gls_figs1_detail": raw_res["free_omega_gls"]["9_figs1_full"],
    }
    (cwd / "ablation_2pts_and_free_omega_gls.json").write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")

    lines = ["=== 10-WAY FACTORIAL ABLATION & FREE-OMEGA JOINT GLS SUMMARY ===", "\n[1] FACTORIAL TABLE ACROSS 10 VARIANTS:"]
    lines.append(df_tab.to_string(index=False))
    lines.append("\n[2] EXACT EFFECT DECOMPOSITION (MEAN vs SIGMA vs INTERACTION):")
    for k, v in decomp.items():
        lines.append(f"  * {k}: {json.dumps(v)}")
    lines.append("\n[3] FREE-OMEGA JOINT (beta=0, slope=+0.7416) GLS DETAIL (FIG 2a vs FIG S1):")
    for ds_k in ("0_fig2a_base", "9_figs1_full"):
        lines.append(f"  --- {ds_k} ---")
        for mode in ("ols_quad", "wls_quad"):
            lines.append(f"    [{mode}] empirical: {json.dumps(raw_res['free_omega_gls'][ds_k][mode]['empirical_pairs'])}")
            for sub_k, sv in raw_res["free_omega_gls"][ds_k][mode]["subsets"].items():
                lines.append(f"    [{mode} | {sub_k}] {json.dumps(sv)}")

    txt = "\n".join(lines) + "\n"
    (cwd / "ablation_2pts_and_free_omega_summary.txt").write_text(txt, encoding="utf-8")
    print(txt)


if __name__ == "__main__":
    main()
```

