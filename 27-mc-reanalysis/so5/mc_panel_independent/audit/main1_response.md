1. **概要**：已给出图2(a)与图S1并行对比拟合代码，待代跑后量化两点影响。

2. **最关键的细节**：
   - [so5_fig2a_Q78_38_table.csv](../../gemini_carbon_fuzzy_mc/so5_fig2a_Q78_38_table.csv) 与 [patch_so5_auxiliary_ratios.csv](../../gemini_carbon_fuzzy_mc/patch_so5_auxiliary_ratios.csv#L386-L513) 中 `Q_7/8_3/8_S1` 共 126 点差异 $\le 7.60\times 10^{-8}$，仅 $\theta=255\pi/512$ 处 $N_{\mathrm{orb}}=25,49$ 两点的 $\bar g$ 在图 S1 中分别上移 $+0.004245,+0.002158$，且统计权重 $1/\sigma^2$ 分别放大 $10.82$ 倍与 $3.99$ 倍。
   - 下附 `fig2a_vs_figs1_parallel_audit.py` 直接复用 [phase2_bootstrap_vs_slowflow_and_singlet.py](../../gemini_carbon_fuzzy_mc/phase2_bootstrap_vs_slowflow_and_singlet.py) 与 [phase1_incremental_fixes.py](../../gemini_carbon_fuzzy_mc/phase1_incremental_fixes.py) 原函数，以 `ProcessPoolExecutor` 并行重算两套数据在全部窗口、留出检验、局部 2D FSS、GLS 斜率及无先验锚定模型下的结果。
   - 结果独立另存为 `fig2a_vs_figs1_parallel_results.json`、`fig2a_vs_figs1_parallel_comparison.csv` 和 `fig2a_vs_figs1_parallel_summary.txt`，不改动任何既有产物。

3. **可能会出问题的细节**：
   - 无先验模型 `Anchored_H1a/H1b` 原分界 $\bar g^*=0.5683$ 取自图 2(a) 的 $N=25$ 最大 $\bar g$，而图 S1 该点升至 $0.5725$，须联合查看 `H1a` 与 `H1b` 以覆盖完整幺正实固定点域。
   - 当前环境不可直接执行命令，需代跑该脚本后依据实际输出给出两点差异对实/复固定点判据的定量结论。

```python
#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
fig2a_vs_figs1_parallel_audit.py
Parallel side-by-side sensitivity audit of Fig. 2(a) vs Fig. S1 Q_{7/8,3/8} datasets
across Phase-2A (locked bootstrap real FP vs complex-FP slow flow) and Phase-1
(prior-free anchored real FP vs complex-FP walking), keeping all prior files untouched.
"""

from __future__ import annotations

import json
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd

from phase1_incremental_fixes import run_anchored_rg_models
from phase2_bootstrap_vs_slowflow_and_singlet import (
    configure_utf8,
    run_task2a_global_and_holdout,
    test_local_fss_and_beta_slope_at_bs,
)


def load_fig2a_and_figs1(cwd: Path) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, Any]]:
    df_2a = pd.read_csv(cwd / "so5_fig2a_Q78_38_table.csv").sort_values(["N_orb", "theta_idx"]).reset_index(drop=True)
    aux = pd.read_csv(cwd / "patch_so5_auxiliary_ratios.csv")
    s1 = (
        aux[(aux["source_file"] == "figs1.pdf") & (aux["observable"] == "Q_7/8_3/8_S1")]
        .sort_values(["N_orb", "theta_idx"])
        .reset_index(drop=True)
    )
    if len(df_2a) != 128 or len(s1) != 128:
        raise RuntimeError(f"Expected 128 rows each, got fig2a={len(df_2a)}, figs1={len(s1)}")
    if not (np.array_equal(df_2a["N_orb"].to_numpy(), s1["N_orb"].to_numpy()) and np.array_equal(df_2a["theta_idx"].to_numpy(), s1["theta_idx"].to_numpy())):
        raise RuntimeError("Grid mismatch between fig2a and figs1 tables")

    df_s1 = df_2a.copy()
    df_s1["Q_78_38"] = s1["value"].to_numpy(dtype=float)
    df_s1["sigma_Q"] = s1["sigma"].to_numpy(dtype=float)
    df_s1["gbar"] = 1.0 - df_s1["Q_78_38"]
    df_s1["sigma_gbar"] = df_s1["sigma_Q"]
    df_s1["Delta_phi_eff"] = s1["Delta_phi_eff"].to_numpy(dtype=float)
    df_s1["sigma_Delta_phi_eff"] = s1["sigma_Delta_phi_eff"].to_numpy(dtype=float)

    dq = np.abs(df_2a["Q_78_38"].to_numpy() - df_s1["Q_78_38"].to_numpy())
    diff_rows = []
    for idx in np.where(dq > 1e-5)[0]:
        r2, rs = df_2a.iloc[int(idx)], df_s1.iloc[int(idx)]
        diff_rows.append({
            "N_orb": int(r2["N_orb"]),
            "theta_idx": int(r2["theta_idx"]),
            "theta_label": str(r2["theta_label"]),
            "fig2a_gbar": round(float(r2["gbar"]), 6),
            "fig2a_sigma": round(float(r2["sigma_gbar"]), 6),
            "figs1_gbar": round(float(rs["gbar"]), 6),
            "figs1_sigma": round(float(rs["sigma_gbar"]), 6),
            "delta_gbar_s1_minus_2a": round(float(rs["gbar"] - r2["gbar"]), 6),
            "weight_ratio_s1_over_2a": round(float((r2["sigma_gbar"] / rs["sigma_gbar"]) ** 2), 3),
        })
    audit = {
        "n_identical_within_1e7": int(np.sum(dq <= 1e-5)),
        "max_abs_diff_identical_pts": float(np.max(dq[dq <= 1e-5])),
        "differing_points": diff_rows,
    }
    return df_2a, df_s1, audit


def _run_worker(job: Tuple[str, str, pd.DataFrame, float, float, Dict[str, Any]]) -> Tuple[str, str, Any]:
    task_id, ds_name, df, dphi_bs, ds_bs, kw = job
    if task_id.startswith("p2_global_"):
        return task_id, ds_name, run_task2a_global_and_holdout(df, dphi_bs, ds_bs, **kw)
    if task_id == "p2_local_and_gls":
        return task_id, ds_name, test_local_fss_and_beta_slope_at_bs(df, dphi_bs, ds_bs, **kw)
    if task_id.startswith("p1_anchored_"):
        res = run_anchored_rg_models(df, **kw)
        for m in res["models"]:
            m.pop("_raw_x", None)
        return task_id, ds_name, res
    raise ValueError(f"Unknown task_id: {task_id}")


def main() -> None:
    configure_utf8()
    cwd = Path.cwd()
    df_2a, df_s1, diff_audit = load_fig2a_and_figs1(cwd)

    p2_json = json.loads((cwd / "phase2_results.json").read_text(encoding="utf-8"))
    prim = p2_json["paper2_extracted_inputs"]["bootstrap_candidates"]["Lambda23_gt4_eq18_primary"]
    dphi_bs, ds_bs = float(prim["Delta_phi"]), float(prim["Delta_s"])

    specs = [
        ("p2_global_N25_all", {"n_min": 25}),
        ("p2_global_N25_high_theta", {"n_min": 25, "theta_min_idx": 7}),
        ("p2_global_N49_all", {"n_min": 49}),
        ("p2_global_N13_all", {"n_min": 13}),
        ("p2_global_holdout_13_97", {"n_min": 13, "holdout_max": 97}),
        ("p2_local_and_gls", {"n_boot": 400, "seed": 20261223}),
        ("p1_anchored_N25_all", {"n_min": 25, "theta_min_idx": 0}),
        ("p1_anchored_N25_high_theta", {"n_min": 25, "theta_min_idx": 7}),
        ("p1_anchored_holdout_13_97", {"n_min": 13, "holdout_max": 97, "theta_min_idx": 0}),
    ]
    jobs = [
        (tid, ds_name, df_obj, dphi_bs, ds_bs, kw)
        for tid, kw in specs
        for ds_name, df_obj in (("fig2a", df_2a), ("figs1", df_s1))
    ]

    max_w = min(len(jobs), max(1, os.cpu_count() or 4))
    results: Dict[str, Dict[str, Any]] = {tid: {} for tid, _ in specs}
    with ProcessPoolExecutor(max_workers=max_w) as ex:
        for tid, ds_name, out in ex.map(_run_worker, jobs):
            results[tid][ds_name] = out

    # Build flat comparison table & decision-delta summary
    rows: List[Dict[str, Any]] = []
    decision_deltas: List[Dict[str, Any]] = []

    for tid, _ in specs:
        if tid.startswith("p2_global_"):
            m2 = {m["model"]: m for m in results[tid]["fig2a"]["models"]}
            ms = {m["model"]: m for m in results[tid]["figs1"]["models"]}
            for mname in m2:
                a, b = m2[mname], ms[mname]
                rows.append({
                    "task": tid, "model": mname,
                    "chi2_dof_fig2a": a["chi2_dof"], "chi2_dof_figs1": b["chi2_dof"],
                    "p_fig2a": a["p_value"], "p_figs1": b["p_value"],
                    "AIC_fig2a": a["AIC"], "AIC_figs1": b["AIC"], "delta_AIC_s1_minus_2a": round(b["AIC"] - a["AIC"], 2),
                    "omega_fig2a": a["omega_hat"], "omega_figs1": b["omega_hat"],
                    "holdout_fig2a": a["holdout_mse_chi2_per_pt"], "holdout_figs1": b["holdout_mse_chi2_per_pt"],
                })
            d2_lin = round(m2["BS_Fixed_1curv_FSE_lin_omegaFree"]["AIC"] - m2["CFP_Walking_FSE_lin_omegaFree"]["AIC"], 2)
            ds_lin = round(ms["BS_Fixed_1curv_FSE_lin_omegaFree"]["AIC"] - ms["CFP_Walking_FSE_lin_omegaFree"]["AIC"], 2)
            d2_quad = round(m2["BS_Fixed_2curv_FSE_quad_omegaFree"]["AIC"] - m2["CFP_Walking_FSE_lin_omegaFree"]["AIC"], 2)
            ds_quad = round(ms["BS_Fixed_2curv_FSE_quad_omegaFree"]["AIC"] - ms["CFP_Walking_FSE_lin_omegaFree"]["AIC"], 2)
            decision_deltas.append({
                "window": tid,
                "dAIC_BSlin_minus_CFPlin_fig2a": d2_lin,
                "dAIC_BSlin_minus_CFPlin_figs1": ds_lin,
                "dAIC_BSquad_minus_CFPlin_fig2a": d2_quad,
                "dAIC_BSquad_minus_CFPlin_figs1": ds_quad,
                "winner_flip_lin": (d2_lin < 0) != (ds_lin < 0),
                "winner_flip_quad": (d2_quad < 0) != (ds_quad < 0),
            })
        elif tid.startswith("p1_anchored_"):
            m2 = {(m["model"], m["with_fse"]): m for m in results[tid]["fig2a"]["models"]}
            ms = {(m["model"], m["with_fse"]): m for m in results[tid]["figs1"]["models"]}
            for (mname, wf), a in m2.items():
                if not wf:
                    continue
                b = ms[(mname, wf)]
                rows.append({
                    "task": tid, "model": f"{mname}+FSE",
                    "chi2_dof_fig2a": a["chi2_dof"], "chi2_dof_figs1": b["chi2_dof"],
                    "p_fig2a": a["p_value"], "p_figs1": b["p_value"],
                    "AIC_fig2a": a["AIC"], "AIC_figs1": b["AIC"], "delta_AIC_s1_minus_2a": round(b["AIC"] - a["AIC"], 2),
                    "omega_fig2a": a["fse"][2], "omega_figs1": b["fse"][2],
                    "holdout_fig2a": a["holdout_mse_chi2"], "holdout_figs1": b["holdout_mse_chi2"],
                })
            best_real_2a = min(m2[("Anchored_H1a_Unitary_InRange_RealFP", True)]["AIC"], m2[("Anchored_H1b_Unitary_OutOfRange_RealFP", True)]["AIC"])
            best_real_s1 = min(ms[("Anchored_H1a_Unitary_InRange_RealFP", True)]["AIC"], ms[("Anchored_H1b_Unitary_OutOfRange_RealFP", True)]["AIC"])
            d2_p1 = round(best_real_2a - m2[("Anchored_H2_ComplexFP_Walking", True)]["AIC"], 2)
            ds_p1 = round(best_real_s1 - ms[("Anchored_H2_ComplexFP_Walking", True)]["AIC"], 2)
            decision_deltas.append({
                "window": tid,
                "dAIC_PriorFreeRealFP_minus_CFP_fig2a": d2_p1,
                "dAIC_PriorFreeRealFP_minus_CFP_figs1": ds_p1,
                "winner_flip": (d2_p1 < 0) != (ds_p1 < 0),
            })

    loc2 = results["p2_local_and_gls"]["fig2a"]
    locs = results["p2_local_and_gls"]["figs1"]
    for r2, rs in zip(loc2["local_2D_FSS_vs_SlowFlow"], locs["local_2D_FSS_vs_SlowFlow"]):
        rows.append({
            "task": f"local_N>={r2['N_orb_min']}", "model": r2["theta_c_domain"],
            "chi2_dof_fig2a": r2["chi2_dof"], "chi2_dof_figs1": rs["chi2_dof"],
            "p_fig2a": r2["p_value"], "p_figs1": rs["p_value"],
            "AIC_fig2a": r2["AIC"], "AIC_figs1": rs["AIC"], "delta_AIC_s1_minus_2a": round(rs["AIC"] - r2["AIC"], 2),
            "omega_fig2a": r2.get("omega_hat"), "omega_figs1": rs.get("omega_hat"),
            "holdout_fig2a": None, "holdout_figs1": None,
        })

    pd.DataFrame(rows).to_csv(cwd / "fig2a_vs_figs1_parallel_comparison.csv", index=False, encoding="utf-8")
    full_payload = {
        "two_point_input_difference_audit": diff_audit,
        "real_vs_complex_decision_deltas": decision_deltas,
        "gls_zero_slope_fig2a_vs_figs1": {
            "fig2a_empirical": loc2["empirical_beta_and_slope_at_gstarBS"],
            "figs1_empirical": locs["empirical_beta_and_slope_at_gstarBS"],
            "fig2a_gls": loc2["joint_zero_and_slope_GLS_scan"],
            "figs1_gls": locs["joint_zero_and_slope_GLS_scan"],
        },
        "detailed_results": results,
    }
    (cwd / "fig2a_vs_figs1_parallel_results.json").write_text(json.dumps(full_payload, ensure_ascii=False, indent=2), encoding="utf-8")

    lines = [
        "=== FIG 2(a) VS FIG S1 PARALLEL SENSITIVITY SUMMARY ===",
        f"Differing points: {json.dumps(diff_audit['differing_points'])}",
        "\n[1] REAL-FP VS COMPLEX-FP DECISION DELTAS (dAIC = AIC_RealFP - AIC_ComplexFP):",
    ]
    for d in decision_deltas:
        lines.append(f"  - {json.dumps(d)}")
    lines.append("\n[2] KEY MODEL ROWS (FIG 2a -> FIG S1):")
    for r in rows:
        if any(k in r["model"] for k in ("BS_Fixed_1curv_FSE_lin_omegaFree", "BS_Fixed_2curv_FSE_quad", "CFP_Walking_FSE_lin_omegaFree", "Anchored_H1", "Anchored_H2", "physical_U>=0", "Smooth_SlowFlow")):
            lines.append(
                f"  - [{r['task']}] {r['model']}: chi2/dof {r['chi2_dof_fig2a']} -> {r['chi2_dof_figs1']} | "
                f"p {r['p_fig2a']:.3e} -> {r['p_figs1']:.3e} | AIC {r['AIC_fig2a']} -> {r['AIC_figs1']} (d={r['delta_AIC_s1_minus_2a']:+.2f}) | "
                f"om {r['omega_fig2a']} -> {r['omega_figs1']} | ho {r['holdout_fig2a']} -> {r['holdout_figs1']}"
            )
    lines.append("\n[3] JOINT (beta=0, slope=+0.7416) GLS p-VALUES (FIG 2a -> FIG S1):")
    for g2, gs in zip(loc2["joint_zero_and_slope_GLS_scan"], locs["joint_zero_and_slope_GLS_scan"]):
        lines.append(f"  - omega={g2['omega']}: chi2/8 {g2['joint_chi2_dof8']} (p={g2['p_value']:.3e}) -> {gs['joint_chi2_dof8']} (p={gs['p_value']:.3e})")

    summary_txt = "\n".join(lines) + "\n"
    (cwd / "fig2a_vs_figs1_parallel_summary.txt").write_text(summary_txt, encoding="utf-8")
    print(summary_txt)


if __name__ == "__main__":
    main()
```

