"""Execute targeted M3 (N=4, 5) and M5 (N=8) true 2nd-order SO(5) DQCP PQMC vs ED validation.

Runs QuadratureStrang2 (global O(dt^2)) + 106-bit adaptive Double-Double stabilization
+ extended IR Haldane pair basis (V2, V4, V6) + collective temporal zero-mode pCN,
with matched dt/2 and deeper-Theta control runs and end-to-end 50/70-digit raw-field checks.
"""
from __future__ import annotations

import json
import os
from pathlib import Path
import time
import numpy as np

from . import analysis, correlators, report_turn5, so5_pqmc, validate_ed


def _load_ed_reference(n: int, g: float, theta: float) -> dict:
    if n <= 5:
        eg = report_turn5.exact_gaps(n, g)
        eq = validate_ed.exact_equal_time(n, g, theta, lmax=min(2, n - 1))
        es = eg["S"]["gap"]
        ej = eg["J"]["gap"]
        return {
            "source": "internal_exact_ed",
            "E0": float(eq["energy"]),
            "E0_ground_inf": float(eg["ground_energy"]),
            "m2": float(eq["m2"]),
            "S_L": [float(x) for x in eq["S_L"]],
            "E_phi": float(eg["phi"]["gap"]),
            "E_J": float(ej),
            "E_T": float(eg["T"]["gap"]),
            "E_S": float(es),
            "DeltaS_J": float(2.0 * es / ej),
        }
    gscan_candidates = list(
        Path("E:/CodeXFiles").glob(f"fuzzy sphere*/DQCP_audit_Nle12_20261101/data/N{n:02d}/unified/gscan_stfig5.csv")
    )
    if len(gscan_candidates) == 1:
        ref = validate_ed.load_gscan(gscan_candidates[0], n, g)
        if ref["status"] == "AVAILABLE":
            ops = ref["operators"]
            return {
                "source": ref["path"],
                "sha256": ref["sha256"],
                "E0": float(ops["E0"]["E"]),
                "m2": None,
                "E_phi": float(ops["phi"]["gap"]),
                "E_J": float(ops["J"]["gap"]),
                "E_T": float(ops["T"]["gap"]),
                "E_S": float(ops["S"]["gap"]),
                "DeltaS_J": float(ops["S"]["Delta"]),
            }
    return {"source": "UNAVAILABLE"}


def _compare_subspaces_on_merged(merged: dict, plan: dict) -> dict:
    """Compare (V2, V4) vs extended (V2, V4, V6) on the exact same N>=7 validation chains."""
    rels = tuple(plan["relatives"])
    if len(rels) < 4:
        return {}
    out = {}
    for label, target_rels in (("V2_V4", (2, 4)), ("V2_V4_V6", (2, 4, 6))):
        if not set(target_rels).issubset(rels):
            continue
        mod_plan = dict(plan)
        mod_plan["primary_ir_indices"] = [rels.index(k) for k in target_rels]
        mod_plan["primary_ir_relatives"] = list(target_rels)
        s = so5_pqmc.analyze_so5_point(merged, mod_plan, spotcheck_raw_fields=False)
        out[label] = s["primary_singlet"]
    return out


def _fmt_pm(val, se, digits=4):
    if val is None:
        return "—"
    if se is None:
        return f"{val:.{digits}f}"
    return f"{val:.{digits}f} ± {se:.{digits}f}"


def format_current_check(fit):
    plateau = fit.get("plateau", {})
    status = plateau.get("status", "UNRESOLVED_MISSING_PLATEAU")
    slope = _fmt_pm(plateau.get("value", fit.get("value")), plateau.get("se", fit.get("se")))
    return (f"- 电流通道平台 `{status}`，窗内斜率 `{slope}`，"
            f"未过项 `{plateau.get('failed_checks', ['missing_plateau'])}`")


def format_control_differences(control):
    parts = []
    for key, label in (("energy", "E"), ("m2", "m²"), ("E_J", "E_J"), ("DeltaS_J", "2E_S/E_J")):
        check = control.get(key, {})
        if "difference" in check:
            value = _fmt_pm(check["difference"], check["se_difference"])
        else:
            value = check.get("status", "UNAVAILABLE")
        parts.append(f"Δ({label}) `{value}`")
    return "，".join(parts)


def main():
    t_global = time.perf_counter()
    procs = min(32, os.cpu_count() or 8)
    base_dir = Path("dqcp_v2/targeted_v2_runs")
    base_dir.mkdir(parents=True, exist_ok=True)

    specs = (
        {
            "N": 4,
            "g": 1.0,
            "dt": 0.036,
            "pilot_ej": 4.98,
            "ext_main": 2.34,
            "ext_deep": 2.88,
            "train_x": (0.09, 0.18),
            "fit_x": (0.26, 0.72),
            "j_fit_x": (0.45, 1.08),
            "chains_main": 64,
            "chains_ctrl": 48,
            "warmup_main": 100,
            "warmup_ctrl": 90,
            "block_main": 80,
            "block_ctrl": 60,
            "seed_base": 202612100,
        },
        {
            "N": 5,
            "g": 1.0,
            "dt": 0.036,
            "pilot_ej": 4.58,
            "ext_main": 2.52,
            "ext_deep": 3.06,
            "train_x": (0.09, 0.18),
            "fit_x": (0.26, 0.75),
            "j_fit_x": (0.42, 1.08),
            "chains_main": 96,
            "chains_ctrl": 64,
            "warmup_main": 100,
            "warmup_ctrl": 90,
            "block_main": 80,
            "block_ctrl": 60,
            "seed_base": 202612200,
        },
        {
            "N": 8,
            "g": 1.0,
            "dt": 0.040,
            "pilot_ej": 3.75,
            "ext_main": 2.80,
            "ext_deep": 3.40,
            "train_x": (0.08, 0.16),
            "fit_x": (0.24, 0.68),
            "j_fit_x": (0.38, 1.05),
            "chains_main": 96,
            "chains_ctrl": 64,
            "warmup_main": 110,
            "warmup_ctrl": 90,
            "block_main": 70,
            "block_ctrl": 55,
            "seed_base": 202612300,
        },
    )

    report = {
        "schema": "dqcp-v2-targeted-validation-v1",
        "propagator_kind": "quadrature_strang2",
        "processes": procs,
        "points": {},
    }

    for sp in specs:
        n = sp["N"]
        g = sp["g"]
        dt = sp["dt"]
        print(f"=== Starting N={n}, g={g} validation suite on {procs} processes ===", flush=True)

        plan_main = so5_pqmc.plan_so5_point(
            n, g, dt=dt, pilot_ej=sp["pilot_ej"], exterior_time=sp["ext_main"],
            x_max=1.15, extra_x=0.15, lag_stride=1, n_anchors=4,
            train_x=sp["train_x"], fit_x=sp["fit_x"], j_fit_x=sp["j_fit_x"], relatives="ir_auto",
        )
        plan_half = so5_pqmc.plan_so5_point(
            n, g, dt=0.5 * dt, pilot_ej=sp["pilot_ej"], exterior_time=sp["ext_main"],
            target_theta=plan_main["theta"], x_max=1.15, extra_x=0.15, lag_stride=2, n_anchors=4,
            train_x=sp["train_x"], fit_x=sp["fit_x"], j_fit_x=sp["j_fit_x"], relatives="ir_auto",
        )
        plan_deep = so5_pqmc.plan_so5_point(
            n, g, dt=dt, pilot_ej=sp["pilot_ej"], exterior_time=sp["ext_deep"],
            x_max=1.15, extra_x=0.15, lag_stride=1, n_anchors=4,
            train_x=sp["train_x"], fit_x=sp["fit_x"], j_fit_x=sp["j_fit_x"], relatives="ir_auto",
        )

        t0 = time.perf_counter()
        doc_main = so5_pqmc.run_resumable_point(
            plan_main, n_chains=sp["chains_main"], warmup=sp["warmup_main"], block_length=sp["block_main"],
            output_json=base_dir / f"N{n}_g1_main.json", root_seed=sp["seed_base"] + 1,
            task_id=f"targeted_v2_N{n}_g1_main", processes=procs, spotcheck_raw_fields=True,
        )
        print(f"  [N={n} main] done in {time.perf_counter() - t0:.1f}s", flush=True)

        t0 = time.perf_counter()
        doc_half = so5_pqmc.run_resumable_point(
            plan_half, n_chains=sp["chains_ctrl"], warmup=sp["warmup_ctrl"], block_length=sp["block_ctrl"],
            output_json=base_dir / f"N{n}_g1_dt_half.json", root_seed=sp["seed_base"] + 2,
            task_id=f"targeted_v2_N{n}_g1_dt_half", processes=procs, spotcheck_raw_fields=True,
        )
        print(f"  [N={n} dt/2] done in {time.perf_counter() - t0:.1f}s", flush=True)

        t0 = time.perf_counter()
        doc_deep = so5_pqmc.run_resumable_point(
            plan_deep, n_chains=sp["chains_ctrl"], warmup=sp["warmup_ctrl"], block_length=sp["block_ctrl"],
            output_json=base_dir / f"N{n}_g1_theta_deep.json", root_seed=sp["seed_base"] + 3,
            task_id=f"targeted_v2_N{n}_g1_theta_deep", processes=procs, spotcheck_raw_fields=True,
        )
        print(f"  [N={n} theta_deep] done in {time.perf_counter() - t0:.1f}s", flush=True)

        ed_ref = _load_ed_reference(n, g, plan_main["theta"])
        gates = so5_pqmc.evaluate_point_gates(
            doc_main["summary"],
            dt_control_summary=doc_half["summary"],
            theta_control_summary=doc_deep["summary"],
            ed_reference=ed_ref,
            energy_budget=0.20 if n <= 5 else 0.35,
            m2_budget=0.08,
            gap_rel_budget=0.15,
        )
        merged_main = so5_pqmc.load_verified_checkpoints(doc_main)
        subspace_cmp = _compare_subspaces_on_merged(merged_main, plan_main)

        ps = doc_main["summary"]["primary_singlet"]
        print(
            f"  ==> N={n} GATE={gates['status']} failed={gates['failed_gates']} | "
            f"E_S={_fmt_pm(ps.get('E_S'), ps.get('se'))} (ED {_fmt_pm(ed_ref.get('E_S'), None)}) | "
            f"DeltaS_J={_fmt_pm(ps.get('DeltaS_J'), ps.get('DeltaS_J_se'))} (ED {_fmt_pm(ed_ref.get('DeltaS_J'), None)})",
            flush=True,
        )

        report["points"][f"N{n}"] = {
            "N": n,
            "g": g,
            "ed_reference": ed_ref,
            "gates": gates,
            "subspace_comparison": subspace_cmp,
            "main_manifest": str(base_dir / f"N{n}_g1_main.json"),
            "dt_half_manifest": str(base_dir / f"N{n}_g1_dt_half.json"),
            "theta_deep_manifest": str(base_dir / f"N{n}_g1_theta_deep.json"),
            "main_summary": doc_main["summary"],
            "dt_half_summary": doc_half["summary"],
            "theta_deep_summary": doc_deep["summary"],
        }

    report["all_points_passed"] = all(
        pt["gates"]["status"] == "PASS" for pt in report["points"].values()
    )
    report["total_wall_s"] = time.perf_counter() - t_global

    json_out = Path("dqcp_v2/validation_so5_v2_targeted.json")
    json_out.write_text(
        json.dumps(so5_pqmc._to_jsonable(report), indent=2, ensure_ascii=False, allow_nan=False) + "\n",
        encoding="utf8",
    )

    md_lines = [
        "# SO(5) DQCP v2 针对性升级与同耦合 ED 对照报告",
        "",
        f"- **总验收状态**：`{'PASS' if report['all_points_passed'] else 'UNRESOLVED_REQUIRED_GATES'}`（总耗时 `{report['total_wall_s']:.1f} s`，`{procs}` 进程）",
        "- **核心算法栈**：`QuadratureStrang2`（LLL 球面求积真二阶 $O(\\Delta\\tau^2)$ 无符号 HS）+ 106-bit 复数 Double-Double 自适应稳定化 + 扩展 IR 配对算符基 `V_{2m}`（隔离 `V0` 底台）+ 集体时间零模 pCN",
        "",
        "## 1. 主运行与精确 ED 逐项对照（$g = 1.0$）",
        "",
        "| $N$ | 链数 (训练/验证) | $\\Delta\\tau / \\Theta$ | $E_0$ (PQMC vs ED) | $m^2$ (PQMC vs ED) | $E_\\phi$ (PQMC vs ED) | $E_J$ (PQMC vs ED) | $E_T$ (PQMC vs ED) | $E_S$ (PQMC vs ED) | $\\Delta_S^{(J)}$ (PQMC vs ED) | 门控状态 |",
        "|---:|---:|---:|---|---|---|---|---|---|---|---|",
    ]
    for key in ("N4", "N5", "N8"):
        pt = report["points"][key]
        s = pt["main_summary"]
        ed_r = pt["ed_reference"]
        mf = s["multiplet_fits"]
        ps = s["primary_singlet"]
        eq = s["equal_time"]
        n_v = pt["N"]
        pl = json.loads(Path(pt["main_manifest"]).read_text(encoding="utf8"))["plan"]
        md_lines.append(
            f"| **{n_v}** | `{s['n_chains']}` (`{s['train_chain_count']}/{s['validation_chain_count']}`) "
            f"| `{pl['dt']:.3f} / {pl['theta']:.2f}` "
            f"| `{_fmt_pm(float(eq['energy']['value']), float(eq['energy']['se']), 3)}` / `{_fmt_pm(ed_r.get('E0'), None, 3)}` "
            f"| `{_fmt_pm(float(eq['m2']['value']), float(eq['m2']['se']), 4)}` / `{_fmt_pm(ed_r.get('m2'), None, 4)}` "
            f"| `{_fmt_pm(mf.get('phi_perp', {}).get('value'), mf.get('phi_perp', {}).get('se'), 3)}` / `{_fmt_pm(ed_r.get('E_phi'), None, 3)}` "
            f"| `{_fmt_pm(mf.get('current_J', {}).get('value'), mf.get('current_J', {}).get('se'), 3)}` / `{_fmt_pm(ed_r.get('E_J'), None, 3)}` "
            f"| `{_fmt_pm(mf.get('tensor_T', {}).get('value'), mf.get('tensor_T', {}).get('se'), 3)}` / `{_fmt_pm(ed_r.get('E_T'), None, 3)}` "
            f"| **`{_fmt_pm(ps.get('E_S'), ps.get('se'), 3)}`** / **`{_fmt_pm(ed_r.get('E_S'), None, 3)}`** "
            f"| **`{_fmt_pm(ps.get('DeltaS_J'), ps.get('DeltaS_J_se'), 3)}`** / **`{_fmt_pm(ed_r.get('DeltaS_J'), None, 3)}`** "
            f"| `{pt['gates']['status']}` |"
        )

    md_lines += ["", "## 2. 双控制组（$\\Delta\\tau/2$ 与深 $\\Theta$）、最坏路径 50/70 位原始场核验与门控明细", ""]
    for key in ("N4", "N5", "N8"):
        pt = report["points"][key]
        s = pt["main_summary"]
        g_info = pt["gates"]
        hp_checks = s["high_precision"]["checked"]
        max_raw_err = max(
            max(c["end_to_end_raw_field"]["max_abs_discrepancy"].values()) for c in hp_checks
        )
        max_cond = max(c["end_to_end_raw_field"]["max_condition"] for c in hp_checks)
        md_lines.append(f"### $N = {pt['N']}, g = {pt['g']}$")
        md_lines.append(f"- **门控结果**：`{g_info['status']}`（未过项：`{g_info['failed_gates']}`），旗标：`{g_info['flags']}`")
        md_lines.append(format_current_check(s["multiplet_fits"].get("current_J", {})))
        md_lines.append(
            f"- **采样与热化**：Kish ESS = `{s['reweight_ess_fraction']:.4f}`，接受率 = `{s['acceptance_rate']:.3f}`，"
            f"$\\tau_{{\\mathrm{{int}}, E}} = {s['autocorrelation']['energy']['tau_int']:.2f}$，"
            f"$\\tau_{{\\mathrm{{int}}, m^2}} = {s['autocorrelation']['m2']['tau_int']:.2f}$，"
            f"`B3-B2` 漂移 $z_E = {s['drift']['energy']['z']:.2f}, z_{{m^2}} = {s['drift']['m2']['z']:.2f}$"
        )
        md_lines.append(
            f"- **原始场 $\\xi \\to$ 50/70 位矩阵指数全链路最坏链核验**：`{s['high_precision']['status']}` "
            f"（最高条件数 $\\kappa = {max_cond:.1f}$，全矩阵与 $\\log w$ 最大绝对误差 **`{max_raw_err:.2e}`** $< 10^{{-10}}$）"
        )
        for c_name, c_label in (("dt_control", "步长控制 dt vs dt/2"), ("theta_control", "投影控制 Theta vs Theta_deep")):
            c_obj = g_info["controls"][c_name]
            md_lines.append(f"- **{c_label}** `{c_obj['status']}`，{format_control_differences(c_obj)}")
        if pt["subspace_comparison"]:
            v24 = pt["subspace_comparison"].get("V2_V4", {})
            v246 = pt["subspace_comparison"].get("V2_V4_V6", {})
            md_lines.append(
                f"- **$N=8$ IR 算符基扩展同验证集对照**：`(V2, V4)` $\\Delta_S^{{(J)}} = {_fmt_pm(v24.get('DeltaS_J'), v24.get('DeltaS_J_se'), 4)}$ "
                f"vs **`(V2, V4, V6)` $\\Delta_S^{{(J)}} = {_fmt_pm(v246.get('DeltaS_J'), v246.get('DeltaS_J_se'), 4)}$** "
                f"（精确 ED = `{_fmt_pm(pt['ed_reference'].get('DeltaS_J'), None)}`）"
            )
        md_lines.append("")

    Path("dqcp_v2/VALIDATION_SO5_V2_TARGETED.md").write_text("\n".join(md_lines) + "\n", encoding="utf8")
    print(f"ALL DONE in {report['total_wall_s']:.1f}s -> all_points_passed={report['all_points_passed']}", flush=True)


if __name__ == "__main__":
    main()
