"""Stage-1 SO(5) DQCP v2 cluster campaign: N=8 gate closure & N=12 same-g exact ED confrontation.

Executes four matched arms at every Stage-1 (N, g) point:
  1. `main`       : Gaussian hot start, dt = 0.04, deep physical Theta (Theta * E_phi >= 11.9, 2*T_ext*E_phi >= 11.0).
  2. `dt_half`    : Gaussian hot start, dt = 0.02, identical physical Theta (2x slices, lag_stride = 2).
  3. `theta_deep` : Gaussian hot start, dt = 0.04, 1.40x deeper physical Theta (Theta_deep * E_phi >= 16.7, g*Theta <= 18.6).
  4. `init_zeros` : Zero-field cold start, dt = 0.04, identical physical Theta (opposite-side thermalization proof).

Enforces long warmup (800-1200 sweeps), collective temporal zero-mode pCN + two-bridge importance sampling,
adaptive 106-bit Double-Double stabilization, extended IR pair basis `ir_auto`, SO(5) residual trial-breaking
anisotropy gate (`|A_rel| + 2*SE < 0.01`), paired B3-B1 & B3-B2 drift gates, and offline subspace ablation
`(V2, V4)` vs `(V2, V4, V6[, V8])` on identical validation checkpoints.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import time
import numpy as np

from . import correlators, model, propagator, report_turn5, sampler, so5_pqmc, validate_ed
from .run_targeted_validation import format_control_differences, format_current_check


# Provenanced exact ED benchmarks from DQCP_audit_Nle12_20261101 unified gscan_stfig5.csv & gscan_fig3.csv
# N=8  gscan_stfig5.csv sha256: 82897939744ad4fcb362e32d50fc925ccfae0834e4795812220ff58d611632df
# N=12 gscan_stfig5.csv sha256: a8de34f3fd7aa231cf1079e0a906db9da596d1c0094e1b1d1617ddb7e21591ab
STAGE1_EXACT_ED: dict[tuple[int, float], dict] = {
    (8, 0.8): {
        "source": "DQCP_audit_Nle12_20261101/N08/unified/gscan_stfig5+fig3",
        "stfig5_sha256": "82897939744ad4fcb362e32d50fc925ccfae0834e4795812220ff58d611632df",
        "E0": 13.354638567367,
        "m2": 1.01664897993564,
        "E_phi": 0.8961062538792,
        "E_dphi": 2.6783651879975015,
        "E_ddphi": 4.1935346308339,
        "E_J": 3.1833469363155995,
        "E_T": 2.2289841834223,
        "E_S": 4.520304755883201,
        "DeltaS_J": 2.83996990985532,
    },
    (8, 1.0): {
        "source": "DQCP_audit_Nle12_20261101/N08/unified/gscan_stfig5+fig3",
        "stfig5_sha256": "82897939744ad4fcb362e32d50fc925ccfae0834e4795812220ff58d611632df",
        "E0": 9.03439241529895,
        "m2": 0.997368208281287,
        "E_phi": 1.1322548108317498,
        "E_dphi": 3.1549572107136505,
        "E_ddphi": 4.78878552485685,
        "E_J": 3.75411975623995,
        "E_T": 2.827392955086051,
        "E_S": 5.43310549013875,
        "DeltaS_J": 2.89447638483459,
    },
    (8, 1.2): {
        "source": "DQCP_audit_Nle12_20261101/N08/unified/gscan_stfig5+fig3",
        "stfig5_sha256": "82897939744ad4fcb362e32d50fc925ccfae0834e4795812220ff58d611632df",
        "E0": 4.70197589766245,
        "m2": 0.983212967351966,
        "E_phi": 1.3674124828124201,
        "E_dphi": 3.6333571815297105,
        "E_ddphi": 5.38678035912125,
        "E_J": 4.320697902833629,
        "E_T": 3.4267935727276893,
        "E_S": 6.35509767852815,
        "DeltaS_J": 2.94169961494429,
    },
    (12, 0.8): {
        "source": "DQCP_audit_Nle12_20261101/N12/unified/gscan_stfig5+fig3",
        "stfig5_sha256": "a8de34f3fd7aa231cf1079e0a906db9da596d1c0094e1b1d1617ddb7e21591ab",
        "E0": 21.0688358522366,
        "m2": 0.812231740837286,
        "E_phi": 0.7227101535791007,
        "E_dphi": 2.212048341066801,
        "E_ddphi": 3.546008067388801,
        "E_J": 2.631151724242301,
        "E_T": 1.7925997708723003,
        "E_S": 3.624128161174802,
        "DeltaS_J": 2.75478462741899,
    },
    (12, 1.0): {
        "source": "DQCP_audit_Nle12_20261101/N12/unified/gscan_stfig5+fig3",
        "stfig5_sha256": "a8de34f3fd7aa231cf1079e0a906db9da596d1c0094e1b1d1617ddb7e21591ab",
        "E0": 14.5515437993254,
        "m2": 0.788797590385377,
        "E_phi": 0.9180854068228008,
        "E_dphi": 2.623359988335201,
        "E_ddphi": 4.0950269914222,
        "E_J": 3.1206551289697995,
        "E_T": 2.286573011004302,
        "E_S": 4.3896325185697,
        "DeltaS_J": 2.81327627511268,
    },
    (12, 1.2): {
        "source": "DQCP_audit_Nle12_20261101/N12/unified/gscan_stfig5+fig3",
        "stfig5_sha256": "a8de34f3fd7aa231cf1079e0a906db9da596d1c0094e1b1d1617ddb7e21591ab",
        "E0": 8.01361223483996,
        "m2": 0.772022245360625,
        "E_phi": 1.1121794532677303,
        "E_dphi": 3.0360045465301404,
        "E_ddphi": 4.646760085034542,
        "E_J": 3.604682247831441,
        "E_T": 2.7807222891455403,
        "E_S": 5.1641755339570405,
        "DeltaS_J": 2.86525978097723,
    },
}


STAGE1_SPECS: dict[str, dict] = {
    "N8_g1.0": {
        "point_id": "N8_g1.0",
        "N": 8,
        "g": 1.0,
        "dt": 0.04,
        "pilot_ej": 3.75,
        "pilot_ephi": 1.13,
        "theta_deep_factor": 1.40,
        "x_max": 1.35,
        "extra_x": 0.15,
        "n_anchors": 4,
        "train_x": (0.10, 0.20),
        "fit_x": (0.28, 0.86),
        "j_fit_x": (0.42, 1.15),
        "chains_main": 512,
        "chains_ctrl": 256,
        "warmup_main": 800,
        "warmup_dt_half": 1000,
        "warmup_ctrl": 800,
        "block_length": 120,
        "measure_every": 2,
        "batch_chains": 256,
        "seed_base": 2026121100,
    },
    "N12_g0.8": {
        "point_id": "N12_g0.8",
        "N": 12,
        "g": 0.8,
        "dt": 0.04,
        "pilot_ej": 2.63,
        "pilot_ephi": 0.72,
        "theta_deep_factor": 1.40,
        "x_max": 1.35,
        "extra_x": 0.15,
        "n_anchors": 4,
        "train_x": (0.10, 0.20),
        "fit_x": (0.28, 0.86),
        "j_fit_x": (0.42, 1.15),
        "chains_main": 512,
        "chains_ctrl": 256,
        "warmup_main": 1000,
        "warmup_dt_half": 1200,
        "warmup_ctrl": 1000,
        "block_length": 120,
        "measure_every": 2,
        "batch_chains": 256,
        "seed_base": 2026121200,
    },
    "N12_g1.0": {
        "point_id": "N12_g1.0",
        "N": 12,
        "g": 1.0,
        "dt": 0.04,
        "pilot_ej": 3.12,
        "pilot_ephi": 0.92,
        "theta_deep_factor": 1.40,
        "x_max": 1.35,
        "extra_x": 0.15,
        "n_anchors": 4,
        "train_x": (0.10, 0.20),
        "fit_x": (0.28, 0.86),
        "j_fit_x": (0.42, 1.15),
        "chains_main": 512,
        "chains_ctrl": 256,
        "warmup_main": 1000,
        "warmup_dt_half": 1200,
        "warmup_ctrl": 1000,
        "block_length": 120,
        "measure_every": 2,
        "batch_chains": 256,
        "seed_base": 2026121300,
    },
    "N12_g1.2": {
        "point_id": "N12_g1.2",
        "N": 12,
        "g": 1.2,
        "dt": 0.04,
        "pilot_ej": 3.60,
        "pilot_ephi": 1.11,
        "theta_deep_factor": 1.40,
        "x_max": 1.35,
        "extra_x": 0.15,
        "n_anchors": 4,
        "train_x": (0.10, 0.20),
        "fit_x": (0.28, 0.86),
        "j_fit_x": (0.42, 1.15),
        "chains_main": 512,
        "chains_ctrl": 256,
        "warmup_main": 1000,
        "warmup_dt_half": 1200,
        "warmup_ctrl": 1000,
        "block_length": 120,
        "measure_every": 2,
        "batch_chains": 256,
        "seed_base": 2026121400,
    },
}


def warmup_numba_jit(*, layer_backend=None, sampler_backend=None, measurement_backend=None) -> None:
    """Exercise the selected kernels and JIT-compile DD before spawning workers."""
    t0 = time.perf_counter()
    p = propagator.make_propagator("quadrature_strang2", 4, 1.0, 0.04, backend=layer_backend)
    s = sampler.SlicePCNSampler(p, 12, 1, "jit_warmup", (0,), step=0.35, warmup=1,
                                collective_step=0.25, sampler_backend=sampler_backend)
    s.sweep()
    correlators.measure_spin_all(s.layers, ((2, 6), (6, 10)), 1.0, relatives=(0, 2),
                                 measurement_backend=measurement_backend)
    # Also trigger 106-bit Double-Double JIT kernels
    from . import _dd_linalg
    trial0 = model.trial_frames(4)[0]
    _dd_linalg.refine_unequal_greens_dd_single(s.layers[:, 0], trial0, ((2, 6),))
    print(f"[warmup_numba_jit] warmed selected kernels in {time.perf_counter() - t0:.2f}s", flush=True)


def build_point_plans(sp: dict) -> dict[str, dict]:
    """Construct matched main, dt_half, 1.4x theta_deep, and init_zeros plans for one (N, g) point."""
    n = int(sp["N"])
    g = float(sp["g"])
    dt = float(sp["dt"])
    common = dict(
        pilot_ej=sp["pilot_ej"],
        pilot_ephi=sp["pilot_ephi"],
        x_max=sp["x_max"],
        extra_x=sp["extra_x"],
        n_anchors=sp["n_anchors"],
        train_x=tuple(sp["train_x"]),
        fit_x=tuple(sp["fit_x"]),
        j_fit_x=tuple(sp["j_fit_x"]),
        relatives="ir_auto",
    )
    plan_main = so5_pqmc.plan_so5_point(n, g, dt=dt, lag_stride=1, **common)
    plan_half = so5_pqmc.plan_so5_point(
        n, g, dt=0.5 * dt, target_theta=plan_main["theta"], lag_stride=2, **common
    )
    deep_slices = int(round(sp["theta_deep_factor"] * plan_main["slices"] / 2.0)) * 2
    theta_deep = round(deep_slices * dt, 10)
    plan_deep = so5_pqmc.plan_so5_point(
        n, g, dt=dt, target_theta=theta_deep, lag_stride=1, **common
    )
    return {
        "main": plan_main,
        "dt_half": plan_half,
        "theta_deep": plan_deep,
        "init_zeros": plan_main,
    }


def _load_ed_ref(n: int, g: float, theta: float) -> dict:
    key = (int(n), round(float(g), 4))
    if key in STAGE1_EXACT_ED:
        return dict(STAGE1_EXACT_ED[key])
    if n <= 5:
        eg = report_turn5.exact_gaps(n, g)
        eq = validate_ed.exact_equal_time(n, g, theta, lmax=min(2, n - 1))
        es = eg["S"]["gap"]
        ej = eg["J"]["gap"]
        return {
            "source": "internal_exact_ed",
            "E0": float(eq["energy"]),
            "m2": float(eq["m2"]),
            "E_phi": float(eg["phi"]["gap"]),
            "E_J": float(ej),
            "E_T": float(eg["T"]["gap"]),
            "E_S": float(es),
            "DeltaS_J": float(2.0 * es / ej),
        }
    return {"source": "UNAVAILABLE"}


def _subspace_ablation(merged: dict, plan: dict) -> dict:
    """Offline comparison of short-range (V2, V4) vs extended IR subspaces on identical checkpoints."""
    rels = tuple(plan["relatives"])
    ir_full = tuple(k for k in rels if k >= 2)
    candidates = [("V2_V4", (2, 4))]
    if (2, 4, 6) != ir_full and set((2, 4, 6)).issubset(rels):
        candidates.append(("V2_V4_V6", (2, 4, 6)))
    if len(ir_full) > 2:
        candidates.append(("_".join(f"V{k}" for k in ir_full), ir_full))
    out = {}
    for label, target in candidates:
        if not set(target).issubset(rels):
            continue
        mod_plan = dict(plan)
        mod_plan["primary_ir_indices"] = [rels.index(k) for k in target]
        mod_plan["primary_ir_relatives"] = list(target)
        s = so5_pqmc.analyze_so5_point(merged, mod_plan, spotcheck_raw_fields=False)
        ps = dict(s["primary_singlet"])
        out[label] = ps
    return out


def run_point(
    point_id: str,
    *,
    out_dir: Path,
    processes: int,
    smoke: bool = False,
    layer_backend: str | None = None,
    sampler_backend: str | None = None,
    measurement_backend: str | None = None,
) -> dict:
    if point_id not in STAGE1_SPECS:
        raise ValueError(f"unknown Stage-1 point_id {point_id!r}; expected one of {sorted(STAGE1_SPECS)}")
    sp = dict(STAGE1_SPECS[point_id])
    if smoke:
        sp["chains_main"] = 16
        sp["chains_ctrl"] = 16
        sp["warmup_main"] = 6
        sp["warmup_dt_half"] = 6
        sp["warmup_ctrl"] = 6
        sp["block_length"] = 4
        sp["measure_every"] = 1
        sp["batch_chains"] = 16

    plans = build_point_plans(sp)
    pt_dir = out_dir / "points" / point_id
    pt_dir.mkdir(parents=True, exist_ok=True)

    arms_cfg = (
        ("main", plans["main"], sp["chains_main"], sp["warmup_main"], "gaussian", sp["seed_base"] + 1),
        ("init_zeros", plans["init_zeros"], sp["chains_ctrl"], sp["warmup_ctrl"], "zeros", sp["seed_base"] + 4),
        ("theta_deep", plans["theta_deep"], sp["chains_ctrl"], sp["warmup_ctrl"], "gaussian", sp["seed_base"] + 3),
        ("dt_half", plans["dt_half"], sp["chains_ctrl"], sp["warmup_dt_half"], "gaussian", sp["seed_base"] + 2),
    )

    docs = {}
    t_point = time.perf_counter()
    for arm_name, plan_arm, n_chains, w_sweeps, init_m, seed_arm in arms_cfg:
        t0 = time.perf_counter()
        print(
            f"[{point_id} :: {arm_name}] starting chains={n_chains} warmup={w_sweeps} "
            f"blocks=3x{sp['block_length']}x{sp['measure_every']} dt={plan_arm['dt']} "
            f"slices={plan_arm['slices']} theta={plan_arm['theta']:.2f} init={init_m} procs={processes}",
            flush=True,
        )
        docs[arm_name] = so5_pqmc.run_resumable_point(
            plan_arm,
            n_chains=n_chains,
            warmup=w_sweeps,
            block_length=sp["block_length"],
            measure_every=sp["measure_every"],
            init_mode=init_m,
            output_json=pt_dir / f"{point_id}_{arm_name}.json",
            root_seed=seed_arm,
            task_id=f"stage1_{point_id}_{arm_name}" + ("_smoke" if smoke else ""),
            propagator_kwargs=None if layer_backend is None else {"backend": layer_backend},
            sampler_backend=sampler_backend,
            measurement_backend=measurement_backend,
            processes=processes,
            batch_chains=min(n_chains, sp["batch_chains"]),
            spotcheck_raw_fields=(not smoke) and (arm_name == "main"),
        )
        print(f"[{point_id} :: {arm_name}] finished in {time.perf_counter() - t0:.1f}s", flush=True)

    ed_ref = _load_ed_ref(sp["N"], sp["g"], plans["main"]["theta"])
    gates = so5_pqmc.evaluate_point_gates(
        docs["main"]["summary"],
        dt_control_summary=docs["dt_half"]["summary"],
        theta_control_summary=docs["theta_deep"]["summary"],
        thermal_control_summary=docs["init_zeros"]["summary"],
        require_thermal_control=True,
        ed_reference=ed_ref if ed_ref.get("source") != "UNAVAILABLE" else None,
    )
    merged_main = so5_pqmc.load_verified_checkpoints(docs["main"])
    ablation = _subspace_ablation(merged_main, plans["main"])

    point_bundle = {
        "schema": "dqcp-v2-stage1-point-v1",
        "point_id": point_id,
        "smoke": bool(smoke),
        "N": sp["N"],
        "g": sp["g"],
        "wall_s": float(time.perf_counter() - t_point),
        "ed_reference": ed_ref,
        "gates": gates,
        "subspace_ablation": ablation,
        "geometry": {
            arm: {
                "dt": plans[arm]["dt"],
                "slices": plans[arm]["slices"],
                "theta": plans[arm]["theta"],
                "exterior_time": plans[arm]["exterior_time"],
                "theta_times_ephi": plans[arm]["theta_times_ephi"],
                "two_ext_times_ephi": plans[arm]["two_ext_times_ephi"],
                "g_theta": plans[arm]["g_theta"],
                "relatives": plans[arm]["relatives"],
                "singlet_fit_window": plans[arm]["singlet_fit_window"],
                "multiplet_fit_window": plans[arm]["multiplet_fit_window"],
                "current_fit_window": plans[arm]["current_fit_window"],
            }
            for arm in ("main", "dt_half", "theta_deep", "init_zeros")
        },
        "manifests": {arm: str(pt_dir / f"{point_id}_{arm}.json") for arm in docs},
        "summaries": {arm: docs[arm]["summary"] for arm in docs},
    }
    bundle_path = pt_dir / f"{point_id}_bundle.json"
    tmp = bundle_path.with_name(bundle_path.name + ".tmp")
    tmp.write_text(
        json.dumps(so5_pqmc._to_jsonable(point_bundle), indent=2, ensure_ascii=False, allow_nan=False) + "\n",
        encoding="utf8",
    )
    tmp.replace(bundle_path)
    print(
        f"[{point_id}] COMPLETE status={gates['status']} failed={gates['failed_gates']} wall={point_bundle['wall_s']:.1f}s",
        flush=True,
    )
    return point_bundle


def _fmt_pm(val, se, digits=4) -> str:
    if val is None:
        return "—"
    if se is None:
        return f"{val:.{digits}f}"
    return f"{val:.{digits}f} ± {se:.{digits}f}"


def aggregate_stage1_report(out_dir: Path, point_ids: tuple[str, ...] = tuple(STAGE1_SPECS)) -> dict:
    """Aggregate completed Stage-1 point bundles into unified JSON and Markdown reports."""
    points = {}
    missing = []
    for pid in point_ids:
        bpath = out_dir / "points" / pid / f"{pid}_bundle.json"
        if not bpath.exists():
            missing.append(pid)
            continue
        rec = json.loads(bpath.read_text(encoding="utf8"))
        summaries = rec["summaries"]
        ed = rec["ed_reference"]
        rec["gates"] = so5_pqmc.evaluate_point_gates(
            summaries["main"], dt_control_summary=summaries.get("dt_half"),
            theta_control_summary=summaries.get("theta_deep"), thermal_control_summary=summaries.get("init_zeros"),
            require_thermal_control=True, ed_reference=ed if ed.get("source") != "UNAVAILABLE" else None,
        )
        points[pid] = rec

    all_present = len(missing) == 0
    all_passed = all_present and all(points[pid]["gates"]["status"] == "PASS" for pid in point_ids)
    report = {
        "schema": "dqcp-v2-stage1-campaign-report-v1",
        "status": "PASS" if all_passed else ("INCOMPLETE_MISSING_POINTS" if not all_present else "UNRESOLVED_REQUIRED_GATES"),
        "missing_points": missing,
        "all_points_passed": bool(all_passed),
        "points": points,
    }

    rep_dir = out_dir / "reports"
    rep_dir.mkdir(parents=True, exist_ok=True)
    json_path = rep_dir / "stage1_ed_closure_report.json"
    md_path = rep_dir / "STAGE1_ED_CLOSURE_REPORT.md"
    json_path.write_text(
        json.dumps(so5_pqmc._to_jsonable(report), indent=2, ensure_ascii=False, allow_nan=False) + "\n",
        encoding="utf8",
    )

    lines = [
        "# SO(5) DQCP v2 第一批集群测试报告（`N = 8` 门控闭环 + `N = 12` 同耦合精确 ED 对照）",
        "",
        f"- **总门控状态**：`{report['status']}`（缺失点位：`{missing}`）",
        "- **四臂对照设计**：`main`（高斯热启动，`dt = 0.04`）、`dt_half`（`dt = 0.02` 同 `Θ`）、`theta_deep`（`1.40× Θ`）、`init_zeros`（零场冷启动热化对照）",
        "",
        "## 1. 主运行与精确 ED 逐项对照",
        "",
        "| 点位 | $\\Theta_{\\mathrm{main}} / \\Theta_{\\mathrm{deep}}$ | $\\Theta E_\\phi$ | $A_{\\mathrm{rel}}$ | $E_0$ (PQMC / ED) | $m^2$ (PQMC / ED) | $E_\\phi$ (PQMC / ED) | $E_J$ (PQMC / ED) | $E_T$ (PQMC / ED) | $E_S$ (PQMC / ED) | $\\Delta_S^{(J)}$ (PQMC / ED) | 状态 |",
        "|---|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for pid in point_ids:
        if pid not in points:
            lines.append(f"| **{pid}** | — | — | — | — | — | — | — | — | — | — | `MISSING` |")
            continue
        rec = points[pid]
        ms = rec["summaries"]["main"]
        ed = rec["ed_reference"]
        gm = rec["geometry"]["main"]
        gd = rec["geometry"]["theta_deep"]
        eq = ms["equal_time"]
        mf = ms["multiplet_fits"]
        ps = ms["primary_singlet"]
        j_fit = mf.get("current_J", {}) if rec["gates"]["flags"]["current_window_plateau"] else {}
        aniso = ms.get("so5_anisotropy", {})
        lines.append(
            f"| **{pid}** | `{gm['theta']:.2f} / {gd['theta']:.2f}` | `{gm['theta_times_ephi']:.2f}` | "
            f"`{_fmt_pm(aniso.get('A_rel'), aniso.get('se'), 4)}` | "
            f"`{_fmt_pm(eq['energy']['value'], eq['energy']['se'], 3)}` / `{_fmt_pm(ed.get('E0'), None, 3)}` | "
            f"`{_fmt_pm(eq['m2']['value'], eq['m2']['se'], 4)}` / `{_fmt_pm(ed.get('m2'), None, 4)}` | "
            f"`{_fmt_pm(mf.get('phi_perp', {}).get('value'), mf.get('phi_perp', {}).get('se'), 3)}` / `{_fmt_pm(ed.get('E_phi'), None, 3)}` | "
            f"`{_fmt_pm(j_fit.get('value'), j_fit.get('se'), 3)}` / `{_fmt_pm(ed.get('E_J'), None, 3)}` | "
            f"`{_fmt_pm(mf.get('tensor_T', {}).get('value'), mf.get('tensor_T', {}).get('se'), 3)}` / `{_fmt_pm(ed.get('E_T'), None, 3)}` | "
            f"**`{_fmt_pm(ps.get('E_S'), ps.get('se'), 3)}`** / **`{_fmt_pm(ed.get('E_S'), None, 3)}`** | "
            f"**`{_fmt_pm(ps.get('DeltaS_J') if j_fit else None, ps.get('DeltaS_J_se'), 3)}`** / **`{_fmt_pm(ed.get('DeltaS_J'), None, 4)}`** | "
            f"`{rec['gates']['status']}` |"
        )

    lines.extend(["", "## 2. 各点位热化、投影深度、步长控制与算符基消融明细", ""])
    for pid in point_ids:
        if pid not in points:
            continue
        rec = points[pid]
        ms = rec["summaries"]["main"]
        gt = rec["gates"]
        lines.append(f"### `{pid}` (`N = {rec['N']}, g = {rec['g']}`)")
        lines.append(f"- **门控结果**：`{gt['status']}`（未过项：`{gt['failed_gates']}`）")
        lines.append(format_current_check(ms["multiplet_fits"].get("current_J", {})))
        lines.append(
            f"- **热化与混合**：Kish ESS = `{ms['reweight_ess_fraction']:.4f}`，接受率 = `{ms['acceptance_rate']:.3f}`，"
            f"$\\tau_{{\\mathrm{{int}}, E}} = {ms['autocorrelation']['energy']['tau_int']:.2f}$，"
            f"$\\tau_{{\\mathrm{{int}}, m^2}} = {ms['autocorrelation']['m2']['tau_int']:.2f}$，"
            f"`B3-B2` $z_E = {ms['drift']['energy']['z']:.2f}, z_{{m^2}} = {ms['drift']['m2']['z']:.2f}$，"
            f"`B3-B1` $z_E = {ms['drift']['energy']['z_B3_B1']:.2f}, z_{{m^2}} = {ms['drift']['m2']['z_B3_B1']:.2f}$"
        )
        for cname, label in (
            ("dt_control", "步长控制 dt vs dt/2"),
            ("theta_control", "投影控制 Theta vs 1.4x Theta_deep"),
            ("thermal_control", "冷热启动控制 Gaussian vs Zeros"),
        ):
            c = gt["controls"].get(cname, {})
            lines.append(f"- **{label}** `{c.get('status')}`，{format_control_differences(c)}")
        ab = rec.get("subspace_ablation", {})
        if ab and gt["flags"]["current_window_plateau"]:
            ab_str = " vs ".join(
                f"`{k}`: `{_fmt_pm(v.get('DeltaS_J'), v.get('DeltaS_J_se'), 4)}`" for k, v in ab.items()
            )
            lines.append(f"- **同验证集 IR 算符基消融**：{ab_str}（ED = `{_fmt_pm(rec['ed_reference'].get('DeltaS_J'), None)}`）")
        lines.append("")

    md_path.write_text("\n".join(lines) + "\n", encoding="utf8")
    print(f"[aggregate_stage1_report] wrote {json_path} and {md_path} (status={report['status']})", flush=True)
    return report


def main() -> None:  # pragma: no cover
    ap = argparse.ArgumentParser(description="Stage-1 SO(5) DQCP v2 cluster campaign runner")
    ap.add_argument("--mode", choices=("warmup-jit", "run-point", "aggregate", "print-plan"), required=True)
    ap.add_argument("--point-id", choices=tuple(STAGE1_SPECS), default=None)
    ap.add_argument("--out-dir", type=Path, default=Path("results/stage1_ed_closure_20261211"))
    ap.add_argument("--processes", type=int, default=max(1, os.cpu_count() or 1))
    ap.add_argument("--smoke", action="store_true")
    so5_pqmc._add_backend_arguments(ap)
    args = ap.parse_args()
    backends = dict(layer_backend=args.layer_backend, sampler_backend=args.sampler_backend,
                    measurement_backend=args.measurement_backend)

    if args.mode == "warmup-jit":
        warmup_numba_jit(**backends)
    elif args.mode == "print-plan":
        out = {}
        for pid, sp in STAGE1_SPECS.items():
            plans = build_point_plans(sp)
            out[pid] = {
                arm: {k: plans[arm][k] for k in ("dt", "slices", "theta", "exterior_time", "theta_times_ephi", "two_ext_times_ephi", "g_theta", "relatives", "singlet_fit_window")}
                for arm in plans
            }
        print(json.dumps(out, indent=2))
    elif args.mode == "run-point":
        if not args.point_id:
            raise SystemExit("--point-id is required for --mode run-point")
        run_point(args.point_id, out_dir=args.out_dir, processes=args.processes, smoke=args.smoke, **backends)
    elif args.mode == "aggregate":
        aggregate_stage1_report(args.out_dir)


if __name__ == "__main__":
    main()
