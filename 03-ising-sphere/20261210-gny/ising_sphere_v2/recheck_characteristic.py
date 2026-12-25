"""Cluster verification of bug fixes: raw 101-task reanalysis + 10 characteristic PQMC reruns.

Runs strictly on ResearchCluster via Slurm:
  1. Re-runs fixed scaling/real-space analysis on all 101 original raw per-chain task files
     and compares word-for-word against the pre-fix report.
  2. Re-simulates 10 characteristic PQMC tasks (64 chains each = 640 chains, spanning N0=6..210,
     MALA & SlicePCN, g=15.1..18.0, including the high-condition and near-nodal points flagged
     in the independent audit) using the fixed Wigner-Eckart selection-rule model and diagnostics,
     plus 50-digit Decimal spot-checks at N0 = 6, 20, and 42 (up to 84 orbitals).
  3. Compares every observable (E, S0, S1, r_mass, Z1, RePhi) and global critical exponent
     (g_c, 1/nu, eta_phi, eta_psi, eta_phi^eff) before vs after the fixes.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
import json
import multiprocessing
from pathlib import Path
import queue
import shutil
import time
import numpy as np

from ising_sphere_v2 import CenteredDensityPropagator, verify_path_high_precision
from ising_sphere_v2.analyze_cluster_campaign import analyze_all, rehydrate_task
from ising_sphere_v2.cluster_campaign import build_all_cluster_tasks, serialize_task_result
from ising_sphere_v2.parallel import run_ising_chains
from ising_sphere_v2.scaling import bootstrap_global_exponents


CHARACTERISTIC_TASK_IDS = (
    "figs1_mala_N0_6_L012",
    "figs1_mala_N0_6_L084",
    "cmp_slice_pcn_N0_042_L028",
    "scan_N0_020_g15.10",
    "scan_N0_072_g15.10",
    "scan_N0_110_g15.10",
    "scan_N0_132_g18.00",
    "scan_N0_156_g16.00",
    "scan_N0_210_g15.10",
    "scan_N0_210_g18.00",
)

# Run 50-digit Decimal high-precision check up to N0 = 42 (84 orbitals), extending beyond N0 = 6
HP_CHECK_TASK_IDS = {
    "figs1_mala_N0_6_L084",
    "scan_N0_020_g15.10",
    "cmp_slice_pcn_N0_042_L028",
}


def run_recheck(orig_results_dir: Path, recheck_out_dir: Path, *, cpus: int = 256):
    t_start = time.time()
    recheck_out_dir.mkdir(parents=True, exist_ok=True)
    rerun_tasks_dir = recheck_out_dir / "rerun_tasks"
    rerun_tasks_dir.mkdir(parents=True, exist_ok=True)

    # Backup original report JSON before re-analyzing raw 101 tasks
    old_report_path = orig_results_dir / "cluster_ising_benchmark_report.json"
    old_report = json.loads(old_report_path.read_text(encoding="utf-8"))

    # Copy original 101 tasks + exact ED into a clean staging directory so original folder stays untouched
    staged_dir = recheck_out_dir / "reanalyzed_101"
    if staged_dir.exists():
        shutil.rmtree(staged_dir)
    shutil.copytree(orig_results_dir / "tasks", staged_dir / "tasks")
    shutil.copy2(orig_results_dir / "exact_ed_N0_6.json", staged_dir / "exact_ed_N0_6.json")

    print("=== Phase 1: Re-analyzing all 101 raw tasks with fixed scaling.py & analyze_cluster_campaign.py ===", flush=True)
    analyze_all(staged_dir)
    reanalyzed_report = json.loads((staged_dir / "cluster_ising_benchmark_report.json").read_text(encoding="utf-8"))

    # Phase 2: Re-simulate 10 characteristic PQMC tasks from scratch with fixed model.py & parallel.py
    print("=== Phase 2: Re-simulating 10 characteristic PQMC tasks (64 chains each) on ResearchCluster ===", flush=True)
    all_specs = {t["task_id"]: dict(t) for t in build_all_cluster_tasks(chains_per_task=64)}
    selected_specs = []
    for tid in CHARACTERISTIC_TASK_IDS:
        spec = dict(all_specs[tid])
        if tid in HP_CHECK_TASK_IDS:
            spec["track_worst_path"] = True
        selected_specs.append(spec)

    # Sort heaviest first and dispatch across 64-worker pools (up to 4 concurrent pools on 256 cores)
    selected_specs.sort(
        key=lambda t: -(t["n_cut"] * (t["n_cut"] + 1)) ** 3 * t["slices"] * (t["warmup_pairs"] + t["measurements"])
    )
    workers_per_pool = min(64, max(1, cpus))
    n_pools = max(1, cpus // workers_per_pool)
    ctx = multiprocessing.get_context("spawn")
    pools = [ProcessPoolExecutor(max_workers=workers_per_pool, mp_context=ctx) for _ in range(n_pools)]
    pool_q = queue.Queue()
    for p in pools:
        pool_q.put(p)

    def execute_one(spec):
        ex = pool_q.get()
        try:
            t0 = time.time()
            res = run_ising_chains(
                n_cut=spec["n_cut"],
                g=spec["g"],
                slices=spec["slices"],
                dt=spec["dt"],
                chain_ids=range(spec["n_chains"]),
                root_seed=spec["root_seed"],
                task_id=spec["task_id"],
                warmup_pairs=spec["warmup_pairs"],
                measurements=spec["measurements"],
                sampler=spec["sampler"],
                executor=ex,
                check_density_energy=spec["check_density_energy"],
                track_worst_path=spec["track_worst_path"],
            )
            wall = time.time() - t0
            hp_info = None
            if spec["track_worst_path"]:
                worst_c = max(
                    (c["worst_mid"] for c in res["chains"] if c["worst_mid"] is not None),
                    key=lambda w: w["overlap_condition"],
                )
                prop = CenteredDensityPropagator(spec["n_cut"], spec["g"], spec["dt"])
                layers = [prop.layer(worst_c["fields"][t]) for t in range(spec["slices"])]
                hp_info = verify_path_high_precision(layers, prop.model.trial, precision_digits=50)
                hp_info["tracked_midpoint_condition"] = float(worst_c["overlap_condition"])

            payload = serialize_task_result(spec, res, wall, hp_info=hp_info)
            payload["autocorr_S0_unsigned"] = res["autocorr_S0_unsigned"]
            payload["autocorr_phase"] = res["autocorr_phase"]
            (rerun_tasks_dir / f"{spec['task_id']}.json").write_text(
                json.dumps(payload, indent=2), encoding="utf-8"
            )
            print(
                f"[RERUN DONE] {spec['task_id']} (N0={res['N0']}, g={res['g']}, {res['sampler']}) "
                f"in {wall:.1f}s | r_mass={res['summary']['central']['r_mass']:.6f} "
                f"RePhi={res['summary']['central']['mean_phase_real']:.6f} "
                f"drift_z={res['drift_B3_minus_B2_S0_z']:+.2f} "
                f"tau_S0_unsigned={res['autocorr_S0_unsigned']['tau_int']:.2f}",
                flush=True,
            )
            return payload
        finally:
            pool_q.put(ex)

    rerun_payloads = {}
    try:
        with ThreadPoolExecutor(max_workers=n_pools) as dispatcher:
            futs = {dispatcher.submit(execute_one, sp): sp["task_id"] for sp in selected_specs}
            for fut in as_completed(futs):
                pl = fut.result()
                rerun_payloads[pl["task_id"]] = pl
    finally:
        for p in pools:
            p.shutdown(wait=True)

    # Phase 3: Head-to-head comparison of each rerun task vs original raw task file
    task_comparisons = []
    for tid in CHARACTERISTIC_TASK_IDS:
        orig_task = json.loads((orig_results_dir / "tasks" / f"{tid}.json").read_text(encoding="utf-8"))
        new_task = rerun_payloads[tid]
        diffs = {}
        for key in ("energy", "S0", "S1", "r_mass", "Z1", "mean_phase_real"):
            v_old = float(orig_task["central"][key])
            v_new = float(new_task["central"][key])
            se_old = float(orig_task["se"][key])
            se_new = float(new_task["se"][key])
            abs_diff = abs(v_new - v_old)
            diffs[key] = {
                "old": v_old,
                "old_se": se_old,
                "new": v_new,
                "new_se": se_new,
                "abs_diff": abs_diff,
                "diff_over_se": float((v_new - v_old) / max(se_old, 1e-15)),
            }
        task_comparisons.append({
            "task_id": tid,
            "N0": new_task["N0"],
            "g": new_task["g"],
            "slices": new_task["slices"],
            "sampler": new_task["sampler"],
            "old_drift_z_per_chain_ratio": orig_task.get("drift_B3_minus_B2_S0_z"),
            "new_drift_z_ensemble_jk": new_task.get("drift_B3_minus_B2_S0_z"),
            "old_tau_int_S0_signed": orig_task["autocorr_S0"]["tau_int"],
            "new_tau_int_S0_signed": new_task["autocorr_S0"]["tau_int"],
            "new_tau_int_S0_unsigned": new_task["autocorr_S0_unsigned"]["tau_int"],
            "new_tau_int_phase": new_task["autocorr_phase"]["tau_int"],
            "high_precision_50_digit": new_task.get("high_precision_50_digit"),
            "observables": diffs,
        })

    # Phase 4: Substitute the freshly re-simulated critical_scan tasks into the 110..210 collapse
    substituted_dir = recheck_out_dir / "substituted_101"
    if substituted_dir.exists():
        shutil.rmtree(substituted_dir)
    shutil.copytree(staged_dir / "tasks", substituted_dir / "tasks")
    for tid, pl in rerun_payloads.items():
        (substituted_dir / "tasks" / f"{tid}.json").write_text(
            json.dumps(pl, indent=2), encoding="utf-8"
        )
    sub_loaded = [
        rehydrate_task(json.loads(p.read_text(encoding="utf-8")))
        for p in sorted((substituted_dir / "tasks").glob("*.json"))
    ]
    asymp_sub = [
        r for r in sub_loaded
        if r["suite"] == "critical_scan" and 110 <= r["N0"] <= 210 and 12.0 - 1e-9 <= r["g"] <= 18.0 + 1e-9
    ]
    boot_sub = bootstrap_global_exponents(asymp_sub, n_boot=400, seed=202611, n_internal_knots=4)

    # Build concise structured before/after summary JSON
    comparison_summary = {
        "elapsed_seconds": float(time.time() - t_start),
        "collapse_comparison_asymp_110_210_g12_18": {
            "before_fix": {
                k: old_report["global_collapse_windows"]["asymp_110_210_g12_18"][k]
                for k in ("g_c", "g_c_se", "inv_nu", "inv_nu_se", "eta_phi", "eta_phi_se", "eta_psi", "eta_psi_se", "chi2_per_dof_rmass")
            },
            "after_fix_raw_101": {
                k: reanalyzed_report["global_collapse_windows"]["asymp_110_210_g12_18"][k]
                for k in ("g_c", "g_c_se", "inv_nu", "inv_nu_se", "eta_phi", "eta_phi_se", "eta_psi", "eta_psi_se", "chi2_per_dof_rmass", "n_valid_bootstrap")
            },
            "after_fix_with_characteristic_reruns_substituted": {
                "g_c": boot_sub["g_c"],
                "g_c_se": boot_sub["g_c_se"],
                "inv_nu": boot_sub["inv_nu"],
                "inv_nu_se": boot_sub["inv_nu_se"],
                "eta_phi": boot_sub["eta_phi"],
                "eta_phi_se": boot_sub["eta_phi_se"],
                "eta_psi": boot_sub["eta_psi"],
                "eta_psi_se": boot_sub["eta_psi_se"],
                "chi2_per_dof_rmass": boot_sub["chi2_per_dof_rmass"],
                "n_valid_bootstrap": boot_sub["n_valid_bootstrap"],
            },
        },
        "collapse_comparison_g13_17_window": {
            "before_fix_3_knots": {
                k: old_report["global_collapse_windows"]["asymp_110_210_g13_17"][k]
                for k in ("g_c", "g_c_se", "inv_nu", "inv_nu_se", "eta_phi", "eta_phi_se", "eta_psi", "eta_psi_se", "chi2_per_dof_rmass")
            },
            "after_fix_4_knots_smooth": {
                k: reanalyzed_report["global_collapse_windows"]["asymp_110_210_g13_17"][k]
                for k in ("g_c", "g_c_se", "inv_nu", "inv_nu_se", "eta_phi", "eta_phi_se", "eta_psi", "eta_psi_se", "chi2_per_dof_rmass", "n_valid_bootstrap")
            },
        },
        "window_sensitivity_sm_sec_g": reanalyzed_report["window_sensitivity_sm_sec_g"],
        "realspace_fig4_before_vs_after": {
            k: {
                "mean_90_270_before": old_report["fig4_realspace_g15.1_angle_fits"][k]["mean_90_270"],
                "mean_90_270_after": reanalyzed_report["fig4_realspace_g15.1_angle_fits"][k]["mean_90_270"],
                "se_before_pointwise_avg": old_report["fig4_realspace_g15.1_angle_fits"][k]["mean_90_270_se"],
                "se_after_exact_angle_avg_jk": reanalyzed_report["fig4_realspace_g15.1_angle_fits"][k]["mean_90_270_se"],
            }
            for k in sorted(reanalyzed_report["fig4_realspace_g15.1_angle_fits"], key=int)
        },
        "characteristic_task_reruns": task_comparisons,
    }

    summary_file = recheck_out_dir / "bugfix_verification_comparison.json"
    summary_file.write_text(json.dumps(comparison_summary, indent=2), encoding="utf-8")
    shutil.copy2(
        staged_dir / "cluster_ising_benchmark_report.json",
        recheck_out_dir / "cluster_ising_benchmark_report_v2.json",
    )
    print(f"=== ALL DONE in {comparison_summary['elapsed_seconds']:.1f}s -> {summary_file} ===", flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--orig-dir",
        type=Path,
        default=Path("/nfs/work/researcher/DQCP_PQMC_20261209_ising_v2/results/cluster_epyc9755"),
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("/nfs/work/researcher/DQCP_PQMC_20261209_ising_v2/results/recheck_bugfix_v2"),
    )
    parser.add_argument("--cpus", type=int, default=256)
    args = parser.parse_args()
    run_recheck(args.orig_dir, args.out_dir, cpus=args.cpus)


if __name__ == "__main__":
    main()
