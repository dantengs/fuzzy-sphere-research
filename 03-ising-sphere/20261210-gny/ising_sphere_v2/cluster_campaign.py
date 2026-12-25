"""Multi-node EPYC9755 cluster campaign runner for arXiv:2611.37075 validation.

Shards all tasks deterministically across `--num-shards` Slurm nodes, running
`node_cores // chains_per_task` concurrent worker pools per node and writing each
completed task atomically to `<out_dir>/tasks/<task_id>.json`.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
import json
import multiprocessing
import os
from pathlib import Path
import queue
import time
import numpy as np

from ising_sphere_v2 import CenteredDensityPropagator, ed, verify_path_high_precision
from ising_sphere_v2.parallel import default_slices_for_tproj, run_ising_chains


def build_all_cluster_tasks(*, chains_per_task=64):
    """Build complete task manifest covering Fig. S1, Fig. S2, Figs. 1-4, Table I, and MALA vs SlicePCN."""
    tasks = []

    # 1. Suite A1: Paper Fig. S1 (N_0 = 6, g = 15.1, t_proj = 0.6) across all 7 time steps
    r_n2 = float(np.sqrt(6.0 / 2.0))
    theta_n2 = 0.6 * r_n2
    for slices in (4, 6, 12, 22, 42, 84, 168):
        dt = theta_n2 / slices
        meas = 800 if slices <= 84 else 600
        tasks.append({
            "suite": "fig_s1_dt_scan",
            "task_id": f"figs1_mala_N0_6_L{slices:03d}",
            "n_cut": 2,
            "g": 15.1,
            "slices": slices,
            "dt": dt,
            "sampler": "mala",
            "n_chains": chains_per_task,
            "warmup_pairs": 150,
            "measurements": meas,
            "root_seed": 20261127 + slices,
            "check_density_energy": (slices in (4, 12, 42)),
            "track_worst_path": (slices in (12, 84, 168)),
        })

    # 2. Suite A2: Head-to-head MALA vs dqcp_v2-style SlicePCN across N_0 = 6, 20, 42, 72, 110 at g = 15.1
    cmp_specs = [
        (2, 12, 120, 500),
        (2, 84, 120, 400),
        (4, None, 80, 300),   # N_0 = 20
        (6, None, 70, 220),   # N_0 = 42
        (8, None, 60, 150),   # N_0 = 72
        (10, None, 45, 100),  # N_0 = 110
    ]
    for n_cut, sl_ov, warm, meas in cmp_specs:
        sl_def, dt_def, _, r_rad = default_slices_for_tproj(n_cut, t_proj=0.6, max_dt=0.1)
        sl = sl_def if sl_ov is None else sl_ov
        dt = (0.6 * r_rad) / sl
        n0 = n_cut * (n_cut + 1)
        for samp_idx, samp in enumerate(("mala", "slice_pcn")):
            tasks.append({
                "suite": "sampler_comparison",
                "task_id": f"cmp_{samp}_N0_{n0:03d}_L{sl:03d}",
                "n_cut": n_cut,
                "g": 15.1,
                "slices": sl,
                "dt": dt,
                "sampler": samp,
                "n_chains": chains_per_task,
                "warmup_pairs": warm,
                "measurements": meas,
                "root_seed": 20261200 + n_cut * 20 + samp_idx * 7 + sl,
                "check_density_energy": (n_cut <= 4),
                "track_worst_path": False,
            })

    # 3. Suite B: Small/medium spheres N_0 = 20, 30, 42, 56, 72, 90
    #    - At g = 15.1: completes the exact 10-radius set of Paper Fig. 4
    #      (N_0 = 20, 42, 56, 72, 90, 110, 132, 156, 182, 210)!
    #    - At g = 12.0, 14.0, 15.1, 16.0, 18.0: maps Re(Phi) across sizes [Fig. S2] and crossing drift!
    small_med_budgets = {
        4: (70, 240, (12.0, 15.1, 18.0)),                    # N_0 = 20 (in Fig. 4 & Fig. S2)
        5: (65, 200, (12.0, 15.1, 18.0)),                    # N_0 = 30 (in Fig. S2)
        6: (60, 180, (12.0, 14.0, 15.1, 16.0, 18.0)),        # N_0 = 42 (in Fig. 4 & Fig. S2)
        7: (55, 150, (12.0, 14.0, 15.1, 16.0, 18.0)),        # N_0 = 56 (in Fig. 4 & Fig. S2)
        8: (50, 125, (12.0, 14.0, 14.5, 15.0, 15.1, 15.5, 16.0, 18.0)),  # N_0 = 72
        9: (45, 105, (12.0, 14.0, 14.5, 15.0, 15.1, 15.5, 16.0, 18.0)),  # N_0 = 90
    }
    for n_cut, (warm, meas, g_list) in small_med_budgets.items():
        sl, dt, _, _ = default_slices_for_tproj(n_cut, t_proj=0.6, max_dt=0.1)
        n0 = n_cut * (n_cut + 1)
        for g_val in g_list:
            tasks.append({
                "suite": "critical_scan",
                "task_id": f"scan_N0_{n0:03d}_g{g_val:05.2f}",
                "n_cut": n_cut,
                "g": g_val,
                "slices": sl,
                "dt": dt,
                "sampler": "mala",
                "n_chains": chains_per_task,
                "warmup_pairs": warm,
                "measurements": meas,
                "root_seed": 20270000 + n_cut * 1000 + int(round(g_val * 100)),
                "check_density_energy": False,
                "track_worst_path": False,
            })

    # 4. Suite C: Asymptotic scaling window of Paper Figs. 1, 2, 3, 4, Fig. S2 & Table I:
    #    N_0 = 110, 132, 156, 182, 210 across g in [12, 18]!
    asymp_couplings = (12.0, 13.0, 14.0, 14.5, 15.0, 15.1, 15.5, 16.0, 17.0, 18.0)
    asymp_budgets = {
        10: (40, 90),   # N_0 = 110 (5,760 samples)
        11: (35, 75),   # N_0 = 132 (4,800 samples)
        12: (32, 64),   # N_0 = 156 (4,096 samples)
        13: (28, 52),   # N_0 = 182 (3,328 samples)
        14: (25, 44),   # N_0 = 210 (2,816 samples; 2N_0 = 420 orbitals!)
    }
    for n_cut, (warm, meas) in asymp_budgets.items():
        sl, dt, _, _ = default_slices_for_tproj(n_cut, t_proj=0.6, max_dt=0.1)
        n0 = n_cut * (n_cut + 1)
        for g_val in asymp_couplings:
            tasks.append({
                "suite": "critical_scan",
                "task_id": f"scan_N0_{n0:03d}_g{g_val:05.2f}",
                "n_cut": n_cut,
                "g": g_val,
                "slices": sl,
                "dt": dt,
                "sampler": "mala",
                "n_chains": chains_per_task,
                "warmup_pairs": warm,
                "measurements": meas,
                "root_seed": 20280000 + n_cut * 1000 + int(round(g_val * 100)),
                "check_density_energy": False,
                "track_worst_path": False,
            })

    # Sort descending by estimated FLOP cost so heavy tasks start immediately across all shards
    def est_cost(t):
        n0 = t["n_cut"] * (t["n_cut"] + 1)
        return (n0 ** 3) * t["slices"] * (t["warmup_pairs"] + t["measurements"])

    tasks.sort(key=lambda t: (-est_cost(t), t["task_id"]))
    return tasks


def serialize_task_result(spec, res, wall_sec, hp_info=None):
    c = res["summary"]["central"]
    se = res["summary"]["se"]
    return {
        "suite": spec["suite"],
        "task_id": spec["task_id"],
        "n_cut": res["n_cut"],
        "N0": res["N0"],
        "R": res["R"],
        "g": res["g"],
        "slices": res["slices"],
        "dt": res["dt"],
        "Theta": res["Theta"],
        "t_proj": res["t_proj"],
        "sampler": res["sampler"],
        "n_chains": spec["n_chains"],
        "warmup_pairs": res["warmup_pairs"],
        "measurements_per_chain": res["measurements_per_chain"],
        "wall_sec": float(wall_sec),
        "mean_accept": res["mean_accept"],
        "mean_final_step": res["mean_final_step"],
        "max_condition": res["max_condition"],
        "max_qr_residual": res["max_qr_residual"],
        "max_fierz_diff": res["max_fierz_diff"],
        "autocorr_S0": res["autocorr_S0"],
        "autocorr_energy": res["autocorr_energy"],
        "drift_B3_minus_B2_S0_z": res["drift_B3_minus_B2_S0_z"],
        "high_precision_50_digit": hp_info,
        "central": {
            k: (v.tolist() if isinstance(v, np.ndarray) else v)
            for k, v in c.items()
        },
        "se": {
            k: (v.tolist() if isinstance(v, np.ndarray) else v)
            for k, v in se.items()
        },
        "chain_sums": [
            {
                "chain_id": ch["chain_id"],
                "count": ch["count"],
                "phase_re": float(ch["phase_sum"].real),
                "phase_im": float(ch["phase_sum"].imag),
                "energy_re": float(ch["energy_sum"].real),
                "energy_im": float(ch["energy_sum"].imag),
                "S_ell_re": ch["S_ell_sum"].real.tolist(),
                "S_ell_im": ch["S_ell_sum"].imag.tolist(),
                "Z_k_re": ch["Z_k_sum"].real.tolist(),
                "Z_k_im": ch["Z_k_sum"].imag.tolist(),
            }
            for ch in res["chains"]
        ],
    }


def atomic_write_json(path: Path, payload: dict):
    tmp = path.with_name(f"{path.name}.{os.getpid()}.tmp")
    tmp.write_text(json.dumps(payload, indent=2), encoding="utf8")
    os.replace(tmp, path)


def main():
    parser = argparse.ArgumentParser(description="Run sharded spherical chiral Ising PQMC campaign.")
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--shard-id", type=int, default=0)
    parser.add_argument("--num-shards", type=int, default=1)
    parser.add_argument("--node-cores", type=int, default=256)
    parser.add_argument("--chains-per-task", type=int, default=64)
    args = parser.parse_args()

    for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[k] = "1"

    out_dir = Path(args.out_dir).resolve()
    tasks_dir = out_dir / "tasks"
    tasks_dir.mkdir(parents=True, exist_ok=True)

    # Shard 0 writes the exact N_0 = 6 ED reference file once
    if args.shard_id == 0:
        ed_path = out_dir / "exact_ed_N0_6.json"
        if not ed_path.exists():
            exact = ed.exact_projected_observables(2, g=15.1, t_proj=0.6)
            atomic_write_json(
                ed_path,
                {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in exact.items()},
            )
            print(
                f"[Shard 0] Saved exact ED benchmark: E={exact['energy']:.6f}, S0={exact['S0']:.6f}",
                flush=True,
            )

    all_tasks = build_all_cluster_tasks(chains_per_task=args.chains_per_task)
    my_tasks = [t for idx, t in enumerate(all_tasks) if (idx % args.num_shards) == args.shard_id]
    n_slots = max(1, args.node_cores // args.chains_per_task)
    print(
        f"[Shard {args.shard_id}/{args.num_shards}] Assigned {len(my_tasks)}/{len(all_tasks)} tasks | "
        f"node_cores={args.node_cores}, chains_per_task={args.chains_per_task}, concurrent_slots={n_slots}",
        flush=True,
    )

    ctx = multiprocessing.get_context("spawn")
    pools = [ProcessPoolExecutor(max_workers=args.chains_per_task, mp_context=ctx) for _ in range(n_slots)]
    pool_queue = queue.Queue()
    for slot_id, p in enumerate(pools):
        pool_queue.put((slot_id, p))

    t_shard_start = time.perf_counter()

    def execute_one(idx_in_shard, spec):
        target_file = tasks_dir / f"{spec['task_id']}.json"
        if target_file.exists():
            print(f"[Shard {args.shard_id} | {idx_in_shard}/{len(my_tasks)}] Cached {spec['task_id']}", flush=True)
            return
        slot_id, pool = pool_queue.get()
        try:
            t0 = time.perf_counter()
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
                measure_every=1,
                sampler=spec["sampler"],
                processes=spec["n_chains"],
                executor=pool,
                check_density_energy=spec["check_density_energy"],
                track_worst_path=spec["track_worst_path"],
            )
            hp_info = None
            if spec["track_worst_path"]:
                worst_ch = max(res["chains"], key=lambda r: r["worst_mid"]["overlap_condition"])
                prop = CenteredDensityPropagator(spec["n_cut"], spec["g"], spec["dt"])
                wf = worst_ch["worst_mid"]["fields"]
                wl = [prop.layer(wf[t]) for t in range(spec["slices"])]
                hp_info = verify_path_high_precision(wl, prop.model.trial, precision_digits=50)
                hp_info["chain_id"] = worst_ch["chain_id"]

            wall = time.perf_counter() - t0
            payload = serialize_task_result(spec, res, wall, hp_info=hp_info)
            atomic_write_json(target_file, payload)
            c = payload["central"]
            se = payload["se"]
            print(
                f"[Shard {args.shard_id} slot {slot_id} | {idx_in_shard:2d}/{len(my_tasks)}] "
                f"Done {spec['task_id']} (N0={payload['N0']:3d}, g={payload['g']:5.2f}, L={payload['slices']:3d}) | "
                f"r_mass={c['r_mass']:.4f}+-{se['r_mass']:.4f}, S0={c['S0']:.4f}, Z1={c['Z1']:.4f}, "
                f"RePhi={c['mean_phase_real']:.4f}+-{se['mean_phase_real']:.4f}, wall={wall:.1f}s",
                flush=True,
            )
        finally:
            pool_queue.put((slot_id, pool))

    try:
        with ThreadPoolExecutor(max_workers=n_slots) as dispatcher:
            futs = [
                dispatcher.submit(execute_one, idx, spec)
                for idx, spec in enumerate(my_tasks, 1)
            ]
            for fut in as_completed(futs):
                fut.result()
    finally:
        for p in pools:
            p.shutdown(wait=True)

    print(
        f"[Shard {args.shard_id}/{args.num_shards}] ALL {len(my_tasks)} TASKS COMPLETE in "
        f"{time.perf_counter() - t_shard_start:.1f}s",
        flush=True,
    )


if __name__ == "__main__":
    main()
