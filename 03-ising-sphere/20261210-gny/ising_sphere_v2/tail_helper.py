"""Zen 5 tail-drainer helper: pre-computes queued medium/small tasks (index >= 5 in active shards)."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import multiprocessing
import os
from pathlib import Path
import time

from ising_sphere_v2 import CenteredDensityPropagator, verify_path_high_precision
from ising_sphere_v2.cluster_campaign import atomic_write_json, build_all_cluster_tasks, serialize_task_result
from ising_sphere_v2.parallel import run_ising_chains


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--helper-id", type=int, required=True)
    parser.add_argument("--num-helpers", type=int, default=2)
    parser.add_argument("--chains-per-task", type=int, default=64)
    args = parser.parse_args()

    for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[k] = "1"

    out_dir = Path(args.out_dir).resolve()
    tasks_dir = out_dir / "tasks"
    all_tasks = build_all_cluster_tasks(chains_per_task=args.chains_per_task)

    # Collect tasks from active shards (0, 2, 3, 4, 5, 6 of 7) at local shard position >= 5
    # (positions 0..4 are either done or currently running on those shards).
    candidates = []
    for sid in (0, 5, 6, 2, 3, 4):
        shard_list = [t for idx, t in enumerate(all_tasks) if (idx % 7) == sid]
        candidates.extend(shard_list[5:])

    my_queue = [t for i, t in enumerate(candidates) if (i % args.num_helpers) == args.helper_id]
    print(f"[Helper {args.helper_id}/{args.num_helpers}] Queued {len(my_queue)} tail tasks", flush=True)

    ctx = multiprocessing.get_context("spawn")
    with ProcessPoolExecutor(max_workers=args.chains_per_task, mp_context=ctx) as pool:
        for idx, spec in enumerate(my_queue, 1):
            target = tasks_dir / f"{spec['task_id']}.json"
            if target.exists():
                continue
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
            if not target.exists():
                payload = serialize_task_result(spec, res, wall, hp_info=hp_info)
                atomic_write_json(target, payload)
                print(
                    f"[Helper {args.helper_id} | {idx:2d}/{len(my_queue)}] Done {spec['task_id']} "
                    f"(N0={payload['N0']:3d}, g={payload['g']:5.2f}) wall={wall:.1f}s",
                    flush=True,
                )


if __name__ == "__main__":
    main()
