"""Multi-process chain parallelism, atomic batch checkpointing, and resource telemetry.

Spawns single-threaded BLAS workers (OPENBLAS_NUM_THREADS=1, OMP_NUM_THREADS=1,
MKL_NUM_THREADS=1) so 16-core workstations and 256-core EPYC 9755-384 nodes
scale cleanly without BLAS thread oversubscription.
"""

from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import multiprocessing
import os
from pathlib import Path
from time import perf_counter

import numpy as np


def _init_worker():
    """Enforce single-threaded BLAS inside every worker before heavy linear algebra."""
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    os.environ["NUMEXPR_NUM_THREADS"] = "1"
    os.environ["VECLIB_MAXIMUM_THREADS"] = "1"


def _compute_tau_int_blocks(chain_series, n_blocks=8):
    """Estimate within-chain autocorrelation factor tau_int via block-variance ratio."""
    sweeps, chains = chain_series.shape
    if sweeps < n_blocks * 4:
        return None
    usable = (sweeps // n_blocks) * n_blocks
    trimmed = chain_series[:usable]
    b_size = usable // n_blocks
    blocks = trimmed.reshape(n_blocks, b_size, chains).mean(axis=1)
    var_block = blocks.var(axis=0, ddof=1)
    var_raw = trimmed.var(axis=0, ddof=1)
    valid = var_raw > 0
    if not np.any(valid):
        return None
    tau_est = float(np.mean(b_size * var_block[valid] / var_raw[valid]))
    return max(1.0, tau_est)


def _worker_task(task_cfg):
    """Execute one independent chunk of chains, optionally with batch checkpointing."""
    _init_worker()
    from .afqmc import run_chains_raw
    from .resources import PhaseTimer, cpu_time_info, process_memory_info

    t0 = perf_counter()
    cpu0 = cpu_time_info()
    timer = PhaseTimer()

    chunk_id = int(task_cfg["chunk_id"])
    n = int(task_cfg["n"])
    g = float(task_cfg["g"])
    theta = float(task_cfg["theta"])
    slices = int(task_cfg["slices"])
    warmup = int(task_cfg["warmup"])
    sweeps = int(task_cfg["sweeps"])
    chains = int(task_cfg["chains"])
    step = float(task_cfg["step"])
    method = task_cfg["method"]
    backend = task_cfg["backend"]
    angular = bool(task_cfg["angular"])
    multipoles = bool(task_cfg["multipoles"])
    corr_steps = task_cfg["correlator_tau_steps"]
    measure_every = int(task_cfg["measure_every"])
    n_anchors = int(task_cfg["n_anchors"])
    min_buffer = int(task_cfg["min_buffer"])
    avg_spatial = bool(task_cfg["avg_spatial"])
    auto_tune_step = bool(task_cfg["auto_tune_step"])
    batch_sweeps = task_cfg["batch_sweeps"]
    ckpt_path = Path(task_cfg["ckpt_path"]) if task_cfg["ckpt_path"] else None
    resume = bool(task_cfg["resume"])
    seed_entropy = task_cfg["seed_entropy"]

    rng = np.random.default_rng(np.random.SeedSequence(seed_entropy))

    done_sweeps = 0
    done_warmup = False
    cur_step = step
    fields = None
    acc_samples_sum = np.zeros((chains, 2), dtype=float)
    acc_samples_sq = np.zeros((chains, 2), dtype=float)
    acc_accepts = np.zeros(chains, dtype=int)
    acc_angular_sum = np.zeros((chains, 2), dtype=float) if angular else None
    acc_mp_sum = np.zeros((chains, 6), dtype=float) if multipoles else None
    acc_corr_2pt = None
    acc_corr_1pt_t2 = None
    acc_corr_1pt_t1 = None
    acc_corr_count = 0
    corr_meta = None
    block_energy_means = []
    block_m2_means = []

    if resume and ckpt_path is not None and ckpt_path.exists():
        with timer.phase("checkpoint_io"):
            with np.load(ckpt_path, allow_pickle=True) as data:
                meta = json.loads(str(data["meta_json"]))
                if (
                    meta["n"] == n and abs(meta["g"] - g) < 1e-14
                    and abs(meta["theta"] - theta) < 1e-14 and meta["slices"] == slices
                    and meta["chains"] == chains and meta["method"] == method
                ):
                    done_sweeps = int(meta["done_sweeps"])
                    done_warmup = bool(meta["done_warmup"])
                    cur_step = float(meta.get("cur_step", step))
                    fields = np.array(data["final_fields"], copy=True)
                    rng.bit_generator.state = json.loads(str(data["rng_state_json"]))
                    acc_samples_sum = np.array(data["acc_samples_sum"], copy=True)
                    acc_samples_sq = np.array(data["acc_samples_sq"], copy=True)
                    acc_accepts = np.array(data["acc_accepts"], copy=True)
                    if angular and "acc_angular_sum" in data:
                        acc_angular_sum = np.array(data["acc_angular_sum"], copy=True)
                    if multipoles and "acc_mp_sum" in data:
                        acc_mp_sum = np.array(data["acc_mp_sum"], copy=True)
                    if "corr_meta_json" in data:
                        corr_meta = json.loads(str(data["corr_meta_json"]))
                        acc_corr_count = int(corr_meta["count"])
                        acc_corr_2pt = {k: np.array(data[f"c2_{k}"], copy=True) for k in corr_meta["keys_2pt"]}
                        acc_corr_1pt_t2 = {k: np.array(data[f"c1t2_{k}"], copy=True) for k in corr_meta["keys_1pt"]}
                        acc_corr_1pt_t1 = {k: np.array(data[f"c1t1_{k}"], copy=True) for k in corr_meta["keys_1pt"]}
                    if "block_energy_means" in data:
                        block_energy_means = data["block_energy_means"].tolist()
                        block_m2_means = data["block_m2_means"].tolist()

    batch_sz = int(batch_sweeps) if (batch_sweeps and batch_sweeps > 0) else sweeps
    tau_int_e_list = []
    tau_int_m2_list = []

    while done_sweeps < sweeps:
        cur_sweeps = min(batch_sz, sweeps - done_sweeps)
        cur_warmup = 0 if done_warmup else warmup
        cur_tune = (not done_warmup) and auto_tune_step
        raw = run_chains_raw(
            n, g, theta, slices, cur_warmup, cur_sweeps, chains, rng, cur_step,
            method=method, backend=backend, angular=angular, multipoles=multipoles,
            correlator_tau_steps=corr_steps, measure_every=measure_every,
            n_anchors=n_anchors, min_buffer=min_buffer, avg_spatial=avg_spatial,
            auto_tune_step=cur_tune, initial_fields=fields, return_state=True, timer=timer,
        )
        done_warmup = True
        cur_step = float(raw["tuned_step"])
        done_sweeps += cur_sweeps
        fields = raw["final_fields"]
        s = raw["samples"]
        acc_samples_sum += s.sum(axis=0)
        acc_samples_sq += (s ** 2).sum(axis=0)
        acc_accepts += raw["accepts"]
        block_energy_means.append(s[:, :, 0].mean(axis=0).tolist())
        block_m2_means.append(s[:, :, 1].mean(axis=0).tolist())
        te = _compute_tau_int_blocks(s[:, :, 0])
        tm = _compute_tau_int_blocks(s[:, :, 1])
        if te is not None:
            tau_int_e_list.append(te)
        if tm is not None:
            tau_int_m2_list.append(tm)

        if angular:
            acc_angular_sum += raw["angular_samples"].sum(axis=0)
        if multipoles:
            acc_mp_sum += raw["multipole_samples"].sum(axis=0)
        if raw["correlator_data"] is not None:
            cd = raw["correlator_data"]
            cnt = cd["count"]
            if acc_corr_2pt is None:
                acc_corr_2pt = {k: v * cnt for k, v in cd["means_2pt"].items()}
                acc_corr_1pt_t2 = {k: v * cnt for k, v in cd["means_1pt_t2"].items()}
                acc_corr_1pt_t1 = {k: v * cnt for k, v in cd["means_1pt_t1"].items()}
                corr_meta = {
                    "n": n,
                    "taus": cd["taus"],
                    "tau_steps": cd["tau_steps"],
                    "singlet_labels": cd["singlet_labels"],
                    "keys_2pt": sorted(cd["means_2pt"].keys()),
                    "keys_1pt": sorted(cd["means_1pt_t2"].keys()),
                }
            else:
                for k, v in cd["means_2pt"].items():
                    acc_corr_2pt[k] += v * cnt
                for k, v in cd["means_1pt_t2"].items():
                    acc_corr_1pt_t2[k] += v * cnt
                for k, v in cd["means_1pt_t1"].items():
                    acc_corr_1pt_t1[k] += v * cnt
            acc_corr_count += cnt
            corr_meta["count"] = acc_corr_count

        if ckpt_path is not None:
            with timer.phase("checkpoint_io"):
                ckpt_path.parent.mkdir(parents=True, exist_ok=True)
                payload = {
                    "meta_json": json.dumps({
                        "chunk_id": chunk_id, "n": n, "g": g, "theta": theta,
                        "slices": slices, "chains": chains, "method": method,
                        "done_sweeps": done_sweeps, "done_warmup": done_warmup,
                        "cur_step": cur_step,
                    }),
                    "final_fields": fields,
                    "rng_state_json": json.dumps(raw["rng_state"]),
                    "acc_samples_sum": acc_samples_sum,
                    "acc_samples_sq": acc_samples_sq,
                    "acc_accepts": acc_accepts,
                    "block_energy_means": np.asarray(block_energy_means, dtype=float),
                    "block_m2_means": np.asarray(block_m2_means, dtype=float),
                }
                if angular:
                    payload["acc_angular_sum"] = acc_angular_sum
                if multipoles:
                    payload["acc_mp_sum"] = acc_mp_sum
                if acc_corr_2pt is not None:
                    payload["corr_meta_json"] = json.dumps(corr_meta)
                    for k, v in acc_corr_2pt.items():
                        payload[f"c2_{k}"] = v
                    for k, v in acc_corr_1pt_t2.items():
                        payload[f"c1t2_{k}"] = v
                    for k, v in acc_corr_1pt_t1.items():
                        payload[f"c1t1_{k}"] = v
                tmp_path = ckpt_path.with_name(ckpt_path.stem + ".tmp.npz")
                np.savez(tmp_path, **payload)
                os.replace(tmp_path, ckpt_path)

    cpu1 = cpu_time_info()
    mem1 = process_memory_info()
    wall = perf_counter() - t0
    cpu_self = max(0.0, cpu1["self_cpu_s"] - cpu0["self_cpu_s"])

    chain_means = acc_samples_sum / done_sweeps
    chain_vars = np.maximum(0.0, acc_samples_sq / done_sweeps - chain_means ** 2)

    corr_out = None
    if acc_corr_2pt is not None and acc_corr_count > 0:
        inv_c = 1.0 / acc_corr_count
        corr_out = {
            "n": n,
            "taus": corr_meta["taus"],
            "tau_steps": corr_meta["tau_steps"],
            "singlet_labels": corr_meta["singlet_labels"],
            "count": acc_corr_count,
            "means_2pt": {k: v * inv_c for k, v in acc_corr_2pt.items()},
            "means_1pt_t2": {k: v * inv_c for k, v in acc_corr_1pt_t2.items()},
            "means_1pt_t1": {k: v * inv_c for k, v in acc_corr_1pt_t1.items()},
        }

    return {
        "chunk_id": chunk_id,
        "chains": chains,
        "done_sweeps": done_sweeps,
        "tuned_step": cur_step,
        "chain_means": chain_means,
        "chain_vars": chain_vars,
        "accepts": acc_accepts,
        "angular_chain_means": (acc_angular_sum / done_sweeps) if angular else None,
        "multipole_chain_means": (acc_mp_sum / done_sweeps) if multipoles else None,
        "correlator_data": corr_out,
        "tau_int_energy": float(np.mean(tau_int_e_list)) if tau_int_e_list else None,
        "tau_int_m2": float(np.mean(tau_int_m2_list)) if tau_int_m2_list else None,
        "phase_timings": timer.to_dict(),
        "worker_wall_seconds": wall,
        "worker_cpu_seconds": cpu_self,
        "worker_peak_rss_mib": mem1["peak_rss_bytes"] / (1024.0 ** 2),
        "worker_final_rss_mib": mem1["rss_bytes"] / (1024.0 ** 2),
    }


def run_parallel(
    n, g, theta, slices, warmup, sweeps, chains, seed, step,
    method="mala", backend="banded", *,
    workers=1, batch_sweeps=None, checkpoint_dir=None, resume=False,
    angular=False, multipoles=True, correlator_tau_steps=None,
    measure_every=1, n_anchors=1, min_buffer=0, avg_spatial=True,
    auto_tune_step=True, monitor_interval=1.0, progress_label=None,
):
    """Run independent chains across worker processes with resource monitoring & checkpointing."""
    if chains < 2:
        raise ValueError("require chains >= 2")
    if workers < 1:
        raise ValueError("require workers >= 1")

    from .angular import summarize_angular, summarize_multipoles
    from .correlators import summarize_correlators
    from .resources import PhaseTimer, ResourceMonitor, host_hardware_info

    n_workers = min(int(workers), int(chains))
    base = chains // n_workers
    rem = chains % n_workers
    chunk_sizes = [base + (1 if i < rem else 0) for i in range(n_workers)]
    child_seeds = np.random.SeedSequence(int(seed)).spawn(n_workers)

    ckpt_root = Path(checkpoint_dir) if checkpoint_dir else None
    tasks = []
    for idx, (c_sz, c_seed) in enumerate(zip(chunk_sizes, child_seeds)):
        tasks.append({
            "chunk_id": idx,
            "n": int(n),
            "g": float(g),
            "theta": float(theta),
            "slices": int(slices),
            "warmup": int(warmup),
            "sweeps": int(sweeps),
            "chains": int(c_sz),
            "step": float(step),
            "method": method,
            "backend": backend,
            "angular": bool(angular),
            "multipoles": bool(multipoles),
            "correlator_tau_steps": list(correlator_tau_steps) if correlator_tau_steps is not None else None,
            "measure_every": int(measure_every),
            "n_anchors": int(n_anchors),
            "min_buffer": int(min_buffer),
            "avg_spatial": bool(avg_spatial),
            "auto_tune_step": bool(auto_tune_step),
            "batch_sweeps": int(batch_sweeps) if batch_sweeps else None,
            "ckpt_path": str(ckpt_root / f"chunk_{idx:04d}.npz") if ckpt_root else None,
            "resume": bool(resume),
            "seed_entropy": int(c_seed.generate_state(1, dtype=np.uint64)[0]),
        })

    chunk_results = [None] * n_workers
    with ResourceMonitor(interval_sec=monitor_interval) as mon:
        if n_workers == 1:
            chunk_results[0] = _worker_task(tasks[0])
        else:
            ctx = multiprocessing.get_context("spawn")
            with ProcessPoolExecutor(max_workers=n_workers, mp_context=ctx) as pool:
                fut_map = {pool.submit(_worker_task, t): t["chunk_id"] for t in tasks}
                completed = 0
                for fut in as_completed(fut_map):
                    cid = fut_map[fut]
                    chunk_results[cid] = fut.result()
                    completed += 1
                    if progress_label and (completed == n_workers or completed % max(1, n_workers // 4) == 0):
                        print(
                            f"[{progress_label}] chunks {completed}/{n_workers} done "
                            f"(last peak_rss={chunk_results[cid]['worker_peak_rss_mib']:.1f} MiB)",
                            flush=True,
                        )

    chain_means = np.concatenate([r["chain_means"] for r in chunk_results], axis=0)
    chain_vars = np.concatenate([r["chain_vars"] for r in chunk_results], axis=0)
    accepts = np.concatenate([r["accepts"] for r in chunk_results], axis=0)
    tuned_steps = [r["tuned_step"] for r in chunk_results]

    values = chain_means.mean(axis=0)
    se = chain_means.std(axis=0, ddof=1) / np.sqrt(chains)
    between_var = chain_means.var(axis=0, ddof=1)
    total_var = chain_vars.mean(axis=0) + between_var
    ess = np.divide(total_var, se ** 2, out=np.zeros_like(se), where=se > 0)

    result = {
        "n": int(n),
        "g": float(g),
        "theta": float(theta),
        "slices": int(slices),
        "dt": float(theta / slices),
        "warmup": int(warmup),
        "sweeps": int(sweeps),
        "chains": int(chains),
        "workers": int(n_workers),
        "seed": int(seed),
        "step": float(step),
        "tuned_step_mean": float(np.mean(tuned_steps)),
        "auto_tune_step": bool(auto_tune_step),
        "method": method,
        "backend": backend,
        "acceptance": float(accepts.mean() / (sweeps * slices)),
        "acceptance_by_chain": (accepts / (sweeps * slices)).tolist(),
        "wall_seconds": mon.summary["wall_seconds"],
    }
    for i, name in enumerate(("energy", "m2")):
        result[name] = float(values[i])
        result[name + "_se"] = float(se[i])
        result[name + "_chain_means"] = chain_means[:, i].tolist()
        result[name + "_ess_estimate"] = (
            float(min(ess[i], sweeps * chains))
            if total_var[i] > 0 and se[i] > 0 else None
        )

    tau_e_vals = [r["tau_int_energy"] for r in chunk_results if r["tau_int_energy"] is not None]
    tau_m_vals = [r["tau_int_m2"] for r in chunk_results if r["tau_int_m2"] is not None]
    result["tau_int_energy"] = float(np.mean(tau_e_vals)) if tau_e_vals else None
    result["tau_int_m2"] = float(np.mean(tau_m_vals)) if tau_m_vals else None

    if angular:
        ang_cm = np.concatenate([r["angular_chain_means"] for r in chunk_results], axis=0)
        result.update(summarize_angular(ang_cm[None, :, :]))
    if multipoles:
        mp_cm = np.concatenate([r["multipole_chain_means"] for r in chunk_results], axis=0)
        result["multipoles"] = summarize_multipoles(mp_cm, already_chain_means=True)
    if correlator_tau_steps is not None and len(correlator_tau_steps) > 0:
        c0 = chunk_results[0]["correlator_data"]
        merged_corr = {
            "n": int(n),
            "taus": c0["taus"],
            "tau_steps": c0["tau_steps"],
            "singlet_labels": c0["singlet_labels"],
            "count": c0["count"],
            "means_2pt": {
                k: np.concatenate([r["correlator_data"]["means_2pt"][k] for r in chunk_results], axis=0)
                for k in c0["means_2pt"]
            },
            "means_1pt_t2": {
                k: np.concatenate([r["correlator_data"]["means_1pt_t2"][k] for r in chunk_results], axis=0)
                for k in c0["means_1pt_t2"]
            },
            "means_1pt_t1": {
                k: np.concatenate([r["correlator_data"]["means_1pt_t1"][k] for r in chunk_results], axis=0)
                for k in c0["means_1pt_t1"]
            },
        }
        result["correlators"] = summarize_correlators(merged_corr)

    merged_timer = PhaseTimer()
    for r in chunk_results:
        merged_timer.merge(r["phase_timings"])
    phase_dict = merged_timer.to_dict()

    worker_walls = [r["worker_wall_seconds"] for r in chunk_results]
    worker_cpus = [r["worker_cpu_seconds"] for r in chunk_results]
    worker_peaks = [r["worker_peak_rss_mib"] for r in chunk_results]
    sum_worker_cpu = float(sum(worker_cpus))
    sum_worker_wall = float(sum(worker_walls))
    wall_s = float(mon.summary["wall_seconds"])
    total_slice_updates = (warmup + sweeps) * slices * chains
    sum_sweep_update_s = sum(
        phase_dict.get(k, {}).get("seconds", 0.0)
        for k in ("assemble", "expm", "mala_drift", "qr_right", "qr_left")
    )
    eq_meas_s = phase_dict.get("equal_measure", {}).get("seconds", 0.0)
    corr_meas_s = (
        phase_dict.get("correlator_greens", {}).get("seconds", 0.0)
        + phase_dict.get("correlator_wick", {}).get("seconds", 0.0)
    )
    n_corr_calls = (
        ((sweeps + measure_every - 1) // measure_every) * chains * len(correlator_tau_steps) * n_anchors
        if correlator_tau_steps else 0
    )

    e_ess = result.get("energy_ess_estimate")
    result["resources"] = {
        "host": host_hardware_info(),
        "coordinator": {k: v for k, v in mon.summary.items() if k != "timeline"},
        "workers_aggregate": {
            "workers": int(n_workers),
            "chains": int(chains),
            "chains_per_worker_max": int(max(chunk_sizes)),
            "sum_worker_wall_seconds": round(sum_worker_wall, 4),
            "mean_worker_wall_seconds": round(float(np.mean(worker_walls)), 4),
            "max_worker_wall_seconds": round(float(np.max(worker_walls)), 4),
            "sum_worker_cpu_seconds": round(sum_worker_cpu, 4),
            "total_core_hours": round(sum_worker_cpu / 3600.0, 6),
            "effective_parallel_cores": round(sum_worker_cpu / max(wall_s, 1e-9), 3),
            "parallel_efficiency": round(sum_worker_cpu / max(wall_s * n_workers, 1e-9), 4),
            "max_worker_peak_rss_mib": round(float(np.max(worker_peaks)), 3),
            "mean_worker_peak_rss_mib": round(float(np.mean(worker_peaks)), 3),
            "sum_worker_peak_rss_gib": round(float(sum(worker_peaks)) / 1024.0, 4),
        },
        "phase_breakdown": phase_dict,
        "unit_costs": {
            "slice_update_ms_per_chain": round(1000.0 * sum_sweep_update_s / max(total_slice_updates, 1), 5),
            "equal_measure_ms_per_chain": round(1000.0 * eq_meas_s / max(sweeps * chains, 1), 5),
            "correlator_ms_per_tau_per_chain": (
                round(1000.0 * corr_meas_s / max(n_corr_calls, 1), 5) if n_corr_calls > 0 else 0.0
            ),
            "core_seconds_per_energy_ess": round(sum_worker_cpu / e_ess, 5) if (e_ess and e_ess > 0) else None,
        },
    }
    return result
