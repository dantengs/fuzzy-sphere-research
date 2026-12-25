"""Parallel Slurm campaign for the 4-flavor LLL fuzzy-sphere 3D Ising model.

Executes three quantitative benchmarks against exact ED and arXiv:2310.19880:
  1. Small-N Exact 4-flavor Fock ED vs PQMC at N = 2, 3, 4 (h = 0.212):
     compares ground-state energy E_0, <M^2>, <M^4>, Binder U_4, Delta_sigma^proxy,
     and unequal-time spectral gaps delta E(n^z, n^x, n^0).
  2. Finite-Size Scaling & Two-Point Proxy across N = 6, 8, 10, 12, 14 and
     13 transverse fields h in [0.17, 0.24] (64 independent chains per (N, h)):
     reproduces Fig. 1 (U_4, <M^2>/N^{2-Delta_sigma}, universal collapse h_c)
     and Fig. 2 (Delta_sigma^proxy crossing, 1/sqrt(N) extrapolation, G_{sigma,sigma}(theta)).
  3. State-Operator CFT Spectrum at N = 8, h = 0.212 (256 independent chains):
     reproduces Fig. 3 rescaled scaling dimensions (normalized to Delta(n^0_{2,0}) = 4.0)
     and Appendix C gapped SU(2)-layer triplet check.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import nullcontext
import json
import os
from pathlib import Path
import socket
import time
import numpy as np

try:
    from threadpoolctl import threadpool_limits
except ImportError:
    def threadpool_limits(**_kwargs):
        return nullcontext()

from fuzzy_ising_3d_v2.analysis import (
    extrapolate_delta_proxy_vs_inv_sqrtn,
    fit_magnetization_collapse,
    summarize_equal_time_chains,
    summarize_unequal_time_spectrum,
)
from fuzzy_ising_3d_v2.ed import solve_ed_benchmark
from fuzzy_ising_3d_v2.model import FuzzySphereIsingModel
from fuzzy_ising_3d_v2.observables import equal_time_observables, measure_unequal_time_spectrum
from fuzzy_ising_3d_v2.propagator import FuzzyIsingPropagator
from fuzzy_ising_3d_v2.sampler import FuzzyIsingSliceSampler
from fuzzy_ising_3d_v2.stabilization import midpoint_state


FSS_N_VALUES = (6, 8, 10, 12, 14)
FSS_H_VALUES = (
    0.170,
    0.180,
    0.190,
    0.200,
    0.203,
    0.206,
    0.209,
    0.210,
    0.212,
    0.215,
    0.220,
    0.230,
    0.240,
)
PAPER_FINE_H = (0.203, 0.206, 0.209, 0.212, 0.215)
THETA_GRID = np.linspace(0.18 * np.pi, np.pi, 25).tolist()


def _run_equal_time_batch(spec):
    with threadpool_limits(limits=1):
        n = int(spec["n"])
        h = float(spec["h"])
        dt = float(spec["dt"])
        slices = int(spec["slices"])
        warmup = int(spec["warmup"])
        measure_sweeps = int(spec["measure_sweeps"])
        stride = int(spec["stride"])
        chain_ids = tuple(spec["chain_ids"])
        include_energy = bool(spec.get("include_energy", False))
        root_seed = int(spec["root_seed"])
        task_id = str(spec["task_id"])

        model = FuzzySphereIsingModel(n, h=h, v0=0.5564, v1=0.1)
        prop = FuzzyIsingPropagator(model, dt=dt)
        sampler = FuzzyIsingSliceSampler(
            prop, slices, root_seed, task_id, chain_ids, warmup=warmup
        )

        for _ in range(warmup):
            sampler.sweep()

        c = len(chain_ids)
        p_sum = np.zeros(c, dtype=np.complex128)
        cnt = np.zeros(c, dtype=np.float64)
        m2_num = np.zeros(c, dtype=np.complex128)
        m4_num = np.zeros(c, dtype=np.complex128)
        nzl_num = np.zeros((c, n), dtype=np.complex128)
        e_num = np.zeros(c, dtype=np.complex128) if include_energy else None
        acc_rates = []
        col_rates = []
        worst_cond = 1.0

        for sw in range(measure_sweeps):
            info = sampler.sweep()
            acc_rates.append(info["slice_accept_rate"])
            col_rates.append(info["collective_accept_rate"])
            if (sw % stride) == 0:
                mid = midpoint_state(sampler.layers, model.trial)
                worst_cond = max(worst_cond, mid["max_condition"])
                obs = equal_time_observables(model, mid["density"], include_energy=include_energy)
                ph = mid["phase_2layer"]
                p_sum += ph
                cnt += 1.0
                m2_num += ph * obs["m2"]
                m4_num += ph * obs["m4"]
                nzl_num += ph[:, None] * obs["nz_l0_sq"]
                if include_energy:
                    e_num += ph * obs["energy"]

        return {
            "key": spec["key"],
            "n": n,
            "h": h,
            "chain_ids": list(chain_ids),
            "p_sum_real": p_sum.real.tolist(),
            "p_sum_imag": p_sum.imag.tolist(),
            "cnt": cnt.tolist(),
            "m2_real": m2_num.real.tolist(),
            "m2_imag": m2_num.imag.tolist(),
            "m4_real": m4_num.real.tolist(),
            "m4_imag": m4_num.imag.tolist(),
            "nzl_real": nzl_num.real.tolist(),
            "nzl_imag": nzl_num.imag.tolist(),
            "e_real": None if e_num is None else e_num.real.tolist(),
            "e_imag": None if e_num is None else e_num.imag.tolist(),
            "slice_accept_rate": float(np.mean(acc_rates)),
            "collective_accept_rate": float(np.mean(col_rates)),
            "max_condition": float(worst_cond),
        }


def _run_spectrum_batch(spec):
    with threadpool_limits(limits=1):
        n = int(spec["n"])
        h = float(spec["h"])
        dt = float(spec["dt"])
        slices = int(spec["slices"])
        warmup = int(spec["warmup"])
        measure_sweeps = int(spec["measure_sweeps"])
        stride = int(spec["stride"])
        anchors = tuple(int(a) for a in spec["anchors"])
        lag_steps = tuple(int(k) for k in spec["lag_steps"])
        chain_ids = tuple(spec["chain_ids"])
        root_seed = int(spec["root_seed"])
        task_id = str(spec["task_id"])

        model = FuzzySphereIsingModel(n, h=h, v0=0.5564, v1=0.1)
        prop = FuzzyIsingPropagator(model, dt=dt)
        sampler = FuzzyIsingSliceSampler(
            prop, slices, root_seed, task_id, chain_ids, warmup=warmup
        )
        for _ in range(warmup):
            sampler.sweep()

        pairs = []
        for a in anchors:
            for k in lag_steps:
                pairs.append((a, a + k))
        pairs = tuple(pairs)

        c = len(chain_ids)
        n_lags = len(lag_steps)
        n_anchors = len(anchors)
        p_sum = np.zeros(c, dtype=np.complex128)
        cnt = np.zeros(c, dtype=np.float64)
        two_num = None
        early_num = None
        late_num = None
        channel_names = None
        worst_cond = 1.0

        for sw in range(measure_sweeps):
            sampler.sweep()
            if (sw % stride) == 0:
                duals = prop.dual_layer(
                    sampler.fields.swapaxes(0, 1).reshape(slices * c, prop.n_fields)
                ).reshape(slices, c, 2 * n, 2 * n)
                meas = measure_unequal_time_spectrum(model, sampler.layers, duals, pairs)
                worst_cond = max(worst_cond, meas["max_condition"])
                if channel_names is None:
                    channel_names = meas["channel_names"]
                    n_ops = len(channel_names)
                    two_num = np.zeros((c, n_lags, n_ops), dtype=np.complex128)
                    early_num = np.zeros((c, n_lags, n_ops), dtype=np.complex128)
                    late_num = np.zeros((c, n_lags, n_ops), dtype=np.complex128)

                # Average across the interior translational anchors within each chain configuration
                tp = meas["two_point"].reshape(c, n_anchors, n_lags, -1).mean(axis=1)
                eo = meas["early_one"].reshape(c, n_anchors, n_lags, -1).mean(axis=1)
                lo = meas["late_one"].reshape(c, n_anchors, n_lags, -1).mean(axis=1)
                ph = meas["phase_2layer"]
                p_sum += ph
                cnt += 1.0
                two_num += ph[:, None, None] * tp
                early_num += ph[:, None, None] * eo
                late_num += ph[:, None, None] * lo

        return {
            "key": spec["key"],
            "n": n,
            "h": h,
            "dt": dt,
            "lag_steps": list(lag_steps),
            "channel_names": list(channel_names),
            "chain_ids": list(chain_ids),
            "p_sum_real": p_sum.real.tolist(),
            "p_sum_imag": p_sum.imag.tolist(),
            "cnt": cnt.tolist(),
            "two_real": two_num.real.tolist(),
            "two_imag": two_num.imag.tolist(),
            "early_real": early_num.real.tolist(),
            "early_imag": early_num.imag.tolist(),
            "late_real": late_num.real.tolist(),
            "late_imag": late_num.imag.tolist(),
            "max_condition": float(worst_cond),
        }


def _merge_equal_time_batches(batches, *, include_energy=False, include_theta=False):
    batches = sorted(batches, key=lambda b: b["chain_ids"][0])
    n = batches[0]["n"]
    h = batches[0]["h"]
    p_sum = np.concatenate([np.array(b["p_sum_real"]) + 1j * np.array(b["p_sum_imag"]) for b in batches])
    cnt = np.concatenate([np.array(b["cnt"]) for b in batches])
    m2 = np.concatenate([np.array(b["m2_real"]) + 1j * np.array(b["m2_imag"]) for b in batches])
    m4 = np.concatenate([np.array(b["m4_real"]) + 1j * np.array(b["m4_imag"]) for b in batches])
    nzl = np.concatenate([np.array(b["nzl_real"]) + 1j * np.array(b["nzl_imag"]) for b in batches], axis=0)
    e_num = None
    if include_energy:
        e_num = np.concatenate([np.array(b["e_real"]) + 1j * np.array(b["e_imag"]) for b in batches])

    summary = summarize_equal_time_chains(
        n,
        h,
        p_sum,
        cnt,
        m2,
        m4,
        nzl,
        chain_energy_num=e_num,
        thetas=THETA_GRID if include_theta else None,
    )
    summary["slice_accept_rate"] = float(np.mean([b["slice_accept_rate"] for b in batches]))
    summary["collective_accept_rate"] = float(np.mean([b["collective_accept_rate"] for b in batches]))
    summary["max_condition"] = float(max(b["max_condition"] for b in batches))
    return summary


def _merge_spectrum_batches(batches):
    batches = sorted(batches, key=lambda b: b["chain_ids"][0])
    dt = batches[0]["dt"]
    lags = np.array(batches[0]["lag_steps"], dtype=np.float64) * dt
    names = batches[0]["channel_names"]
    p_sum = np.concatenate([np.array(b["p_sum_real"]) + 1j * np.array(b["p_sum_imag"]) for b in batches])
    two = np.concatenate([np.array(b["two_real"]) + 1j * np.array(b["two_imag"]) for b in batches], axis=0)
    early = np.concatenate([np.array(b["early_real"]) + 1j * np.array(b["early_imag"]) for b in batches], axis=0)
    late = np.concatenate([np.array(b["late_real"]) + 1j * np.array(b["late_imag"]) for b in batches], axis=0)

    summary = summarize_unequal_time_spectrum(lags, names, p_sum, two, early, late)
    summary["n"] = int(batches[0]["n"])
    summary["h"] = float(batches[0]["h"])
    summary["n_chains"] = int(len(p_sum))
    summary["max_condition"] = float(max(b["max_condition"] for b in batches))
    return summary


def build_all_fuzzy_tasks(root_seed=20261209):
    """Build fine-grained (2-4 chains/task) manifest for 1,280-core multi-node execution."""
    equal_specs = []
    # Suite 1: PQMC vs Exact 4-flavor Fock ED at N = 2, 3, 4, 5 (64 chains each, dt = 0.05, beta = 28.0)
    for n_ed in (2, 3, 4, 5):
        for b_idx in range(16):
            c_ids = list(range(4 * b_idx, 4 * (b_idx + 1)))
            equal_specs.append(
                {
                    "kind": "eq",
                    "key": f"ed_pqmc_N{n_ed}",
                    "n": n_ed,
                    "h": 0.212,
                    "dt": 0.05,
                    "slices": 560,
                    "warmup": 160,
                    "measure_sweeps": 320,
                    "stride": 2,
                    "chain_ids": c_ids,
                    "include_energy": True,
                    "root_seed": root_seed,
                    "task_id": f"ed_check_N{n_ed}",
                }
            )

    # Suite 2: Finite-size scaling across N = 6, 8, 10, 12, 14 and 13 h values (64 chains each, 4 chains/batch)
    for n_val in FSS_N_VALUES:
        for h_val in FSS_H_VALUES:
            for b_idx in range(16):
                c_ids = list(range(4 * b_idx, 4 * (b_idx + 1)))
                equal_specs.append(
                    {
                        "kind": "eq",
                        "key": f"fss_N{n_val}_h{h_val:.3f}",
                        "n": n_val,
                        "h": h_val,
                        "dt": 0.10,
                        "slices": 400,  # beta = 40.0
                        "warmup": 180,
                        "measure_sweeps": 440,
                        "stride": 2,
                        "chain_ids": c_ids,
                        "include_energy": False,
                        "root_seed": root_seed,
                        "task_id": f"fss_N{n_val}_h{h_val:.3f}",
                    }
                )

    # Suite 2b: Fine-dt Trotter control at N = 8, h = 0.212 (dt = 0.05, beta = 40.0, 64 chains, 2 chains/batch)
    for b_idx in range(32):
        c_ids = list(range(2 * b_idx, 2 * (b_idx + 1)))
        equal_specs.append(
            {
                "kind": "eq",
                "key": "dt_control_N8_h0.212_dt0.05",
                "n": 8,
                "h": 0.212,
                "dt": 0.05,
                "slices": 800,
                "warmup": 180,
                "measure_sweeps": 440,
                "stride": 2,
                "chain_ids": c_ids,
                "include_energy": False,
                "root_seed": root_seed,
                "task_id": "dt_control_N8_h0.212_dt0.05",
            }
        )

    spec_jobs = []
    # Suite 1b: Unequal-time gaps at N = 3, h = 0.212 vs Exact ED (64 chains, dt = 0.05, beta = 28.0, 2 chains/batch)
    lags_n3 = list(range(0, 121, 2))  # tau = 0.0 .. 6.0 step 0.1
    for b_idx in range(32):
        c_ids = list(range(2 * b_idx, 2 * (b_idx + 1)))
        spec_jobs.append(
            {
                "kind": "sp",
                "key": "spec_N3",
                "n": 3,
                "h": 0.212,
                "dt": 0.05,
                "slices": 560,
                "warmup": 160,
                "measure_sweeps": 320,
                "stride": 4,
                "anchors": (200, 220, 240),
                "lag_steps": lags_n3,
                "chain_ids": c_ids,
                "root_seed": root_seed,
                "task_id": "spec_N3_h0.212",
            }
        )

    # Suite 3: Fig. 3 CFT State-Operator Spectrum at N = 8, h = 0.212 (256 chains, dt = 0.1, beta = 48.0, 2 chains/batch)
    lags_n8 = list(range(0, 61)) + list(range(62, 161, 2))  # 0..6.0 step 0.1, 6.2..16.0 step 0.2
    for b_idx in range(128):
        c_ids = list(range(2 * b_idx, 2 * (b_idx + 1)))
        spec_jobs.append(
            {
                "kind": "sp",
                "key": "spec_N8_h0.212",
                "n": 8,
                "h": 0.212,
                "dt": 0.10,
                "slices": 480,  # beta = 48.0; anchors 140,160,180 keep >=14.0 margin on both sides
                "warmup": 200,
                "measure_sweeps": 600,
                "stride": 4,
                "anchors": (140, 160, 180),
                "lag_steps": lags_n8,
                "chain_ids": c_ids,
                "root_seed": root_seed,
                "task_id": "spec_N8_h0.212",
            }
        )

    all_tasks = []
    # Put heavier tasks first so round-robin sharding balances heaviest workloads identically across all nodes!
    for s in spec_jobs:
        all_tasks.append(s)
    for s in reversed(equal_specs):
        all_tasks.append(s)
    for idx, item in enumerate(all_tasks):
        item["global_idx"] = idx
    return all_tasks


def _execute_one_manifest_task(spec):
    if spec["kind"] == "eq":
        payload = _run_equal_time_batch(spec)
    else:
        payload = _run_spectrum_batch(spec)
    return {
        "global_idx": int(spec["global_idx"]),
        "kind": spec["kind"],
        "key": spec["key"],
        "payload": payload,
    }


def run_shard_campaign(workers, tasks_dir, *, num_shards=1, shard_id=0, root_seed=20261209):
    t0 = time.time()
    out_dir = Path(tasks_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    all_tasks = build_all_fuzzy_tasks(root_seed=root_seed)
    my_tasks = [
        t for t in all_tasks
        if (t["global_idx"] % int(num_shards)) == int(shard_id)
        and not (out_dir / f"task_{t['global_idx']:04d}.json").exists()
    ]
    print(
        f"[SHARD {shard_id}/{num_shards}] pending={len(my_tasks)} (of {len(all_tasks)} total) workers={workers}",
        flush=True,
    )
    if not my_tasks:
        return
    done = 0
    host = socket.gethostname()
    pid = os.getpid()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        futs = [pool.submit(_execute_one_manifest_task, t) for t in my_tasks]
        for fut in as_completed(futs):
            rec = fut.result()
            gidx = rec["global_idx"]
            fp = out_dir / f"task_{gidx:04d}.json"
            tmp = out_dir / f"task_{gidx:04d}.{host}.{pid}.tmp"
            tmp.write_text(json.dumps(rec), encoding="utf-8")
            tmp.replace(fp)
            done += 1
            if done % 20 == 0 or done == len(my_tasks):
                print(
                    f"[SHARD {shard_id} {time.time() - t0:6.1f}s] saved {done}/{len(my_tasks)} tasks",
                    flush=True,
                )


def analyze_saved_campaign(tasks_dir, output_path, *, workers=16, root_seed=20261209):
    t0 = time.time()
    tdir = Path(tasks_dir)
    all_tasks = build_all_fuzzy_tasks(root_seed=root_seed)
    grouped_eq = {}
    grouped_sp = {}
    missing = []
    for t in all_tasks:
        fp = tdir / f"task_{t['global_idx']:04d}.json"
        if not fp.exists():
            missing.append(t["global_idx"])
            continue
        rec = json.loads(fp.read_text(encoding="utf-8"))
        if rec["kind"] == "eq":
            grouped_eq.setdefault(rec["key"], []).append(rec["payload"])
        else:
            grouped_sp.setdefault(rec["key"], []).append(rec["payload"])
    if missing:
        raise RuntimeError(f"missing {len(missing)} task files (first 10: {missing[:10]})")

    # Exact 4-flavor Fock ED at N = 2, 3, 4, 5 (up to 63,504-dim Hilbert space!)
    tau_ed = np.linspace(0.0, 8.0, 81)
    ed_results = {}
    for n_ed in (2, 3, 4, 5):
        m_ed = FuzzySphereIsingModel(n_ed, h=0.212, v0=0.5564, v1=0.1)
        ed_results[str(n_ed)] = solve_ed_benchmark(
            m_ed,
            tau_grid=tau_ed if n_ed <= 3 else None,
            n_eigs_sparse=128,
        )

    ed_pqmc_comparison = {}
    for n_ed in (2, 3, 4, 5):
        pq = _merge_equal_time_batches(grouped_eq[f"ed_pqmc_N{n_ed}"], include_energy=True)
        ed_pqmc_comparison[str(n_ed)] = {
            "ed": ed_results[str(n_ed)],
            "pqmc": pq,
        }

    spec_n3 = _merge_spectrum_batches(grouped_sp["spec_N3"])
    ed_pqmc_comparison["3"]["pqmc_spectrum"] = spec_n3

    fss_records = []
    for n_val in FSS_N_VALUES:
        for h_val in FSS_H_VALUES:
            key = f"fss_N{n_val}_h{h_val:.3f}"
            fss_records.append(
                _merge_equal_time_batches(
                    grouped_eq[key],
                    include_energy=False,
                    include_theta=abs(h_val - 0.212) < 1e-7,
                )
            )

    collapse_fixed_exp = fit_magnetization_collapse(
        fss_records, n_min=10, h_range=(0.18, 0.24), fix_exponents=True
    )
    collapse_free_exp_h021 = fit_magnetization_collapse(
        fss_records, n_min=10, h_range=(0.18, 0.24), fix_exponents=False, fixed_hc=0.210
    )
    collapse_free_exp_h0212 = fit_magnetization_collapse(
        fss_records, n_min=10, h_range=(0.18, 0.24), fix_exponents=False, fixed_hc=0.2129
    )
    twopoint_extrap = extrapolate_delta_proxy_vs_inv_sqrtn(fss_records, PAPER_FINE_H)
    dt_control_n8 = _merge_equal_time_batches(
        grouped_eq["dt_control_N8_h0.212_dt0.05"], include_energy=False
    )
    spec_n8 = _merge_spectrum_batches(grouped_sp["spec_N8_h0.212"])

    report = {
        "model": "4-flavor LLL fuzzy-sphere 3D Ising model [Hofmann et al., arXiv:2310.19880]",
        "parameters": {"V0": 0.5564, "V1": 0.1},
        "elapsed_seconds": float(time.time() - t0),
        "workers": int(workers),
        "total_manifest_tasks": len(all_tasks),
        "paper_reference_values": {
            "hc_collapse": 0.2129,
            "hc_collapse_err": 0.0008,
            "binder_crossing_N8_N10": 0.200,
            "binder_crossing_N12_N14": 0.210,
            "delta_sigma_3d_ising": 0.5181489,
            "delta_epsilon_3d_ising": 1.412625,
            "fig3_N8_h0212_approx": {
                "nz_00": 0.54,
                "nz_10": 1.40,
                "nz_20": 2.16,
                "nx_00": 1.64,
                "nx_10": 2.23,
                "nx_20": 3.36,
                "n0_20": 4.00,
            },
        },
        "ed_vs_pqmc_small_n": ed_pqmc_comparison,
        "fss_records": fss_records,
        "scaling_collapse_fixed_ising": collapse_fixed_exp,
        "scaling_collapse_free_at_h021": collapse_free_exp_h021,
        "scaling_collapse_free_at_h02129": collapse_free_exp_h0212,
        "twopoint_extrapolation_inv_sqrtn": twopoint_extrap,
        "dt_control_N8_h0212_dt005": dt_control_n8,
        "cft_spectrum_N8_h0212": spec_n8,
    }

    out_file = Path(output_path)
    out_file.parent.mkdir(parents=True, exist_ok=True)
    out_file.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(f"Saved report to {out_file} in {report['elapsed_seconds']:.1f}s", flush=True)


def run_full_campaign(workers, output_path, *, root_seed=20261209):
    tasks_dir = Path(output_path).parent / "tasks"
    run_shard_campaign(workers, tasks_dir, num_shards=1, shard_id=0, root_seed=root_seed)
    analyze_saved_campaign(tasks_dir, output_path, workers=workers, root_seed=root_seed)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=("full", "shard", "analyze"), default="full")
    parser.add_argument(
        "--workers",
        type=int,
        default=max(1, int(os.environ.get("SLURM_CPUS_PER_TASK", "16"))),
    )
    parser.add_argument("--num-shards", type=int, default=1)
    parser.add_argument("--shard-id", type=int, default=0)
    parser.add_argument(
        "--tasks-dir",
        type=str,
        default="fuzzy_ising_3d_v2/results/tasks",
    )
    parser.add_argument(
        "--output",
        type=str,
        default="fuzzy_ising_3d_v2/results/cluster_fuzzy_3d_ising_report.json",
    )
    parser.add_argument("--seed", type=int, default=20261209)
    args = parser.parse_args()
    if args.mode == "shard":
        run_shard_campaign(
            args.workers,
            args.tasks_dir,
            num_shards=args.num_shards,
            shard_id=args.shard_id,
            root_seed=args.seed,
        )
    elif args.mode == "analyze":
        analyze_saved_campaign(
            args.tasks_dir,
            args.output,
            workers=args.workers,
            root_seed=args.seed,
        )
    else:
        run_full_campaign(args.workers, args.output, root_seed=args.seed)


if __name__ == "__main__":
    main()
