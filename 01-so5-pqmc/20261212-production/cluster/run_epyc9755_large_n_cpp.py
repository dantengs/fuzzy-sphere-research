"""EPYC 9755 5-node beyond-ED large-sphere deep-Theta spectroscopy campaign (C++17 CPU engine).

Covers N = 16, 20, 24, 32 at g = 1.0, dt = 0.04 using the exact same predefined
projection and exterior-buffer schedule as cluster/run_n5_12_ed_benchmark.py:
  - Primary Theta(N) = ceil_grid(2.30 * sqrt(N), 0.08), buffer = ceil_grid(1.00 * sqrt(N), 0.04)
  - Diagnostic Theta(N) = ceil_grid(1.80 * sqrt(N), 0.08), buffer = ceil_grid(0.75 * sqrt(N), 0.04)
  - Centered single anchor (n_anchors = 1), 8 even lags tau = 0.00..0.56 (measure_every = 2)
  - Unitary two-bridge importance sampling (bridge_weight = 0.25)
  - Zero-tape native C++17 streaming engine (engine = "cpp") with atomic batch checkpoints
"""

import argparse
import json
import math
import os
from pathlib import Path
import shutil
import sys
from time import perf_counter

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from cluster.run_n5_12_ed_benchmark import (
    DEFAULT_BRIDGE_WEIGHT,
    DIAG_MIN_BUFFER_COEFF,
    DIAG_THETA_COEFF,
    PRIMARY_MIN_BUFFER_COEFF,
    PRIMARY_THETA_COEFF,
    TAU_STEPS_DT04,
    _ceil_grid,
    _fmt_val,
    _slices_for,
    init_step,
)
from so5_sphere_qmc.parallel import merge_shard_files, run_parallel
from so5_sphere_qmc.resources import cpu_time_info, host_hardware_info, process_memory_info

OUT_DIR = ROOT / "results" / "large_n_cpp"
LARGE_NS = (16, 20, 24, 32)
PRIMARY_SWEEPS_BY_N = {16: 2000, 20: 1600, 24: 1600, 32: 1200}
PRIMARY_BATCH_BY_N = {16: 400, 20: 400, 24: 400, 32: 300}
DIAG_SWEEPS_BY_N = {16: 1000, 20: 1000, 24: 1000, 32: 1000}
DIAG_BATCH_BY_N = {16: 500, 20: 500, 24: 500, 32: 250}


def build_tasks(workers=192, bridge_weight=DEFAULT_BRIDGE_WEIGHT, engine="cpp"):
    tasks = []
    dt = 0.04
    for n in LARGE_NS:
        th_p = _ceil_grid(PRIMARY_THETA_COEFF * math.sqrt(n), 0.08)
        buf_p = _ceil_grid(PRIMARY_MIN_BUFFER_COEFF * math.sqrt(n), 0.04)
        th_p_tag = f"{int(round(th_p * 100)):04d}"
        tasks.append(dict(
            task_id=f"N{n:02d}_g100_Th{th_p_tag}_dt04",
            campaign="large_n_primary",
            n=n, g=1.0, theta=th_p, dt=dt, slices=_slices_for(th_p, dt),
            warmup=300, sweeps=PRIMARY_SWEEPS_BY_N[n], batch_sweeps=PRIMARY_BATCH_BY_N[n],
            chains=workers, workers=workers, engine=engine,
            method="pcn", step=init_step(n, dt), bridge_weight=float(bridge_weight),
            tau_steps=list(TAU_STEPS_DT04), n_anchors=1,
            min_buffer=int(round(buf_p / dt)), measure_every=2,
            seed=20261300 + n * 100 + 1,
        ))
        th_d = _ceil_grid(DIAG_THETA_COEFF * math.sqrt(n), 0.08)
        buf_d = _ceil_grid(DIAG_MIN_BUFFER_COEFF * math.sqrt(n), 0.04)
        th_d_tag = f"{int(round(th_d * 100)):04d}"
        tasks.append(dict(
            task_id=f"N{n:02d}_g100_Th{th_d_tag}_dt04",
            campaign="large_n_diag",
            n=n, g=1.0, theta=th_d, dt=dt, slices=_slices_for(th_d, dt),
            warmup=250, sweeps=DIAG_SWEEPS_BY_N[n], batch_sweeps=DIAG_BATCH_BY_N[n],
            chains=workers, workers=workers, engine=engine,
            method="pcn", step=init_step(n, dt), bridge_weight=float(bridge_weight),
            tau_steps=list(TAU_STEPS_DT04), n_anchors=1,
            min_buffer=int(round(buf_d / dt)), measure_every=2,
            seed=20261300 + n * 100 + 2,
        ))
    return tasks


def _atomic_write_json(path, payload):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp.json")
    tmp.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    os.replace(tmp, path)


def _merge_all_shards(tasks, hw):
    shard_dir = OUT_DIR / "shards"
    merged_count = 0
    for cfg in tasks:
        tid = cfg["task_id"]
        out_path = OUT_DIR / f"{tid}.json"
        if out_path.exists():
            continue
        shard_files = sorted(shard_dir.glob(f"{tid}_s*of*.pkl.gz"))
        if not shard_files:
            continue
        name_tail = shard_files[0].name.split("_s")[-1].replace(".pkl.gz", "")
        expected_k = int(name_tail.split("of")[1])
        expected_paths = [shard_dir / f"{tid}_s{i}of{expected_k}.pkl.gz" for i in range(expected_k)]
        missing = [str(p.name) for p in expected_paths if not p.exists()]
        if missing:
            raise RuntimeError(f"Incomplete shards for {tid}: missing {missing}")
        res = merge_shard_files(expected_paths)
        res["task_id"] = tid
        res["campaign"] = cfg["campaign"]
        _atomic_write_json(out_path, res)
        merged_count += 1
        wa = res["resources"]["workers_aggregate"]
        mp = res["multipoles"]
        ch = res["correlators"]["channels"]
        sc = res["correlators"]["self_calibrated"]
        print(
            f"  MERGED {tid} ({expected_k} shards -> {res['chains']} chains x {res['sweeps']} sw): "
            f"core_h={wa['total_core_hours']:.3f} rw_ess={res.get('reweight_ess_fraction', 1.0):.3f} | "
            f"E={_fmt_val(res['energy'], res['energy_se'])} rel_aniso={mp['so5_rel_anisotropy']:.4f} "
            f"r_iso={_fmt_val(mp['r_iso'], mp['r_iso_se'])} "
            f"phi={_fmt_val(ch['phi_perp'].get('gap'), ch['phi_perp'].get('gap_se'))} "
            f"T={_fmt_val(ch['tensor_T'].get('gap'), ch['tensor_T'].get('gap_se'))} "
            f"J={_fmt_val(ch['current_J'].get('gap'), ch['current_J'].get('gap_se'))} "
            f"S={_fmt_val(ch['singlet_S'].get('gap'), ch['singlet_S'].get('gap_se'))} "
            f"alpha={_fmt_val(sc.get('alpha_qmc'), sc.get('alpha_qmc_se'))}",
            flush=True,
        )

    manifest_rows = []
    tot_core_hours = 0.0
    peak_agg_rss_gib = 0.0
    missing_tasks = []
    for cfg in tasks:
        tid = cfg["task_id"]
        out_path = OUT_DIR / f"{tid}.json"
        if not out_path.exists():
            missing_tasks.append(tid)
            continue
        res = json.loads(out_path.read_text(encoding="utf-8"))
        wa = res["resources"]["workers_aggregate"]
        uc = res["resources"]["unit_costs"]
        mp = res["multipoles"]
        ch = res["correlators"]["channels"]
        sc = res["correlators"]["self_calibrated"]
        tot_core_hours += wa["total_core_hours"]
        peak_agg_rss_gib = max(peak_agg_rss_gib, wa["sum_worker_peak_rss_gib"])
        manifest_rows.append({
            "task_id": tid, "campaign": cfg["campaign"], "status": "completed",
            "engine": res.get("engine", "cpp"),
            "n": cfg["n"], "g": cfg["g"], "theta": cfg["theta"],
            "dt": cfg["dt"], "slices": cfg["slices"], "sweeps": res["sweeps"],
            "chains": res["chains"], "workers": res["workers"],
            "bridge_weight": res.get("bridge_weight", 0.0),
            "reweight_ess_fraction": res.get("reweight_ess_fraction"),
            "shard_count": res.get("shard_merge_info", {}).get("shard_count", 1),
            "wall_seconds": res["wall_seconds"],
            "total_core_hours": wa["total_core_hours"],
            "sum_worker_peak_rss_gib": wa["sum_worker_peak_rss_gib"],
            "slice_update_ms_per_chain": uc["slice_update_ms_per_chain"],
            "correlator_ms_per_tau_per_chain": uc["correlator_ms_per_tau_per_chain"],
            "energy": res["energy"], "energy_se": res["energy_se"],
            "m2_iso": mp["s0_iso"], "m2_iso_se": mp["s0_iso_se"],
            "r_iso": mp["r_iso"], "r_iso_se": mp["r_iso_se"],
            "so5_rel_anisotropy": mp["so5_rel_anisotropy"],
            "phi_gap": ch["phi_perp"].get("gap"), "phi_gap_se": ch["phi_perp"].get("gap_se"),
            "T_gap": ch["tensor_T"].get("gap"), "T_gap_se": ch["tensor_T"].get("gap_se"),
            "J_gap": ch["current_J"].get("gap"), "J_gap_se": ch["current_J"].get("gap_se"),
            "S_gap": ch["singlet_S"].get("gap"), "S_gap_se": ch["singlet_S"].get("gap_se"),
            "alpha_qmc": sc.get("alpha_qmc"), "alpha_qmc_se": sc.get("alpha_qmc_se"),
        })

    _atomic_write_json(OUT_DIR / "manifest.json", {
        "host": hw,
        "completed_tasks": len(manifest_rows),
        "missing_tasks": missing_tasks,
        "failed_tasks": len(missing_tasks),
        "total_tasks": len(tasks),
        "merged_sharded_tasks": merged_count,
        "cumulative_core_hours": round(tot_core_hours, 4),
        "peak_aggregate_rss_gib": round(peak_agg_rss_gib, 4),
        "tasks": manifest_rows,
    })

    print("\n=== FINITE-THETA CONVERGENCE CHECK (N=16, 20, 24, 32) ===", flush=True)
    by_key = {(r["n"], r["campaign"]): r for r in manifest_rows}
    for n in LARGE_NS:
        rp = by_key.get((n, "large_n_primary"))
        rd = by_key.get((n, "large_n_diag"))
        if rp and rd:
            print(
                f"  N={n:2d} | Diag Th={rd['theta']:.2f} ({rd['chains']}ch): "
                f"E={_fmt_val(rd['energy'], rd['energy_se'])} aniso={rd['so5_rel_anisotropy']:.4f} "
                f"phi={_fmt_val(rd['phi_gap'], rd['phi_gap_se'])} J={_fmt_val(rd['J_gap'], rd['J_gap_se'])}\n"
                f"       | Prim Th={rp['theta']:.2f} ({rp['chains']}ch): "
                f"E={_fmt_val(rp['energy'], rp['energy_se'])} aniso={rp['so5_rel_anisotropy']:.4f} "
                f"phi={_fmt_val(rp['phi_gap'], rp['phi_gap_se'])} J={_fmt_val(rp['J_gap'], rp['J_gap_se'])} "
                f"alpha={_fmt_val(rp['alpha_qmc'], rp['alpha_qmc_se'])}",
                flush=True,
            )

    print(
        f"\n=== MERGE SUMMARY: merged={merged_count}, completed={len(manifest_rows)}/{len(tasks)}, "
        f"missing={len(missing_tasks)}, total_core_h={tot_core_hours:.2f} ===",
        flush=True,
    )
    if missing_tasks:
        print(f"Missing tasks: {missing_tasks}", flush=True)
        sys.exit(1)


def main():
    parser = argparse.ArgumentParser(description="EPYC 9755 large-N (16..32) C++ PQMC spectroscopy runner.")
    parser.add_argument("--only-n", type=str, default=None)
    parser.add_argument("--only-task", type=str, default=None)
    parser.add_argument("--shard-index", type=int, default=None)
    parser.add_argument("--shard-count", type=int, default=1)
    parser.add_argument("--engine", choices=("cpp", "python"), default="cpp")
    parser.add_argument("--merge-shards", action="store_true")
    args = parser.parse_args()

    t_campaign_0 = perf_counter()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    max_workers = int(os.environ.get("PQMC_WORKERS", "192"))
    bridge_weight = float(os.environ.get("PQMC_BRIDGE_WEIGHT", str(DEFAULT_BRIDGE_WEIGHT)))
    all_tasks = build_tasks(workers=max_workers, bridge_weight=bridge_weight, engine=args.engine)
    hw = host_hardware_info()

    if args.merge_shards:
        _merge_all_shards(all_tasks, hw)
        return

    tasks = list(all_tasks)
    if args.only_n is not None:
        allow_n = {int(x.strip()) for x in args.only_n.split(",") if x.strip()}
        tasks = [t for t in tasks if t["n"] in allow_n]
    if args.only_task is not None:
        allow_t = {x.strip() for x in args.only_task.split(",") if x.strip()}
        tasks = [t for t in tasks if t["task_id"] in allow_t]
    if not tasks:
        raise ValueError("Task filter matched 0 tasks")

    sharded = args.shard_count > 1 or args.shard_index is not None
    if sharded:
        if args.shard_index is None or not (0 <= args.shard_index < args.shard_count):
            raise ValueError(f"Invalid shard-index={args.shard_index} for shard-count={args.shard_count}")
        (OUT_DIR / "shards").mkdir(parents=True, exist_ok=True)

    print(
        f"=== Starting EPYC9755 Large-N (16..32) Spectroscopy Campaign ({args.engine.upper()}) ===\n"
        f"Host: {hw['hostname']} | Platform: {hw['platform']} | logical_cpus={hw['cpu_count_logical']} | "
        f"total_ram={hw['sys_total_gib']} GiB | workers={max_workers} | tasks={len(tasks)} "
        f"| shard={f'{args.shard_index}/{args.shard_count}' if sharded else 'none'}",
        flush=True,
    )

    n_failed = 0
    for idx, cfg in enumerate(tasks, start=1):
        tid = cfg["task_id"]
        if sharded:
            # Each shard runs full sweeps per chain on `workers` independent chains;
            # merge_shard_files pools all K * workers chains together cleanly.
            run_sweeps = cfg["sweeps"]
            run_seed = cfg["seed"] + args.shard_index * 10000
            shard_tag = f"{tid}_s{args.shard_index}of{args.shard_count}"
            shard_path = OUT_DIR / "shards" / f"{shard_tag}.pkl.gz"
            out_path = OUT_DIR / "shards" / f"{shard_tag}.json"
            if shard_path.exists() and out_path.exists():
                print(f"[{idx:02d}/{len(tasks)}] SKIP existing shard {shard_tag}", flush=True)
                continue
        else:
            run_sweeps = cfg["sweeps"]
            run_seed = cfg["seed"]
            shard_tag = tid
            shard_path = None
            out_path = OUT_DIR / f"{tid}.json"
            if out_path.exists():
                print(f"[{idx:02d}/{len(tasks)}] SKIP existing {tid}", flush=True)
                continue

        ckpt_dir = OUT_DIR / "checkpoints" / shard_tag
        print(
            f"\n[{idx:02d}/{len(tasks)}] RUN {shard_tag} | engine={cfg['engine']} N={cfg['n']} "
            f"g={cfg['g']:.3f} Th={cfg['theta']:.2f} dt={cfg['dt']:.2f} L={cfg['slices']} "
            f"sw={run_sweeps} (batch={cfg['batch_sweeps']}) wu={cfg['warmup']} "
            f"ch={cfg['chains']} bw={cfg['bridge_weight']:.2f} min_buf={cfg['min_buffer']}",
            flush=True,
        )
        try:
            res = run_parallel(
                n=cfg["n"], g=cfg["g"], theta=cfg["theta"], slices=cfg["slices"],
                warmup=cfg["warmup"], sweeps=run_sweeps, chains=cfg["chains"],
                seed=run_seed, step=cfg["step"], method=cfg["method"], backend="banded",
                engine=cfg["engine"], workers=cfg["workers"],
                batch_sweeps=cfg["batch_sweeps"], checkpoint_dir=ckpt_dir, resume=True,
                multipoles=True, correlator_tau_steps=cfg["tau_steps"],
                measure_every=cfg["measure_every"], n_anchors=cfg["n_anchors"],
                min_buffer=cfg["min_buffer"], avg_spatial=True, auto_tune_step=True,
                bridge_weight=cfg["bridge_weight"],
                monitor_interval=2.0, progress_label=shard_tag,
                shard_export_path=shard_path,
            )
        except FloatingPointError as exc:
            n_failed += 1
            print(f"  FAIL_STABILITY {shard_tag}: {exc}", flush=True)
            continue

        res["task_id"] = shard_tag
        res["campaign"] = cfg["campaign"]
        _atomic_write_json(out_path, res)
        shutil.rmtree(ckpt_dir, ignore_errors=True)

        wa = res["resources"]["workers_aggregate"]
        uc = res["resources"]["unit_costs"]
        mp = res["multipoles"]
        ch = res["correlators"]["channels"]
        sc = res["correlators"]["self_calibrated"]
        print(
            f"  DONE {shard_tag}: wall={res['wall_seconds']:.1f}s core_h={wa['total_core_hours']:.3f} "
            f"eff={wa['parallel_efficiency']:.3f} agg_RSS={wa['sum_worker_peak_rss_gib']:.2f}GiB "
            f"slice={uc['slice_update_ms_per_chain']:.4f}ms/ch pair={uc['correlator_ms_per_tau_per_chain']:.3f}ms/ch "
            f"step->{res['tuned_step_mean']:.3f} acc={res['acceptance']:.3f} "
            f"rw_ess={res.get('reweight_ess_fraction', 1.0):.3f} | "
            f"E={_fmt_val(res['energy'], res['energy_se'])} rel_aniso={mp['so5_rel_anisotropy']:.4f} "
            f"r_iso={_fmt_val(mp['r_iso'], mp['r_iso_se'])} "
            f"phi={_fmt_val(ch['phi_perp'].get('gap'), ch['phi_perp'].get('gap_se'))} "
            f"J={_fmt_val(ch['current_J'].get('gap'), ch['current_J'].get('gap_se'))} "
            f"alpha={_fmt_val(sc.get('alpha_qmc'), sc.get('alpha_qmc_se'))}",
            flush=True,
        )

    total_wall = perf_counter() - t_campaign_0
    print(
        f"\n=== FINISHED {len(tasks)} TASK(S) (failed={n_failed}) | "
        f"wall={total_wall / 60.0:.2f} min | coord_mem={process_memory_info()['peak_rss_bytes'] / 1024**2:.1f} MiB | "
        f"coord_cpu={cpu_time_info()['self_cpu_s']:.1f}s ===",
        flush=True,
    )
    if n_failed > 0:
        sys.exit(1)


if __name__ == "__main__":
    main()
