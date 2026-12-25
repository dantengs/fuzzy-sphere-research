"""N=5..12 benchmark with physical projection lengths growing as sqrt(N).

Primary Theta >= 2.30 sqrt(N) (Theta_CFT ~ 10.7..12.6, rel_aniso < 1%);
diagnostic Theta >= 1.80 sqrt(N), rounded up to a common 0.08 grid. These are
predefined schedules, not fitted to ED. Primary insertions retain at least
1.0 sqrt(N) exterior projection on both sides (0.75 sqrt(N) for diagnostic).
A centered anchor (n_anchors=1) and even coarse lags give identical physical
insertion geometry at dt=0.04 and 0.02, including shifted singlet lags.
Unitary two-bridge importance sampling (bridge_weight=0.25) suppresses deep-
Theta heavy-tail variance spikes while preserving high reweighting ESS (~0.95).
"""

import argparse
import json
import math
import os
from pathlib import Path
import sys
from time import perf_counter

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from so5_sphere_qmc.critical_analysis import richardson_extrapolate_dt
from so5_sphere_qmc.parallel import merge_shard_files, run_parallel
from so5_sphere_qmc.resources import cpu_time_info, host_hardware_info, process_memory_info

OUT_DIR = ROOT / "results" / "n5_12_projection_scaled"
TCC_REF = ROOT / "results" / "tcc_reference" / "tcc_unified_N5_12.json"

def _ceil_grid(value, grid):
    return round(math.ceil(value / grid) * grid, 12)


PRIMARY_THETA_COEFF = 2.30
DIAG_THETA_COEFF = 1.80
PRIMARY_MIN_BUFFER_COEFF = 1.00
DIAG_MIN_BUFFER_COEFF = 0.75
DEFAULT_BRIDGE_WEIGHT = 0.25

PRIMARY_THETA_BY_N = {n: _ceil_grid(PRIMARY_THETA_COEFF * math.sqrt(n), 0.08) for n in range(5, 13)}
DIAG_THETA_BY_N = {n: _ceil_grid(DIAG_THETA_COEFF * math.sqrt(n), 0.08) for n in range(5, 13)}
MIN_BUFFER_TAU_BY_N = {n: _ceil_grid(PRIMARY_MIN_BUFFER_COEFF * math.sqrt(n), 0.04) for n in range(5, 13)}
DIAG_MIN_BUFFER_TAU_BY_N = {n: _ceil_grid(DIAG_MIN_BUFFER_COEFF * math.sqrt(n), 0.04) for n in range(5, 13)}

TAU_STEPS_DT04 = [2 * k for k in range(8)]  # 0, 2, ..., 14 -> taus = 0.00..0.56 (all even)
TAU_STEPS_DT02 = [4 * k for k in range(8)]  # 0, 4, ..., 28 -> exact same taus (all even)


def init_step(n, dt):
    return round(float(min(0.92, 1.35 / (n ** 0.38) * ((0.05 / dt) ** 0.25))), 3)


def _slices_for(theta, dt):
    slices = int(round(theta / dt))
    if slices < 2 or slices % 2 != 0:
        raise ValueError(f"theta={theta}, dt={dt} yields non-even slices={slices}")
    if abs(slices * dt - theta) > 1e-12:
        raise ValueError(f"theta={theta} is not an exact multiple of dt={dt}")
    return slices


def build_tasks(tcc_sizes, workers=256, bridge_weight=DEFAULT_BRIDGE_WEIGHT):
    tasks = []

    # Layer 1: Primary Richardson dt=0.04 & dt=0.02 pairs for all N=5..12
    for n in range(5, 13):
        g_val = float(tcc_sizes[str(n)]["g_star"])
        theta = PRIMARY_THETA_BY_N[n]
        tasks.append(dict(
            task_id=f"N{n:02d}_gstar_dt04",
            campaign="primary_dt04",
            n=n, g=g_val, theta=theta, dt=0.04, slices=_slices_for(theta, 0.04),
            warmup=300, sweeps=2000, chains=workers, workers=workers,
            method="pcn", step=init_step(n, 0.04), bridge_weight=float(bridge_weight),
            tau_steps=list(TAU_STEPS_DT04), n_anchors=1,
            min_buffer=int(round(MIN_BUFFER_TAU_BY_N[n] / 0.04)), measure_every=2,
            seed=20261202 + n * 100 + 4,
        ))
        tasks.append(dict(
            task_id=f"N{n:02d}_gstar_dt02",
            campaign="primary_dt02",
            n=n, g=g_val, theta=theta, dt=0.02, slices=_slices_for(theta, 0.02),
            warmup=300, sweeps=2400, chains=workers, workers=workers,
            method="pcn", step=init_step(n, 0.02), bridge_weight=float(bridge_weight),
            tau_steps=list(TAU_STEPS_DT02), n_anchors=1,
            min_buffer=int(round(MIN_BUFFER_TAU_BY_N[n] / 0.02)), measure_every=2,
            seed=20261202 + n * 100 + 2,
        ))

    # Layer 2: finite-Theta convergence diagnostic on the same physical lag grid.
    for n in range(5, 13):
        g_val = float(tcc_sizes[str(n)]["g_star"])
        theta = DIAG_THETA_BY_N[n]
        th_tag = f"{int(round(theta * 100)):04d}"
        tasks.append(dict(
            task_id=f"N{n:02d}_gstar_Th{th_tag}_dt04",
            campaign="finite_theta_diag",
            n=n, g=g_val, theta=theta, dt=0.04, slices=_slices_for(theta, 0.04),
            warmup=250, sweeps=1200, chains=workers, workers=workers,
            method="pcn", step=init_step(n, 0.04), bridge_weight=float(bridge_weight),
            tau_steps=list(TAU_STEPS_DT04), n_anchors=1,
            min_buffer=int(round(DIAG_MIN_BUFFER_TAU_BY_N[n] / 0.04)), measure_every=2,
            seed=20261260 + n * 100 + 4,
        ))

    return tasks


def _fmt_val(val, se=None, digits=4):
    if val is None:
        return "None"
    if se is None:
        return f"{val:.{digits}f}"
    return f"{val:.{digits}f}({se:.{digits}f})"


def _print_live_richardson(n, tcc_entry):
    p04 = OUT_DIR / f"N{n:02d}_gstar_dt04.json"
    p02 = OUT_DIR / f"N{n:02d}_gstar_dt02.json"
    if not (p04.exists() and p02.exists()):
        return
    c04 = json.loads(p04.read_text(encoding="utf-8"))
    c02 = json.loads(p02.read_text(encoding="utf-8"))
    rx = richardson_extrapolate_dt(c04, c02)

    ed_ch = tcc_entry["channels_gstar"]
    e0_r = rx["observables"].get("energy", {})
    phi_r = rx["gaps"].get("phi_perp", {})
    t_r = rx["gaps"].get("tensor_T", {})
    j_r = rx["gaps"].get("current_J", {})
    s_r = rx["gaps"].get("singlet_S", {})
    d_phi_r = rx["dimensions"].get("phi_perp", {})
    d_t_r = rx["dimensions"].get("tensor_T", {})
    d_s_r = rx["dimensions"].get("singlet_S", {})

    print(
        f"  >>> LIVE RICHARDSON N={n:02d} (Th={c04['theta']:.1f}) vs ED:\n"
        f"      E0    : PQMC={_fmt_val(e0_r.get('value'), e0_r.get('se'))} [{e0_r.get('status')}] | ED={tcc_entry['E0']:.4f}\n"
        f"      phi   : PQMC={_fmt_val(phi_r.get('value'), phi_r.get('se'))} [{phi_r.get('status')}] | ED={ed_ch['phi']['gap']:.4f} | Delta={_fmt_val(d_phi_r.get('value'), d_phi_r.get('se'))} vs {ed_ch['phi']['Delta']:.4f}\n"
        f"      T     : PQMC={_fmt_val(t_r.get('value'), t_r.get('se'))} [{t_r.get('status')}] | ED={ed_ch['tensor_T']['gap']:.4f} | Delta={_fmt_val(d_t_r.get('value'), d_t_r.get('se'))} vs {ed_ch['tensor_T']['Delta']:.4f}\n"
        f"      J     : PQMC={_fmt_val(j_r.get('value'), j_r.get('se'))} [{j_r.get('status')}] | ED={ed_ch['current_J']['gap']:.4f}\n"
        f"      S     : PQMC={_fmt_val(s_r.get('value'), s_r.get('se'))} [{s_r.get('status')}] | ED={ed_ch['singlet_S']['gap']:.4f} | Delta={_fmt_val(d_s_r.get('value'), d_s_r.get('se'))} vs {ed_ch['singlet_S']['Delta']:.4f}",
        flush=True,
    )


def _atomic_write_json(path, payload):
    tmp = path.with_suffix(".tmp.json")
    tmp.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    os.replace(tmp, path)


def _merge_all_shards(tasks, tcc_sizes, hw, t_campaign_0):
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
        # Verify complete shard set (e.g., s0of3..s2of3)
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
        print(
            f"  MERGED {tid} ({expected_k} shards -> {res['chains']} chains x {res['sweeps']} sw): "
            f"core_h={wa['total_core_hours']:.3f} rw_ess={res.get('reweight_ess_fraction', 1.0):.3f} | "
            f"E={_fmt_val(res['energy'], res['energy_se'])} rel_aniso={mp['so5_rel_anisotropy']:.4f} "
            f"phi={_fmt_val(ch['phi_perp'].get('gap'), ch['phi_perp'].get('gap_se'))} "
            f"J={_fmt_val(ch['current_J'].get('gap'), ch['current_J'].get('gap_se'))}",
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
            "energy": res["energy"], "energy_se": res["energy_se"],
            "m2_iso": mp["s0_iso"], "m2_iso_se": mp["s0_iso_se"],
            "so5_rel_anisotropy": mp["so5_rel_anisotropy"],
            "phi_gap": ch["phi_perp"].get("gap"), "phi_gap_se": ch["phi_perp"].get("gap_se"),
            "J_gap": ch["current_J"].get("gap"), "J_gap_se": ch["current_J"].get("gap_se"),
            "S_gap": ch["singlet_S"].get("gap"), "S_gap_se": ch["singlet_S"].get("gap_se"),
            "alpha_qmc": sc.get("alpha_qmc"), "alpha_qmc_se": sc.get("alpha_qmc_se"),
        })
        if cfg["campaign"] == "primary_dt02":
            _print_live_richardson(cfg["n"], tcc_sizes[str(cfg["n"])])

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
    print(
        f"\n=== MERGE SUMMARY: merged={merged_count}, completed={len(manifest_rows)}/{len(tasks)}, "
        f"missing={len(missing_tasks)}, total_core_h={tot_core_hours:.2f} ===",
        flush=True,
    )
    if missing_tasks:
        print(f"Missing tasks: {missing_tasks}", flush=True)
        sys.exit(1)


def main():
    parser = argparse.ArgumentParser(description="EPYC9755 N=5..12 deep-Theta PQMC vs ED benchmark runner.")
    parser.add_argument("--only-n", type=str, default=None, help="Comma-separated list of N values to run (e.g. '5' or '5,6').")
    parser.add_argument("--only-task", type=str, default=None, help="Comma-separated list of task_ids to run.")
    parser.add_argument("--shard-index", type=int, default=None, help="0-based shard index when splitting a task across nodes.")
    parser.add_argument("--shard-count", type=int, default=1, help="Total number of independent shards for selected task(s).")
    parser.add_argument("--merge-shards", action="store_true", help="Merge all completed shards and build final manifest.")
    args = parser.parse_args()

    t_campaign_0 = perf_counter()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    tcc_sizes = json.loads(TCC_REF.read_text(encoding="utf-8"))["sizes"]
    max_workers = int(os.environ.get("PQMC_WORKERS", "256"))
    bridge_weight = float(os.environ.get("PQMC_BRIDGE_WEIGHT", str(DEFAULT_BRIDGE_WEIGHT)))
    all_tasks = build_tasks(tcc_sizes, workers=max_workers, bridge_weight=bridge_weight)
    hw = host_hardware_info()

    if args.merge_shards:
        _merge_all_shards(all_tasks, tcc_sizes, hw, t_campaign_0)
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
    isolated_subset = (args.only_n is not None) or (args.only_task is not None) or sharded

    print(
        f"=== Starting EPYC9755-384 N=5..12 Audited PQMC vs ED Benchmark ===\n"
        f"Host: {hw['hostname']} | Platform: {hw['platform']} | logical_cpus={hw['cpu_count_logical']} | "
        f"total_ram={hw['sys_total_gib']} GiB | workers={max_workers} | tasks={len(tasks)} "
        f"| shard={f'{args.shard_index}/{args.shard_count}' if sharded else 'none'}",
        flush=True,
    )

    manifest_rows = []
    tot_core_hours = 0.0
    peak_agg_rss_gib = 0.0
    n_failed = 0

    for idx, cfg in enumerate(tasks, start=1):
        tid = cfg["task_id"]
        if sharded:
            if cfg["sweeps"] % args.shard_count != 0:
                raise ValueError(f"{tid}: sweeps={cfg['sweeps']} not divisible by shard_count={args.shard_count}")
            run_sweeps = cfg["sweeps"] // args.shard_count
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
                existing = json.loads(out_path.read_text(encoding="utf-8"))
                wa = existing["resources"]["workers_aggregate"]
                tot_core_hours += wa["total_core_hours"]
                peak_agg_rss_gib = max(peak_agg_rss_gib, wa["sum_worker_peak_rss_gib"])
                manifest_rows.append({
                    "task_id": tid, "campaign": cfg["campaign"], "status": "cached",
                    "n": cfg["n"], "g": cfg["g"], "theta": cfg["theta"],
                    "dt": cfg["dt"], "slices": cfg["slices"], "sweeps": existing["sweeps"],
                    "wall_seconds": existing["wall_seconds"],
                    "total_core_hours": wa["total_core_hours"],
                    "sum_worker_peak_rss_gib": wa["sum_worker_peak_rss_gib"],
                })
                if cfg["campaign"] == "primary_dt02":
                    _print_live_richardson(cfg["n"], tcc_sizes[str(cfg["n"])])
                continue

        print(
            f"\n[{idx:02d}/{len(tasks)}] RUN {shard_tag} | N={cfg['n']} g={cfg['g']:.6f} Th={cfg['theta']:.2f} "
            f"dt={cfg['dt']:.2f} L={cfg['slices']} sw={run_sweeps} wu={cfg['warmup']} "
            f"ch={cfg['chains']} bw={cfg['bridge_weight']:.2f} n_taus={len(cfg['tau_steps'])} n_anc={cfg['n_anchors']}",
            flush=True,
        )
        try:
            res = run_parallel(
                n=cfg["n"], g=cfg["g"], theta=cfg["theta"], slices=cfg["slices"],
                warmup=cfg["warmup"], sweeps=run_sweeps, chains=cfg["chains"],
                seed=run_seed, step=cfg["step"], method=cfg["method"], backend="banded",
                workers=cfg["workers"], batch_sweeps=None, checkpoint_dir=None, resume=False,
                multipoles=True, correlator_tau_steps=cfg["tau_steps"],
                measure_every=cfg["measure_every"], n_anchors=cfg["n_anchors"],
                min_buffer=cfg["min_buffer"], avg_spatial=True, auto_tune_step=True,
                bridge_weight=cfg["bridge_weight"],
                monitor_interval=1.0, progress_label=shard_tag,
                shard_export_path=shard_path,
            )
        except FloatingPointError as exc:
            n_failed += 1
            print(f"  FAIL_STABILITY {shard_tag}: {exc}", flush=True)
            manifest_rows.append({
                "task_id": shard_tag, "campaign": cfg["campaign"], "status": "failed_stability",
                "n": cfg["n"], "g": cfg["g"], "theta": cfg["theta"],
                "dt": cfg["dt"], "slices": cfg["slices"], "error": str(exc),
            })
            if not isolated_subset:
                _atomic_write_json(OUT_DIR / "manifest.json", {
                    "host": hw,
                    "completed_tasks": len(manifest_rows),
                    "failed_tasks": n_failed,
                    "total_tasks": len(tasks),
                    "elapsed_wall_seconds": round(perf_counter() - t_campaign_0, 2),
                    "cumulative_core_hours": round(tot_core_hours, 4),
                    "peak_aggregate_rss_gib": round(peak_agg_rss_gib, 4),
                    "tasks": manifest_rows,
                })
            continue

        res["task_id"] = shard_tag
        res["campaign"] = cfg["campaign"]
        _atomic_write_json(out_path, res)

        wa = res["resources"]["workers_aggregate"]
        uc = res["resources"]["unit_costs"]
        mp = res["multipoles"]
        ch = res["correlators"]["channels"]
        sc = res["correlators"]["self_calibrated"]
        tot_core_hours += wa["total_core_hours"]
        peak_agg_rss_gib = max(peak_agg_rss_gib, wa["sum_worker_peak_rss_gib"])

        print(
            f"  DONE {shard_tag}: wall={res['wall_seconds']:.2f}s core_h={wa['total_core_hours']:.3f} "
            f"eff={wa['parallel_efficiency']:.3f} agg_RSS={wa['sum_worker_peak_rss_gib']:.2f}GiB "
            f"step->{res['tuned_step_mean']:.3f} acc={res['acceptance']:.3f} "
            f"rw_ess={res.get('reweight_ess_fraction', 1.0):.3f} | "
            f"E={_fmt_val(res['energy'], res['energy_se'])} "
            f"rel_aniso={mp['so5_rel_anisotropy']:.4f} "
            f"phi={_fmt_val(ch['phi_perp'].get('gap'), ch['phi_perp'].get('gap_se'))} "
            f"J={_fmt_val(ch['current_J'].get('gap'), ch['current_J'].get('gap_se'))} "
            f"S={_fmt_val(ch['singlet_S'].get('gap'), ch['singlet_S'].get('gap_se'))}[{ch['singlet_S'].get('gap_method')}] "
            f"alpha={_fmt_val(sc.get('alpha_qmc'), sc.get('alpha_qmc_se'))}",
            flush=True,
        )

        manifest_rows.append({
            "task_id": shard_tag,
            "campaign": cfg["campaign"],
            "status": "completed",
            "n": cfg["n"],
            "g": cfg["g"],
            "theta": cfg["theta"],
            "dt": cfg["dt"],
            "slices": cfg["slices"],
            "sweeps": run_sweeps,
            "chains": cfg["chains"],
            "workers": cfg["workers"],
            "bridge_weight": cfg["bridge_weight"],
            "reweight_ess_fraction": res.get("reweight_ess_fraction"),
            "tuned_step_mean": res["tuned_step_mean"],
            "acceptance": res["acceptance"],
            "wall_seconds": res["wall_seconds"],
            "total_core_hours": wa["total_core_hours"],
            "parallel_efficiency": wa["parallel_efficiency"],
            "sum_worker_peak_rss_gib": wa["sum_worker_peak_rss_gib"],
            "slice_update_ms_per_chain": uc["slice_update_ms_per_chain"],
            "correlator_ms_per_tau_per_chain": uc["correlator_ms_per_tau_per_chain"],
            "energy": res["energy"],
            "energy_se": res["energy_se"],
            "m2_iso": mp["s0_iso"],
            "m2_iso_se": mp["s0_iso_se"],
            "r_iso": mp["r_iso"],
            "r_iso_se": mp["r_iso_se"],
            "so5_rel_anisotropy": mp["so5_rel_anisotropy"],
            "phi_gap": ch["phi_perp"].get("gap"),
            "phi_gap_se": ch["phi_perp"].get("gap_se"),
            "J_gap": ch["current_J"].get("gap"),
            "J_gap_se": ch["current_J"].get("gap_se"),
            "S_gap": ch["singlet_S"].get("gap"),
            "S_gap_se": ch["singlet_S"].get("gap_se"),
            "S_method": ch["singlet_S"].get("gap_method"),
            "alpha_qmc": sc.get("alpha_qmc"),
            "alpha_qmc_se": sc.get("alpha_qmc_se"),
        })

        if not isolated_subset:
            _atomic_write_json(OUT_DIR / "manifest.json", {
                "host": hw,
                "completed_tasks": len(manifest_rows),
                "failed_tasks": n_failed,
                "total_tasks": len(tasks),
                "elapsed_wall_seconds": round(perf_counter() - t_campaign_0, 2),
                "cumulative_core_hours": round(tot_core_hours, 4),
                "peak_aggregate_rss_gib": round(peak_agg_rss_gib, 4),
                "tasks": manifest_rows,
            })

        if (not sharded) and cfg["campaign"] == "primary_dt02":
            _print_live_richardson(cfg["n"], tcc_sizes[str(cfg["n"])])

    total_wall = perf_counter() - t_campaign_0
    if not isolated_subset:
        telem = {
            "slurm_job_id": os.environ.get("SLURM_JOB_ID"),
            "slurm_nodelist": os.environ.get("SLURM_JOB_NODELIST"),
            "host": hw,
            "total_tasks": len(tasks),
            "failed_tasks": n_failed,
            "total_wall_seconds": round(total_wall, 3),
            "total_wall_minutes": round(total_wall / 60.0, 3),
            "cumulative_worker_core_hours": round(tot_core_hours, 4),
            "peak_aggregate_worker_rss_gib": round(peak_agg_rss_gib, 4),
            "coordinator_cpu": cpu_time_info(),
            "coordinator_mem": process_memory_info(),
        }
        _atomic_write_json(OUT_DIR / "job_telemetry_summary.json", telem)
    print(
        f"\n=== FINISHED {len(tasks)} TASKS (failed={n_failed}) ===\n"
        f"Total wall: {total_wall / 60.0:.2f} min ({total_wall:.1f} s) | "
        f"Total core-hours: {tot_core_hours:.2f} | Peak agg RSS: {peak_agg_rss_gib:.2f} GiB",
        flush=True,
    )
    if n_failed > 0:
        sys.exit(1)


if __name__ == "__main__":
    main()
