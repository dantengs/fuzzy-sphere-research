"""256-core EPYC9755-384 production PQMC campaign (N=5..64) with incremental persistence & telemetry."""

import json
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

from so5_sphere_qmc.parallel import run_parallel
from so5_sphere_qmc.resources import cpu_time_info, host_hardware_info, process_memory_info

OUT_DIR = ROOT / "results" / "cluster_epyc9755"
CKPT_ROOT = OUT_DIR / "checkpoints"
TCC_REF = ROOT / "results" / "tcc_reference" / "tcc_unified_N5_12.json"


def init_step(n, method, dt=0.05):
    if method == "pcn":
        return round(float(min(0.92, 1.35 / (n ** 0.38) * ((0.05 / dt) ** 0.25))), 3)
    return round(float(0.95 / (n ** 0.35) * ((0.05 / dt) ** 0.25)), 3)


def build_tasks(tcc_sizes, workers=256):
    def g_star(n):
        return float(tcc_sizes[str(n)]["g_star"])

    tasks = []

    # ------------------------------------------------------------------
    # Campaign A1: Systematic Tcc g*(N) spectroscopy (N=5,6,8,10,12)
    #   + dt=0.025 Richardson dt->0 (N=5,6,8,10)
    #   + Theta=2.5 convergence (N=6,8,10)
    #   + MALA vs pCN sampler cross-check (N=8)
    # ------------------------------------------------------------------
    tau_u05 = list(range(0, 11))             # 0.00, 0.05, ..., 0.50 (11 uniform points)
    tau_u025 = [2 * k for k in range(0, 11)] # exact same physical taus at dt=0.025
    tau_u05_short = list(range(0, 9))        # 0.00, 0.05, ..., 0.40 (9 uniform points)

    for idx, (n, sw) in enumerate(((5, 1200), (6, 1200), (8, 1200), (10, 1000), (12, 1000))):
        tasks.append(dict(
            task_id=f"A1_N{n:02d}_gstar_dt05",
            campaign="A1_tcc_gstar",
            n=n, g=g_star(n), theta=5.0, slices=100,
            warmup=200, sweeps=sw, chains=workers, workers=workers,
            method="pcn", step=init_step(n, "pcn", 0.05),
            tau_steps=tau_u05, n_anchors=3, measure_every=2,
            seed=910100 + idx * 17 + n, batch_sweeps=None,
        ))

    for idx, n in enumerate((5, 6, 8, 10)):
        tasks.append(dict(
            task_id=f"A1_N{n:02d}_gstar_dt025",
            campaign="A1_tcc_dt025",
            n=n, g=g_star(n), theta=5.0, slices=200,
            warmup=200, sweeps=800, chains=workers, workers=workers,
            method="pcn", step=init_step(n, "pcn", 0.025),
            tau_steps=tau_u025, n_anchors=2, measure_every=2,
            seed=910200 + idx * 17 + n, batch_sweeps=None,
        ))

    for idx, n in enumerate((6, 8, 10)):
        tasks.append(dict(
            task_id=f"A1_N{n:02d}_gstar_Th25",
            campaign="A1_theta_conv",
            n=n, g=g_star(n), theta=2.5, slices=50,
            warmup=160, sweeps=800, chains=workers, workers=workers,
            method="pcn", step=init_step(n, "pcn", 0.05),
            tau_steps=tau_u05_short, n_anchors=2, measure_every=2,
            seed=910300 + idx * 17 + n, batch_sweeps=None,
        ))

    # MALA vs pCN exact cross-check at N=8, g*(8)
    tasks.append(dict(
        task_id="A1_N08_gstar_mala",
        campaign="A1_sampler_check",
        n=8, g=g_star(8), theta=5.0, slices=100,
        warmup=200, sweeps=1000, chains=workers, workers=workers,
        method="mala", step=init_step(8, "mala", 0.05),
        tau_steps=tau_u05, n_anchors=3, measure_every=2,
        seed=910408, batch_sweeps=None,
    ))

    # ------------------------------------------------------------------
    # Campaign A2: Fixed-g scan vs Tcc gscan_fig3 & gscan_stfig5 (N=6,8,10,12)
    # ------------------------------------------------------------------
    for n in (6, 8, 10, 12):
        for gi, g_val in enumerate((0.8, 0.9, 1.0, 1.1)):
            g_tag = f"{int(round(g_val * 100)):03d}"
            tasks.append(dict(
                task_id=f"A2_N{n:02d}_g{g_tag}",
                campaign="A2_tcc_gscan",
                n=n, g=g_val, theta=5.0, slices=100,
                warmup=160, sweeps=600, chains=workers, workers=workers,
                method="pcn", step=init_step(n, "pcn", 0.05),
                tau_steps=tau_u05_short, n_anchors=2, measure_every=2,
                seed=920000 + n * 100 + gi * 13, batch_sweeps=None,
            ))

    # ------------------------------------------------------------------
    # Campaign B: Large-sphere beyond-ED R_iso crossing & spectroscopy (N=16, 24, 32)
    # ------------------------------------------------------------------
    b_specs = {
        16: dict(scan_sw=500, spec_sw=800, scan_wu=150, spec_wu=180, taus=list(range(0, 9)), n_anc=2, me=2, bsw=None),
        24: dict(scan_sw=400, spec_sw=600, scan_wu=120, spec_wu=150, taus=list(range(0, 8)), n_anc=2, me=2, bsw=150),
        32: dict(scan_sw=320, spec_sw=400, scan_wu=100, spec_wu=120, taus=list(range(0, 7)), n_anc=1, me=3, bsw=100),
    }
    for n, sp in b_specs.items():
        for gi, g_val in enumerate((0.90, 0.95, 1.00, 1.05, 1.10)):
            g_tag = f"{int(round(g_val * 100)):03d}"
            is_spec = abs(g_val - 1.00) < 1e-9
            tasks.append(dict(
                task_id=f"B_N{n:02d}_g{g_tag}" + ("_spec" if is_spec else ""),
                campaign="B_large_n_spec" if is_spec else "B_large_n_crossing",
                n=n, g=g_val, theta=5.0, slices=100,
                warmup=sp["spec_wu"] if is_spec else sp["scan_wu"],
                sweeps=sp["spec_sw"] if is_spec else sp["scan_sw"],
                chains=workers, workers=workers,
                method="pcn", step=init_step(n, "pcn", 0.05),
                tau_steps=sp["taus"] if is_spec else None,
                n_anchors=sp["n_anc"] if is_spec else 1,
                measure_every=sp["me"] if is_spec else 1,
                seed=930000 + n * 100 + gi * 19,
                batch_sweeps=sp["bsw"] if is_spec else None,
            ))

    # ------------------------------------------------------------------
    # Campaign C: Flagship N=48 (96 fermions) + N=64 (128 fermions) stress probe
    # ------------------------------------------------------------------
    tasks.append(dict(
        task_id="C_N48_flagship_g100",
        campaign="C_flagship_N48",
        n=48, g=1.00, theta=5.0, slices=100,
        warmup=100, sweeps=280, chains=workers, workers=workers,
        method="pcn", step=init_step(48, "pcn", 0.05),
        tau_steps=[0, 1, 2, 3, 4, 5], n_anchors=1, measure_every=4,
        seed=940048, batch_sweeps=40,
    ))
    n64_workers = min(128, workers)
    tasks.append(dict(
        task_id="C_N64_stress_probe_g100",
        campaign="C_stress_N64",
        n=64, g=1.00, theta=4.0, slices=80,
        warmup=20, sweeps=40, chains=n64_workers, workers=n64_workers,
        method="pcn", step=init_step(64, "pcn", 0.05),
        tau_steps=[0, 1, 2], n_anchors=1, measure_every=2,
        seed=940064, batch_sweeps=20,
    ))

    return tasks


def main():
    t_campaign_0 = perf_counter()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    CKPT_ROOT.mkdir(parents=True, exist_ok=True)

    tcc_sizes = json.loads(TCC_REF.read_text(encoding="utf-8"))["sizes"]
    max_workers = int(os.environ.get("PQMC_WORKERS", "256"))
    tasks = build_tasks(tcc_sizes, workers=max_workers)

    hw = host_hardware_info()
    print(
        f"=== Starting EPYC9755-384 DQCP PQMC Production Campaign ===\n"
        f"Host: {hw['hostname']} | Platform: {hw['platform']} | logical_cpus={hw['cpu_count_logical']} | "
        f"total_ram={hw['sys_total_gib']} GiB | workers={max_workers} | total_tasks={len(tasks)}",
        flush=True,
    )

    manifest_rows = []
    tot_core_hours = 0.0
    peak_agg_rss_gib = 0.0

    for idx, cfg in enumerate(tasks, start=1):
        tid = cfg["task_id"]
        out_path = OUT_DIR / f"{tid}.json"
        if out_path.exists():
            print(f"[{idx:02d}/{len(tasks)}] SKIP existing {tid}", flush=True)
            existing = json.loads(out_path.read_text(encoding="utf-8"))
            wa = existing["resources"]["workers_aggregate"]
            tot_core_hours += wa["total_core_hours"]
            peak_agg_rss_gib = max(peak_agg_rss_gib, wa["sum_worker_peak_rss_gib"])
            manifest_rows.append({
                "task_id": tid, "campaign": cfg["campaign"], "status": "cached",
                "n": cfg["n"], "g": cfg["g"], "theta": cfg["theta"], "slices": cfg["slices"],
                "method": cfg["method"], "wall_seconds": existing["wall_seconds"],
                "total_core_hours": wa["total_core_hours"],
                "sum_worker_peak_rss_gib": wa["sum_worker_peak_rss_gib"],
            })
            continue

        ckpt_dir = (CKPT_ROOT / tid) if cfg["batch_sweeps"] else None
        print(
            f"\n[{idx:02d}/{len(tasks)}] RUN {tid} | N={cfg['n']} g={cfg['g']:.6f} Th={cfg['theta']} "
            f"L={cfg['slices']} method={cfg['method']} sw={cfg['sweeps']} ch={cfg['chains']} "
            f"n_taus={len(cfg['tau_steps']) if cfg['tau_steps'] else 0}",
            flush=True,
        )
        res = run_parallel(
            n=cfg["n"], g=cfg["g"], theta=cfg["theta"], slices=cfg["slices"],
            warmup=cfg["warmup"], sweeps=cfg["sweeps"], chains=cfg["chains"],
            seed=cfg["seed"], step=cfg["step"], method=cfg["method"], backend="banded",
            workers=cfg["workers"], batch_sweeps=cfg["batch_sweeps"],
            checkpoint_dir=ckpt_dir, resume=True,
            multipoles=True, correlator_tau_steps=cfg["tau_steps"],
            measure_every=cfg["measure_every"], n_anchors=cfg["n_anchors"],
            avg_spatial=True, auto_tune_step=True, monitor_interval=1.0,
            progress_label=tid,
        )
        res["task_id"] = tid
        res["campaign"] = cfg["campaign"]

        # Atomic JSON write
        tmp_json = out_path.with_suffix(".tmp.json")
        tmp_json.write_text(json.dumps(res, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        os.replace(tmp_json, out_path)

        wa = res["resources"]["workers_aggregate"]
        uc = res["resources"]["unit_costs"]
        mp = res["multipoles"]
        tot_core_hours += wa["total_core_hours"]
        peak_agg_rss_gib = max(peak_agg_rss_gib, wa["sum_worker_peak_rss_gib"])

        corr_info = ""
        if "correlators" in res:
            sc = res["correlators"]["self_calibrated"]
            ch = res["correlators"]["channels"]
            a_phi = res["correlators"].get("A_phi")
            j_g = ch["current_J"]["gap"]
            j_se = ch["current_J"]["gap_se"]
            s_g = ch["singlet_S"]["gap"]
            s_se = ch["singlet_S"]["gap_se"]
            corr_info = (
                f" | A_phi={a_phi:.4f} J_gap={j_g:.3f}({j_se:.3f}) "
                f"S_gap={s_g}({s_se}) alpha={sc['alpha_qmc']}"
                if (a_phi is not None and j_g is not None and j_se is not None) else ""
            )

        print(
            f"  DONE {tid}: wall={res['wall_seconds']:.2f}s core_h={wa['total_core_hours']:.3f} "
            f"eff={wa['parallel_efficiency']:.3f} agg_RSS={wa['sum_worker_peak_rss_gib']:.2f}GiB "
            f"step->{res['tuned_step_mean']:.3f} acc={res['acceptance']:.3f} "
            f"t_sl={uc['slice_update_ms_per_chain']:.4f}ms | "
            f"E={res['energy']:.4f}({res['energy_se']:.4f}) R_iso={mp['r_iso']:.5f}({mp['r_iso_se']:.5f}) "
            f"aniso={mp['so5_anisotropy']:.4f}{corr_info}",
            flush=True,
        )

        manifest_rows.append({
            "task_id": tid,
            "campaign": cfg["campaign"],
            "status": "completed",
            "n": cfg["n"],
            "g": cfg["g"],
            "theta": cfg["theta"],
            "slices": cfg["slices"],
            "method": cfg["method"],
            "sweeps": cfg["sweeps"],
            "chains": cfg["chains"],
            "workers": cfg["workers"],
            "tuned_step_mean": res["tuned_step_mean"],
            "acceptance": res["acceptance"],
            "wall_seconds": res["wall_seconds"],
            "total_core_hours": wa["total_core_hours"],
            "parallel_efficiency": wa["parallel_efficiency"],
            "max_worker_peak_rss_mib": wa["max_worker_peak_rss_mib"],
            "sum_worker_peak_rss_gib": wa["sum_worker_peak_rss_gib"],
            "slice_update_ms_per_chain": uc["slice_update_ms_per_chain"],
            "correlator_ms_per_tau_per_chain": uc["correlator_ms_per_tau_per_chain"],
            "core_seconds_per_energy_ess": uc["core_seconds_per_energy_ess"],
            "energy": res["energy"],
            "energy_se": res["energy_se"],
            "m2_iso": mp["s0_iso"],
            "m2_iso_se": mp["s0_iso_se"],
            "r_iso": mp["r_iso"],
            "r_iso_se": mp["r_iso_se"],
            "so5_anisotropy": mp["so5_anisotropy"],
        })

        # Update manifest incrementally after each task
        manifest = {
            "host": hw,
            "completed_tasks": len(manifest_rows),
            "total_tasks": len(tasks),
            "elapsed_wall_seconds": round(perf_counter() - t_campaign_0, 2),
            "cumulative_core_hours": round(tot_core_hours, 4),
            "peak_aggregate_rss_gib": round(peak_agg_rss_gib, 4),
            "tasks": manifest_rows,
        }
        m_tmp = OUT_DIR / "campaign_manifest.tmp.json"
        m_tmp.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        os.replace(m_tmp, OUT_DIR / "campaign_manifest.json")

    total_wall = perf_counter() - t_campaign_0
    telem = {
        "slurm_job_id": os.environ.get("SLURM_JOB_ID"),
        "slurm_nodelist": os.environ.get("SLURM_JOB_NODELIST"),
        "host": hw,
        "total_tasks": len(tasks),
        "total_wall_seconds": round(total_wall, 3),
        "total_wall_minutes": round(total_wall / 60.0, 3),
        "cumulative_worker_core_hours": round(tot_core_hours, 4),
        "peak_aggregate_worker_rss_gib": round(peak_agg_rss_gib, 4),
        "coordinator_cpu": cpu_time_info(),
        "coordinator_mem": process_memory_info(),
    }
    (OUT_DIR / "job_telemetry_summary.json").write_text(
        json.dumps(telem, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print(
        f"\n=== ALL {len(tasks)} TASKS COMPLETED ===\n"
        f"Total wall: {total_wall/60.0:.2f} min ({total_wall:.1f} s) | "
        f"Total core-hours: {tot_core_hours:.2f} | Peak agg RSS: {peak_agg_rss_gib:.2f} GiB",
        flush=True,
    )


if __name__ == "__main__":
    main()
