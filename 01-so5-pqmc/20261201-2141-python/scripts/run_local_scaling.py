"""Local resource-monitored scaling benchmark (N=4..12 + probes N=16..48) and EPYC9755-384 projection (Phase 2)."""

import json
import os
from pathlib import Path
import sys

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from so5_sphere_qmc.parallel import run_parallel
from so5_sphere_qmc.resources import fit_scaling_model, predict_resources

OUT_DIR = Path(r"e:\AntigravityFiles\DQCP_PQMC\results\local_scaling")
TCC_REF = Path(r"e:\AntigravityFiles\DQCP_PQMC\results\tcc_reference\tcc_unified_N5_12.json")


def default_mala_step(n, dt=0.05):
    return round(float(0.95 / (n ** 0.35) * ((0.05 / dt) ** 0.25)), 3)


def default_pcn_step(n, dt=0.05):
    return round(float(min(0.92, 1.35 / (n ** 0.38) * ((0.05 / dt) ** 0.25))), 3)


def main():
    tcc = json.loads(TCC_REF.read_text(encoding="utf-8"))["sizes"] if TCC_REF.exists() else {}

    def g_for(n):
        return float(tcc[str(n)]["g_star"]) if str(n) in tcc else 1.0

    # Medium-size auto-tuned MALA vs pCN comparison + high-N timing/memory probes
    configs = [
        dict(n=4, g=1.0, theta=3.0, slices=60, warmup=80, sweeps=240, chains=16, workers=16, method="mala", step=default_mala_step(4), corr_steps=[0, 2, 4, 6, 8, 10]),
        dict(n=6, g=g_for(6), theta=3.0, slices=60, warmup=80, sweeps=240, chains=16, workers=16, method="mala", step=default_mala_step(6), corr_steps=[0, 2, 4, 6, 8, 10]),
        dict(n=6, g=g_for(6), theta=3.0, slices=60, warmup=80, sweeps=240, chains=16, workers=16, method="pcn", step=default_pcn_step(6), corr_steps=[0, 2, 4, 6, 8, 10]),
        dict(n=8, g=g_for(8), theta=3.0, slices=60, warmup=80, sweeps=200, chains=16, workers=16, method="mala", step=default_mala_step(8), corr_steps=[0, 2, 4, 6, 8, 10]),
        dict(n=8, g=g_for(8), theta=3.0, slices=60, warmup=80, sweeps=200, chains=16, workers=16, method="pcn", step=default_pcn_step(8), corr_steps=[0, 2, 4, 6, 8, 10]),
        dict(n=10, g=g_for(10), theta=3.0, slices=60, warmup=80, sweeps=160, chains=16, workers=16, method="pcn", step=default_pcn_step(10), corr_steps=[0, 2, 4, 6, 8, 10]),
        dict(n=12, g=g_for(12), theta=3.0, slices=60, warmup=80, sweeps=120, chains=16, workers=16, method="mala", step=default_mala_step(12), corr_steps=[0, 2, 4, 6, 8, 10]),
        dict(n=12, g=g_for(12), theta=3.0, slices=60, warmup=80, sweeps=120, chains=16, workers=16, method="pcn", step=default_pcn_step(12), corr_steps=[0, 2, 4, 6, 8, 10]),
        # High-N full-pipeline timing + RSS probes for both MALA and pCN
        dict(n=16, g=1.0, theta=3.0, slices=60, warmup=10, sweeps=20, chains=4, workers=4, method="mala", step=default_mala_step(16), corr_steps=[0, 2, 4, 6]),
        dict(n=16, g=1.0, theta=3.0, slices=60, warmup=10, sweeps=20, chains=4, workers=4, method="pcn", step=default_pcn_step(16), corr_steps=[0, 2, 4, 6]),
        dict(n=24, g=1.0, theta=3.0, slices=60, warmup=6, sweeps=12, chains=4, workers=4, method="pcn", step=default_pcn_step(24), corr_steps=[0, 2, 4, 6]),
        dict(n=32, g=1.0, theta=3.0, slices=60, warmup=4, sweeps=8, chains=4, workers=4, method="pcn", step=default_pcn_step(32), corr_steps=[0, 2, 4]),
        dict(n=48, g=1.0, theta=3.0, slices=60, warmup=2, sweeps=4, chains=2, workers=2, method="mala", step=default_mala_step(48), corr_steps=[0, 2]),
        dict(n=48, g=1.0, theta=3.0, slices=60, warmup=2, sweeps=4, chains=2, workers=2, method="pcn", step=default_pcn_step(48), corr_steps=[0, 2]),
    ]

    bench_rows = []
    for idx, cfg in enumerate(configs):
        print(
            f"[Scaling {idx+1}/{len(configs)}] N={cfg['n']:2d} method={cfg['method']:4s} "
            f"step={cfg['step']:.3f} slices={cfg['slices']} chains={cfg['chains']} sweeps={cfg['sweeps']}",
            flush=True,
        )
        res = run_parallel(
            n=cfg["n"], g=cfg["g"], theta=cfg["theta"], slices=cfg["slices"],
            warmup=cfg["warmup"], sweeps=cfg["sweeps"], chains=cfg["chains"],
            seed=620000 + idx * 100 + cfg["n"], step=cfg["step"],
            method=cfg["method"], backend="banded", workers=cfg["workers"],
            multipoles=True, correlator_tau_steps=cfg["corr_steps"],
            measure_every=1, n_anchors=1, auto_tune_step=True, monitor_interval=0.5,
        )
        uc = res["resources"]["unit_costs"]
        wa = res["resources"]["workers_aggregate"]
        corr_ch = res["correlators"]["channels"]
        row = {
            "n": cfg["n"],
            "g": cfg["g"],
            "theta": cfg["theta"],
            "slices": cfg["slices"],
            "method": cfg["method"],
            "step": cfg["step"],
            "tuned_step_mean": res["tuned_step_mean"],
            "chains": cfg["chains"],
            "workers": cfg["workers"],
            "chains_per_worker": wa["chains_per_worker_max"],
            "acceptance": res["acceptance"],
            "wall_seconds": res["wall_seconds"],
            "total_core_hours": wa["total_core_hours"],
            "parallel_efficiency": wa["parallel_efficiency"],
            "worker_peak_rss_mib": wa["max_worker_peak_rss_mib"],
            "slice_update_ms_per_chain": uc["slice_update_ms_per_chain"],
            "equal_measure_ms_per_chain": uc["equal_measure_ms_per_chain"],
            "correlator_ms_per_tau_per_chain": uc["correlator_ms_per_tau_per_chain"],
            "core_seconds_per_energy_ess": uc["core_seconds_per_energy_ess"],
            "energy": res["energy"],
            "energy_se": res["energy_se"],
            "m2_iso": res["multipoles"]["s0_iso"],
            "m2_iso_se": res["multipoles"]["s0_iso_se"],
            "r_iso": res["multipoles"]["r_iso"],
            "r_iso_se": res["multipoles"]["r_iso_se"],
            "so5_anisotropy": res["multipoles"]["so5_anisotropy"],
            "phi_gap_se": corr_ch["phi_perp"]["gap_se"],
            "current_J_gap_se": corr_ch["current_J"]["gap_se"],
            "tau_int_energy": res["tau_int_energy"],
        }
        bench_rows.append(row)
        print(
            f"   -> wall={row['wall_seconds']:.2f}s step->{row['tuned_step_mean']:.3f} acc={row['acceptance']:.3f} "
            f"t_slice={row['slice_update_ms_per_chain']:.4f}ms t_eq={row['equal_measure_ms_per_chain']:.3f}ms "
            f"t_corr/tau={row['correlator_ms_per_tau_per_chain']:.3f}ms "
            f"rss={row['worker_peak_rss_mib']:.1f}MiB core_s/ESS={row['core_seconds_per_energy_ess']} "
            f"J_se={row['current_J_gap_se']}"
        )

    model = fit_scaling_model(bench_rows)

    # Select optimal primary method for EPYC9755-384 projection (compare pCN vs MALA core_s/ESS at N=6,8,12)
    pcn_ess = [r["core_seconds_per_energy_ess"] for r in bench_rows if r["method"] == "pcn" and r["n"] in (6, 8, 12) and r["core_seconds_per_energy_ess"]]
    mala_ess = [r["core_seconds_per_energy_ess"] for r in bench_rows if r["method"] == "mala" and r["n"] in (6, 8, 12) and r["core_seconds_per_energy_ess"]]
    primary_method = "pcn" if (pcn_ess and mala_ess and sum(pcn_ess) < sum(mala_ess)) else "mala"
    print(f"\nAuto-tuned sampler comparison (N=6,8,12 mean core_s/ESS): pCN={sum(pcn_ess)/len(pcn_ess):.4f} vs MALA={sum(mala_ess)/len(mala_ess):.4f} -> primary={primary_method}")

    # Project EPYC9755-384 (256 physical Zen 5 cores, 367 GiB RAM, conservative 0.85 single-core speed factor)
    cluster_plan = [
        # Campaign A1: N=5,6,8,10,12 at g*(N), Theta=5.0 (slices=100, dt=0.05), 256 chains
        dict(label="A1_N05_gstar_dt05", n=5, slices=100, warmup=200, sweeps=1200, chains=256, workers=256, n_taus=7, n_anchors=3, measure_every=2, method=primary_method),
        dict(label="A1_N06_gstar_dt05", n=6, slices=100, warmup=200, sweeps=1200, chains=256, workers=256, n_taus=7, n_anchors=3, measure_every=2, method=primary_method),
        dict(label="A1_N08_gstar_dt05", n=8, slices=100, warmup=200, sweeps=1200, chains=256, workers=256, n_taus=7, n_anchors=3, measure_every=2, method=primary_method),
        dict(label="A1_N10_gstar_dt05", n=10, slices=100, warmup=200, sweeps=1000, chains=256, workers=256, n_taus=7, n_anchors=3, measure_every=2, method=primary_method),
        dict(label="A1_N12_gstar_dt05", n=12, slices=100, warmup=200, sweeps=1000, chains=256, workers=256, n_taus=7, n_anchors=3, measure_every=2, method=primary_method),
        # Fine dt=0.025 (slices=200) at N=5,6,8,10 for Richardson dt->0 extrapolation
        dict(label="A1_N05_gstar_dt025", n=5, slices=200, warmup=200, sweeps=800, chains=256, workers=256, n_taus=7, n_anchors=2, measure_every=2, method=primary_method),
        dict(label="A1_N06_gstar_dt025", n=6, slices=200, warmup=200, sweeps=800, chains=256, workers=256, n_taus=7, n_anchors=2, measure_every=2, method=primary_method),
        dict(label="A1_N08_gstar_dt025", n=8, slices=200, warmup=200, sweeps=800, chains=256, workers=256, n_taus=7, n_anchors=2, measure_every=2, method=primary_method),
        dict(label="A1_N10_gstar_dt025", n=10, slices=200, warmup=200, sweeps=800, chains=256, workers=256, n_taus=7, n_anchors=2, measure_every=2, method=primary_method),
        # Theta=2.5 (slices=50) convergence check at N=6,8,10 + MALA/pCN cross-check at N=8
        dict(label="A1_Th25_N6_8_10_x3", n=8, slices=50, warmup=150, sweeps=800, chains=256, workers=256, n_taus=7, n_anchors=2, measure_every=2, method=primary_method, count=3),
        dict(label="A1_N08_alt_sampler", n=8, slices=100, warmup=200, sweeps=1000, chains=256, workers=256, n_taus=7, n_anchors=3, measure_every=2, method="mala" if primary_method == "pcn" else "pcn"),
        # Campaign A2: Fixed-g scan g in {0.8, 0.9, 1.0, 1.1} across N=6,8,10,12 (16 runs)
        dict(label="A2_gscan_N06_x4", n=6, slices=100, warmup=160, sweeps=600, chains=256, workers=256, n_taus=6, n_anchors=2, measure_every=2, method=primary_method, count=4),
        dict(label="A2_gscan_N08_x4", n=8, slices=100, warmup=160, sweeps=600, chains=256, workers=256, n_taus=6, n_anchors=2, measure_every=2, method=primary_method, count=4),
        dict(label="A2_gscan_N10_x4", n=10, slices=100, warmup=160, sweeps=600, chains=256, workers=256, n_taus=6, n_anchors=2, measure_every=2, method=primary_method, count=4),
        dict(label="A2_gscan_N12_x4", n=12, slices=100, warmup=160, sweeps=600, chains=256, workers=256, n_taus=6, n_anchors=2, measure_every=2, method=primary_method, count=4),
        # Campaign B: N=16, 24, 32 crossing scan (5 g values each) + g=1.0 spectroscopy
        dict(label="B_N16_gscan_x5", n=16, slices=100, warmup=150, sweeps=500, chains=256, workers=256, n_taus=0, n_anchors=1, measure_every=2, method=primary_method, count=5),
        dict(label="B_N16_spec_g1", n=16, slices=100, warmup=180, sweeps=800, chains=256, workers=256, n_taus=7, n_anchors=2, measure_every=2, method=primary_method),
        dict(label="B_N24_gscan_x5", n=24, slices=100, warmup=120, sweeps=400, chains=256, workers=256, n_taus=0, n_anchors=1, measure_every=2, method=primary_method, count=5),
        dict(label="B_N24_spec_g1", n=24, slices=100, warmup=150, sweeps=600, chains=256, workers=256, n_taus=6, n_anchors=2, measure_every=2, method=primary_method),
        dict(label="B_N32_gscan_x5", n=32, slices=100, warmup=100, sweeps=320, chains=256, workers=256, n_taus=0, n_anchors=1, measure_every=2, method=primary_method, count=5),
        dict(label="B_N32_spec_g1", n=32, slices=100, warmup=120, sweeps=400, chains=256, workers=256, n_taus=6, n_anchors=1, measure_every=3, method=primary_method),
        # Campaign C: Flagship N=48 (96 fermions, 256 chains) + N=64 stress probe (128 workers)
        dict(label="C_N48_flagship_g1", n=48, slices=100, warmup=80, sweeps=240, chains=256, workers=256, n_taus=5, n_anchors=1, measure_every=4, method=primary_method),
        dict(label="C_N64_stress_probe", n=64, slices=80, warmup=20, sweeps=40, chains=128, workers=128, n_taus=3, n_anchors=1, measure_every=2, method=primary_method),
    ]

    projections = []
    tot_wall_s = 0.0
    tot_core_h = 0.0
    max_agg_ram_gib = 0.0
    print("\n=== EPYC9755-384 (256 physical cores, 367 GiB RAM) Projected Resources ===")
    for item in cluster_plan:
        cnt = item.get("count", 1)
        pred = predict_resources(
            model,
            n=item["n"], slices=item["slices"], warmup=item["warmup"], sweeps=item["sweeps"],
            chains=item["chains"], workers=item["workers"], n_taus=item["n_taus"],
            n_anchors=item["n_anchors"], measure_every=item["measure_every"],
            method=item["method"], core_speed_factor=0.85,
        )
        pred["label"] = item["label"]
        pred["count"] = cnt
        pred["total_wall_seconds"] = round(pred["predicted_wall_seconds"] * cnt, 2)
        pred["total_core_hours"] = round(pred["predicted_core_hours"] * cnt, 4)
        projections.append(pred)
        tot_wall_s += pred["total_wall_seconds"]
        tot_core_h += pred["total_core_hours"]
        max_agg_ram_gib = max(max_agg_ram_gib, pred["predicted_aggregate_rss_gib"])
        print(
            f"  {item['label']:22s}: wall={pred['total_wall_seconds']/60.0:6.2f} min  "
            f"core_h={pred['total_core_hours']:6.2f}  agg_RAM={pred['predicted_aggregate_rss_gib']:6.2f} GiB"
        )
    print(
        f"  TOTAL PROJECTED: wall={tot_wall_s/60.0:.2f} min, core_hours={tot_core_h:.2f}, "
        f"peak_agg_RAM={max_agg_ram_gib:.2f} GiB / 367 GiB"
    )

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    payload = {
        "primary_method": primary_method,
        "benchmark_rows": bench_rows,
        "scaling_model": model,
        "epyc9755_projections": projections,
        "epyc9755_totals": {
            "predicted_wall_minutes": round(tot_wall_s / 60.0, 2),
            "predicted_core_hours": round(tot_core_h, 2),
            "predicted_peak_aggregate_rss_gib": round(max_agg_ram_gib, 2),
        },
    }
    (OUT_DIR / "scaling_model.json").write_text(
        json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print(f"Wrote {OUT_DIR / 'scaling_model.json'}")


if __name__ == "__main__":
    main()
