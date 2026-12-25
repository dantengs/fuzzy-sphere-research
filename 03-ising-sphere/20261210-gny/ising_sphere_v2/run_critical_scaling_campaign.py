"""Multi-size spherical PQMC campaign matching Figs. 1-4, Fig. S2, and Table I of arXiv:2611.37075.

Runs:
1. Radius scan at g = 15.1 (~ g_c), t_proj = 0.6 across N_0 = 20, 30, 42, 56, 72, 90, 110, 132
   to reconstruct real-space mass correlations C_R(theta) and test eta_phi^{eff}(theta) [Fig. 4].
2. Multi-size coupling scan across g in [12, 18] for N_0 = 30, 42, 56, 72, 90 and near-critical
   g in [14, 16] for N_0 = 110 to test:
   - Mean phase Re(Phi) vs (N_0, g) [Fig. S2],
   - Local quadratic crossings g_c^* and slope quotients 1/nu_eff [Fig. 2, Eq. (9)],
   - Global inverse-variance spline collapse for (g_c, 1/nu, eta_phi, eta_psi) and
     fixed-1/nu chi^2/dof discrimination against small-sphere ED [Figs. 1 & 3, Table I].
"""

from concurrent.futures import ProcessPoolExecutor
import json
import multiprocessing
import os
from pathlib import Path
import time
import numpy as np

from ising_sphere_v2.parallel import default_slices_for_tproj, run_ising_chains
from ising_sphere_v2.scaling import (
    bootstrap_global_exponents,
    fit_mass_ratio_collapse,
    fit_realspace_eta_phi_angles,
    pairwise_local_crossings,
)


def _serialize_run_compact(res):
    """Retain full per-chain complex sums for exact whole-chain jackknife/bootstrap."""
    c = res["summary"]["central"]
    se = res["summary"]["se"]
    return {
        "n_cut": res["n_cut"],
        "N0": res["N0"],
        "R": res["R"],
        "g": res["g"],
        "slices": res["slices"],
        "dt": res["dt"],
        "Theta": res["Theta"],
        "t_proj": res["t_proj"],
        "sampler": res["sampler"],
        "warmup_pairs": res["warmup_pairs"],
        "measurements_per_chain": res["measurements_per_chain"],
        "mean_accept": res["mean_accept"],
        "mean_final_step": res["mean_final_step"],
        "max_condition": res["max_condition"],
        "max_qr_residual": res["max_qr_residual"],
        "autocorr_S0": res["autocorr_S0"],
        "drift_B3_minus_B2_S0_z": res["drift_B3_minus_B2_S0_z"],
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


def _rehydrate_run(entry):
    from ising_sphere_v2.observables import reweight_chains

    chains = []
    for cs in entry["chain_sums"]:
        chains.append({
            "chain_id": cs["chain_id"],
            "count": cs["count"],
            "phase_sum": complex(cs["phase_re"], cs["phase_im"]),
            "energy_sum": complex(cs["energy_re"], cs["energy_im"]),
            "S_ell_sum": np.asarray(cs["S_ell_re"]) + 1j * np.asarray(cs["S_ell_im"]),
            "Z_k_sum": np.asarray(cs["Z_k_re"]) + 1j * np.asarray(cs["Z_k_im"]),
        })
    summary = reweight_chains(chains, radius=entry["R"])
    return {**entry, "chains": chains, "summary": summary}


def build_schedule():
    """Return ordered list of (n_cut, g, warmup_pairs, measurements) points.

    Uses 28 independent chains per point. Since measured tau_int(S0) ~ 0.55-0.62,
    50-200 post-warmup sweeps per chain yield 1,400-5,600 effectively independent samples.
    """
    schedule = []
    # 1. Near-critical g = 15.1 radius scan across N_0 = 20, 30, 42, 56, 72, 90, 110, 132
    radius_budget = {
        4: (45, 200),   # N0 = 20  (5,600 samples)
        5: (45, 180),   # N0 = 30  (5,040 samples)
        6: (40, 150),   # N0 = 42  (4,200 samples)
        7: (35, 120),   # N0 = 56  (3,360 samples)
        8: (35, 95),    # N0 = 72  (2,660 samples)
        9: (30, 75),    # N0 = 90  (2,100 samples)
        10: (25, 55),   # N0 = 110 (1,540 samples)
        11: (25, 42),   # N0 = 132 (1,176 samples)
    }
    for nc, (w, m) in radius_budget.items():
        schedule.append((nc, 15.1, w, m))

    # 2. Multi-size coupling scan across g in [12, 18] for N_0 = 30, 42, 56, 72, 90
    scan_couplings_full = (12.0, 14.0, 14.5, 15.5, 16.0, 18.0)
    scan_budget = {
        5: (40, 140),   # N0 = 30
        6: (35, 120),   # N0 = 42
        7: (30, 95),    # N0 = 56
        8: (30, 75),    # N0 = 72
        9: (25, 55),    # N0 = 90
    }
    for nc, (w, m) in scan_budget.items():
        for g_val in scan_couplings_full:
            schedule.append((nc, g_val, w, m))

    # 3. Near-critical [14, 16] couplings at N0 = 110 (n_cut = 10) for the 90/110 crossing & collapse
    for g_val in (14.0, 14.5, 15.5, 16.0):
        schedule.append((10, g_val, 25, 48))

    return schedule


def main():
    for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[k] = "1"

    out_dir = Path(__file__).resolve().parent / "results"
    out_dir.mkdir(parents=True, exist_ok=True)
    ckpt_path = out_dir / "scaling_campaign_raw.json"

    saved = {}
    if ckpt_path.exists():
        raw_loaded = json.loads(ckpt_path.read_text(encoding="utf8"))
        for item in raw_loaded.get("runs", []):
            saved[(item["n_cut"], round(item["g"], 4))] = item

    schedule = build_schedule()
    t_all = time.perf_counter()
    n_chains = 28
    n_workers = 28

    ctx = multiprocessing.get_context("spawn")
    with ProcessPoolExecutor(max_workers=n_workers, mp_context=ctx) as pool:
        for idx, (nc, g_val, warm, meas) in enumerate(schedule, 1):
            key = (nc, round(g_val, 4))
            if key in saved:
                c = saved[key]["central"]
                print(
                    f"[{idx:2d}/{len(schedule)}] Cached n_cut={nc:2d} (N0={nc*(nc+1):3d}), g={g_val:4.1f}: "
                    f"r_mass={c['r_mass']:.4f}, RePhi={c['mean_phase_real']:.4f}",
                    flush=True,
                )
                continue

            slices, dt, _, _ = default_slices_for_tproj(nc, t_proj=0.6, max_dt=0.1)
            t0 = time.perf_counter()
            res = run_ising_chains(
                n_cut=nc,
                g=g_val,
                slices=slices,
                dt=dt,
                chain_ids=range(n_chains),
                root_seed=20261100 + nc * 100 + int(round(g_val * 10)),
                task_id=f"scan_nc{nc}_g{g_val:.2f}",
                warmup_pairs=warm,
                measurements=meas,
                measure_every=1,
                sampler="mala",
                processes=n_workers,
                executor=pool,
            )
            wall = time.perf_counter() - t0
            compact = _serialize_run_compact(res)
            compact["wall_sec"] = wall
            saved[key] = compact
            ckpt_path.write_text(
                json.dumps({"runs": list(saved.values())}, indent=2),
                encoding="utf8",
            )
            c = compact["central"]
            se = compact["se"]
            print(
                f"[{idx:2d}/{len(schedule)}] Done n_cut={nc:2d} (N0={compact['N0']:3d}, L={slices:2d}, dt={dt:.4f}) g={g_val:4.1f} | "
                f"r_mass={c['r_mass']:.4f}+-{se['r_mass']:.4f}, S0={c['S0']:.3f}, Z1={c['Z1']:.4f}, "
                f"RePhi={c['mean_phase_real']:.4f}+-{se['mean_phase_real']:.4f}, cond={compact['max_condition']:.1f}, wall={wall:.1f}s",
                flush=True,
            )

    hydrated = [_rehydrate_run(v) for v in saved.values()]

    # 1. Global collapse across size windows N0 >= 42, 56, 72
    collapse_windows = {}
    for n0_min in (42, 56, 72):
        sub = [r for r in hydrated if r["N0"] >= n0_min]
        boot = bootstrap_global_exponents(sub, n_boot=400, seed=202611 + n0_min, n_internal_knots=3)
        pts = [
            {
                "N0": r["N0"],
                "g": r["g"],
                "r_mass": r["summary"]["central"]["r_mass"],
                "r_mass_se": r["summary"]["se"]["r_mass"],
            }
            for r in sub
        ]
        lit_checks = {}
        for label, fixed_val in (
            ("paper_pqmc_1.23", 1.23),
            ("slac_tabatabaei_1.19", 1.19),
            ("slac_yu_1.18", 1.18),
            ("bootstrap_1.26", 1.26),
            ("ed_24orb_0.79", 0.79),
            ("ed_12orb_0.65", 0.65),
        ):
            fit_lit = fit_mass_ratio_collapse(pts, fixed_inv_nu=fixed_val, n_internal_knots=3)
            lit_checks[label] = {
                "fixed_inv_nu": fixed_val,
                "fitted_g_c": fit_lit["g_c"],
                "chi2_per_dof": fit_lit["chi2_per_dof"],
            }
        collapse_windows[f"N0_ge_{n0_min}"] = {
            "n_points": len(sub),
            "sizes": sorted({r["N0"] for r in sub}),
            "g_c": boot["g_c"],
            "g_c_se": boot["g_c_se"],
            "inv_nu": boot["inv_nu"],
            "inv_nu_se": boot["inv_nu_se"],
            "eta_phi": boot["eta_phi"],
            "eta_phi_se": boot["eta_phi_se"],
            "eta_psi": boot["eta_psi"],
            "eta_psi_se": boot["eta_psi_se"],
            "chi2_per_dof_rmass": boot["chi2_per_dof_rmass"],
            "chi2_per_dof_S0": boot["chi2_per_dof_S0"],
            "chi2_per_dof_Z1": boot["chi2_per_dof_Z1"],
            "literature_fixed_inv_nu_tests": lit_checks,
        }
        print(
            f"[Global collapse N0>={n0_min:2d} ({len(sub)} pts)] "
            f"g_c={boot['g_c']:.3f}+-{boot['g_c_se']:.3f}, "
            f"1/nu={boot['inv_nu']:.3f}+-{boot['inv_nu_se']:.3f}, "
            f"eta_phi={boot['eta_phi']:.3f}+-{boot['eta_phi_se']:.3f}, "
            f"eta_psi={boot['eta_psi']:.4f}+-{boot['eta_psi_se']:.4f}, "
            f"chi2/dof={boot['chi2_per_dof_rmass']:.2f} "
            f"(fixed 1.23 -> {lit_checks['paper_pqmc_1.23']['chi2_per_dof']:.2f}, "
            f"ED 0.79 -> {lit_checks['ed_24orb_0.79']['chi2_per_dof']:.2f}, "
            f"ED 0.65 -> {lit_checks['ed_12orb_0.65']['chi2_per_dof']:.2f})",
            flush=True,
        )

    # 2. Local pairwise quadratic crossings over 14 <= g <= 16
    crossings = pairwise_local_crossings(hydrated, g_window=(14.0, 16.0), n_boot=400)
    for row in crossings:
        c = row["central"]
        if c is not None:
            print(
                f"[Local crossing {row['pair']:>7s}] "
                f"g_c*={c['g_c_star']:.3f}+-{row['g_c_star_se']:.3f}, "
                f"1/nu_eff={c['inv_nu_eff']:.3f}+-{row['inv_nu_eff_se']:.3f} "
                f"(valid boot={row['n_unique_replicates']}/400)",
                flush=True,
            )

    # 3. Real-space angular fits at g = 15.1
    crit_runs = [r for r in hydrated if abs(r["g"] - 15.1) < 1e-6]
    realspace = fit_realspace_eta_phi_angles(
        crit_runs, n0_min_list=(20, 30, 42, 56, 72), theta_deg_grid=np.linspace(10.0, 350.0, 69)
    )
    realspace_json = {}
    for k, val in realspace.items():
        print(
            f"[Real-space g=15.1 N0_min={k:2d} sizes={val['sizes']}] "
            f"mean eta_phi^eff (90..270 deg) = {val['mean_90_270']:.3f} +- {val['mean_90_270_se']:.3f}",
            flush=True,
        )
        realspace_json[str(k)] = {
            "sizes": val["sizes"],
            "mean_90_270": val["mean_90_270"],
            "mean_90_270_se": val["mean_90_270_se"],
            "theta_deg": val["theta_deg"].tolist(),
            "eta_phi_eff": val["eta_phi_eff"].tolist(),
            "eta_phi_se": val["eta_phi_se"].tolist(),
        }

    summary_out = {
        "total_wall_sec": time.perf_counter() - t_all,
        "global_collapse_windows": collapse_windows,
        "pairwise_local_crossings": crossings,
        "realspace_g15.1_angle_fits": realspace_json,
    }
    summary_path = out_dir / "scaling_analysis_summary.json"
    summary_path.write_text(json.dumps(summary_out, indent=2), encoding="utf8")
    print(f"Saved {summary_path} (total campaign elapsed {summary_out['total_wall_sec']:.1f}s)", flush=True)


if __name__ == "__main__":
    main()
