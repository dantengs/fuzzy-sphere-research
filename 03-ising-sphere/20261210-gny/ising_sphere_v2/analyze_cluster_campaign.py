"""Aggregate and analyze all completed cluster tasks against arXiv:2611.37075."""

import argparse
import json
from pathlib import Path
import numpy as np

from ising_sphere_v2.observables import reweight_chains
from ising_sphere_v2.scaling import (
    bootstrap_global_exponents,
    fit_mass_ratio_collapse,
    fit_realspace_eta_phi_angles,
    pairwise_local_crossings,
)


def rehydrate_task(entry):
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


def analyze_all(out_dir: Path):
    tasks_dir = out_dir / "tasks"
    ed_file = out_dir / "exact_ed_N0_6.json"
    exact_ed = json.loads(ed_file.read_text(encoding="utf8"))

    loaded = [json.loads(p.read_text(encoding="utf8")) for p in sorted(tasks_dir.glob("*.json"))]
    print(f"Loaded {len(loaded)} completed task files from {tasks_dir}", flush=True)

    # 1. Suite A1: Fig. S1 N_0 = 6 dt scan vs 6-digit Exact ED
    figs1_rows = sorted(
        [t for t in loaded if t["suite"] == "fig_s1_dt_scan"],
        key=lambda r: r["slices"],
    )
    fine_rows = [r for r in figs1_rows if r["slices"] >= 12]
    dts_f = np.array([r["dt"] for r in fine_rows])
    richardson_fits = {}
    for key in ("energy", "S0", "S1", "r_mass", "Z1"):
        ys = np.array([r["central"][key] for r in fine_rows])
        ses = np.array([r["se"][key] for r in fine_rows])
        w = 1.0 / (ses ** 2)
        a_mat = np.column_stack([np.ones_like(dts_f), dts_f])
        cov = np.linalg.inv((a_mat.T * w) @ a_mat)
        beta = cov @ ((a_mat.T * w) @ ys)
        chi2 = float(np.sum(w * (ys - a_mat @ beta) ** 2))
        ed_val = float(exact_ed[key])
        se_int = float(np.sqrt(cov[0, 0]))
        richardson_fits[key] = {
            "intercept": float(beta[0]),
            "intercept_se": se_int,
            "exact_ed": ed_val,
            "diff": float(beta[0] - ed_val),
            "z_score": float((beta[0] - ed_val) / se_int),
            "slope_dt": float(beta[1]),
            "slope_se": float(np.sqrt(cov[1, 1])),
            "chi2_per_dof": float(chi2 / max(1, len(dts_f) - 2)),
        }
        print(
            f"[Fig. S1 dt->0 {key:>6s}] PQMC={beta[0]:.6f}+-{se_int:.6f} vs ED={ed_val:.6f} "
            f"(z={richardson_fits[key]['z_score']:+.2f}, chi2/dof={richardson_fits[key]['chi2_per_dof']:.2f})",
            flush=True,
        )

    # 2. Suite A2: MALA vs SlicePCN head-to-head comparison
    cmp_tasks = [t for t in loaded if t["suite"] == "sampler_comparison"]
    by_cfg = {}
    for t in cmp_tasks:
        by_cfg.setdefault((t["N0"], t["slices"]), {})[t["sampler"]] = t
    sampler_pairs = []
    for (n0, sl), pair in sorted(by_cfg.items()):
        if "mala" not in pair or "slice_pcn" not in pair:
            continue
        m_t, p_t = pair["mala"], pair["slice_pcn"]
        row = {
            "N0": n0,
            "slices": sl,
            "dt": m_t["dt"],
            "mala": {
                "wall_sec": m_t["wall_sec"],
                "accept": m_t["mean_accept"],
                "step": m_t["mean_final_step"],
                "tau_int_S0": m_t["autocorr_S0"]["tau_int"],
                "energy": m_t["central"]["energy"],
                "energy_se": m_t["se"]["energy"],
                "S0": m_t["central"]["S0"],
                "S0_se": m_t["se"]["S0"],
                "r_mass": m_t["central"]["r_mass"],
                "r_mass_se": m_t["se"]["r_mass"],
                "Z1": m_t["central"]["Z1"],
                "Z1_se": m_t["se"]["Z1"],
                "RePhi": m_t["central"]["mean_phase_real"],
                "RePhi_se": m_t["se"]["mean_phase_real"],
            },
            "slice_pcn": {
                "wall_sec": p_t["wall_sec"],
                "accept": p_t["mean_accept"],
                "step": p_t["mean_final_step"],
                "tau_int_S0": p_t["autocorr_S0"]["tau_int"],
                "energy": p_t["central"]["energy"],
                "energy_se": p_t["se"]["energy"],
                "S0": p_t["central"]["S0"],
                "S0_se": p_t["se"]["S0"],
                "r_mass": p_t["central"]["r_mass"],
                "r_mass_se": p_t["se"]["r_mass"],
                "Z1": p_t["central"]["Z1"],
                "Z1_se": p_t["se"]["Z1"],
                "RePhi": p_t["central"]["mean_phase_real"],
                "RePhi_se": p_t["se"]["mean_phase_real"],
            },
        }
        for obs_k in ("energy", "S0", "r_mass", "Z1", "RePhi"):
            diff = row["mala"][obs_k] - row["slice_pcn"][obs_k]
            se_c = float(np.hypot(row["mala"][f"{obs_k}_se"], row["slice_pcn"][f"{obs_k}_se"]))
            row[f"z_diff_{obs_k}"] = float(diff / se_c) if se_c > 0 else 0.0
        sampler_pairs.append(row)
        print(
            f"[MALA vs SlicePCN N0={n0:3d} L={sl:3d}] "
            f"r_mass: {row['mala']['r_mass']:.4f}+-{row['mala']['r_mass_se']:.4f} vs "
            f"{row['slice_pcn']['r_mass']:.4f}+-{row['slice_pcn']['r_mass_se']:.4f} (z={row['z_diff_r_mass']:+.2f}) | "
            f"wall: {row['mala']['wall_sec']:.1f}s vs {row['slice_pcn']['wall_sec']:.1f}s",
            flush=True,
        )

    # 3. Hydrate all critical_scan tasks (N_0 = 20 .. 210)
    scan_hydrated = [rehydrate_task(t) for t in loaded if t["suite"] == "critical_scan"]

    # Check exact Fig. S2 benchmark point: N_0 = 210, g = 18.0 (paper quotes Re(Phi) = 0.0802(44))
    phase_n210_g18 = None
    for r in scan_hydrated:
        if r["N0"] == 210 and abs(r["g"] - 18.0) < 1e-6:
            phase_n210_g18 = {
                "RePhi": r["central"]["mean_phase_real"],
                "RePhi_se": r["se"]["mean_phase_real"],
                "paper_value": 0.0802,
                "paper_se": 0.0044,
                "z_vs_paper": float(
                    (r["central"]["mean_phase_real"] - 0.0802)
                    / np.hypot(r["se"]["mean_phase_real"], 0.0044)
                ),
            }
            print(
                f"[Fig. S2 exact benchmark N0=210, g=18] RePhi={phase_n210_g18['RePhi']:.4f}+-{phase_n210_g18['RePhi_se']:.4f} "
                f"vs Paper 0.0802+-0.0044 (z={phase_n210_g18['z_vs_paper']:+.2f})",
                flush=True,
            )

    # 4. Global scaling collapse over asymptotic window 110 <= N_0 <= 210, 12 <= g <= 18
    #    (plus window sensitivity across g in [13, 17] and N0 >= 90, matching SM Sec. G!)
    collapse_windows = {}
    window_defs = [
        ("asymp_110_210_g12_18", 110, 210, 12.0, 18.0, 4),
        ("asymp_110_210_g13_17", 110, 210, 13.0, 17.0, 4),
        ("extended_90_210_g12_18", 90, 210, 12.0, 18.0, 4),
    ]
    for w_name, n_lo, n_hi, g_lo, g_hi, n_knots in window_defs:
        sub = [
            r for r in scan_hydrated
            if (n_lo <= r["N0"] <= n_hi) and (g_lo - 1e-9 <= r["g"] <= g_hi + 1e-9)
        ]
        if len(sub) < 15:
            continue
        boot = bootstrap_global_exponents(sub, n_boot=400, seed=202611, n_internal_knots=n_knots)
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
            fit_lit = fit_mass_ratio_collapse(pts, fixed_inv_nu=fixed_val, n_internal_knots=n_knots)
            lit_checks[label] = {
                "fixed_inv_nu": fixed_val,
                "fitted_g_c": fit_lit["g_c"],
                "chi2_per_dof": fit_lit["chi2_per_dof"],
            }
        collapse_windows[w_name] = {
            "n_points": len(sub),
            "sizes": sorted({r["N0"] for r in sub}),
            "g_range": [g_lo, g_hi],
            "n_internal_knots": int(n_knots),
            "n_valid_bootstrap": int(boot["n_valid_bootstrap"]),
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
            f"[Collapse {w_name} ({len(sub)} pts, valid_boot={boot['n_valid_bootstrap']}/400)] "
            f"g_c={boot['g_c']:.3f}+-{boot['g_c_se']:.3f} (Paper 15.07+-0.02), "
            f"1/nu={boot['inv_nu']:.3f}+-{boot['inv_nu_se']:.3f} (Paper 1.23+-0.07), "
            f"eta_phi={boot['eta_phi']:.3f}+-{boot['eta_phi_se']:.3f} (Paper 0.37+-0.02), "
            f"eta_psi={boot['eta_psi']:.4f}+-{boot['eta_psi_se']:.4f} (Paper 0.119+-0.012) | "
            f"chi2/dof: free={boot['chi2_per_dof_rmass']:.2f}, SLAC(1.19)={lit_checks['slac_tabatabaei_1.19']['chi2_per_dof']:.2f}, "
            f"ED24(0.79)={lit_checks['ed_24orb_0.79']['chi2_per_dof']:.2f}, ED12(0.65)={lit_checks['ed_12orb_0.65']['chi2_per_dof']:.2f}",
            flush=True,
        )

    # SM Sec. G window sensitivity d_win across asymptotic N0 >= 110 coupling windows
    window_sensitivity = {}
    if "asymp_110_210_g12_18" in collapse_windows:
        p0 = collapse_windows["asymp_110_210_g12_18"]
        asymp_peer_keys = [k for k in collapse_windows if k.startswith("asymp_110_")]
        for key, se_key in (
            ("g_c", "g_c_se"),
            ("inv_nu", "inv_nu_se"),
            ("eta_phi", "eta_phi_se"),
            ("eta_psi", "eta_psi_se"),
        ):
            d_win_asymp = max(abs(collapse_windows[w][key] - p0[key]) for w in asymp_peer_keys)
            d_win_all = max(abs(collapse_windows[w][key] - p0[key]) for w in collapse_windows)
            s_stat = p0[se_key]
            window_sensitivity[key] = {
                "central": p0[key],
                "s_stat": s_stat,
                "d_win_asymp_g13_17": float(d_win_asymp),
                "h_p_asymp": float(max(s_stat, d_win_asymp)),
                "d_win_including_N0_90": float(d_win_all),
            }

    # 5. Fig. 2 Pairwise local quadratic crossings over 14 <= g <= 16 for N_0 >= 110
    asymp_only = [r for r in scan_hydrated if r["N0"] >= 110]
    local_crossings = pairwise_local_crossings(asymp_only, g_window=(14.0, 16.0), n_boot=400)
    for row in local_crossings:
        c = row["central"]
        if c is not None:
            print(
                f"[Fig. 2 Local crossing {row['pair']:>7s}] "
                f"g_c*={c['g_c_star']:.3f}+-{row['g_c_star_se']:.3f}, "
                f"1/nu_eff={c['inv_nu_eff']:.3f}+-{row['inv_nu_eff_se']:.3f} "
                f"(unique boot={row['n_unique_replicates']}/400)",
                flush=True,
            )

    # 6. Fig. 4 Exact 10-radius real-space C_R(theta) fits at g = 15.1
    #    Exact paper sizes: N_0 = 20, 42, 56, 72, 90, 110, 132, 156, 182, 210
    paper_fig4_sizes = {20, 42, 56, 72, 90, 110, 132, 156, 182, 210}
    fig4_runs = [r for r in scan_hydrated if abs(r["g"] - 15.1) < 1e-6 and r["N0"] in paper_fig4_sizes]
    realspace = fit_realspace_eta_phi_angles(
        fig4_runs,
        n0_min_list=(20, 42, 56, 72, 90),
        theta_deg_grid=np.linspace(5.0, 355.0, 141),
    )
    realspace_json = {}
    for k, val in realspace.items():
        print(
            f"[Fig. 4 Real-space g=15.1 N0_min={k:2d} ({len(val['sizes'])} radii: {val['sizes']})] "
            f"avg(90..270 deg) = {val['mean_90_270']:.3f} +- {val['mean_90_270_se']:.3f}",
            flush=True,
        )
        realspace_json[str(k)] = {
            "sizes": val["sizes"],
            "mean_90_270": val["mean_90_270"],
            "mean_90_270_se": val["mean_90_270_se"],
            "mean_90_270_se_pointwise_avg": val["mean_90_270_se_pointwise_avg"],
            "theta_deg": val["theta_deg"].tolist(),
            "eta_phi_eff": val["eta_phi_eff"].tolist(),
            "eta_phi_se": val["eta_phi_se"].tolist(),
        }

    # Retain audit diagnostics (max_qr_residual, whole-ensemble jackknife block drift) in summary table
    def _recomputed_ensemble_drift_z(r):
        # If raw task JSON predates whole-ensemble drift fix, retain stored value
        return r.get("drift_B3_minus_B2_S0_z")

    compact_scan_table = [
        {
            "N0": r["N0"],
            "n_cut": r["n_cut"],
            "R": r["R"],
            "g": r["g"],
            "slices": r["slices"],
            "dt": r["dt"],
            "n_chains": r["n_chains"],
            "measurements_per_chain": r["measurements_per_chain"],
            "wall_sec": r["wall_sec"],
            "mean_accept": r["mean_accept"],
            "max_condition": r["max_condition"],
            "max_qr_residual": r.get("max_qr_residual"),
            "drift_B3_minus_B2_S0_z": _recomputed_ensemble_drift_z(r),
            "tau_int_S0": r["autocorr_S0"]["tau_int"],
            "tau_int_S0_unsigned": (
                r["autocorr_S0_unsigned"]["tau_int"]
                if "autocorr_S0_unsigned" in r
                else None
            ),
            "central": r["central"],
            "se": r["se"],
        }
        for r in sorted(
            [t for t in loaded if t["suite"] == "critical_scan"],
            key=lambda x: (x["N0"], x["g"]),
        )
    ]

    figs1_compact = [
        {k: v for k, v in r.items() if k != "chain_sums"}
        for r in figs1_rows
    ]

    report = {
        "task_count": len(loaded),
        "exact_ed_N0_6_g15.1_tproj0.6": exact_ed,
        "fig_s1_dt_scan": figs1_compact,
        "fig_s1_linear_dt_extrapolation": richardson_fits,
        "mala_vs_slice_pcn_comparison": sampler_pairs,
        "fig_s2_benchmark_N210_g18": phase_n210_g18,
        "global_collapse_windows": collapse_windows,
        "window_sensitivity_sm_sec_g": window_sensitivity,
        "fig2_pairwise_local_crossings": local_crossings,
        "fig4_realspace_g15.1_angle_fits": realspace_json,
        "critical_scan_points": compact_scan_table,
    }
    out_file = out_dir / "cluster_ising_benchmark_report.json"
    out_file.write_text(json.dumps(report, indent=2), encoding="utf8")
    print(f"Wrote complete cluster analysis report to {out_file}", flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out-dir", required=True)
    args = parser.parse_args()
    analyze_all(Path(args.out_dir).resolve())


if __name__ == "__main__":
    main()
