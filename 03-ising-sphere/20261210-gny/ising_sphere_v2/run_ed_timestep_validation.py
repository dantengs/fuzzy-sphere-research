"""Reproduce Fig. S1 (N_0=6, g=15.1 dt scan vs ED) and compare MALA vs SlicePCN."""

import json
from pathlib import Path
import time
import numpy as np

from ising_sphere_v2 import (
    CenteredDensityPropagator,
    ed,
    run_ising_chains,
    verify_path_high_precision,
)
from ising_sphere_v2.parallel import default_slices_for_tproj


def main():
    out_dir = Path(__file__).resolve().parent / "results"
    out_dir.mkdir(parents=True, exist_ok=True)

    t_start = time.perf_counter()
    exact = ed.exact_projected_observables(2, g=15.1, t_proj=0.6)
    theta = exact["Theta"]
    print(
        f"[Exact ED N0=6, g=15.1, t_proj=0.6] "
        f"E = {exact['energy']:.6f}, S0 = {exact['S0']:.6f}, "
        f"S1 = {exact['S1']:.6f}, r_mass = {exact['r_mass']:.6f}, Z1 = {exact['Z1']:.6f}"
    )

    # Exact 7 time steps displayed in Fig. S1 (ed_energy.pdf) of arXiv:2611.37075:
    # Theta = 0.6 * sqrt(3) = 1.0392304845
    # L_tau = 4, 6, 12, 22, 42, 84, 168
    slices_list = (4, 6, 12, 22, 42, 84, 168)
    dt_scan_mala = []
    worst_hp_checks = []

    for slices in slices_list:
        dt = theta / slices
        # Scale measurements slightly for L_tau=168 to keep total runtime crisp while SE <= 0.001
        n_chains = 24
        n_meas = 1200 if slices <= 42 else (900 if slices == 84 else 700)
        warmup = 250 if slices <= 84 else 200
        t0 = time.perf_counter()
        res = run_ising_chains(
            n_cut=2,
            g=15.1,
            slices=slices,
            dt=dt,
            chain_ids=range(n_chains),
            root_seed=20261127,
            task_id=f"fig_s1_mala_L{slices}",
            warmup_pairs=warmup,
            measurements=n_meas,
            measure_every=1,
            sampler="mala",
            processes=24,
            check_density_energy=(slices in (4, 42)),
            track_worst_path=(slices in (12, 84)),
        )
        wall = time.perf_counter() - t0
        c = res["summary"]["central"]
        se = res["summary"]["se"]
        z_e = (c["energy"] - exact["energy"]) / se["energy"]
        z_s0 = (c["S0"] - exact["S0"]) / se["S0"]
        print(
            f"  [MALA L={slices:3d} dt={dt:.6f}] "
            f"E={c['energy']:.6f}+-{se['energy']:.6f} (z_ED={z_e:+.2f}), "
            f"S0={c['S0']:.6f}+-{se['S0']:.6f} (z_ED={z_s0:+.2f}), "
            f"RePhi={c['mean_phase_real']:.4f}, acc={res['mean_accept']:.3f}, "
            f"cond={res['max_condition']:.2f}, wall={wall:.1f}s"
        )

        hp_info = None
        if slices in (12, 84):
            worst_chain = max(res["chains"], key=lambda r: r["worst_mid"]["overlap_condition"])
            prop = CenteredDensityPropagator(2, 15.1, dt)
            w_fields = worst_chain["worst_mid"]["fields"]
            w_layers = [prop.layer(w_fields[t]) for t in range(slices)]
            hp_info = verify_path_high_precision(w_layers, prop.model.trial, precision_digits=50)
            hp_info["slices"] = slices
            hp_info["chain_id"] = worst_chain["chain_id"]
            worst_hp_checks.append(hp_info)
            print(
                f"    [50-digit check L={slices}] max_rho_diff={hp_info['max_abs_rho_diff']:.3e}, "
                f"logw_diff={hp_info['abs_log_weight_diff']:.3e}, phase_diff={hp_info['abs_phase_diff']:.3e}"
            )

        dt_scan_mala.append({
            "slices": slices,
            "dt": dt,
            "n_chains": n_chains,
            "measurements_per_chain": n_meas,
            "wall_sec": wall,
            "mean_accept": res["mean_accept"],
            "mean_final_step": res["mean_final_step"],
            "max_condition": res["max_condition"],
            "max_qr_residual": res["max_qr_residual"],
            "max_fierz_diff": res["max_fierz_diff"],
            "autocorr_S0": res["autocorr_S0"],
            "autocorr_energy": res["autocorr_energy"],
            "drift_B3_minus_B2_S0_z": res["drift_B3_minus_B2_S0_z"],
            "central": {
                k: (v.tolist() if isinstance(v, np.ndarray) else v)
                for k, v in c.items()
            },
            "se": {
                k: (v.tolist() if isinstance(v, np.ndarray) else v)
                for k, v in se.items()
            },
        })

    # Linear O(dt) Richardson check on fine steps (dt <= 0.09: L = 12, 22, 42, 84, 168)
    fine_rows = [r for r in dt_scan_mala if r["slices"] >= 12]
    dts_f = np.array([r["dt"] for r in fine_rows])
    for key, exact_val in (("energy", exact["energy"]), ("S0", exact["S0"]), ("r_mass", exact["r_mass"]), ("Z1", exact["Z1"])):
        ys = np.array([r["central"][key] for r in fine_rows])
        ses = np.array([r["se"][key] for r in fine_rows])
        w = 1.0 / (ses ** 2)
        A = np.column_stack([np.ones_like(dts_f), dts_f])
        cov = np.linalg.inv((A.T * w) @ A)
        beta = cov @ ((A.T * w) @ ys)
        chi2 = float(np.sum(w * (ys - A @ beta) ** 2))
        print(
            f"[Linear dt->0 fit {key}] intercept={beta[0]:.6f}+-{np.sqrt(cov[0,0]):.6f} "
            f"vs ED={exact_val:.6f} (diff={beta[0]-exact_val:+.6f}), slope={beta[1]:+.4f}, chi2/dof={chi2/(len(dts_f)-2):.2f}"
        )

    # 2. Head-to-head comparison: Paper's JointLayerMALA vs dqcp_v2's JointLayerSlicePCN
    # across N_0 = 6 (L=12, L=84), N_0 = 20, N_0 = 42, N_0 = 72 at g = 15.1, t_proj = 0.6
    sampler_comparison = []
    comp_configs = [
        (2, 12, 200, 800),
        (2, 84, 200, 600),
        (4, None, 150, 400),  # N_0 = 20
        (6, None, 150, 300),  # N_0 = 42
        (8, None, 120, 200),  # N_0 = 72
    ]
    for n_cut, sl_override, warm, meas in comp_configs:
        sl_def, dt_def, _, _ = default_slices_for_tproj(n_cut, t_proj=0.6, max_dt=0.1)
        sl = sl_def if sl_override is None else sl_override
        n0 = n_cut * (n_cut + 1)
        r_rad = float(np.sqrt(n0 / 2.0))
        dt_val = (0.6 * r_rad) / sl
        pair_entry = {"n_cut": n_cut, "N0": n0, "slices": sl, "dt": dt_val, "g": 15.1}
        for samp in ("mala", "slice_pcn"):
            t0 = time.perf_counter()
            r_s = run_ising_chains(
                n_cut=n_cut,
                g=15.1,
                slices=sl,
                dt=dt_val,
                chain_ids=range(24),
                root_seed=20261209 + (100 if samp == "slice_pcn" else 0),
                task_id=f"cmp_{samp}_nc{n_cut}_L{sl}",
                warmup_pairs=warm,
                measurements=meas,
                measure_every=1,
                sampler=samp,
                processes=24,
            )
            wall = time.perf_counter() - t0
            cs = r_s["summary"]["central"]
            ses = r_s["summary"]["se"]
            pair_entry[samp] = {
                "wall_sec": wall,
                "mean_accept": r_s["mean_accept"],
                "mean_final_step": r_s["mean_final_step"],
                "tau_int_S0": r_s["autocorr_S0"]["tau_int"],
                "ess_S0": r_s["autocorr_S0"].get("ess_estimate"),
                "max_condition": r_s["max_condition"],
                "energy": cs["energy"],
                "energy_se": ses["energy"],
                "S0": cs["S0"],
                "S0_se": ses["S0"],
                "r_mass": cs["r_mass"],
                "r_mass_se": ses["r_mass"],
                "Z1": cs["Z1"],
                "Z1_se": ses["Z1"],
                "RePhi": cs["mean_phase_real"],
                "RePhi_se": ses["mean_phase_real"],
            }
        m_d, p_d = pair_entry["mala"], pair_entry["slice_pcn"]
        z_rm = (m_d["r_mass"] - p_d["r_mass"]) / np.hypot(m_d["r_mass_se"], p_d["r_mass_se"])
        z_s0 = (m_d["S0"] - p_d["S0"]) / np.hypot(m_d["S0_se"], p_d["S0_se"])
        pair_entry["z_diff_S0"] = float(z_s0)
        pair_entry["z_diff_r_mass"] = float(z_rm)
        sampler_comparison.append(pair_entry)
        print(
            f"[MALA vs SlicePCN N0={n0:2d} L={sl:2d}] "
            f"S0: {m_d['S0']:.5f}+-{m_d['S0_se']:.5f} vs {p_d['S0']:.5f}+-{p_d['S0_se']:.5f} (z={z_s0:+.2f}) | "
            f"tau_int(S0): MALA={m_d['tau_int_S0']:.2f} (step={m_d['mean_final_step']:.3f}) "
            f"vs pCN={p_d['tau_int_S0']:.2f} (step={p_d['mean_final_step']:.3f})"
        )

    payload = {
        "exact_ed_N0_6_g15.1_tproj0.6": {
            k: (v.tolist() if isinstance(v, np.ndarray) else v)
            for k, v in exact.items()
        },
        "fig_s1_dt_scan_mala": dt_scan_mala,
        "high_precision_50_digit_checks": worst_hp_checks,
        "mala_vs_slice_pcn_comparison": sampler_comparison,
        "total_wall_sec": time.perf_counter() - t_start,
    }
    out_file = out_dir / "ed_timestep_and_sampler_benchmark.json"
    out_file.write_text(json.dumps(payload, indent=2), encoding="utf8")
    print(f"Saved {out_file} in {payload['total_wall_sec']:.1f}s")


if __name__ == "__main__":
    main()
