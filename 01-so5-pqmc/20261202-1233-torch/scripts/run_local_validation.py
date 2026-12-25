"""Local small-sphere (N=3, N=5) full-curve QMC vs exact finite-Theta ED validation (Phase 2)."""

import json
import os
from pathlib import Path
import sys

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from so5_sphere_qmc.critical_analysis import richardson_extrapolate_dt
from so5_sphere_qmc.ed_correlators import exact_correlators
from so5_sphere_qmc.parallel import run_parallel

OUT_DIR = Path(r"e:\AntigravityFiles\DQCP_PQMC\results\local_ed_correlators")


def run_case(n, g, theta, dt, chains, workers, warmup, sweeps, step, seed, tau_max=0.8, method="mala", tag=None):
    slices = int(round(theta / dt))
    if slices % 2:
        slices += 1
    actual_dt = theta / slices
    # Even slice steps so midpoint-symmetric t1 = mid - k, t2 = mid + k aligns exactly with ED (Theta/2 +/- tau/2)
    max_step = min(slices // 2 - 2, int(round(tau_max / actual_dt)))
    step_inc = 2 if actual_dt >= 0.04 else 4
    # For fine dt=0.025 include tau=0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 0.80
    if actual_dt < 0.04:
        tau_steps = sorted(set([0, 2, 4, 6, 8] + list(range(8, max_step + 1, 4))))
        tau_steps = [d for d in tau_steps if d <= max_step]
    else:
        tau_steps = list(range(0, max_step + 1, 2))
    taus = [d * actual_dt for d in tau_steps]

    label = tag or f"N{n}_Th{theta:.1f}"
    print(
        f"\n=== Local ED vs QMC [{label}]: N={n}, g={g:.6f}, Theta={theta}, slices={slices} (dt={actual_dt:.4f}), "
        f"method={method}, chains={chains}, workers={workers}, sweeps={sweeps}, n_taus={len(taus)} ===",
        flush=True,
    )
    ed = exact_correlators(n, g, theta, taus)
    qmc = run_parallel(
        n=n, g=g, theta=theta, slices=slices, warmup=warmup, sweeps=sweeps,
        chains=chains, seed=seed, step=step, method=method, backend="banded",
        workers=workers, multipoles=True, correlator_tau_steps=tau_steps,
        measure_every=1, n_anchors=1, auto_tune_step=True, progress_label=label,
    )

    residuals = {}
    for ch_name, ed_vals in ed["channels"].items():
        q_ch = qmc["correlators"]["channels"][ch_name]
        q_vals = q_ch["C"]
        q_ses = q_ch["C_se"]
        z_scores = [
            float((qv - ev) / qs) if qs > 0 else 0.0
            for qv, qs, ev in zip(q_vals, q_ses, ed_vals)
        ]
        residuals[ch_name] = {
            "max_abs_z": float(max(abs(z) for z in z_scores)),
            "rms_z": float(np.sqrt(np.mean(np.array(z_scores) ** 2))),
            "z_scores": z_scores,
            "qmc_gap": q_ch["gap"],
            "qmc_gap_se": q_ch["gap_se"],
            "qmc_amp": q_ch.get("amp"),
            "qmc_amp_se": q_ch.get("amp_se"),
        }

    q_s = qmc["correlators"]["channels"]["singlet_S"]
    e_s = ed["singlet_S_matrix"]
    for idx_s, lbl in enumerate(ed["singlet_labels"]):
        q_vals = [m[idx_s][idx_s] for m in q_s["C_matrix"]]
        q_ses = [m[idx_s][idx_s] for m in q_s["C_matrix_se"]]
        e_vals = [m[idx_s][idx_s] for m in e_s]
        zs = [float((qv - ev) / qs) if qs > 0 else 0.0 for qv, qs, ev in zip(q_vals, q_ses, e_vals)]
        residuals[f"singlet_{lbl}"] = {
            "max_abs_z": float(max(abs(z) for z in zs)),
            "rms_z": float(np.sqrt(np.mean(np.array(zs) ** 2))),
            "z_scores": zs,
        }

    mp_q = qmc["multipoles"]
    mp_e = ed["multipoles"]
    mp_cmp = {}
    for key in ("s0_para", "s0_perp", "s0_iso", "r_para", "r_perp", "r_iso", "so5_anisotropy"):
        qv, qe, ev = mp_q[key], mp_q[key + "_se"], mp_e[key]
        mp_cmp[key] = {
            "qmc": qv, "se": qe, "ed": ev,
            "z": float((qv - ev) / qe) if (qv is not None and qe and ev is not None) else None,
        }

    e_z = (qmc["energy"] - ed["energy"]) / qmc["energy_se"]
    a_phi = qmc["correlators"].get("A_phi")
    a_phi_se = qmc["correlators"].get("A_phi_se")
    sc = qmc["correlators"]["self_calibrated"]
    print(
        f"  E: QMC={qmc['energy']:.5f}({qmc['energy_se']:.5f}) ED={ed['energy']:.5f} (z={e_z:+.2f}) | "
        f"m2_iso: QMC={mp_q['s0_iso']:.5f}({mp_q['s0_iso_se']:.5f}) ED={mp_e['s0_iso']:.5f} | "
        f"A_phi={a_phi:.5f}({a_phi_se:.5f}) | alpha={sc['alpha_qmc']:.5f}({sc['alpha_qmc_se']:.5f})"
    )
    print(
        f"  step={step:.3f}->tuned={qmc['tuned_step_mean']:.3f} acc={qmc['acceptance']:.3f} | "
        f"wall={qmc['wall_seconds']:.2f}s peak_rss={qmc['resources']['workers_aggregate']['max_worker_peak_rss_mib']:.1f}MiB"
    )
    for k, r in residuals.items():
        gap_str = f"gap={r['qmc_gap']:.4f}+/-{r['qmc_gap_se']:.4f}" if r.get("qmc_gap") is not None else ""
        print(f"    {k:16s}: rms_z={r['rms_z']:.2f}, max|z|={r['max_abs_z']:.2f}  {gap_str}")
    print(
        f"    singlet_S best ({q_s['gap_method']}): {q_s['gap']} +/- {q_s['gap_se']} | "
        f"gevp_ps_diff={q_s['gevp_ps_diff']['gap']}({q_s['gevp_ps_diff']['gap_se']}) | "
        f"gevp_ps_raw={q_s['gevp_ps_raw']['gap']}({q_s['gevp_ps_raw']['gap_se']}) | "
        f"v2_diff={q_s['v2_pair_diff_gap']}({q_s['v2_pair_diff_gap_se']})"
    )

    payload = {"ed": ed, "qmc": qmc, "channel_residuals": residuals, "multipole_comparison": mp_cmp}
    out_file = OUT_DIR / f"ed_vs_qmc_{label}.json"
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out_file.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return payload


def main():
    cases = [
        dict(n=3, g=1.0, theta=2.0, dt=0.05, chains=32, workers=16, warmup=150, sweeps=1000, step=0.72, seed=510301, tau_max=0.6, tag="N3_Th2.0"),
        dict(n=3, g=1.0, theta=4.0, dt=0.05, chains=32, workers=16, warmup=150, sweeps=1000, step=0.68, seed=510302, tau_max=0.8, tag="N3_Th4.0"),
        dict(n=5, g=0.8642902899515241, theta=2.0, dt=0.05, chains=32, workers=16, warmup=150, sweeps=1000, step=0.58, seed=510501, tau_max=0.6, tag="N5_Th2.0"),
        dict(n=5, g=0.8642902899515241, theta=4.0, dt=0.05, chains=32, workers=16, warmup=150, sweeps=1000, step=0.55, seed=510502, tau_max=0.8, tag="N5_Th4.0"),
        dict(n=5, g=0.8642902899515241, theta=4.0, dt=0.025, chains=32, workers=16, warmup=150, sweeps=800, step=0.65, seed=510503, tau_max=0.8, tag="N5_Th4.0_dt025"),
    ]
    results_by_tag = {}
    summary = []
    for cfg in cases:
        res = run_case(**cfg)
        results_by_tag[cfg["tag"]] = res
        summary.append({
            "tag": cfg["tag"],
            "n": cfg["n"],
            "theta": cfg["theta"],
            "dt": res["qmc"]["dt"],
            "tuned_step_mean": res["qmc"]["tuned_step_mean"],
            "acceptance": res["qmc"]["acceptance"],
            "energy_qmc": res["qmc"]["energy"],
            "energy_se": res["qmc"]["energy_se"],
            "energy_ed": res["ed"]["energy"],
            "energy_z": (res["qmc"]["energy"] - res["ed"]["energy"]) / res["qmc"]["energy_se"],
            "A_phi": res["qmc"]["correlators"].get("A_phi"),
            "A_phi_se": res["qmc"]["correlators"].get("A_phi_se"),
            "wall_s": res["qmc"]["wall_seconds"],
            "self_calibrated": res["qmc"]["correlators"]["self_calibrated"],
            "channel_rms_z": {k: v["rms_z"] for k, v in res["channel_residuals"].items()},
            "channel_gaps": {
                k: [v["qmc_gap"], v["qmc_gap_se"]]
                for k, v in res["channel_residuals"].items()
                if v.get("qmc_gap") is not None
            },
            "singlet_best": {
                "method": res["qmc"]["correlators"]["channels"]["singlet_S"]["gap_method"],
                "gap": res["qmc"]["correlators"]["channels"]["singlet_S"]["gap"],
                "gap_se": res["qmc"]["correlators"]["channels"]["singlet_S"]["gap_se"],
            },
        })

    # Compute local Richardson dt->0 extrapolation at N=5, Theta=4.0
    n5_extrap = richardson_extrapolate_dt(
        results_by_tag["N5_Th4.0"]["qmc"],
        results_by_tag["N5_Th4.0_dt025"]["qmc"],
    )
    ed_n5 = results_by_tag["N5_Th4.0"]["ed"]
    e_ext = n5_extrap["observables"]["energy"]
    print(
        f"\n=== Local Richardson dt->0 at N=5, Theta=4.0 ===\n"
        f"  E(dt->0)   = {e_ext['value']:.5f} +/- {e_ext['se']:.5f}  vs ED = {ed_n5['energy']:.5f} "
        f"(z = {(e_ext['value'] - ed_n5['energy']) / e_ext['se']:+.2f})\n"
        f"  m2(dt->0)  = {n5_extrap['observables']['s0_iso']['value']:.5f} +/- {n5_extrap['observables']['s0_iso']['se']:.5f} "
        f"vs ED = {ed_n5['multipoles']['s0_iso']:.5f}\n"
        f"  A_phi(0)   = {n5_extrap['observables']['A_phi']['value']:.5f} +/- {n5_extrap['observables']['A_phi']['se']:.5f} "
        f"(Tcc ground = 1.14691)\n"
        f"  alpha(0)   = {n5_extrap['observables']['alpha_qmc']['value']:.5f} +/- {n5_extrap['observables']['alpha_qmc']['se']:.5f}"
    )

    out_payload = {"cases": summary, "n5_theta4_richardson_dt0": n5_extrap}
    (OUT_DIR / "validation_summary.json").write_text(
        json.dumps(out_payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print(f"\nSaved Phase 2 local ED vs QMC validation summary to {OUT_DIR / 'validation_summary.json'}.")


if __name__ == "__main__":
    main()
