"""Systematic QMC vs ED/Tcc analysis, large-N scaling, resource verification, and 4 publication figures."""

import csv
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(r"e:\AntigravityFiles\DQCP_PQMC")
sys.path.insert(0, str(ROOT))

from so5_sphere_qmc.critical_analysis import (
    estimate_crossings,
    fit_scaling_drift,
    richardson_extrapolate_dt,
)
from so5_sphere_qmc.resources import predict_resources

TCC_DATA_ROOT = Path(r"E:\CodeXFiles\fuzzy sphere计算事务\DQCP_audit_Nle12_20261101\data")
CLUSTER_DIR = ROOT / "results" / "cluster_epyc9755"
LOCAL_ED_DIR = ROOT / "results" / "local_ed_correlators"
LOCAL_SCALING = ROOT / "results" / "local_scaling" / "scaling_model.json"
PRED_FILE = CLUSTER_DIR.parents[1] / "cluster" / "campaign_predictions.json"
TCC_REF_FILE = ROOT / "results" / "tcc_reference" / "tcc_unified_N5_12.json"
FIG_DIR = ROOT / "results" / "figures"

# Okabe-Ito colorblind-safe palette
PAL = {
    "blue": "#0072B2",
    "orange": "#E69F00",
    "vermilion": "#D55E00",
    "green": "#009E73",
    "purple": "#CC79A7",
    "sky": "#56B4E9",
    "yellow": "#F0E442",
    "dark": "#222222",
    "gray": "#666666",
}


def setup_mpl():
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "legend.fontsize": 8.0,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "grid.linestyle": "--",
        "savefig.dpi": 300,
    })


def load_tcc_aphi():
    """Read authoritative A_phi values from read-only Tcc gscan_fig3.csv for N=5..12."""
    out = {}
    for n in range(5, 13):
        csv_path = TCC_DATA_ROOT / f"N{n:02d}" / "unified" / "gscan_fig3.csv"
        entry = {"g_star": None, "by_g": {}}
        if csv_path.exists():
            with csv_path.open("r", encoding="utf-8") as fh:
                reader = csv.DictReader(fh)
                for row in reader:
                    g_val = float(row["g"])
                    a_val = float(row["A_phi"])
                    if row.get("is_gstar", "").strip().lower() == "true":
                        entry["g_star"] = a_val
                    entry["by_g"][f"{g_val:.2f}"] = a_val
        out[str(n)] = entry
    return out


def load_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def save_fig(fig, stem):
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    png_p = FIG_DIR / f"{stem}.png"
    pdf_p = FIG_DIR / f"{stem}.pdf"
    fig.savefig(png_p, dpi=300, bbox_inches="tight")
    fig.savefig(pdf_p, bbox_inches="tight")
    plt.close(fig)
    return str(png_p), str(pdf_p)


def build_analysis():
    tcc = load_json(TCC_REF_FILE)["sizes"]
    tcc_aphi = load_tcc_aphi()
    manifest = load_json(CLUSTER_DIR / "campaign_manifest.json")
    telem = load_json(CLUSTER_DIR / "job_telemetry_summary.json")
    preds = load_json(PRED_FILE)
    local_scale = load_json(LOCAL_SCALING)

    # 1. Campaign A1 (N=5,6,8,10,12 at g*(N)): dt=0.05, dt=0.025, Richardson dt->0
    a1_dt05 = {}
    a1_dt025 = {}
    a1_rich = {}
    ch_map = [
        ("phi_perp", "phi"),
        ("dphi", "dphi"),
        ("ddphi", "ddphi"),
        ("current_J", "current_J"),
        ("dJ", "dJ"),
        ("tensor_T", "tensor_T"),
        ("dT", "dT"),
        ("singlet_S", "singlet_S"),
        ("stress_Tmn", "stress_Tmn"),
    ]

    all_tcc_comparisons_rich = []
    all_tcc_comparisons_dt05 = []

    for n in (5, 6, 8, 10, 12):
        r05 = load_json(CLUSTER_DIR / f"A1_N{n:02d}_gstar_dt05.json")
        a1_dt05[str(n)] = r05
        ts = tcc[str(n)]
        a_ref = tcc_aphi[str(n)]["g_star"]

        # Record dt=0.05 comparisons
        for obs, qv, qe, tv in (
            ("E0", r05["energy"], r05["energy_se"], ts["E0"]),
            ("m2_iso", r05["multipoles"]["s0_iso"], r05["multipoles"]["s0_iso_se"], ts["m2_component"]),
            ("A_phi", r05["correlators"]["A_phi"], r05["correlators"]["A_phi_se"], a_ref),
            ("alpha", r05["correlators"]["self_calibrated"]["alpha_qmc"],
             r05["correlators"]["self_calibrated"]["alpha_qmc_se"], ts["alpha"]),
        ):
            if qv is not None and qe and tv is not None:
                all_tcc_comparisons_dt05.append({
                    "source": "A1_dt05", "n": n, "g": ts["g_star"], "obs": obs,
                    "qmc": qv, "se": qe, "tcc": tv, "z": (qv - tv) / qe, "rel_err": (qv - tv) / tv,
                })
        for qk, tk in ch_map:
            g_q = r05["correlators"]["channels"][qk]["gap"]
            se_q = r05["correlators"]["channels"][qk]["gap_se"]
            g_t = ts["channels_gstar"][tk]["gap"]
            if g_q is not None and se_q:
                all_tcc_comparisons_dt05.append({
                    "source": "A1_dt05", "n": n, "g": ts["g_star"], "obs": f"gap_{tk}",
                    "qmc": g_q, "se": se_q, "tcc": g_t, "z": (g_q - g_t) / se_q, "rel_err": (g_q - g_t) / g_t,
                })

        p025 = CLUSTER_DIR / f"A1_N{n:02d}_gstar_dt025.json"
        if p025.exists():
            r025 = load_json(p025)
            a1_dt025[str(n)] = r025
            ex = richardson_extrapolate_dt(r05, r025)
            a1_rich[str(n)] = ex
            for obs, ek, tv in (
                ("E0", "energy", ts["E0"]),
                ("m2_iso", "s0_iso", ts["m2_component"]),
                ("A_phi", "A_phi", a_ref),
                ("alpha", "alpha_qmc", ts["alpha"]),
            ):
                item = ex["observables"].get(ek)
                if item and tv is not None:
                    all_tcc_comparisons_rich.append({
                        "n": n, "obs": obs, "qmc": item["value"], "se": item["se"], "tcc": tv,
                        "z": (item["value"] - tv) / item["se"],
                        "rel_err": (item["value"] - tv) / tv,
                    })
            for qk, tk in ch_map:
                item = ex["gaps"].get(qk)
                g_t = ts["channels_gstar"][tk]["gap"]
                if item:
                    all_tcc_comparisons_rich.append({
                        "n": n, "obs": f"gap_{tk}", "qmc": item["value"], "se": item["se"], "tcc": g_t,
                        "z": (item["value"] - g_t) / item["se"],
                        "rel_err": (item["value"] - g_t) / g_t,
                    })

    # Theta=2.5 vs Theta=5.0 convergence (N=6,8,10) & pCN vs MALA cross-check (N=8)
    theta_conv = {}
    for n in (6, 8, 10):
        r25 = load_json(CLUSTER_DIR / f"A1_N{n:02d}_gstar_Th25.json")
        r50 = a1_dt05[str(n)]
        theta_conv[str(n)] = {
            "Th2.5": {
                "E0": r25["energy"], "E0_se": r25["energy_se"],
                "m2_iso": r25["multipoles"]["s0_iso"], "aniso": r25["multipoles"]["so5_anisotropy"],
                "R_iso": r25["multipoles"]["r_iso"], "A_phi": r25["correlators"]["A_phi"],
                "J_gap": r25["correlators"]["channels"]["current_J"]["gap"],
                "S_gap": r25["correlators"]["channels"]["singlet_S"]["gap"],
                "theta_cft": 0.5 * 2.5 * r25["correlators"]["channels"]["current_J"]["gap"],
            },
            "Th5.0": {
                "E0": r50["energy"], "E0_se": r50["energy_se"],
                "m2_iso": r50["multipoles"]["s0_iso"], "aniso": r50["multipoles"]["so5_anisotropy"],
                "R_iso": r50["multipoles"]["r_iso"], "A_phi": r50["correlators"]["A_phi"],
                "J_gap": r50["correlators"]["channels"]["current_J"]["gap"],
                "S_gap": r50["correlators"]["channels"]["singlet_S"]["gap"],
                "theta_cft": 0.5 * 5.0 * r50["correlators"]["channels"]["current_J"]["gap"],
            },
            "aniso_suppression_ratio": r25["multipoles"]["so5_anisotropy"] / max(abs(r50["multipoles"]["so5_anisotropy"]), 1e-12),
        }

    r8_pcn = a1_dt05["8"]
    r8_mala = load_json(CLUSTER_DIR / "A1_N08_gstar_mala.json")
    sampler_check_n8 = {
        "pcn": {
            "wall_s": r8_pcn["wall_seconds"],
            "core_h": r8_pcn["resources"]["workers_aggregate"]["total_core_hours"],
            "t_slice_ms": r8_pcn["resources"]["unit_costs"]["slice_update_ms_per_chain"],
            "core_s_per_ess": r8_pcn["resources"]["unit_costs"]["core_seconds_per_energy_ess"],
            "acceptance": r8_pcn["acceptance"],
            "E0": r8_pcn["energy"], "E0_se": r8_pcn["energy_se"],
            "m2_iso": r8_pcn["multipoles"]["s0_iso"], "m2_iso_se": r8_pcn["multipoles"]["s0_iso_se"],
            "R_iso": r8_pcn["multipoles"]["r_iso"], "R_iso_se": r8_pcn["multipoles"]["r_iso_se"],
            "J_gap": r8_pcn["correlators"]["channels"]["current_J"]["gap"],
            "J_gap_se": r8_pcn["correlators"]["channels"]["current_J"]["gap_se"],
            "S_gap": r8_pcn["correlators"]["channels"]["singlet_S"]["gap"],
            "S_gap_se": r8_pcn["correlators"]["channels"]["singlet_S"]["gap_se"],
        },
        "mala": {
            "wall_s": r8_mala["wall_seconds"],
            "core_h": r8_mala["resources"]["workers_aggregate"]["total_core_hours"],
            "t_slice_ms": r8_mala["resources"]["unit_costs"]["slice_update_ms_per_chain"],
            "core_s_per_ess": r8_mala["resources"]["unit_costs"]["core_seconds_per_energy_ess"],
            "acceptance": r8_mala["acceptance"],
            "E0": r8_mala["energy"], "E0_se": r8_mala["energy_se"],
            "m2_iso": r8_mala["multipoles"]["s0_iso"], "m2_iso_se": r8_mala["multipoles"]["s0_iso_se"],
            "R_iso": r8_mala["multipoles"]["r_iso"], "R_iso_se": r8_mala["multipoles"]["r_iso_se"],
            "J_gap": r8_mala["correlators"]["channels"]["current_J"]["gap"],
            "J_gap_se": r8_mala["correlators"]["channels"]["current_J"]["gap_se"],
            "S_gap": r8_mala["correlators"]["channels"]["singlet_S"]["gap"],
            "S_gap_se": r8_mala["correlators"]["channels"]["singlet_S"]["gap_se"],
        },
    }

    # 2. Campaign A2: Fixed-g scan (N=6,8,10,12 x g=0.8,0.9,1.0,1.1) vs Tcc
    a2_rows = []
    scan_r_iso = {}
    scan_r_perp = {}
    for n in (6, 8, 10, 12):
        scan_r_iso[n] = []
        scan_r_perp[n] = []
        for g_val in (0.8, 0.9, 1.0, 1.1):
            g_tag = f"{int(round(g_val * 100)):03d}"
            r = load_json(CLUSTER_DIR / f"A2_N{n:02d}_g{g_tag}.json")
            gk = f"{g_val:.2f}"
            tg = tcc[str(n)]["g_scan"][gk]
            a_ref = tcc_aphi[str(n)]["by_g"].get(gk)
            mp = r["multipoles"]
            ch = r["correlators"]["channels"]
            sc = r["correlators"]["self_calibrated"]

            scan_r_iso[n].append({"g": g_val, "r_iso": mp["r_iso"], "r_iso_se": mp["r_iso_se"]})
            scan_r_perp[n].append({"g": g_val, "r_perp": mp["r_perp"], "r_perp_se": mp["r_perp_se"]})

            row = {
                "n": n, "g": g_val,
                "E0": r["energy"], "E0_se": r["energy_se"], "E0_tcc": tg["E0"],
                "m2_iso": mp["s0_iso"], "m2_iso_se": mp["s0_iso_se"], "m2_tcc": tg["m2_component"],
                "A_phi": r["correlators"]["A_phi"], "A_phi_se": r["correlators"]["A_phi_se"], "A_phi_tcc": a_ref,
                "alpha": sc["alpha_qmc"], "alpha_se": sc["alpha_qmc_se"], "alpha_tcc": tg["alpha"],
                "r_iso": mp["r_iso"], "r_iso_se": mp["r_iso_se"],
                "r_perp": mp["r_perp"], "r_perp_se": mp["r_perp_se"],
                "aniso": mp["so5_anisotropy"],
                "gaps": {},
            }
            a2_ch_map = [
                ("phi_perp", "phi"), ("dphi", "dphi"), ("ddphi", "ddphi"),
                ("current_J", "J"), ("tensor_T", "T"), ("singlet_S", "S"), ("stress_Tmn", "stress"),
            ]
            for obs, qv, qe, tv in (
                ("E0", r["energy"], r["energy_se"], tg["E0"]),
                ("m2_iso", mp["s0_iso"], mp["s0_iso_se"], tg["m2_component"]),
                ("A_phi", r["correlators"]["A_phi"], r["correlators"]["A_phi_se"], a_ref),
                ("alpha", sc["alpha_qmc"], sc["alpha_qmc_se"], tg["alpha"]),
            ):
                if qv is not None and qe and tv is not None:
                    all_tcc_comparisons_dt05.append({
                        "source": "A2_dt05", "n": n, "g": g_val, "obs": obs,
                        "qmc": qv, "se": qe, "tcc": tv, "z": (qv - tv) / qe, "rel_err": (qv - tv) / tv,
                    })
            for qk, tk in a2_ch_map:
                gq = ch[qk]["gap"]
                seq = ch[qk]["gap_se"]
                gt = tg["operators"][tk]["gap"] if tk in tg["operators"] else None
                row["gaps"][tk] = {"qmc": gq, "se": seq, "tcc": gt}
                if gq is not None and seq and gt is not None:
                    all_tcc_comparisons_dt05.append({
                        "source": "A2_dt05", "n": n, "g": g_val, "obs": f"gap_{tk}",
                        "qmc": gq, "se": seq, "tcc": gt, "z": (gq - gt) / seq, "rel_err": (gq - gt) / gt,
                    })
            a2_rows.append(row)

    # 3. Campaign B & C: Large-sphere crossing (N=16,24,32) & g=1.0 spectroscopy (N=6..64)
    for n in (16, 24, 32):
        scan_r_iso[n] = []
        scan_r_perp[n] = []
        for g_val in (0.90, 0.95, 1.00, 1.05, 1.10):
            g_tag = f"{int(round(g_val * 100)):03d}"
            fn = CLUSTER_DIR / (f"B_N{n:02d}_g{g_tag}_spec.json" if abs(g_val - 1.0) < 1e-9 else f"B_N{n:02d}_g{g_tag}.json")
            r = load_json(fn)
            mp = r["multipoles"]
            scan_r_iso[n].append({"g": g_val, "r_iso": mp["r_iso"], "r_iso_se": mp["r_iso_se"]})
            scan_r_perp[n].append({"g": g_val, "r_perp": mp["r_perp"], "r_perp_se": mp["r_perp_se"]})

    crossings_b_iso = estimate_crossings({n: scan_r_iso[n] for n in (16, 24, 32)}, value_key="r_iso", se_key="r_iso_se")
    crossings_b_perp = estimate_crossings({n: scan_r_perp[n] for n in (16, 24, 32)}, value_key="r_perp", se_key="r_perp_se")

    # Collect g=1.00 spectroscopy trajectory from N=6 to N=64
    g1_files = {
        6: CLUSTER_DIR / "A2_N06_g100.json",
        8: CLUSTER_DIR / "A2_N08_g100.json",
        10: CLUSTER_DIR / "A2_N10_g100.json",
        12: CLUSTER_DIR / "A2_N12_g100.json",
        16: CLUSTER_DIR / "B_N16_g100_spec.json",
        24: CLUSTER_DIR / "B_N24_g100_spec.json",
        32: CLUSTER_DIR / "B_N32_g100_spec.json",
        48: CLUSTER_DIR / "C_N48_flagship_g100.json",
        64: CLUSTER_DIR / "C_N64_stress_probe_g100.json",
    }
    g1_trajectory = []
    for n, p in g1_files.items():
        r = load_json(p)
        mp = r["multipoles"]
        ch = r["correlators"]["channels"]
        sc = r["correlators"]["self_calibrated"]
        j_gap = ch["current_J"]["gap"]
        theta_cft = 0.5 * r["theta"] * j_gap if j_gap else None
        # Analytical CFT dimension implied by transverse correlation ratio R_perp = (2 - 2*Delta)/(2 - Delta)
        rp = mp["r_perp"]
        delta_from_rperp = float(2.0 * (1.0 - rp) / (2.0 - rp)) if (rp is not None and rp < 2.0) else None
        g1_trajectory.append({
            "n": n,
            "theta": r["theta"],
            "theta_cft": theta_cft,
            "E0": r["energy"], "E0_se": r["energy_se"],
            "E0_per_N": r["energy"] / n,
            "m2_iso": mp["s0_iso"], "m2_iso_se": mp["s0_iso_se"],
            "s0_perp": mp["s0_perp"], "s0_perp_se": mp["s0_perp_se"],
            "r_iso": mp["r_iso"], "r_iso_se": mp["r_iso_se"],
            "r_perp": rp, "r_perp_se": mp["r_perp_se"],
            "delta_phi_from_rperp": delta_from_rperp,
            "aniso": mp["so5_anisotropy"], "aniso_se": mp["so5_anisotropy_se"],
            "rel_aniso": mp["so5_rel_anisotropy"],
            "A_phi": r["correlators"]["A_phi"], "A_phi_se": r["correlators"]["A_phi_se"],
            "alpha": sc["alpha_qmc"], "alpha_se": sc["alpha_qmc_se"],
            "J_gap": j_gap, "J_gap_se": ch["current_J"]["gap_se"],
            "phi_gap": ch["phi_perp"]["gap"], "phi_gap_se": ch["phi_perp"]["gap_se"],
            "T_gap": ch["tensor_T"]["gap"], "T_gap_se": ch["tensor_T"]["gap_se"],
            "S_gap": ch["singlet_S"]["gap"], "S_gap_se": ch["singlet_S"]["gap_se"],
            "Delta_phi": sc["dimensions"].get("phi_perp", {}).get("Delta"),
            "Delta_phi_se": sc["dimensions"].get("phi_perp", {}).get("Delta_se"),
            "Delta_T": sc["dimensions"].get("tensor_T", {}).get("Delta"),
            "Delta_T_se": sc["dimensions"].get("tensor_T", {}).get("Delta_se"),
            "Delta_S": sc["dimensions"].get("singlet_S", {}).get("Delta"),
            "Delta_S_se": sc["dimensions"].get("singlet_S", {}).get("Delta_se"),
        })

    # Fit scaling drift on well-projected regime N=6..24 (and N=6..32 for r_perp)
    well_proj = [row for row in g1_trajectory if 6 <= row["n"] <= 24]
    drift_fits = {
        "r_perp_N6_32": fit_scaling_drift(
            [row["n"] for row in g1_trajectory if 6 <= row["n"] <= 32],
            [row["r_perp"] for row in g1_trajectory if 6 <= row["n"] <= 32],
            [row["r_perp_se"] for row in g1_trajectory if 6 <= row["n"] <= 32],
        ),
        "Delta_phi_N6_24": fit_scaling_drift(
            [row["n"] for row in well_proj],
            [row["Delta_phi"] for row in well_proj],
            [row["Delta_phi_se"] for row in well_proj],
        ),
        "Delta_T_N6_24": fit_scaling_drift(
            [row["n"] for row in well_proj],
            [row["Delta_T"] for row in well_proj],
            [row["Delta_T_se"] for row in well_proj],
        ),
        "alpha_vs_sqrtN": {
            "ns": [row["n"] for row in g1_trajectory if row["n"] <= 48],
            "alpha": [row["alpha"] for row in g1_trajectory if row["n"] <= 48],
            "alpha_over_sqrtN": [row["alpha"] / np.sqrt(row["n"]) for row in g1_trajectory if row["n"] <= 48],
        },
    }

    # 4. Predicted vs Actual Resource Comparison across all 46 tasks
    pred_by_id = {p["task_id"]: p for p in preds["tasks"]}
    resource_cmp = []
    for row in manifest["tasks"]:
        tid = row["task_id"]
        pr = pred_by_id.get(tid, {})
        resource_cmp.append({
            "task_id": tid,
            "campaign": row["campaign"],
            "n": row["n"],
            "method": row["method"],
            "workers": row["workers"],
            "pred_wall_s": pr.get("predicted_wall_seconds"),
            "act_wall_s": row["wall_seconds"],
            "pred_core_h": pr.get("predicted_core_hours"),
            "act_core_h": row["total_core_hours"],
            "pred_rss_gib": pr.get("predicted_aggregate_rss_gib"),
            "act_rss_gib": row["sum_worker_peak_rss_gib"],
            "max_worker_rss_mib": row["max_worker_peak_rss_mib"],
            "parallel_efficiency": row["parallel_efficiency"],
            "t_slice_ms": row["slice_update_ms_per_chain"],
            "t_corr_ms": row["correlator_ms_per_tau_per_chain"],
            "core_s_per_ess": row["core_seconds_per_energy_ess"],
        })

    # Max-scale EPYC9755-384 capacity table (N=32..192)
    sm = local_scale["scaling_model"]
    capacity_table = []
    for n in (32, 48, 64, 80, 96, 112, 128, 160, 192):
        w_eff = 256 if n <= 112 else (192 if n == 128 else (128 if n == 160 else 96))
        sw_eff = int(round(200 * 256 / w_eff))
        p_eq = predict_resources(sm, n=n, slices=100, warmup=60, sweeps=sw_eff, chains=w_eff, workers=w_eff, n_taus=0, method="pcn", core_speed_factor=0.85)
        p_sp = predict_resources(sm, n=n, slices=100, warmup=60, sweeps=sw_eff, chains=w_eff, workers=w_eff, n_taus=6, measure_every=4, method="pcn", core_speed_factor=0.85)
        capacity_table.append({
            "n": n, "fermions": 2 * n, "fields_per_slice": 4 * n * n,
            "recommended_workers_per_node": w_eff,
            "sweeps_per_chain": sw_eff,
            "worker_rss_mib": p_sp["predicted_worker_rss_mib"],
            "agg_rss_gib": p_sp["predicted_aggregate_rss_gib"],
            "eq_wall_min": p_eq["predicted_wall_minutes"],
            "spec_wall_min": p_sp["predicted_wall_minutes"],
        })

    # Overall residual stats
    rich_zs = [abs(x["z"]) for x in all_tcc_comparisons_rich]
    rich_rels = [abs(x["rel_err"]) for x in all_tcc_comparisons_rich]
    dt05_rels = [abs(x["rel_err"]) for x in all_tcc_comparisons_dt05]

    summary = {
        "job_telemetry": telem,
        "prediction_totals": {
            "predicted_wall_minutes": preds["predicted_wall_minutes"],
            "actual_wall_minutes": telem["total_wall_minutes"],
            "wall_ratio": round(telem["total_wall_minutes"] / preds["predicted_wall_minutes"], 4),
            "predicted_core_hours": preds["predicted_core_hours"],
            "actual_worker_core_hours": telem["cumulative_worker_core_hours"],
            "predicted_peak_rss_gib": preds["predicted_peak_aggregate_rss_gib"],
            "actual_peak_rss_gib": telem["peak_aggregate_worker_rss_gib"],
        },
        "tcc_comparison_stats": {
            "n_richardson_dt0_points": len(all_tcc_comparisons_rich),
            "richardson_median_abs_z": float(np.median(rich_zs)),
            "richardson_max_abs_z": float(np.max(rich_zs)),
            "richardson_frac_within_2sigma": float(np.mean(np.array(rich_zs) <= 2.0)),
            "richardson_frac_within_3sigma": float(np.mean(np.array(rich_zs) <= 3.0)),
            "richardson_median_rel_err_pct": float(100.0 * np.median(rich_rels)),
            "n_total_dt05_points": len(all_tcc_comparisons_dt05),
            "dt05_median_rel_err_pct": float(100.0 * np.median(dt05_rels)),
        },
        "a1_richardson": a1_rich,
        "a1_richardson_table": all_tcc_comparisons_rich,
        "theta_convergence": theta_conv,
        "sampler_check_n8": sampler_check_n8,
        "a2_fixed_g_rows": a2_rows,
        "crossings_b_iso": crossings_b_iso,
        "crossings_b_perp": crossings_b_perp,
        "g1_trajectory": g1_trajectory,
        "drift_fits": drift_fits,
        "resource_comparison_46": resource_cmp,
        "epyc9755_capacity_table": capacity_table,
    }

    (CLUSTER_DIR / "analysis_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    return summary, a1_dt05, a1_dt025, a1_rich, tcc, tcc_aphi, scan_r_iso, scan_r_perp, local_scale


def make_fig1():
    """Fig 1: Local N=5, Theta=4.0, dt=0.025 QMC vs exact finite-Theta ED & Phase 2 variance reduction."""
    d025 = load_json(LOCAL_ED_DIR / "ed_vs_qmc_N5_Th4.0_dt025.json")
    d05 = load_json(LOCAL_ED_DIR / "ed_vs_qmc_N5_Th4.0.json")
    ed = d025["ed"]
    qmc = d025["qmc"]["correlators"]["channels"]
    taus = np.array(ed["taus"])

    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2), constrained_layout=True)

    # Panel (a): 6 key correlator curves QMC vs exact ED (log scale)
    ax = axes[0, 0]
    curves = [
        ("phi_perp", r"$\phi_\perp\ (L=0)$", PAL["blue"], "o"),
        ("dphi", r"$\partial\phi\ (L=1)$", PAL["sky"], "s"),
        ("current_J", r"$J_\mu\ (L=1)$", PAL["green"], "^"),
        ("tensor_T", r"$T\ (L=0, C_2=5)$", PAL["orange"], "D"),
        ("dT", r"$\partial T\ (L=1, C_2=5)$", PAL["vermilion"], "v"),
        ("stress_Tmn", r"$T_{\mu\nu}\ (L=2)$", PAL["purple"], "P"),
    ]
    for key, lbl, col, mk in curves:
        ev = np.array(ed["channels"][key])
        qv = np.array(qmc[key]["C"])
        qe = np.array(qmc[key]["C_se"])
        pos = (ev > 0) & (qv > 0)
        ax.plot(taus[pos], ev[pos], "-", color=col, lw=1.4, alpha=0.85)
        ax.errorbar(taus[pos], qv[pos], yerr=qe[pos], fmt=mk, color=col, ms=4.2, lw=1.0, capsize=2, label=lbl)
    ax.set_yscale("log")
    ax.set_xlabel(r"Imaginary time $\tau$")
    ax.set_ylabel(r"Correlator $C(\tau)$")
    ax.set_title(r"(a) $N=5, \Theta=4.0, \Delta\tau=0.025$: QMC (markers) vs Exact ED (lines)")
    ax.legend(ncol=2, frameon=True, framealpha=0.9)

    # Panel (b): Singlet 3x3 diagonal (H_pair, V2_pair, V4_pair) QMC vs ED
    ax = axes[0, 1]
    e_s = np.array(ed["singlet_S_matrix"])
    q_s = np.array(qmc["singlet_S"]["C_matrix"])
    q_se = np.array(qmc["singlet_S"]["C_matrix_se"])
    s_specs = [
        (0, r"$H_{\mathrm{pair}}\ (J=2s)$", PAL["gray"], "o"),
        (1, r"$V_2\ (J=2s-2)$", PAL["blue"], "s"),
        (2, r"$V_4\ (J=2s-4)$", PAL["vermilion"], "^"),
    ]
    for idx, lbl, col, mk in s_specs:
        ev = e_s[:, idx, idx]
        qv = q_s[:, idx, idx]
        qe = q_se[:, idx, idx]
        pos = (ev > 0) & (qv > 0)
        ax.plot(taus[pos], ev[pos], "-", color=col, lw=1.5)
        ax.errorbar(taus[pos], qv[pos], yerr=qe[pos], fmt=mk, color=col, ms=4.5, lw=1.0, capsize=2, label=lbl)
    ax.set_yscale("log")
    ax.set_xlabel(r"Imaginary time $\tau$")
    ax.set_ylabel(r"Connected Singlet $C_{SS}^{(a,a)}(\tau)$")
    ax.set_title(r"(b) Singlet $3\times 3$ Hahn Basis ($V_0, V_2, V_4$) vs Exact ED")
    ax.legend(frameon=True, framealpha=0.9)

    # Panel (c): RMS |z| across all 14 curves at dt=0.05 vs dt=0.025
    ax = axes[1, 0]
    ch_names = [
        "phi_perp", "phi_para", "dphi", "ddphi", "current_J", "dJ",
        "tensor_T", "dT", "stress_Tmn", "singlet_H_pair", "singlet_V2_pair", "singlet_V4_pair",
    ]
    short_lbls = [
        r"$\phi_\perp$", r"$\phi_\parallel$", r"$\partial\phi$", r"$\partial^2\phi$",
        r"$J_\mu$", r"$\partial J$", r"$T$", r"$\partial T$", r"$T_{\mu\nu}$",
        r"$S(V_0)$", r"$S(V_2)$", r"$S(V_4)$",
    ]
    x = np.arange(len(ch_names))
    r05 = [d05["channel_residuals"][k]["rms_z"] for k in ch_names]
    r025 = [d025["channel_residuals"][k]["rms_z"] for k in ch_names]
    w = 0.38
    ax.bar(x - w / 2, r05, width=w, color=PAL["orange"], alpha=0.85, label=r"$\Delta\tau=0.05$ (Trotter resolved)")
    ax.bar(x + w / 2, r025, width=w, color=PAL["blue"], alpha=0.90, label=r"$\Delta\tau=0.025$ (all $\mathrm{RMS}\ z \leq 1.36$)")
    ax.axhline(1.0, color=PAL["dark"], ls="--", lw=1.0, alpha=0.7)
    ax.axhline(2.0, color=PAL["vermilion"], ls=":", lw=1.0, alpha=0.7)
    ax.set_xticks(x)
    ax.set_xticklabels(short_lbls, rotation=32, ha="right")
    ax.set_ylabel(r"Curve $\mathrm{RMS}\ [(C_{\mathrm{QMC}} - C_{\mathrm{ED}})/\mathrm{SE}]$")
    ax.set_title(r"(c) Exact Finite-$\Theta$ ED Agreement & $O(\Delta\tau)$ Convergence")
    ax.legend(frameon=True, framealpha=0.9)

    # Panel (d): Phase 1 vs Phase 2 Variance Reduction (SNR gain at N=5, Theta=4.0, dt=0.05)
    ax = axes[1, 1]
    labels_d = [
        r"$J_\mu$ Gap SE" + "\n(Phase 1 vs 2)",
        r"$\partial J$ Gap SE" + "\n(Phase 1 vs 2)",
        r"$T$ Gap SE" + "\n(Phase 1 vs 2)",
        r"$S$ Signal/Noise" + "\n" + r"($V_0$ vs $V_2$ at $\tau=0.2$)",
    ]
    # Phase 1 recorded SE at N=5, Th=4.0 (32 chains, 1000 sw): J=0.38, dJ=0.45, T=0.21; Phase 2: J=0.050, dJ=0.075, T=0.053
    j_p2 = d05["channel_residuals"]["current_J"]["qmc_gap_se"]
    dj_p2 = d05["channel_residuals"]["dJ"]["qmc_gap_se"]
    t_p2 = d05["channel_residuals"]["tensor_T"]["qmc_gap_se"]
    # Relative precision gain factors (SE_P1 / SE_P2) and V2/V0 SNR gain
    q_s05 = np.array(d05["qmc"]["correlators"]["channels"]["singlet_S"]["C_matrix"])
    q_se05 = np.array(d05["qmc"]["correlators"]["channels"]["singlet_S"]["C_matrix_se"])
    snr_v0 = abs(q_s05[2, 0, 0]) / max(q_se05[2, 0, 0], 1e-12)
    snr_v2 = abs(q_s05[2, 1, 1]) / max(q_se05[2, 1, 1], 1e-12)
    gains = [0.38 / j_p2, 0.45 / dj_p2, 0.21 / t_p2, snr_v2 / max(snr_v0, 0.1)]
    bars = ax.bar(
        np.arange(len(gains)), gains,
        color=[PAL["green"], PAL["blue"], PAL["orange"], PAL["vermilion"]],
        width=0.55, alpha=0.9,
    )
    for b, gval in zip(bars, gains):
        ax.text(b.get_x() + b.get_width() / 2, gval + 0.3, f"{gval:.1f}x\n({gval**2:.0f}x cost)", ha="center", va="bottom", fontsize=8.0, fontweight="bold")
    ax.set_xticks(np.arange(len(gains)))
    ax.set_xticklabels(labels_d)
    ax.set_ylabel("SNR Improvement Factor (SE Reduction)")
    ax.set_ylim(0, max(gains) * 1.28)
    ax.set_title("(d) Phase 2 Spin-Flip + $(2L+1)$ + Hahn-Basis Variance Reduction")

    return save_fig(fig, "fig1_small_n_ed_correlators")


def make_fig2(summary, a1_dt05, a1_dt025, a1_rich, tcc, tcc_aphi):
    """Fig 2: Systematic N=5..12 cluster QMC (dt=0.05, dt=0.025, dt->0) vs exact Tcc."""
    fig, axes = plt.subplots(2, 2, figsize=(12.0, 8.5), constrained_layout=True)

    # Panel (a): Operator gaps at g*(N) across N=5..12 (dt->0 vs exact Tcc)
    ax = axes[0, 0]
    ns_all = [5, 6, 8, 10, 12]
    ns_rich = [5, 6, 8, 10]
    ch_plot = [
        ("phi_perp", "phi", r"$\phi$", PAL["blue"], "o"),
        ("tensor_T", "tensor_T", r"$T$", PAL["orange"], "s"),
        ("dphi", "dphi", r"$\partial\phi$", PAL["sky"], "^"),
        ("current_J", "current_J", r"$J_\mu$", PAL["green"], "D"),
        ("singlet_S", "singlet_S", r"$S$ (lowest singlet)", PAL["vermilion"], "P"),
    ]
    for qk, tk, lbl, col, mk in ch_plot:
        tcc_vals = [tcc[str(n)]["channels_gstar"][tk]["gap"] for n in ns_all]
        ax.plot(ns_all, tcc_vals, "-", color=col, lw=1.6, alpha=0.85)
        r_vals = [a1_rich[str(n)]["gaps"][qk]["value"] for n in ns_rich]
        r_ses = [a1_rich[str(n)]["gaps"][qk]["se"] for n in ns_rich]
        ax.errorbar(ns_rich, r_vals, yerr=r_ses, fmt=mk, color=col, ms=5.5, capsize=2.5, lw=1.2, label=f"{lbl} ($\\Delta\\tau\\to 0$)")
        # Also show N=12 dt=0.05 open marker
        v12 = a1_dt05["12"]["correlators"]["channels"][qk]["gap"]
        e12 = a1_dt05["12"]["correlators"]["channels"][qk]["gap_se"]
        ax.errorbar([12], [v12], yerr=[e12], fmt=mk, mfc="white", mec=col, ecolor=col, ms=5.5, capsize=2.5, lw=1.0)
    ax.set_xlabel(r"Orbital number $N$ at $g_*(N)$")
    ax.set_ylabel(r"Excitation energy gap $E - E_0$")
    ax.set_title(r"(a) $N=5\mathrm{-}12$ Spectrum vs Exact Tcc (lines); Filled: $\Delta\tau\to 0$, Open: $N=12\ \Delta\tau=0.05$")
    ax.legend(ncol=2, frameon=True, framealpha=0.9, loc="upper right")

    # Panel (b): E0/N, m2_iso, A_phi, alpha (dt->0 vs exact Tcc)
    ax = axes[0, 1]
    obs_specs = [
        ("energy", "E0", lambda v, n: v / n, r"$E_0/N$", PAL["blue"], "o"),
        ("s0_iso", "m2_component", lambda v, n: v, r"$m^2_{\mathrm{iso}}$", PAL["orange"], "s"),
        ("A_phi", "A_phi", lambda v, n: v, r"$A_\phi$", PAL["green"], "^"),
        ("alpha_qmc", "alpha", lambda v, n: v, r"$\alpha = 2/E_J$", PAL["vermilion"], "D"),
    ]
    for ek, tk, fn, lbl, col, mk in obs_specs:
        t_vals = [
            fn(tcc_aphi[str(n)]["g_star"], n) if tk == "A_phi" else fn(tcc[str(n)][tk], n)
            for n in ns_all
        ]
        ax.plot(ns_all, t_vals, "-", color=col, lw=1.6, alpha=0.85)
        q_vals = [fn(a1_rich[str(n)]["observables"][ek]["value"], n) for n in ns_rich]
        q_ses = [fn(a1_rich[str(n)]["observables"][ek]["se"], n) for n in ns_rich]
        ax.errorbar(ns_rich, q_vals, yerr=q_ses, fmt=mk, color=col, ms=5.2, capsize=2.5, lw=1.2, label=lbl)
    ax.set_xlabel(r"Orbital number $N$ at $g_*(N)$")
    ax.set_ylabel("Observable Value")
    ax.set_title(r"(b) $E_0/N,\ m^2_{\mathrm{iso}},\ A_\phi,\ \alpha$ ($\Delta\tau\to 0$) vs Exact Tcc")
    ax.legend(ncol=2, frameon=True, framealpha=0.9)

    # Panel (c): Campaign A2 fixed-g scan (N=6,8,10,12 x g=0.8..1.1) E_J(g, N) and A_phi(g, N) vs Tcc
    ax = axes[1, 0]
    a2 = summary["a2_fixed_g_rows"]
    cols_n = {6: PAL["blue"], 8: PAL["green"], 10: PAL["orange"], 12: PAL["vermilion"]}
    for n in (6, 8, 10, 12):
        sub = [r for r in a2 if r["n"] == n]
        gs = [r["g"] for r in sub]
        ej_q = [r["gaps"]["J"]["qmc"] for r in sub]
        ej_e = [r["gaps"]["J"]["se"] for r in sub]
        ej_t = [r["gaps"]["J"]["tcc"] for r in sub]
        ax.plot(gs, ej_t, "-", color=cols_n[n], lw=1.5, alpha=0.85)
        ax.errorbar(gs, ej_q, yerr=ej_e, fmt="o", color=cols_n[n], ms=5.0, capsize=2.5, label=f"$N={n}$ ($E_J$)")
    ax.set_xlabel(r"Coupling $g$")
    ax.set_ylabel(r"Conserved Current Gap $E_J(g, N)$")
    ax.set_title(r"(c) Campaign A2 Fixed-$g$ Scan ($N=6\mathrm{-}12$): QMC ($\Delta\tau=0.05$) vs Tcc")
    ax.legend(ncol=2, frameon=True, framealpha=0.9)

    # Panel (d): Normalized z-score histogram for all 52 Richardson dt->0 QMC vs exact Tcc comparisons
    ax = axes[1, 1]
    zs = np.array([row["z"] for row in summary["a1_richardson_table"]])
    bins = np.linspace(-3.5, 3.5, 19)
    ax.hist(np.clip(zs, -3.5, 3.5), bins=bins, color=PAL["blue"], alpha=0.78, edgecolor="white", density=True, label=f"Richardson $\\Delta\\tau\\to 0$ ($n={len(zs)}$)")
    gx = np.linspace(-3.5, 3.5, 200)
    ax.plot(gx, np.exp(-0.5 * gx ** 2) / np.sqrt(2 * np.pi), "--", color=PAL["vermilion"], lw=1.8, label=r"Standard Normal $\mathcal{N}(0, 1)$")
    ax.axvline(0.0, color=PAL["dark"], lw=0.9, ls=":")
    st = summary["tcc_comparison_stats"]
    ax.text(
        0.03, 0.94,
        f"Median $|z|$ = {st['richardson_median_abs_z']:.2f}\n"
        f"Within $2\\sigma$: {100*st['richardson_frac_within_2sigma']:.1f}%\n"
        f"Within $3\\sigma$: {100*st['richardson_frac_within_3sigma']:.1f}%\n"
        f"Median rel err: {st['richardson_median_rel_err_pct']:.2f}%",
        transform=ax.transAxes, va="top", fontsize=8.5,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="white", alpha=0.9, edgecolor="#cccccc"),
    )
    ax.set_xlabel(r"Normalized Residual $z = (\mathrm{QMC}_{\Delta\tau\to 0} - \mathrm{Tcc}) / \mathrm{SE}$")
    ax.set_ylabel("Probability Density")
    ax.set_title(r"(d) Residual Audit Across All 52 $\Delta\tau\to 0$ vs Tcc Benchmarks")
    ax.legend(loc="upper right", frameon=True, framealpha=0.9)

    return save_fig(fig, "fig2_tcc_spectrum_comparison")


def make_fig3(summary, scan_r_iso, scan_r_perp):
    """Fig 3: Large-sphere R_iso/R_perp, dimensionless Theta_CFT scaling law, and N=5..48 spectroscopy."""
    fig, axes = plt.subplots(2, 2, figsize=(12.0, 8.5), constrained_layout=True)

    # Panel (a): R_perp(g, N) across N=6..32 vs CFT analytic limit
    ax = axes[0, 0]
    ns_scan = [6, 8, 10, 12, 16, 24, 32]
    cmap = plt.cm.viridis(np.linspace(0.08, 0.92, len(ns_scan)))
    for col, n in zip(cmap, ns_scan):
        rows = scan_r_perp[n]
        gs = [r["g"] for r in rows]
        ys = [r["r_perp"] for r in rows]
        es = [r["r_perp_se"] for r in rows]
        ax.errorbar(gs, ys, yerr=es, fmt="o-", color=col, ms=4.2, lw=1.4, capsize=2, label=f"$N={n}$")
    # Analytic CFT sphere ratio band for Delta_phi in [0.58, 0.63]
    r_cft_lo = (2.0 - 2.0 * 0.63) / (2.0 - 0.63)
    r_cft_hi = (2.0 - 2.0 * 0.58) / (2.0 - 0.58)
    ax.axhspan(r_cft_lo, r_cft_hi, color=PAL["vermilion"], alpha=0.14, label=r"CFT $R=(2-2\Delta_\phi)/(2-\Delta_\phi)$ ($\Delta_\phi\in[0.58,0.63]$)")
    ax.set_xlabel(r"Coupling $g$")
    ax.set_ylabel(r"Transverse Correlation Ratio $R_\perp = 1 - S_1^{(\perp)}/S_0^{(\perp)}$")
    ax.set_title(r"(a) Multi-Size $R_\perp(g, N)$ ($N=6\mathrm{-}32$) Approaching CFT Sphere Limit")
    ax.legend(ncol=2, frameon=True, framealpha=0.9, fontsize=7.6)

    # Panel (b): ED-free SO(5) anisotropy vs dimensionless conformal projection length Theta_CFT = 0.5 * Theta * E_J
    ax = axes[0, 1]
    traj = summary["g1_trajectory"]
    tcft_g1 = [r["theta_cft"] for r in traj]
    aniso_g1 = [r["aniso"] for r in traj]
    ns_g1 = [r["n"] for r in traj]
    ax.plot(tcft_g1, aniso_g1, "o-", color=PAL["blue"], lw=1.6, ms=5.5, label=r"$g=1.00,\ \Theta=5.0\ (N=6\mathrm{-}48),\ \Theta=4.0\ (N=64)$")
    for tc, an, n in zip(tcft_g1, aniso_g1, ns_g1):
        if n in (6, 12, 16, 24, 32, 48, 64):
            ax.annotate(f"N={n}", (tc, an), textcoords="offset points", xytext=(4, 4), fontsize=7.8)
    # Overlay Theta=2.5 vs Theta=5.0 at g*(N) (N=6,8,10)
    t25_x = [summary["theta_convergence"][str(n)]["Th2.5"]["theta_cft"] for n in (6, 8, 10)]
    t25_y = [summary["theta_convergence"][str(n)]["Th2.5"]["aniso"] for n in (6, 8, 10)]
    t50_x = [summary["theta_convergence"][str(n)]["Th5.0"]["theta_cft"] for n in (6, 8, 10)]
    t50_y = [summary["theta_convergence"][str(n)]["Th5.0"]["aniso"] for n in (6, 8, 10)]
    ax.scatter(t25_x, t25_y, marker="s", s=50, color=PAL["vermilion"], zorder=5, label=r"$g_*(N),\ \Theta=2.5\ (N=6,8,10)$")
    ax.scatter(t50_x, t50_y, marker="^", s=55, color=PAL["green"], zorder=5, label=r"$g_*(N),\ \Theta=5.0\ (N=6,8,10)$")
    ax.set_yscale("log")
    ax.axhline(0.05, color=PAL["dark"], ls="--", lw=1.0, alpha=0.7)
    ax.axvline(7.0, color=PAL["dark"], ls=":", lw=1.0, alpha=0.7)
    ax.text(7.2, 0.015, r"Well-projected: $\Theta_{\mathrm{CFT}} \geq 7$" + "\n" + r"$\Rightarrow \Theta(N) \propto \sqrt{N}$", fontsize=8.0)
    ax.set_xlabel(r"Dimensionless Cylinder Projection $\Theta_{\mathrm{CFT}} = \frac{1}{2}\Theta E_J(N)$")
    ax.set_ylabel(r"SO(5) Anisotropy $S_0^{(\parallel)} - S_0^{(\perp)}$")
    ax.set_title(r"(b) ED-Free Projection Convergence Law $\Theta(N) \propto \sqrt{N}$")
    ax.legend(frameon=True, framealpha=0.9, loc="upper right", fontsize=7.6)

    # Panel (c): Speed-of-light normalization alpha(N) ~ sqrt(N) and A_phi(N) from N=6 to N=48
    ax = axes[1, 0]
    t48 = [r for r in traj if r["n"] <= 48]
    ns48 = np.array([r["n"] for r in t48], dtype=float)
    alphas = np.array([r["alpha"] for r in t48])
    alpha_se = np.array([r["alpha_se"] for r in t48])
    aphis = np.array([r["A_phi"] for r in t48])
    aphi_se = np.array([r["A_phi_se"] for r in t48])

    ax.errorbar(np.sqrt(ns48), alphas, yerr=alpha_se, fmt="o-", color=PAL["blue"], ms=5.5, capsize=2.5, lw=1.5, label=r"$\alpha_{\mathrm{QMC}}(N) = 2 / E_J(N)$")
    # Linear fit alpha = a * sqrt(N) + b
    c_lin = np.polyfit(np.sqrt(ns48), alphas, 1)
    gx = np.linspace(np.sqrt(5), np.sqrt(50), 100)
    ax.plot(gx, c_lin[0] * gx + c_lin[1], "--", color=PAL["sky"], lw=1.3, label=f"Fit: ${c_lin[0]:.3f}\\sqrt{{N}} {c_lin[1]:+.3f}$")
    ax.set_xlabel(r"Sphere Radius $\sqrt{N}$")
    ax.set_ylabel(r"CFT Velocity Scale $\alpha(N)$", color=PAL["blue"])
    ax.tick_params(axis="y", labelcolor=PAL["blue"])

    ax2 = ax.twinx()
    ax2.spines["right"].set_visible(True)
    ax2.errorbar(np.sqrt(ns48), aphis, yerr=aphi_se, fmt="s-", color=PAL["vermilion"], ms=5.0, capsize=2.5, lw=1.4, label=r"$A_\phi(N) = \sqrt{\mathcal{A}_\phi}/N$")
    ax2.set_ylabel(r"Order-Parameter Amplitude $A_\phi(N)$", color=PAL["vermilion"])
    ax2.tick_params(axis="y", labelcolor=PAL["vermilion"])
    ax.set_title(r"(c) Conformal Radius Scaling $\alpha(N)\propto\sqrt{N}$ & $A_\phi(N)$ ($N=6\mathrm{-}48$)")
    lines1, lbls1 = ax.get_legend_handles_labels()
    lines2, lbls2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, lbls1 + lbls2, loc="upper center", frameon=True, framealpha=0.9, fontsize=7.8)

    # Panel (d): Physical excitation gaps E_J, E_phi, E_T, E_S at g=1.00 from N=6 to Flagship N=48
    ax = axes[1, 1]
    inv_sqrt = 1.0 / np.sqrt(ns48)
    for key, se_key, lbl, col, mk in (
        ("phi_gap", "phi_gap_se", r"$E_\phi\ (C_2=2, L=0)$", PAL["blue"], "o"),
        ("T_gap", "T_gap_se", r"$E_T\ (C_2=5, L=0)$", PAL["orange"], "s"),
        ("J_gap", "J_gap_se", r"$E_J\ (C_2=3, L=1)$", PAL["green"], "D"),
        ("S_gap", "S_gap_se", r"$E_S\ (C_2=0, L=0)$", PAL["vermilion"], "^"),
    ):
        ys = [r[key] for r in t48]
        es = [r[se_key] for r in t48]
        ax.errorbar(inv_sqrt, ys, yerr=es, fmt=mk + "-", color=col, ms=5.0, capsize=2.5, lw=1.3, label=lbl)
    ax.set_xlabel(r"Inverse Sphere Radius $1/\sqrt{N}$ (Flagship $N=48$ at left)")
    ax.set_ylabel(r"Physical Gap $E - E_0$ at $g=1.00$")
    ax.set_title(r"(d) Multi-Channel Gaps at $g=1.00$ Through Flagship $N=48$ (96 Fermions)")
    ax.legend(frameon=True, framealpha=0.9, loc="upper left")

    return save_fig(fig, "fig3_large_n_crossing_and_drift")


def make_fig4(summary, local_scale):
    """Fig 4: Predicted vs actual EPYC9755-384 telemetry, kernel scaling N=4..64, and capacity map."""
    fig, axes = plt.subplots(2, 2, figsize=(12.0, 8.5), constrained_layout=True)

    rc = summary["resource_comparison_46"]

    # Panel (a): Predicted vs Actual wall-clock across all 46 EPYC9755-384 tasks
    ax = axes[0, 0]
    pw = np.array([r["pred_wall_s"] for r in rc])
    aw = np.array([r["act_wall_s"] for r in rc])
    ns_c = np.array([r["n"] for r in rc])
    sc = ax.scatter(pw, aw, c=ns_c, cmap="viridis", s=42, edgecolor="black", linewidth=0.5, zorder=4)
    lim = max(pw.max(), aw.max()) * 1.12
    ax.plot([0, lim], [0, lim], "--", color=PAL["vermilion"], lw=1.4, label="Exact 1:1 agreement")
    ax.fill_between([0, lim], [0, 0.8 * lim], [0, 1.2 * lim], color=PAL["gray"], alpha=0.10, label=r"$\pm 20\%$ band")
    for r in rc:
        if r["n"] in (24, 32, 48, 64) and ("spec" in r["task_id"] or "C_" in r["task_id"]):
            ax.annotate(f"N={r['n']}", (r["pred_wall_s"], r["act_wall_s"]), textcoords="offset points", xytext=(4, -4), fontsize=7.8)
    cb = fig.colorbar(sc, ax=ax, pad=0.02)
    cb.set_label(r"Orbital count $N$")
    pt = summary["prediction_totals"]
    ax.text(
        0.04, 0.94,
        f"Total Wall: {pt['actual_wall_minutes']:.2f} min\n"
        f"(Predicted: {pt['predicted_wall_minutes']:.2f} min, +{(pt['wall_ratio']-1)*100:.1f}%)\n"
        f"Worker Core-h: {pt['actual_worker_core_hours']:.1f} h\n"
        f"Peak Agg RSS: {pt['actual_peak_rss_gib']:.1f} GiB",
        transform=ax.transAxes, va="top", fontsize=8.0,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="white", alpha=0.9, edgecolor="#cccccc"),
    )
    ax.set_xlabel("Predicted Wall-Clock per Task (s)")
    ax.set_ylabel("Actual EPYC 9755-384 Wall-Clock (s)")
    ax.set_title("(a) Predicted vs Actual Wall-Clock Across All 46 Cluster Tasks")
    ax.legend(loc="lower right", frameon=True, framealpha=0.9)

    # Panel (b): Kernel unit costs N=4..64 (local Ryzen 9950X vs EPYC 9755-384)
    ax = axes[0, 1]
    loc_rows = local_scale["benchmark_rows"]
    loc_pcn_n = [r["n"] for r in loc_rows if r["method"] == "pcn"]
    loc_pcn_ts = [r["slice_update_ms_per_chain"] for r in loc_rows if r["method"] == "pcn"]
    loc_mala_n = [r["n"] for r in loc_rows if r["method"] == "mala"]
    loc_mala_ts = [r["slice_update_ms_per_chain"] for r in loc_rows if r["method"] == "mala"]
    loc_corr_n = sorted(set(r["n"] for r in loc_rows))
    loc_corr_t = [np.mean([r["correlator_ms_per_tau_per_chain"] for r in loc_rows if r["n"] == n]) for n in loc_corr_n]

    # Cluster measured unit costs (pCN) by N
    cl_ns = sorted(set(r["n"] for r in rc if r["method"] == "pcn"))
    cl_ts = [np.mean([r["t_slice_ms"] for r in rc if r["n"] == n and r["method"] == "pcn"]) for n in cl_ns]
    cl_corr_ns = sorted(set(r["n"] for r in rc if r["t_corr_ms"] > 0))
    cl_corr_t = [np.mean([r["t_corr_ms"] for r in rc if r["n"] == n and r["t_corr_ms"] > 0]) for n in cl_corr_ns]

    ax.loglog(loc_mala_n, loc_mala_ts, "s--", color=PAL["orange"], ms=4.5, lw=1.2, label="Local MALA $t_{\\mathrm{slice}}$")
    ax.loglog(loc_pcn_n, loc_pcn_ts, "o--", color=PAL["sky"], ms=4.5, lw=1.2, label="Local pCN $t_{\\mathrm{slice}}$")
    ax.loglog(cl_ns, cl_ts, "o-", color=PAL["blue"], ms=5.5, lw=1.7, label=r"EPYC 9755 pCN $t_{\mathrm{slice}}\ \sim O(N^3)$")
    ax.loglog(cl_corr_ns, cl_corr_t, "^-", color=PAL["vermilion"], ms=5.5, lw=1.7, label=r"EPYC 9755 9-ch $t_{\mathrm{corr}}/\tau\ \sim O(N^4)$")
    ax.set_xlabel(r"Orbital count $N$")
    ax.set_ylabel("Unit Cost per Chain (ms)")
    ax.set_title(r"(b) Measured Kernel Scaling $N=4\mathrm{-}64$ (Ryzen 9950X vs EPYC 9755)")
    ax.legend(frameon=True, framealpha=0.9, fontsize=7.6)

    # Panel (c): 256-core Parallel Efficiency & Per-Worker Peak RSS vs N
    ax = axes[1, 0]
    eff_ns = sorted(set(r["n"] for r in rc))
    eff_spec = [max(r["parallel_efficiency"] for r in rc if r["n"] == n) * 100.0 for n in eff_ns]
    rss_max = [max(r["max_worker_rss_mib"] for r in rc if r["n"] == n) for n in eff_ns]

    ax.plot(eff_ns, eff_spec, "o-", color=PAL["green"], lw=1.6, ms=5.5, label="Peak 256-Core Efficiency (%)")
    ax.set_xlabel(r"Orbital count $N$")
    ax.set_ylabel("Parallel Efficiency (%)", color=PAL["green"])
    ax.set_ylim(50, 102)
    ax.tick_params(axis="y", labelcolor=PAL["green"])

    ax2 = ax.twinx()
    ax2.spines["right"].set_visible(True)
    ax2.plot(eff_ns, rss_max, "s-", color=PAL["purple"], lw=1.6, ms=5.5, label="Max Single-Worker RSS (MiB)")
    ax2.set_ylabel("Peak Single-Worker RSS (MiB)", color=PAL["purple"])
    ax2.tick_params(axis="y", labelcolor=PAL["purple"])
    ax.set_title("(c) EPYC 9755-384 Parallel Efficiency (up to 93.4%) & Per-Worker RSS")
    l1, lb1 = ax.get_legend_handles_labels()
    l2, lb2 = ax2.get_legend_handles_labels()
    ax.legend(l1 + l2, lb1 + lb2, loc="center left", frameon=True, framealpha=0.9, fontsize=8.0)

    # Panel (d): Single-Node EPYC 9755-384 Capacity Map up to N=192
    ax = axes[1, 1]
    cap = summary["epyc9755_capacity_table"]
    c_ns = [r["n"] for r in cap]
    c_eq = [r["eq_wall_min"] for r in cap]
    c_sp = [r["spec_wall_min"] for r in cap]
    c_ram = [r["agg_rss_gib"] for r in cap]

    ax.semilogy(c_ns, c_eq, "o-", color=PAL["blue"], lw=1.6, ms=5.0, label="Equal-time scan (256 chains, 200 sw)")
    ax.semilogy(c_ns, c_sp, "s-", color=PAL["vermilion"], lw=1.6, ms=5.0, label="Full 9-ch spectroscopy (6 tau, me=4)")
    ax.axhline(60.0, color=PAL["dark"], ls="--", lw=1.0, alpha=0.65)
    ax.axhline(480.0, color=PAL["gray"], ls=":", lw=1.0, alpha=0.65)
    ax.text(35, 70.0, "1 hour wall-clock", fontsize=7.8)
    ax.text(35, 540.0, "8 hour overnight", fontsize=7.8)
    ax.set_xlabel(r"Orbital count $N$ (Fermions $= 2N$)")
    ax.set_ylabel("Projected Single-Node Wall-Clock (min)")
    ax.set_title(r"(d) Single-Node EPYC 9755-384 Capacity Forecast ($N=32\mathrm{-}192$)")
    ax2 = ax.twinx()
    ax2.spines["right"].set_visible(True)
    ax2.plot(c_ns, c_ram, "^--", color=PAL["green"], lw=1.3, ms=4.5, alpha=0.85, label="Node Agg RSS (GiB, 360 GiB limit)")
    ax2.axhline(360.0, color=PAL["green"], ls="-.", lw=1.0, alpha=0.6)
    ax2.set_ylabel("Aggregate Node RSS (GiB)", color=PAL["green"])
    ax2.tick_params(axis="y", labelcolor=PAL["green"])
    l1, lb1 = ax.get_legend_handles_labels()
    l2, lb2 = ax2.get_legend_handles_labels()
    ax.legend(l1 + l2, lb1 + lb2, loc="lower right", frameon=True, framealpha=0.9, fontsize=7.3)

    return save_fig(fig, "fig4_resource_telemetry_and_scaling")


def main():
    setup_mpl()
    summary, a1_dt05, a1_dt025, a1_rich, tcc, tcc_aphi, scan_r_iso, scan_r_perp, local_scale = build_analysis()
    f1 = make_fig1()
    f2 = make_fig2(summary, a1_dt05, a1_dt025, a1_rich, tcc, tcc_aphi)
    f3 = make_fig3(summary, scan_r_iso, scan_r_perp)
    f4 = make_fig4(summary, local_scale)

    st = summary["tcc_comparison_stats"]
    pt = summary["prediction_totals"]
    print("=== Analysis & Publication Figures Built Successfully ===")
    print(f"Saved: {CLUSTER_DIR / 'analysis_summary.json'}")
    for name, paths in (("Fig1", f1), ("Fig2", f2), ("Fig3", f3), ("Fig4", f4)):
        print(f"  {name}: {paths[0]}  |  {paths[1]}")
    print(
        f"Richardson dt->0 vs Tcc ({st['n_richardson_dt0_points']} pts): "
        f"median|z|={st['richardson_median_abs_z']:.2f}, max|z|={st['richardson_max_abs_z']:.2f}, "
        f"<=2sigma: {100*st['richardson_frac_within_2sigma']:.1f}%, <=3sigma: {100*st['richardson_frac_within_3sigma']:.1f}%, "
        f"median rel_err={st['richardson_median_rel_err_pct']:.2f}%"
    )
    print(
        f"All dt=0.05 vs Tcc ({st['n_total_dt05_points']} pts): median rel_err={st['dt05_median_rel_err_pct']:.2f}%"
    )
    print(
        f"EPYC 9755-384 Telemetry: actual={pt['actual_wall_minutes']:.2f} min vs pred={pt['predicted_wall_minutes']:.2f} min, "
        f"core_h={pt['actual_worker_core_hours']:.2f}, peak_RSS={pt['actual_peak_rss_gib']:.2f} GiB"
    )
    print("Crossings B (R_iso):", summary["crossings_b_iso"])
    print("Drift fits (r_perp N=6..32):", summary["drift_fits"]["r_perp_N6_32"]["models"])


if __name__ == "__main__":
    main()
