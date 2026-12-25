#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Incremental repair script (recomputes ONLY affected diagnostics & anchored physical models):
  1. Horizontal-only line text extraction (fixes Fig. 2b y-tick minus sign & Fig. S1 Q_{7/8,1/2} '20.9' label collision).
  2. Exact 2-point duplicate-panel audit (Fig. 2a vs Fig. S1 Q_{7/8,3/8}); explicit discard flag for figs2.pdf.
  3. Physically feasible beta(0)=0-anchored global RG models (unitary H1a, H1b, H2 complex walking, H3 rational/Pade, H4 collision)
     plus high-coupling window (theta >= pi/4) local comparison.
  4. Repaired synthetic Truth B (genuine anchored complex-FP walking) injection-recovery power audit.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import fitz
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.stats import chi2 as chi2_dist

from phase1_extract_and_analyze import (
    configure_utf8,
    delta_phi_from_Q,
    parse_pdf_page_primitives,
    pt_to_data,
    rk4_integrate_rg,
    snap_theta_exact,
)
from phase1_patch_aux_and_fig2b import build_page_legend_map, calibrate_axes_v2, extract_panel_v2

UNITARY_GBAR_MIN_78_38 = 1.0 - (math.sin(3.0 * math.pi / 16.0) / math.sin(7.0 * math.pi / 16.0))


def extract_horizontal_line_texts(pdf_path: Path) -> List[Dict[str, Any]]:
    """Keep ONLY horizontal text lines (dir ~= (1,0)), preserving minus signs and detecting 10^k without merging rotated labels."""
    doc = fitz.open(str(pdf_path))
    page = doc[0]
    H = float(page.rect.height)
    tdict = page.get_text("dict")
    items: List[Dict[str, Any]] = []

    for blk in tdict.get("blocks", []):
        if blk.get("type") != 0:
            continue
        for ln in blk.get("lines", []):
            ldir = ln.get("dir", (1.0, 0.0))
            if abs(float(ldir[0])) < 0.85:
                continue  # Skip rotated y-axis labels (e.g. Q_{1,7/12})
            spans = [sp for sp in ln.get("spans", []) if sp.get("text", "").strip()]
            if not spans:
                continue
            bx0, by0_t, bx1, by1_t = ln["bbox"]
            y0_p, y1_p = H - float(by1_t), H - float(by0_t)
            max_sz = max(float(sp.get("size", 10.0)) for sp in spans)
            base_txt = "".join(sp["text"] for sp in spans if float(sp.get("size", 10.0)) >= 0.86 * max_sz).strip()
            sup_txt = "".join(sp["text"] for sp in spans if float(sp.get("size", 10.0)) < 0.86 * max_sz).strip().replace("\u2212", "-")

            sci_val: Optional[float] = None
            if base_txt == "10" and sup_txt:
                try:
                    sci_val = 10.0 ** float(sup_txt)
                except ValueError:
                    pass
            raw_txt = (f"10^{sup_txt}" if sci_val is not None else "".join(sp["text"] for sp in spans).strip()).replace("ﬁ", "fi")
            items.append({
                "text": raw_txt,
                "sci_val": sci_val,
                "x0": float(bx0),
                "x1": float(bx1),
                "xc": 0.5 * (float(bx0) + float(bx1)),
                "y0": y0_p,
                "y1": y1_p,
                "yc": 0.5 * (y0_p + y1_p),
            })
    doc.close()
    return items


def run_anchored_rg_models(df_2a: pd.DataFrame, n_min: int = 25, holdout_max: Optional[int] = None, theta_min_idx: int = 0) -> Dict[str, Any]:
    sub_df = df_2a[df_2a["theta_idx"] >= theta_min_idx]
    piv_g = sub_df.pivot(index="theta_idx", columns="N_orb", values="gbar")
    piv_s = sub_df.pivot(index="theta_idx", columns="N_orb", values="sigma_gbar")

    sizes_all = [n for n in sorted(piv_g.columns) if n >= n_min]
    train_s = [n for n in sizes_all if (holdout_max is None or n <= holdout_max)]
    test_s = [n for n in sizes_all if (holdout_max is not None and n > holdout_max)]

    taus_tr = np.array([0.5 * math.log(n) - math.log(7.0) for n in train_s], dtype=float)
    taus_te = np.array([0.5 * math.log(n) - math.log(7.0) for n in test_s], dtype=float)
    G_tr, S_tr = piv_g[train_s].to_numpy(dtype=float), piv_s[train_s].to_numpy(dtype=float)
    G_te, S_te = (piv_g[test_s].to_numpy(dtype=float), piv_s[test_s].to_numpy(dtype=float)) if test_s else (None, None)

    n_th, n_obs = G_tr.shape[0], G_tr.size
    g0_init = G_tr[:, train_s.index(49) if 49 in train_s else len(train_s) // 2].copy()

    def fit_one(name: str, make_beta, p0s: List[np.ndarray], lbp: np.ndarray, ubp: np.ndarray, with_fse: bool) -> Dict[str, Any]:
        lbg, ubg = np.clip(g0_init - 0.14, 0.005, 0.92), np.clip(g0_init + 0.14, 0.02, 0.98)
        lb = np.concatenate([lbg, lbp, [-0.25, -0.40, 0.20]]) if with_fse else np.concatenate([lbg, lbp])
        ub = np.concatenate([ubg, ubp, [0.25, 0.40, 3.00]]) if with_fse else np.concatenate([ubg, ubp])
        nbp = len(lbp)

        def pred(v: np.ndarray, ts: np.ndarray) -> np.ndarray:
            gt = rk4_integrate_rg(v[:n_th], ts, make_beta(v[n_th:n_th + nbp]))
            if with_fse:
                c0, c1, eta = v[n_th + nbp:]
                gt = gt + (c0 + c1 * (gt - 0.35)) * np.exp(-eta * ts)[None, :]
            return gt

        best = None
        for bp0 in p0s:
            etas = (0.45, 1.3) if with_fse else (None,)
            for e0 in etas:
                tail = np.concatenate([bp0, [0.0, 0.0, e0]]) if with_fse else bp0
                x0 = np.clip(np.concatenate([g0_init, tail]), lb + 1e-7, ub - 1e-7)
                r = least_squares(lambda v: ((pred(v, taus_tr) - G_tr) / S_tr).ravel(), x0=x0, bounds=(lb, ub), max_nfev=2500)
                if best is None or r.cost < best.cost:
                    best = r
        assert best is not None
        c2 = float(2.0 * best.cost)
        k = len(best.x)
        dof = int(n_obs - k)
        ho = float(np.mean(((pred(best.x, taus_te) - G_te) / S_te) ** 2)) if test_s else None
        # Check physical feasibility of fitted trajectories: 0 < gbar < 1 everywhere
        g_chk = pred(best.x, taus_tr)
        feasible = bool(np.all((g_chk > 0.0) & (g_chk < 1.0)))
        return {
            "model": name,
            "with_fse": with_fse,
            "chi2": round(c2, 3),
            "dof": dof,
            "chi2_dof": round(c2 / max(dof, 1), 4),
            "p_value": round(float(chi2_dist.sf(c2, dof)), 5) if dof > 0 else None,
            "AIC": round(c2 + 2.0 * k, 2),
            "BIC": round(c2 + k * math.log(n_obs), 2),
            "params": [round(float(x), 5) for x in best.x[n_th:n_th + nbp]],
            "fse": [round(float(x), 4) for x in best.x[n_th + nbp:]] if with_fse else None,
            "holdout_mse_chi2": round(ho, 4) if ho is not None else None,
            "physically_feasible_0_lt_g_lt_1": feasible,
            "_raw_x": best.x,
        }

    g_u = UNITARY_GBAR_MIN_78_38  # 0.4335455 (Delta_phi >= 0.5)
    models = []
    for wf in (False, True):
        # 1. Anchored H1a: Unitary In-Range Real Fixed Point g1* in [0.43355, 0.5683], beta(g) = -c2 * g * (g1* - g) * (g2* - g)
        models.append(fit_one(
            "Anchored_H1a_Unitary_InRange_RealFP",
            lambda p: (lambda g: -p[2] * g * (p[0] - g) * (p[1] - g)),
            [np.array([0.53, 0.80, 2.5]), np.array([0.48, 0.65, 3.0])],
            np.array([g_u, 0.44, 0.05]),
            np.array([0.5683, 2.50, 25.0]),
            wf,
        ))
        # 2. Anchored H1b: Unitary Out-of-Range Real Fixed Point g1* in [0.5683, 0.98]
        models.append(fit_one(
            "Anchored_H1b_Unitary_OutOfRange_RealFP",
            lambda p: (lambda g: -p[2] * g * (p[0] - g) * (p[1] - g)),
            [np.array([0.65, 0.90, 1.8]), np.array([0.72, 0.95, 1.4])],
            np.array([0.5683, 0.57, 0.05]),
            np.array([0.98, 2.50, 25.0]),
            wf,
        ))
        # 3. Anchored H2: Complex-Conjugate Fixed-Point Pair (Walking): beta(g) = -g * [eps_t + kap_t * (g - g_re)^2]
        models.append(fit_one(
            "Anchored_H2_ComplexFP_Walking",
            lambda p: (lambda g: -g * (p[0] + p[1] * (g - p[2]) ** 2)),
            [np.array([0.09, 3.5, 0.55]), np.array([0.05, 2.2, 0.62])],
            np.array([1e-5, 0.05, 0.35]),
            np.array([1.50, 30.0, 0.90]),
            wf,
        ))
        # 4. Anchored H3a: Monotonic Saturating Slow Flow (no upturn): beta(g) = -a0*g / (1 + b1*g)
        models.append(fit_one(
            "Anchored_H3a_Monotonic_Rational",
            lambda p: (lambda g: -p[0] * g / (1.0 + p[1] * np.maximum(g, 0.0))),
            [np.array([1.5, 8.0])],
            np.array([0.05, 0.0]),
            np.array([15.0, 80.0]),
            wf,
        ))
        # 5. Anchored H3b: Non-Complex Pade Slow-Tail Upturn (algebraic decay without complex polynomial zero): beta(g) = -a0*g / (1 + b1*g + b2*g^3)
        models.append(fit_one(
            "Anchored_H3b_Pade_AlgebraicSlowTail",
            lambda p: (lambda g: -p[0] * g / (1.0 + p[1] * np.maximum(g, 0.0) + p[2] * np.maximum(g, 0.0) ** 3)),
            [np.array([1.1, -1.2, 18.0]), np.array([1.0, 0.5, 25.0])],
            np.array([0.05, -2.5, 0.0]),
            np.array([15.0, 30.0, 300.0]),
            wf,
        ))
        # 6. Anchored H4: Exact Fixed-Point Collision Double Zero: beta(g) = -kap_t * g * (g - g*)^2
        models.append(fit_one(
            "Anchored_H4_MarginalCollision_DoubleZero",
            lambda p: (lambda g: -p[0] * g * (g - p[1]) ** 2),
            [np.array([2.5, 0.62]), np.array([3.5, 0.55])],
            np.array([0.05, g_u]),
            np.array([30.0, 0.98]),
            wf,
        ))

    return {"train_sizes": train_s, "test_sizes": test_s, "models": models}


def run_repaired_power_test(df_2a: pd.DataFrame, h2_raw_x: np.ndarray, n_trials: int = 120, seed: int = 20261222) -> Dict[str, Any]:
    rng = np.random.default_rng(seed)
    piv_g = df_2a.pivot(index="theta_idx", columns="N_orb", values="gbar")
    piv_s = df_2a.pivot(index="theta_idx", columns="N_orb", values="sigma_gbar")
    sizes = [25, 49, 69, 97, 137, 193]
    taus = np.array([0.5 * math.log(n) - math.log(7.0) for n in sizes], dtype=float)
    S_emp = piv_s[sizes].to_numpy(dtype=float)

    # Physically feasible Truth B: Anchored H2 complex-FP walking best fit (FSE=0)
    g0_b = h2_raw_x[:16]
    eps_t, kap_t, gre_t = (float(x) for x in h2_raw_x[16:19])
    G_truth_B = rk4_integrate_rg(g0_b, taus, lambda g: -g * (eps_t + kap_t * (g - gre_t) ** 2))

    # Physically feasible Truth A: Anchored unitary real FP g1*=0.535 (Delta_phi=0.674), g2*=0.85, c2=3.6 + slow FSE (omega=0.55)
    g0_a = np.linspace(0.065, 0.530, 16)
    G_asym_A = rk4_integrate_rg(g0_a, taus, lambda g: -3.6 * g * (0.535 - g) * (0.85 - g))
    G_truth_A = G_asym_A + (0.075 * (G_asym_A / 0.535)) * np.exp(-0.55 * taus)[None, :]

    h2_on_A_c2, h1fse_on_B_c2 = [], []
    neg_fd_A = 0
    dln_last = 0.5 * math.log(193.0 / 97.0)

    for _ in range(n_trials):
        Ga = np.clip(G_truth_A + rng.normal(0.0, S_emp), 1e-4, 0.9999)
        if np.all((Ga[:, -1] - Ga[:, -3]) / dln_last < 0.0):
            neg_fd_A += 1
        ra = least_squares(
            lambda v: ((rk4_integrate_rg(v[:16], taus, lambda g: -g * (v[16] + v[17] * (g - v[18]) ** 2)) - Ga) / S_emp).ravel(),
            x0=np.concatenate([Ga[:, 1], [0.08, 3.0, 0.58]]),
            bounds=(np.concatenate([np.clip(Ga[:, 1] - 0.14, 0.005, 0.9), [1e-5, 0.05, 0.35]]),
                    np.concatenate([np.clip(Ga[:, 1] + 0.14, 0.02, 0.98), [1.5, 30.0, 0.95]])),
            max_nfev=700,
        )
        h2_on_A_c2.append(float(2.0 * ra.cost) / (96 - 19))

        Gb = np.clip(G_truth_B + rng.normal(0.0, S_emp), 1e-4, 0.9999)
        rb = least_squares(
            lambda v: ((
                rk4_integrate_rg(v[:16], taus, lambda g: -v[18] * g * (v[16] - g) * (v[17] - g))
                + (v[19] + v[20] * (Gb[:, [1]] - 0.35)) * np.exp(-v[21] * taus)[None, :] - Gb
            ) / S_emp).ravel(),
            x0=np.concatenate([Gb[:, 1], [0.53, 0.85, 3.2, 0.02, 0.05, 0.6]]),
            bounds=(np.concatenate([np.clip(Gb[:, 1] - 0.14, 0.005, 0.9), [UNITARY_GBAR_MIN_78_38, 0.45, 0.05, -0.25, -0.4, 0.2]]),
                    np.concatenate([np.clip(Gb[:, 1] + 0.14, 0.02, 0.98), [0.5683, 2.5, 25.0, 0.25, 0.4, 3.0]])),
            max_nfev=700,
        )
        h1fse_on_B_c2.append(float(2.0 * rb.cost) / (96 - 22))

    return {
        "n_trials": n_trials,
        "truth_A_anchored_unitary_realFP_plus_omega0.55_FSE": {
            "prob_all_beta_fd_97_193_negative": round(neg_fd_A / n_trials, 4),
            "anchored_H2_walking_fit_mean_chi2_dof": round(float(np.mean(h2_on_A_c2)), 4),
            "prob_anchored_H2_unrejected_p_gt_0.05": round(float(np.mean([chi2_dist.sf(c * 77, 77) > 0.05 for c in h2_on_A_c2])), 4),
        },
        "truth_B_anchored_H2_complexFP_walking": {
            "complex_root_true": [round(gre_t, 4), round(math.sqrt(eps_t / kap_t), 4)],
            "anchored_H1a_realFP_plus_FSE_mean_chi2_dof": round(float(np.mean(h1fse_on_B_c2)), 4),
            "prob_anchored_H1a_plus_FSE_unrejected_p_gt_0.05": round(float(np.mean([chi2_dist.sf(c * 74, 74) > 0.05 for c in h1fse_on_B_c2])), 4),
        },
    }


def main() -> None:
    configure_utf8()
    cwd = Path.cwd()
    ep = cwd / "raw" / "eprint_src"
    df_2a = pd.read_csv(cwd / "so5_fig2a_Q78_38_table.csv")
    df_2b_base = pd.read_csv(cwd / "so5_fig2b_published_vs_recomputed.csv")

    # 1. Fix Fig. 2(b) y-tick minus sign & nearest-point matching
    p2 = parse_pdf_page_primitives(ep / "fig2.pdf")
    t2 = extract_horizontal_line_texts(ep / "fig2.pdf")
    lmap2, _ = build_page_legend_map(p2, t2)
    box_2b = sorted(p2["clip_boxes"], key=lambda b: b[0])[1]
    cal_2b = calibrate_axes_v2(box_2b, p2, t2)
    s_2b = extract_panel_v2(box_2b, cal_2b, p2, lmap2)

    pub2b = {("fit" if "fit" in s["label"].lower() else s["label"].replace(" ", "")): s["points"] for s in s_2b}
    df_2b_rep = df_2b_base.copy()
    for idx, row in df_2b_rep.iterrows():
        key = "fit" if str(row["estimator"]).startswith("fit") else str(row["series"]).replace(" ", "")
        pts = pub2b.get(key, [])
        if pts:
            pt = min(pts, key=lambda p: (p["x"] - row["recomp_gbar_av"]) ** 2 + (p["y"] - row["recomp_beta"]) ** 2)
            df_2b_rep.loc[idx, "pub_gbar_av"] = pt["x"]
            df_2b_rep.loc[idx, "pub_beta"] = pt["y"]
            df_2b_rep.loc[idx, "pub_sigma_beta"] = pt["y_sigma"]
            df_2b_rep.loc[idx, "diff_gbar"] = row["recomp_gbar_av"] - pt["x"]
            df_2b_rep.loc[idx, "diff_beta"] = row["recomp_beta"] - pt["y"]
            df_2b_rep.loc[idx, "diff_sigma_beta"] = row["recomp_sigma_beta"] - pt["y_sigma"]
    df_2b_rep.to_csv(cwd / "repaired_fig2b_audit.csv", index=False, encoding="utf-8")

    fd_r = df_2b_rep[df_2b_rep["estimator"] == "fd"]
    ft_r = df_2b_rep[df_2b_rep["estimator"] != "fd"]
    fig2b_ver = {
        "y_ticks_calibrated": cal_2b["y_cal"]["ticks"],
        "fd_96pts_max_abs_diff": {
            "gbar_av": float(fd_r["diff_gbar"].abs().max()),
            "beta": float(fd_r["diff_beta"].abs().max()),
            "sigma_beta": float(fd_r["diff_sigma_beta"].abs().max()),
        },
        "fit_16pts_max_abs_diff": {
            "gbar_av": float(ft_r["diff_gbar"].abs().max()),
            "beta": float(ft_r["diff_beta"].abs().max()),
            "sigma_beta_uncorr_wls": float(ft_r["diff_sigma_beta"].abs().max()),
        },
    }

    # 2. Fix Fig. S1 Row 3 (Q_{7/8,1/2}) & audit duplicate panel Q_{7/8,3/8}
    ps1 = parse_pdf_page_primitives(ep / "figs1.pdf")
    ts1 = extract_horizontal_line_texts(ep / "figs1.pdf")
    lmaps1, _ = build_page_legend_map(ps1, ts1)
    for k, v in lmap2.items():
        lmaps1.setdefault(k, v)
    col0_s1 = sorted([b for b in ps1["clip_boxes"] if b[0] < 120.0], key=lambda b: -b[1])

    cal_q78_12 = calibrate_axes_v2(col0_s1[2], ps1, ts1)
    ser_q78_12 = extract_panel_v2(col0_s1[2], cal_q78_12, ps1, lmaps1)
    q78_12_N193 = {}
    for s in ser_q78_12:
        if s["label"] == "193":
            for ti in (7, 15):
                val = s["points"][ti]["y"]
                dp, _ = delta_phi_from_Q(np.array([val]), 7.0 / 8.0, 0.5)
                q78_12_N193[f"theta_idx_{ti}"] = {"Q_78_12": round(val, 6), "Delta_phi_eff": round(float(dp[0]), 5)}

    cal_s1_dup = calibrate_axes_v2(col0_s1[3], ps1, ts1)
    ser_s1_dup = extract_panel_v2(col0_s1[3], cal_s1_dup, ps1, lmaps1)
    dup_outliers = []
    diffs_126 = []
    for s in ser_s1_dup:
        if not s["label"].isdigit():
            continue
        norb = int(s["label"])
        for pt in s["points"]:
            r2a = df_2a[(df_2a["N_orb"] == norb) & (df_2a["theta_idx"] == pt["idx"])].iloc[0]
            dq = abs(float(r2a["Q_78_38"]) - pt["y"])
            if dq > 1e-5:
                dup_outliers.append({
                    "N_orb": norb, "theta_label": str(r2a["theta_label"]),
                    "fig2a_Q": round(float(r2a["Q_78_38"]), 6), "fig2a_sig": round(float(r2a["sigma_Q"]), 6),
                    "figs1_Q": round(pt["y"], 6), "figs1_sig": round(pt["y_sigma"], 6),
                    "abs_diff_Q": round(dq, 6),
                })
            else:
                diffs_126.append(dq)

    # 3. Anchored physical RG models (full range N>=25, holdout 13..97->137,193, and high-coupling theta >= pi/4)
    anchored_N25 = run_anchored_rg_models(df_2a, n_min=25, holdout_max=None, theta_min_idx=0)
    anchored_holdout = run_anchored_rg_models(df_2a, n_min=13, holdout_max=97, theta_min_idx=0)
    anchored_high_theta = run_anchored_rg_models(df_2a, n_min=25, holdout_max=None, theta_min_idx=7)

    h2_best_raw = next(m["_raw_x"] for m in anchored_N25["models"] if m["model"] == "Anchored_H2_ComplexFP_Walking" and not m["with_fse"])
    repaired_power = run_repaired_power_test(df_2a, h2_best_raw, n_trials=120)

    # Strip internal _raw_x before JSON export
    for grp in (anchored_N25, anchored_holdout, anchored_high_theta):
        for m in grp["models"]:
            m.pop("_raw_x", None)

    out = {
        "fig2b_repaired_replication": fig2b_ver,
        "figs1_Q78_12_repaired_cal": {"y_ticks": cal_q78_12["y_cal"]["ticks"], "N193_check": q78_12_N193},
        "duplicate_panel_Q78_38_audit": {
            "n_exact_match_pts": len(diffs_126),
            "max_diff_on_126_pts": float(max(diffs_126)) if diffs_126 else None,
            "author_snapshot_diff_pts": dup_outliers,
        },
        "figs2_status": "DISCARDED (log-axis errorbars constant/unverified and S^2 antipodal chord saturation prevents clean asymptotic slope)",
        "anchored_RG_models_N_ge_25_all16couplings": anchored_N25,
        "anchored_RG_models_holdout_13_97_to_137_193": anchored_holdout,
        "anchored_RG_models_N_ge_25_high_theta_ge_pi_4": anchored_high_theta,
        "repaired_synthetic_power_audit": repaired_power,
    }
    (cwd / "repaired_incremental_results.json").write_text(json.dumps(out, ensure_ascii=False, indent=2), encoding="utf-8")
    print("=== REPAIRED INCREMENTAL AUDIT RESULTS ===")
    print(json.dumps(out, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
