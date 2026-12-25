"""Generate estimator-comparison and pedestal-diagnostic figures for the fixed-g
Delta_S(N) scan (2026-12-08, 29/70 completed points as of 13:21+08:00).

Reads exact read-only extraction `exact_estimators_20261208.json` (verified bit-for-bit
against `so5_sphere_qmc/correlators.py`, `max_cmat_diff = 0.000e+00`, using cross-chain
unbiased per-time `means_1pt_by_time` subtraction, LOO-resolved 2x2 (V2, V4) GEVP
eigenvectors, and correlated leave-one-out E_J ratio jackknife error bars).

Outputs (PNG @ 300 DPI + vector PDF in results/figures/, plus PNG copies in artifacts):
  1. fig_delta_s_estimator_compare_by_g_20261208.{png,pdf}
     2x5 small multiples of Delta_S^(J)(N) comparing ps_diff(x1), fix_w_diff,
     exact per-time fix_w_raw, and variable-projection exp+const (expC), with Tcc ED.
  2. fig_delta_s_smoothness_and_pedestal_20261208.{png,pdf}
     2x2 diagnostic figure:
       (a) N=24 (10/10) vs g with chi2/dof and stride/dt switch annotations
       (b) N=32 (7/10) vs g showing collapse of x1 chi2/dof = 49.4/5 -> 4.2/5
       (c) Deep correlator tails lam0(tau)/lam0(tau0) vs tau_CFT (g=0.3 flat pedestal)
       (d) Fitted relative pedestal c_rel vs E_phi * Theta across all 29 completed tasks
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

ROOT = Path(r"e:\AntigravityFiles\DQCP_PQMC")
SNAP = Path(
    r"C:\Users\researcher\.gemini\antigravity\brain\archived-run\scratch\preview_20261208\exact_estimators_20261208.json"
)
TCC_PATH = ROOT / "results" / "tcc_reference" / "tcc_unified_N5_12.json"
OUT_DIR = ROOT / "results" / "figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)
ART_DIR = Path(r"C:\Users\researcher\.gemini\antigravity\brain\archived-run")

ALL_GS = [0.3, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.5, 3.0, 4.0]
ALL_NS = [8, 12, 16, 20, 24, 28, 32]

payload = json.loads(SNAP.read_text(encoding="utf-8"))
rows = payload["rows"]
by_gn = {(round(float(r["g"]), 2), int(r["n"])): r for r in rows}

running_set = set()
for rec in payload.get("running", []):
    nm = rec["name"]
    if nm.startswith("ds_N") and "_g" in nm:
        n_val = int(nm.split("_N")[1].split("_")[0])
        g_val = round(float(nm.split("_g")[1]), 2)
        if (g_val, n_val) not in by_gn:
            running_set.add((g_val, n_val))

tcc = json.loads(TCC_PATH.read_text(encoding="utf-8"))
ed_ref: dict[tuple[float, int], float] = {}
for ns in ("8", "12"):
    for gs, v in tcc["sizes"][ns]["g_scan"].items():
        ops = v["operators"]
        s = ops.get("singlet_S") or ops.get("S", {})
        j = ops.get("current_J") or ops.get("J", {})
        if s.get("gap") and j.get("gap"):
            ed_ref[(round(float(gs), 2), int(ns))] = 2.0 * float(s["gap"]) / float(j["gap"])


def pick_deep_diff(r: dict) -> dict | None:
    cands = [
        (int(k), sf)
        for k, sf in r["sub_fits"].items()
        if isinstance(sf, dict)
        and sf.get("DeltaS_J") is not None
        and sf["DeltaS_J"] > 0
        and sf["DeltaS_J_se"] > 0
    ]
    if not cands:
        return None
    good = [(k, sf) for k, sf in cands if sf["DeltaS_J_se"] / sf["DeltaS_J"] <= 0.35]
    pool = good if good else cands
    return min(pool, key=lambda x: abs(x[1]["dt_cft"] - 0.125))[1]


def fit_lin_chi2(xs, ys, ses):
    xs = np.asarray(xs, dtype=float)
    ys = np.asarray(ys, dtype=float)
    ses = np.asarray(ses, dtype=float)
    w = 1.0 / (ses ** 2)
    mx = (w * xs).sum() / w.sum()
    my = (w * ys).sum() / w.sum()
    sl = float((w * (xs - mx) * (ys - my)).sum() / (w * (xs - mx) ** 2).sum())
    pred = my + sl * (xs - mx)
    chi2 = float((w * (ys - pred) ** 2).sum())
    return sl, my, mx, chi2, len(xs) - 2


STYLE = {
    "font.family": "DejaVu Sans",
    "font.size": 8.4,
    "axes.titlesize": 9.4,
    "axes.labelsize": 8.9,
    "xtick.labelsize": 7.9,
    "ytick.labelsize": 7.9,
    "legend.fontsize": 7.4,
    "axes.linewidth": 0.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "grid.color": "#dde1e7",
    "grid.linewidth": 0.52,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "savefig.dpi": 300,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
}

# Okabe-Ito colorblind-safe palette
C_X1 = "#56B4E9"       # sky blue (reference default x1 ps_diff)
C_X1_EDGE = "#0072B2"  # deeper blue edge
C_FDIFF = "#D55E00"    # vermilion (fix_w_diff on [0.30, 0.72])
C_FRAW = "#009E73"     # bluish green (exact per-time fix_w_raw on [0.30, 0.72])
C_EXPC = "#CC79A7"     # reddish purple (variable-projection A*exp(-E*tau) + c)
C_EXPC_DARK = "#8E3B6B"
C_DEEP = "#E69F00"     # amber/orange (old subsampled x1-x4 deep_diff)
C_ED = "#1F2328"       # charcoal (exact Tcc ED)
C_MARG = "#6E7781"
C_PEND = "#C9CFD6"

# ==============================================================================
# FIGURE 1: 2 x 5 Small Multiples — Estimator comparison of Delta_S(N) by g
# ==============================================================================
with mpl.rc_context(STYLE):
    fig, axes = plt.subplots(
        2, 5, figsize=(14.2, 6.2), sharex=True, sharey=True, layout="constrained"
    )
    for idx, g in enumerate(ALL_GS):
        ax = axes[idx // 5, idx % 5]
        ax.grid(True, alpha=0.85, zorder=0)
        ax.axhline(3.0, color=C_MARG, ls="--", lw=0.85, alpha=0.75, zorder=1)

        sub = [by_gn[(g, n)] for n in ALL_NS if (g, n) in by_gn]
        ns = np.array([r["n"] for r in sub], dtype=float)

        # Status strip at bottom y = 1.82
        for n in ALL_NS:
            if (g, n) in by_gn:
                continue
            is_run = (g, n) in running_set
            ax.scatter(
                [n], [1.80],
                marker="o" if is_run else "s",
                s=18 if is_run else 13,
                color=C_DEEP if is_run else C_PEND,
                edgecolor="#8A5A00" if is_run else "#9BA3AE",
                linewidths=0.5,
                zorder=2,
            )

        if len(sub) > 0:
            # 1. Default x1 ps_diff (dodge -0.60)
            y_x1 = np.array([r["ps_diff_x1"]["DeltaS_J"] for r in sub])
            e_x1 = np.array([r["ps_diff_x1"]["DeltaS_J_se"] for r in sub])
            ax.errorbar(
                ns - 0.60, y_x1, yerr=e_x1,
                fmt="s:", color=C_X1_EDGE, mfc="white", mec=C_X1_EDGE,
                ms=3.9, lw=0.85, elinewidth=0.75, capsize=1.6, alpha=0.68, zorder=3,
            )

            # 2. Fixed window ps_diff (dodge -0.20)
            pts_fd = [
                (r["n"], r["diff_fix_030"]["ivw"]["DeltaS_J"], r["diff_fix_030"]["ivw"]["DeltaS_J_se"])
                for r in sub
                if r.get("diff_fix_030") and r["diff_fix_030"].get("ivw")
            ]
            if pts_fd:
                xn, yv, ev = map(np.array, zip(*pts_fd))
                ax.errorbar(
                    xn - 0.20, yv, yerr=ev,
                    fmt="^--", color=C_FDIFF, mfc=C_FDIFF, mec="white", mew=0.35,
                    ms=4.3, lw=0.95, elinewidth=0.85, capsize=1.7, alpha=0.88, zorder=4,
                )

            # 3. Variable-projection exp+const (expC, dodge +0.20)
            pts_ec = [
                (r["n"], r["pedestal"]["exp_const_DeltaS_J"], r["pedestal"]["exp_const_DeltaS_J_se"])
                for r in sub
                if r.get("pedestal")
            ]
            if pts_ec:
                xn, yv, ev = map(np.array, zip(*pts_ec))
                ax.errorbar(
                    xn + 0.20, yv, yerr=ev,
                    fmt="D-", color=C_EXPC_DARK, mfc=C_EXPC, mec=C_EXPC_DARK, mew=0.6,
                    ms=3.9, lw=1.05, elinewidth=0.90, capsize=1.8, zorder=5,
                )

            # 4. Exact per-time connected fix_w_raw (dodge +0.60)
            pts_fr = [
                (r["n"], r["raw_fits"]["w_030_072"]["ivw"]["DeltaS_J"], r["raw_fits"]["w_030_072"]["ivw"]["DeltaS_J_se"])
                for r in sub
                if r["raw_fits"].get("w_030_072") and r["raw_fits"]["w_030_072"].get("ivw")
            ]
            if pts_fr:
                xn, yv, ev = map(np.array, zip(*pts_fr))
                ax.errorbar(
                    xn + 0.60, yv, yerr=ev,
                    fmt="o-", color=C_FRAW, mfc=C_FRAW, mec="white", mew=0.4,
                    ms=4.5, lw=1.18, elinewidth=0.95, capsize=1.9, zorder=6,
                )

        # Exact Tcc ED at N=8, 12
        ed_pts = [(n, ed_ref[(g, n)]) for n in (8, 12) if (g, n) in ed_ref]
        if ed_pts:
            xn, yv = zip(*ed_pts)
            ax.plot(
                xn, yv, marker="*", ls="-", color=C_ED,
                ms=7.0, lw=0.9, alpha=0.92, zorder=7,
            )

        # Special annotations for key physics diagnostics
        if g == 0.3:
            ax.annotate(
                "flat pedestal\n+0.063±0.018\n(pulls c=0 down)",
                xy=(24.5, 2.58), xytext=(7.2, 2.02),
                fontsize=6.25, color="#00664B",
                bbox=dict(boxstyle="round,pad=0.22", fc="#EFFAF6", ec="#009E73", lw=0.55, alpha=0.94),
                arrowprops=dict(arrowstyle="->", color="#00664B", lw=0.68, connectionstyle="arc3,rad=0.10"),
                zorder=8,
            )
        elif g == 1.0:
            ax.annotate(
                "x1 stride 1→2",
                xy=(31.4, 3.94), xytext=(22.0, 5.45),
                fontsize=6.3, color=C_X1_EDGE,
                arrowprops=dict(arrowstyle="->", color=C_X1_EDGE, lw=0.65, alpha=0.8),
                zorder=8,
            )
        elif g == 0.7:
            ax.text(
                0.04, 0.94, "old x2 dip (2.87)\nresolved: raw=3.71",
                transform=ax.transAxes, va="top", ha="left",
                fontsize=6.2, color="#00664B",
                bbox=dict(boxstyle="round,pad=0.18", fc="#EFFAF6", ec="none", alpha=0.85),
            )

        # Title with completion count
        ax.set_title(f"$g = {g:.1f}$   ({len(sub)}/7 done)", pad=4.5, fontweight="bold")
        ax.set_xticks(ALL_NS)
        ax.set_xlim(5.6, 34.4)
        ax.set_ylim(1.62, 7.35)
        if idx // 5 == 1:
            ax.set_xlabel("Landau orbitals $N$")
        if idx % 5 == 0:
            ax.set_ylabel(r"Singlet dimension $\Delta_S^{(J)} = 2 E_S / E_J$")

    handles = [
        Line2D([0], [0], color=C_FRAW, marker="o", ms=5.0, lw=1.2,
               label=r"Exact connected $fix\_w\_raw$ ($c=0$, $\tau_{\mathrm{CFT}}\in[0.30,0.72]$)"),
        Line2D([0], [0], color=C_EXPC_DARK, mfc=C_EXPC, marker="D", ms=4.5, lw=1.1,
               label=r"Connected + pedestal $A e^{-E\tau}+c$ ($\tau_{\mathrm{CFT}}\geq 0.25$)"),
        Line2D([0], [0], color=C_FDIFF, marker="^", ls="--", ms=4.8, lw=1.0,
               label=r"Differenced $fix\_w\_diff$ ($\tau_{\mathrm{CFT}}\in[0.30,0.72]$)"),
        Line2D([0], [0], color=C_X1_EDGE, mfc="white", marker="s", ls=":", ms=4.4, lw=0.9,
               label=r"Default index $ps\_diff$ ($x1$, ref.)"),
        Line2D([0], [0], color=C_ED, marker="*", ms=7.2, lw=0.9,
               label=r"Exact Tcc ED ($N=8, 12$)"),
        Line2D([0], [0], color=C_MARG, ls="--", lw=0.85, label=r"Marginal $\Delta_S = 3$"),
        Line2D([0], [0], ls="none", marker="o", ms=4.2, color=C_DEEP, mec="#8A5A00", mew=0.5,
               label="Running (8)"),
        Line2D([0], [0], ls="none", marker="s", ms=3.8, color=C_PEND, mec="#9BA3AE", mew=0.5,
               label="Pending (33)"),
    ]
    fig.legend(
        handles=handles, loc="lower center", ncol=4, frameon=True,
        facecolor="#F8FAFC", edgecolor="#CBD5E1", bbox_to_anchor=(0.5, -0.075),
        columnspacing=1.4, handletextpad=0.55,
    )
    fig.suptitle(
        r"Fixed-$g$ $\Delta_S^{(J)}(N)$ Estimator Comparison — 29/70 Completed (Exact per-time $1\mathrm{pt}$ subtraction, LOO-resolved $v_0$, sweeps 801–2400)",
        fontsize=10.6, fontweight="bold",
    )
    fig.get_layout_engine().set(h_pad=0.06, hspace=0.06)
    fig.text(
        0.5, -0.105,
        "Note: Points are horizontally dodged by ±0.2, ±0.6 in N for visibility. "
        "max|C_exact − C_correlators.py| = 0.0 (29/29); all 7,424 LOO 2×2 (V2, V4) GEVP solves converged without fallback. "
        "Snapshot: 2026-12-08 13:21+08:00.",
        ha="center", fontsize=6.9, color="#475569",
    )

    f1_base = "fig_delta_s_estimator_compare_by_g_20261208"
    fig.savefig(OUT_DIR / f"{f1_base}.png", dpi=300, bbox_inches="tight", pad_inches=0.14)
    fig.savefig(OUT_DIR / f"{f1_base}.pdf", bbox_inches="tight", pad_inches=0.14)
    fig.savefig(ART_DIR / f"{f1_base}.png", dpi=300, bbox_inches="tight", pad_inches=0.14)
    plt.close(fig)

# ==============================================================================
# FIGURE 2: 2 x 2 Diagnostic Figure — Smoothness vs g & Pedestal Proof
# ==============================================================================
with mpl.rc_context(STYLE):
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 8.5), layout="constrained")
    fig.get_layout_engine().set(h_pad=0.08, w_pad=0.06, hspace=0.08, wspace=0.05)

    def plot_vs_g(ax, n_target: int, panel_tag: str, title_extra: str):
        ax.grid(True, alpha=0.85, zorder=0)
        ax.axhline(3.0, color=C_MARG, ls="--", lw=0.85, alpha=0.75, zorder=1)
        sub = sorted([r for r in rows if r["n"] == n_target], key=lambda r: r["g"])
        gs = np.array([r["g"] for r in sub], dtype=float)
        lgs = np.log(gs)

        # Mark stride / dt transitions
        if n_target == 24:
            trans = [(0.48, "s: 4→2"), (0.95, "s: 2→1"), (1.34, "dt: 0.04→0.02"), (3.46, "dt→0.01")]
        else:
            trans = [(0.95, "s: 1→2"), (1.34, "dt→0.02, s→1"), (3.46, "dt→0.01")]
        for gx, txt in trans:
            ax.axvline(gx, color="#94A3B8", ls=":", lw=0.75, alpha=0.8, zorder=1)
            ax.text(gx, 6.45 if n_target == 32 else 5.72, txt, fontsize=6.1, color="#475569",
                    ha="center", va="top", rotation=90,
                    bbox=dict(boxstyle="square,pad=0.08", fc="white", ec="none", alpha=0.78))

        series = [
            ("ps_diff x1", [r["ps_diff_x1"] for r in sub], 0.965, "s:", C_X1_EDGE, "white", 4.4, 0.72),
            ("deep_diff (x1–x4)", [pick_deep_diff(r) for r in sub], 0.985, "v:", C_DEEP, C_DEEP, 4.3, 0.72),
            ("fix_w_diff [0.30,0.72]", [(r.get("diff_fix_030") or {}).get("ivw") for r in sub], 1.00, "^--", C_FDIFF, C_FDIFF, 4.6, 0.90),
            ("exp+const (expC)", [{"DeltaS_J": r["pedestal"]["exp_const_DeltaS_J"], "DeltaS_J_se": r["pedestal"]["exp_const_DeltaS_J_se"]} for r in sub], 1.018, "D-", C_EXPC_DARK, C_EXPC, 4.5, 0.95),
            ("fix_w_raw [0.30,0.72]", [(r["raw_fits"].get("w_030_072") or {}).get("ivw") for r in sub], 1.038, "o-", C_FRAW, C_FRAW, 4.8, 0.98),
        ]
        for label, dicts, mult, fmt, col, mfc, ms, alp in series:
            ys = np.array([d["DeltaS_J"] for d in dicts])
            es = np.array([d["DeltaS_J_se"] for d in dicts])
            _, _, _, chi2, dof = fit_lin_chi2(lgs, ys, es)
            ax.errorbar(
                gs * mult, ys, yerr=es, fmt=fmt, color=col, mfc=mfc, mec=col if mfc == "white" else "white",
                mew=0.75 if mfc == "white" else 0.4,
                ms=ms, lw=1.05, elinewidth=0.88, capsize=1.8, alpha=alp,
                label=f"{label}  ($\\chi^2/\\mathrm{{dof}} = {chi2:.1f}/{dof}$)",
                zorder=5 if "raw" in label or "expC" in label else 3,
            )

        ax.set_xscale("log")
        ax.set_xticks(ALL_GS)
        ax.set_xticklabels([f"{gv:.1f}" for gv in ALL_GS], rotation=32, ha="right", fontsize=7.0)
        ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
        ax.set_xlim(0.24, 4.75)
        ax.set_ylim(1.9, 6.65 if n_target == 32 else 5.95)
        ax.set_xlabel(r"Coupling $g$ (log scale; slight multiplicative dodge)")
        ax.set_ylabel(r"$\Delta_S^{(J)} = 2 E_S / E_J$")
        ax.set_title(f"{panel_tag}  $N = {n_target}$ vs $g$ ({len(sub)}/10) — {title_extra}", fontweight="bold", loc="left")
        ax.legend(loc="lower right", frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", fontsize=6.7)

    # (a) N = 24
    plot_vs_g(axes[0, 0], 24, "(a)", "fixed windows remove $g=1.5$ spike & $g=0.7$ dip")
    axes[0, 0].annotate(
        "$x1$: $z=+3.8\\sigma$", xy=(1.5 * 0.965, 4.92), xytext=(1.68, 5.42),
        fontsize=6.6, color=C_X1_EDGE,
        arrowprops=dict(arrowstyle="->", color=C_X1_EDGE, lw=0.7),
    )
    axes[0, 0].annotate(
        "old $x2$: $z=-2.5\\sigma$", xy=(0.7 * 0.985, 2.87), xytext=(0.40, 2.30),
        fontsize=6.6, color="#9A6700",
        arrowprops=dict(arrowstyle="->", color="#9A6700", lw=0.7),
    )

    # (b) N = 32
    plot_vs_g(axes[0, 1], 32, "(b)", r"$\chi^2/\mathrm{dof}$ drops from $49.4/5$ to $4.1/5$")
    axes[0, 1].annotate(
        "$x1$ stride jump\n$z=-4.5\\sigma$", xy=(1.0 * 0.965, 3.94), xytext=(0.47, 3.72),
        fontsize=6.5, color=C_X1_EDGE,
        arrowprops=dict(arrowstyle="->", color=C_X1_EDGE, lw=0.7),
    )
    axes[0, 1].annotate(
        "$x1$: $z=+3.6\\sigma$", xy=(1.5 * 0.965, 5.52), xytext=(1.76, 6.02),
        fontsize=6.5, color=C_X1_EDGE,
        arrowprops=dict(arrowstyle="->", color=C_X1_EDGE, lw=0.7),
    )

    # (c) Deep correlator tails (linear zoom to expose flat positive pedestal at g=0.3!)
    axc = axes[1, 0]
    axc.grid(True, alpha=0.85, zorder=0)
    axc.axhline(0.0, color="#334155", ls="-", lw=0.8, alpha=0.7, zorder=1)
    axc.axvspan(0.30, 0.72, color="#E2E8F0", alpha=0.45, zorder=0, label=r"Fixed fit window $[0.30, 0.72]$")

    tail_specs = [
        ("ds_N24_g0.30", r"$g=0.3, N=24$ ($c=+0.066\pm0.027$)", "#B91C1C", "o-", 0.98),
        ("ds_N28_g0.30", r"$g=0.3, N=28$ ($c=+0.062\pm0.034$)", "#DC2626", "s--", 0.75),
        ("ds_N32_g0.30", r"$g=0.3, N=32$ ($c=+0.060\pm0.033$)", "#EA580C", "^:", 0.85),
        ("ds_N16_g0.30", r"$g=0.3, N=16$ ($c=-0.001\pm0.021$)", "#64748B", "v--", 0.82),
        ("ds_N24_g1.00", r"$g=1.0, N=24$ ($c=+0.046\pm0.017$)", C_X1_EDGE, "d-", 0.85),
        ("ds_N24_g4.00", r"$g=4.0, N=24$ ($c=+0.023\pm0.013$)", C_FRAW, "P-", 0.88),
        ("ds_N12_g1.00", r"$g=1.0, N=12$ ($c=+0.007\pm0.007$)", C_ED, "o-", 0.92),
    ]
    by_tid = {r["task_id"]: r for r in rows}
    for tid, lbl, col, fmt, alp in tail_specs:
        r = by_tid[tid]
        tc = np.asarray(r["profile"]["tcft"], dtype=float)
        ln = np.asarray(r["profile"]["lam_norm"], dtype=float)
        ls = np.asarray(r["profile"]["lam_norm_se"], dtype=float)
        m = tc >= 0.50
        if tid in ("ds_N24_g0.30", "ds_N12_g1.00"):
            axc.fill_between(tc[m], ln[m] - ls[m], ln[m] + ls[m], color=col, alpha=0.14, zorder=2)
        axc.plot(tc[m], ln[m], fmt, color=col, ms=3.5, lw=1.18, alpha=alp, label=lbl, zorder=4)

    # Pure ED exponential reference anchored at N=12, g=1.0, tau_CFT ~ 0.52
    r12 = by_tid["ds_N12_g1.00"]
    tc12 = np.asarray(r12["profile"]["tcft"])
    ln12 = np.asarray(r12["profile"]["lam_norm"])
    ia = int(np.argmin(np.abs(tc12 - 0.52)))
    t_grid = np.linspace(0.50, 1.50, 120)
    y_ed = ln12[ia] * np.exp(-ed_ref[(1.0, 12)] * (t_grid - tc12[ia]))
    axc.plot(t_grid, y_ed, ls="-.", color="#111827", lw=1.05, alpha=0.72,
             label=r"Pure $e^{-\Delta_{\mathrm{ED}}\tau}$ ($N=12, g=1.0$)", zorder=3)

    axc.annotate(
        r"Flat tail $\approx +0.06$–$0.07$" "\n" r"out to $\tau_{\mathrm{CFT}}=1.49$",
        xy=(1.27, 0.070), xytext=(0.75, 0.168),
        fontsize=6.7, color="#991B1B", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.22", fc="#FEF2F2", ec="#DC2626", lw=0.6),
        arrowprops=dict(arrowstyle="->", color="#991B1B", lw=0.75, connectionstyle="arc3,rad=0.14"),
    )
    axc.set_xlim(0.50, 1.56)
    axc.set_ylim(-0.032, 0.248)
    axc.set_xlabel(r"Dimensionless conformal lag $\tau_{\mathrm{CFT}} = \tau E_J / 2$")
    axc.set_ylabel(r"Normalized connected $\lambda_0(\tau) / \lambda_0(\tau_0)$")
    axc.set_title(r"(c)  Deep correlator tails — direct view of $g=0.3$ constant pedestal", fontweight="bold", loc="left")
    axc.legend(loc="upper right", frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", fontsize=6.35)

    # (d) Relative pedestal c_rel vs E_phi * Theta across ALL 29 completed tasks
    axd = axes[1, 1]
    axd.grid(True, alpha=0.85, zorder=0)
    axd.axhline(0.0, color="#334155", ls="-", lw=0.8, alpha=0.7, zorder=1)

    # Pooled bands
    g03_hi = [r["pedestal"] for r in rows if round(r["g"], 2) == 0.3 and r["n"] >= 24]
    w03 = np.array([1.0 / p["c_rel_se"] ** 2 for p in g03_hi])
    mu03 = float((w03 * np.array([p["c_rel"] for p in g03_hi])).sum() / w03.sum())
    se03 = float(1.0 / np.sqrt(w03.sum()))

    g07_all = [r["pedestal"] for r in rows if r["g"] >= 0.7]
    w07 = np.array([1.0 / p["c_rel_se"] ** 2 for p in g07_all])
    mu07 = float((w07 * np.array([p["c_rel"] for p in g07_all])).sum() / w07.sum())
    se07 = float(1.0 / np.sqrt(w07.sum()))

    axd.fill_between([7.05, 8.15], mu03 - se03, mu03 + se03, color="#DC2626", alpha=0.14, zorder=1)
    axd.hlines(mu03, 7.05, 8.15, colors="#B91C1C", linestyles="--", lw=1.15, zorder=2,
               label=f"Pooled $g=0.3, N\\geq 24$: ${mu03:+.4f}\\pm{se03:.4f}$ ($+{mu03/se03:.2f}\\sigma$)")
    axd.fill_between([9.35, 13.55], mu07 - se07, mu07 + se07, color=C_X1_EDGE, alpha=0.14, zorder=1)
    axd.hlines(mu07, 9.35, 13.55, colors=C_X1_EDGE, linestyles="--", lw=1.15, zorder=2,
               label=f"Pooled $g\\geq 0.7$ (25 pts): ${mu07:+.4f}\\pm{se07:.4f}$ ($+{mu07/se07:.2f}\\sigma$)")

    groups = [
        (lambda r: round(r["g"], 2) == 0.3, r"$g = 0.3$ (SO(5) ordered)", "#DC2626", "o"),
        (lambda r: 0.7 <= r["g"] <= 1.2, r"$g \in [0.7, 1.2]$ (near-DQCP)", C_X1_EDGE, "s"),
        (lambda r: r["g"] >= 1.5, r"$g \in [1.5, 4.0]$ (large $g$)", C_FRAW, "^"),
    ]
    all_x = []
    for pred, lbl, col, mk in groups:
        sub = [r for r in rows if pred(r)]
        xs = np.array([r["DeltaPhi_J"] * r["E_J"] * 0.5 * r["theta"] for r in sub])
        ys = np.array([r["pedestal"]["c_rel"] for r in sub])
        es = np.array([r["pedestal"]["c_rel_se"] for r in sub])
        all_x.extend(xs.tolist())
        axd.errorbar(
            xs, ys, yerr=es, fmt=mk, color=col, mec="white", mew=0.4,
            ms=5.4, elinewidth=0.88, capsize=1.8, alpha=0.92, label=lbl, zorder=4,
        )
        label_offsets = {
            "ds_N32_g0.90": (-42, 4),
            "ds_N24_g1.00": (6, 4),
            "ds_N24_g0.90": (6, -3),
            "ds_N12_g0.80": (-42, -2),
        }
        for r, xv, yv in zip(sub, xs, ys):
            if round(r["g"], 2) == 0.3:
                axd.annotate(f"N={r['n']}", (xv, yv), xytext=(0, 7 if r["n"] != 28 else -12),
                             textcoords="offset points", ha="center", fontsize=6.4, color="#991B1B")
            elif r["task_id"] in label_offsets:
                ox, oy = label_offsets[r["task_id"]]
                axd.annotate(f"N{r['n']},g{r['g']:.1f}", (xv, yv), xytext=(ox, oy),
                             textcoords="offset points", fontsize=5.9, color="#1E3A8A",
                             arrowprops=dict(arrowstyle="-", color="#93C5FD", lw=0.45))

    axd.set_xlim(min(all_x) - 0.55, max(all_x) + 0.65)
    axd.set_ylim(-0.045, 0.118)
    axd.set_xlabel(r"Lowest-excitation projection depth $E_\phi \Theta$")
    axd.set_ylabel(r"Fitted relative pedestal $c_{\mathrm{rel}} = c / \lambda_0(\tau_0)$")
    axd.set_title(r"(d)  Pedestal $c_{\mathrm{rel}}$ from $A e^{-E\tau}+c$ vs $E_\phi\Theta$ (29/29 tasks)", fontweight="bold", loc="left")
    axd.legend(loc="upper right", frameon=True, facecolor="#F8FAFC", edgecolor="#CBD5E1", fontsize=6.55)
    axd.text(
        0.025, 0.04,
        r"$g\geq 0.7$ small positive $c_{\mathrm{rel}}\approx +0.015$ reflects" "\n"
        r"two-exp curvature (cf. $N=12$ tail $\leq$ pure ED)" "\n"
        r"and/or tiny residual $\mathrm{Var}_{p_n}(S_{nn})\geq 0$.",
        transform=axd.transAxes, fontsize=6.25, color="#334155",
        bbox=dict(boxstyle="round,pad=0.22", fc="#F8FAFC", ec="#CBD5E1", lw=0.55),
    )

    fig.suptitle(
        r"Why Preliminary $\Delta_S^{(J)}$ Jumped: Index Window Shifts vs Noise vs $g=0.3$ Finite-$\Theta$ Pedestal",
        fontsize=11.0, fontweight="bold",
    )
    f2_base = "fig_delta_s_smoothness_and_pedestal_20261208"
    fig.savefig(OUT_DIR / f"{f2_base}.png", dpi=300, bbox_inches="tight", pad_inches=0.14)
    fig.savefig(OUT_DIR / f"{f2_base}.pdf", bbox_inches="tight", pad_inches=0.14)
    fig.savefig(ART_DIR / f"{f2_base}.png", dpi=300, bbox_inches="tight", pad_inches=0.14)
    plt.close(fig)

print("Generated:", OUT_DIR / f"{f1_base}.png", OUT_DIR / f"{f2_base}.png")
print(f"g=0.3 N>=24 pooled c_rel = {mu03:+.4f} ± {se03:.4f} (z = {mu03/se03:+.2f})")
print(f"g>=0.7 (25 pts) pooled c_rel = {mu07:+.4f} ± {se07:.4f} (z = {mu07/se07:+.2f})")
print(f"E_phi*Theta range: [{min(all_x):.2f}, {max(all_x):.2f}]")
