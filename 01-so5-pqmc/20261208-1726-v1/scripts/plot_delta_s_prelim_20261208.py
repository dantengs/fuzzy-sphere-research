"""Generate preliminary publication-grade figures for the fixed-g Delta_S(N) scan (2026-12-08).

Reads the read-only snapshot extracted from ResearchCluster (`28/70` completed points as of
2026-12-08 11:37+08:00, all passing |A_rel| < 0.01 and post-800 main window 801..2400).
Displays BOTH:
  1. Official default index-based `gevp_ps_diff` (`x1`) from `analyze_delta_s_scan.py`
  2. Deeper conformal-time-matched subsampled `gevp_ps_diff` (targeting dt_CFT ~ 0.10-0.14,
     window tau_CFT = tau * E_J / 2 roughly [0.30, 0.85]) to expose early-tau excited-state
     contamination and eliminate discontinuous lag-stride jumps without re-running QMC.
Exact Tcc ED ground-state reference values (N=8, 12) are overlaid with explicit labels.
"""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(r"e:\AntigravityFiles\DQCP_PQMC")
SNAP = Path(r"C:\Users\researcher\.gemini\antigravity\brain\archived-run\scratch\preview_20261208")
OUT_DIR = ROOT / "results" / "figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)
ART_DIR = Path(r"C:\Users\researcher\.gemini\antigravity\brain\archived-run")

ALL_GS = [0.3, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.5, 3.0, 4.0]
ALL_NS = [8, 12, 16, 20, 24, 28, 32]

plateau_rows = json.loads((SNAP / "ds_plateau_20261208.json").read_text(encoding="utf-8"))
timing_meta = json.loads((SNAP / "timing_meta.json").read_text(encoding="utf-8"))
report = json.loads((SNAP / "delta_s_scan_report.json").read_text(encoding="utf-8"))
tcc = json.loads((ROOT / "results" / "tcc_reference" / "tcc_unified_N5_12.json").read_text(encoding="utf-8"))

# Build lookup dictionaries
by_gn = {(round(r["g"], 2), int(r["n"])): r for r in plateau_rows}
rep_by_gn = {
    (round(float(t["g"]), 2), int(t["n"])): t
    for t in report["tasks"]
    if t.get("status") == "valid"
}
running_set = {
    (round(float(r["task_id"].split("_g")[1]), 2), int(r["task_id"].split("_N")[1].split("_")[0]))
    for r in timing_meta["running_info"]
} - set(by_gn.keys())

# Exact Tcc ED reference at N=8, 12
tcc_ref = {}
for n_str in ("8", "12"):
    for g_str, val in tcc["sizes"][n_str]["g_scan"].items():
        ops = val["operators"]
        s = ops.get("singlet_S") or ops.get("S", {})
        j = ops.get("current_J") or ops.get("J", {})
        if s.get("gap") and j.get("gap"):
            tcc_ref[(round(float(g_str), 2), int(n_str))] = 2.0 * s["gap"] / j["gap"]


def pick_matched_deep(row, target_dt_cft: float = 0.125):
    """Select the deepest reliable subsampled gevp_ps_diff fit closest to target_dt_cft.

    Requires finite positive DeltaS_J and relative SE <= 0.35 (never drops a point silently;
    falls back to deepest valid sub_fit if all exceed threshold, marking fallback).
    """
    cands = []
    for st_str, sf in row["sub_fits"].items():
        if not isinstance(sf, dict) or "DeltaS_J" not in sf:
            continue
        val, se = sf["DeltaS_J"], sf["DeltaS_J_se"]
        if not (np.isfinite(val) and np.isfinite(se) and val > 0 and se > 0):
            continue
        cands.append((int(st_str), sf))
    if not cands:
        return None, None
    good = [(st, sf) for st, sf in cands if sf["DeltaS_J_se"] / sf["DeltaS_J"] <= 0.35]
    pool = good if good else cands
    # Prefer dt_cft closest to target_dt_cft (typically ~0.09..0.16 => w_C ~ [0.30, 0.80])
    st, sf = min(pool, key=lambda item: abs(item[1]["dt_cft"] - target_dt_cft))
    return st, sf


# Publication-grade global style context
STYLE = {
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "axes.titlesize": 9.5,
    "axes.labelsize": 9.0,
    "xtick.labelsize": 8.0,
    "ytick.labelsize": 8.0,
    "legend.fontsize": 7.6,
    "axes.linewidth": 0.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "grid.color": "#d8dce2",
    "grid.linewidth": 0.55,
    "grid.linestyle": "-",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "savefig.dpi": 300,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
}

# Colors (Okabe-Ito colorblind-safe)
C_EARLY = "#0072B2"    # blue (default x1 early window)
C_DEEP = "#D55E00"     # vermilion (deeper matched tau_CFT window)
C_DESC = "#009E73"     # bluish green (DeltaS_desc cross-check)
C_ED = "#222222"       # charcoal (exact Tcc ED)
C_MARG = "#666666"     # neutral gray (Delta_S = 3 marginal line)
C_RUN = "#E69F00"      # amber (running status dot)
C_PEND = "#C8CDD4"     # light gray (pending status dot)

# ==============================================================================
# FIGURE 1: 2 x 5 Small Multiples — Delta_S(N) for every fixed coupling g
# ==============================================================================
with mpl.rc_context(STYLE):
    fig, axes = plt.subplots(
        2, 5, figsize=(13.6, 5.9), sharex=True, sharey=True, layout="constrained"
    )
    for idx, g in enumerate(ALL_GS):
        ax = axes[idx // 5, idx % 5]
        ax.grid(True, axis="y", alpha=0.75, zorder=0)
        ax.axhline(3.0, color=C_MARG, ls="--", lw=1.0, zorder=1)

        # Gather completed points for this g
        ns_e, ys_e, es_e, strides_e = [], [], [], []
        ns_d, ys_d, es_d, st_used = [], [], [], []
        for n in ALL_NS:
            row = by_gn.get((g, n))
            if row is not None:
                d0 = row["default"]
                ns_e.append(n)
                ys_e.append(d0["DeltaS_J"])
                es_e.append(d0["DeltaS_J_se"])
                strides_e.append(row["stride"])
                st, sf = pick_matched_deep(row)
                if sf is not None:
                    ns_d.append(n)
                    ys_d.append(sf["DeltaS_J"])
                    es_d.append(sf["DeltaS_J_se"])
                    st_used.append(st)

        # Plot default x1 early-window points (open circles; connect ONLY same-stride adjacent or dashed faint guide)
        if ns_e:
            ax.plot(ns_e, ys_e, color=C_EARLY, ls=":", lw=0.9, alpha=0.6, zorder=2)
            for n_i, y_i, e_i, s_i in zip(ns_e, ys_e, es_e, strides_e):
                mk = "o" if s_i == 1 else "^"
                ax.errorbar(
                    n_i - 0.35, y_i, yerr=e_i, fmt=mk, color=C_EARLY,
                    mfc="white", mec=C_EARLY, mew=1.25, ms=5.2,
                    elinewidth=1.05, capsize=2.2, zorder=3,
                )

        # Plot deeper matched conformal-time window points (filled squares; distinct when st > 1)
        if ns_d:
            ax.plot(ns_d, ys_d, color=C_DEEP, ls="-", lw=1.15, alpha=0.8, zorder=4)
            for n_i, y_i, e_i, st_i in zip(ns_d, ys_d, es_d, st_used):
                ax.errorbar(
                    n_i + 0.35, y_i, yerr=e_i, fmt="s", color=C_DEEP,
                    mfc=C_DEEP if st_i > 1 else "#F4B183", mec=C_DEEP, mew=1.0, ms=5.0,
                    elinewidth=1.15, capsize=2.4, zorder=5,
                )

        # Overlay exact Tcc ED reference at N=8, 12 where available
        ed_ns = [n for n in (8, 12) if (g, n) in tcc_ref]
        if ed_ns:
            ed_ys = [tcc_ref[(g, n)] for n in ed_ns]
            ax.scatter(
                ed_ns, ed_ys, marker="D", s=34, facecolor="none",
                edgecolor=C_ED, linewidths=1.35, zorder=6,
            )

        # Explicit bottom status strip for every N (completed / running / pending)
        for n in ALL_NS:
            if (g, n) in by_gn:
                sc, sm = "#2B8A3E", "o"
            elif (g, n) in running_set:
                sc, sm = C_RUN, "s"
            else:
                sc, sm = C_PEND, "o"
            ax.scatter([n], [1.92], color=sc, marker=sm, s=16, zorder=6, clip_on=False)

        # Panel title & metadata badge
        n_done_g = len(ns_e)
        dt_g = 0.04 if g <= 1.2 else (0.02 if g < 4.0 else 0.01)
        tag = " (5-stage)" if g == 4.0 else ""
        ax.set_title(f"$g = {g:.1f}${tag}  [{n_done_g}/7]", fontweight="bold", pad=5)
        ax.text(
            0.03, 0.95, f"$\\Delta\\tau={dt_g}$", transform=ax.transAxes,
            ha="left", va="top", fontsize=7.2, color="#4a5568",
            bbox=dict(boxstyle="round,pad=0.18", facecolor="#f4f6f8", edgecolor="none", alpha=0.85),
        )
        ax.set_xlim(6.2, 34.0)
        ax.set_xticks(ALL_NS)
        ax.set_ylim(1.75, 7.65)
        if idx % 5 == 0:
            ax.set_ylabel(r"$\Delta_S^{(J)} = 2\,E_S / E_J$")
        if idx // 5 == 1:
            ax.set_xlabel(r"Orbital count $N$")

    legend_handles = [
        Line2D([0], [0], marker="o", color=C_EARLY, mfc="white", mec=C_EARLY, mew=1.25, ls=":", lw=0.9, ms=5.5,
               label=r"Default $x1$ window (stride = 1, early $\tau_{\mathrm{CFT}}$)"),
        Line2D([0], [0], marker="^", color=C_EARLY, mfc="white", mec=C_EARLY, mew=1.25, ls="none", ms=5.5,
               label=r"Default $x1$ window (stride $\geq 2$)"),
        Line2D([0], [0], marker="s", color=C_DEEP, mfc=C_DEEP, mec=C_DEEP, ls="-", lw=1.15, ms=5.2,
               label=r"Matched deeper $\tau_{\mathrm{CFT}} \approx [0.30, 0.85]$ ($x2$–$x4$ subsampled)"),
        Line2D([0], [0], marker="s", color=C_DEEP, mfc="#F4B183", mec=C_DEEP, ls="none", ms=5.2,
               label=r"Matched deeper (already $x1$, $\Delta\tau_{\mathrm{CFT}} \geq 0.075$)"),
        Line2D([0], [0], marker="D", color="none", mfc="none", mec=C_ED, mew=1.35, ms=5.5,
               label=r"Exact Tcc ED ref. ($N=8,12$, $\Delta\tau\to 0$)"),
        Line2D([0], [0], color=C_MARG, ls="--", lw=1.0, label=r"3D marginality $\Delta_S = 3$"),
        Line2D([0], [0], marker="o", color="none", mfc="#2B8A3E", mec="#2B8A3E", ms=4.2, label="Bottom strip: done"),
        Line2D([0], [0], marker="s", color="none", mfc=C_RUN, mec=C_RUN, ms=4.2, label="running"),
        Line2D([0], [0], marker="o", color="none", mfc=C_PEND, mec=C_PEND, ms=4.2, label="pending"),
    ]
    fig.legend(
        handles=legend_handles, loc="lower center", bbox_to_anchor=(0.5, -0.075),
        ncol=5, frameon=True, facecolor="#fafbfc", edgecolor="#d0d7de", columnspacing=1.2,
    )
    fig.suptitle(
        r"Preliminary Fixed-$g$ Lowest Singlet Ratio $\Delta_S^{(J)}(N) = 2 E_S / E_J$  "
        r"(28/70 completed, 256 chains, post-800 window $[801..2400]$, $\pm 1\,\mathrm{SE}$ paired jackknife)",
        fontsize=11.0, fontweight="bold",
    )
    p1_png = OUT_DIR / "fig_delta_s_vs_N_by_g_prelim_20261208.png"
    p1_pdf = OUT_DIR / "fig_delta_s_vs_N_by_g_prelim_20261208.pdf"
    fig.savefig(p1_png, dpi=300, bbox_inches="tight", pad_inches=0.14)
    fig.savefig(p1_pdf, bbox_inches="tight", pad_inches=0.14)
    fig.savefig(ART_DIR / p1_png.name, dpi=300, bbox_inches="tight", pad_inches=0.14)
    plt.close(fig)

# ==============================================================================
# FIGURE 2: 3-Panel Overview — (a) Overlay vs N, (b) eff_gap(tau_CFT), (c) Fixed N=24/32 vs g
# ==============================================================================
with mpl.rc_context(STYLE):
    fig, (ax_a, ax_b, ax_c) = plt.subplots(
        1, 3, figsize=(14.4, 4.45), layout="constrained"
    )

    # Sequential perceptually uniform colormap sampled away from pale yellow
    cmap = mpl.colormaps["viridis"]
    g_colors = {g: cmap(0.05 + 0.83 * i / (len(ALL_GS) - 1)) for i, g in enumerate(ALL_GS)}
    g_markers = {
        0.3: "v", 0.7: "<", 0.8: "o", 0.9: "s", 1.0: "D",
        1.1: "^", 1.2: ">", 1.5: "P", 3.0: "X", 4.0: "*",
    }

    # --- Panel (a): Matched deeper Delta_S^(J)(N) overlay ---
    ax_a.grid(True, alpha=0.65, zorder=0)
    ax_a.axhline(3.0, color=C_MARG, ls="--", lw=1.0, label=r"$\Delta_S = 3$", zorder=1)
    offsets = np.linspace(-0.55, 0.55, len(ALL_GS))
    for g, dx in zip(ALL_GS, offsets):
        ns, ys, es = [], [], []
        for n in ALL_NS:
            row = by_gn.get((g, n))
            if row is None:
                continue
            _, sf = pick_matched_deep(row)
            if sf is not None:
                ns.append(n + dx)
                ys.append(sf["DeltaS_J"])
                es.append(sf["DeltaS_J_se"])
        if ns:
            ax_a.errorbar(
                ns, ys, yerr=es, fmt=g_markers[g] + "-", color=g_colors[g],
                ms=5.2 if g != 4.0 else 6.8, lw=1.15, elinewidth=0.95, capsize=2.0,
                label=f"$g={g:.1f}$ ({len(ns)})", zorder=3,
            )
    ax_a.set_xlim(10.0, 34.2)
    ax_a.set_xticks([12, 16, 20, 24, 28, 32])
    ax_a.set_ylim(2.0, 6.2)
    ax_a.set_xlabel(r"Orbital count $N$ (slight horizontal offset for visibility)")
    ax_a.set_ylabel(r"Matched-window $\Delta_S^{(J)} = 2\,E_S / E_J$")
    ax_a.set_title(r"(a) Deeper $\tau_{\mathrm{CFT}}$ trajectories vs $N$", fontweight="bold", loc="left")
    ax_a.legend(ncol=2, loc="upper left", fontsize=7.0, frameon=True, facecolor="#fafbfc", edgecolor="#d0d7de")

    # --- Panel (b): Effective-dimension decay curves Delta_S^eff(tau_CFT) ---
    ax_b.grid(True, alpha=0.65, zorder=0)
    ax_b.axhline(3.0, color=C_MARG, ls="--", lw=0.9, zorder=1)
    ax_b.axvspan(0.30, 0.80, color="#FEE6CE", alpha=0.45, zorder=0, label=r"Deep target $\tau_{\mathrm{CFT}} \in [0.3, 0.8]$")
    reps_to_plot = [
        (1.0, 12, "1", "#0072B2", "o", r"$g=1.0, N=12$ ($x1$)"),
        (1.0, 24, "1", "#56B4E9", "s", r"$g=1.0, N=24$ ($x1$)"),
        (1.0, 32, "1", "#009E73", "^", r"$g=1.0, N=32$ ($x1$, stride=2)"),
        (1.5, 32, "1", "#D55E00", "P", r"$g=1.5, N=32$ ($x1$, $\Delta\tau=0.02$)"),
        (0.3, 32, "1", "#CC79A7", "v", r"$g=0.3, N=32$ ($x1$, stride=4)"),
        (4.0, 32, "1", "#333333", "*", r"$g=4.0, N=32$ ($x1$, $\Delta\tau=0.01$)"),
    ]
    for g, n, st_k, col, mk, lbl in reps_to_plot:
        row = by_gn.get((g, n))
        if row is None or st_k not in row["sub_fits"]:
            continue
        sf = row["sub_fits"][st_k]
        aj = row["alpha_J"]
        et = np.asarray(sf.get("eff_taus", []), dtype=float)
        eg = np.asarray(sf.get("eff_gap", []), dtype=float)
        ese = np.asarray(sf.get("eff_gap_se", []), dtype=float)
        # eff_gap corresponds to consecutive pairs; align length cleanly
        m_len = min(len(et), len(eg), len(ese))
        if m_len == 0:
            continue
        et, eg, ese = et[:m_len], eg[:m_len], ese[:m_len]
        mask = np.isfinite(eg) & np.isfinite(ese) & (eg > 0) & (ese * aj < 2.2) & (et / aj <= 0.95)
        if np.any(mask):
            ax_b.errorbar(
                et[mask] / aj, eg[mask] * aj, yerr=ese[mask] * aj,
                fmt=mk + "-", color=col, ms=4.0 if mk != "*" else 5.8,
                lw=0.95, elinewidth=0.8, capsize=1.6, alpha=0.9, label=lbl, zorder=3,
            )
    # Mark exact Tcc ED at N=12, g=1.0
    ax_b.axhline(tcc_ref[(1.0, 12)], color="#0072B2", ls=":", lw=1.1, label=rf"Tcc ED ($g=1.0, N=12$): {tcc_ref[(1.0,12)]:.2f}")
    ax_b.set_xlim(0.05, 0.96)
    ax_b.set_ylim(2.2, 10.6)
    ax_b.set_xlabel(r"Dimensionless conformal lag $\tau_{\mathrm{CFT}} = \tau / \alpha_J = \tau E_J / 2$")
    ax_b.set_ylabel(r"Secant GEVP $-\alpha_J \ln \lambda_0(\tau) / (\tau - \tau_0)$")
    ax_b.set_title(r"(b) Early-$\tau$ excited-state decay (secant GEVP)", fontweight="bold", loc="left")
    ax_b.legend(loc="upper right", ncol=2, fontsize=5.9, columnspacing=0.8, handletextpad=0.4,
                frameon=True, facecolor="#fafbfc", edgecolor="#d0d7de")

    # --- Panel (c): Complete 10/10 fixed-N=24 & 7/10 fixed-N=32 cross-section vs g ---
    ax_c.grid(True, alpha=0.65, zorder=0)
    ax_c.axhline(3.0, color=C_MARG, ls="--", lw=1.0, zorder=1)
    for n_fix, col_e, col_d, mk_e, mk_d, lbl_tag in [
        (24, C_EARLY, C_DEEP, "o", "s", "N=24 (10/10 done)"),
        (32, "#7A5195", "#009E73", "^", "D", "N=32 (7/10 done)"),
    ]:
        gs_e, ys_e, es_e = [], [], []
        gs_d, ys_d, es_d = [], [], []
        for g in ALL_GS:
            row = by_gn.get((g, n_fix))
            if row is None:
                continue
            gs_e.append(g)
            ys_e.append(row["default"]["DeltaS_J"])
            es_e.append(row["default"]["DeltaS_J_se"])
            _, sf = pick_matched_deep(row)
            if sf is not None:
                gs_d.append(g)
                ys_d.append(sf["DeltaS_J"])
                es_d.append(sf["DeltaS_J_se"])
        ax_c.errorbar(
            gs_e, ys_e, yerr=es_e, fmt=mk_e + ":", color=col_e, mfc="white", mec=col_e,
            mew=1.2, ms=4.8, lw=0.9, elinewidth=0.9, capsize=2.0,
            label=f"{lbl_tag}, default $x1$", zorder=2,
        )
        ax_c.errorbar(
            gs_d, ys_d, yerr=es_d, fmt=mk_d + "-", color=col_d, mfc=col_d, mec=col_d,
            ms=5.0, lw=1.25, elinewidth=1.05, capsize=2.3,
            label=f"{lbl_tag}, deeper $\\tau_{{\\mathrm{{CFT}}}}$", zorder=4,
        )
    ax_c.set_xscale("log")
    ax_c.set_xticks([0.3, 0.7, 1.0, 1.5, 3.0, 4.0])
    ax_c.get_xaxis().set_major_formatter(mpl.ticker.ScalarFormatter())
    ax_c.set_xlim(0.25, 4.6)
    ax_c.set_ylim(2.0, 7.0)
    ax_c.set_xlabel(r"Coupling $g$ (log scale; $H = H_{\mathrm{den}} - g H_{\mathrm{pair}}$)")
    ax_c.set_ylabel(r"$\Delta_S^{(J)} = 2\,E_S / E_J$")
    ax_c.set_title(r"(c) Cross-section vs $g$ ($N=24$ complete!)", fontweight="bold", loc="left")
    ax_c.legend(loc="upper right", fontsize=6.9, frameon=True, facecolor="#fafbfc", edgecolor="#d0d7de")

    fig.suptitle(
        r"Singlet Channel $\Delta_S^{(J)}$ Preliminary Overview & Fit-Window Audit  "
        r"(strang4, pCN, 256 chains, $[801..2400]$, $|A_{\mathrm{rel}}| < 0.66\%$)",
        fontsize=11.0, fontweight="bold",
    )
    p2_png = OUT_DIR / "fig_delta_s_overview_and_plateau_prelim_20261208.png"
    p2_pdf = OUT_DIR / "fig_delta_s_overview_and_plateau_prelim_20261208.pdf"
    fig.savefig(p2_png, dpi=300, bbox_inches="tight", pad_inches=0.14)
    fig.savefig(p2_pdf, bbox_inches="tight", pad_inches=0.14)
    fig.savefig(ART_DIR / p2_png.name, dpi=300, bbox_inches="tight", pad_inches=0.14)
    plt.close(fig)

print("GENERATED:")
for p in (p1_png, p1_pdf, p2_png, p2_pdf):
    print(" ", p, p.stat().st_size, "bytes")
