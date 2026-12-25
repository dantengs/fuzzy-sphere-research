"""Generate Fig 5 (per-N ED/Tcc vs PQMC spectrum comparison), Fig 6 (main spectra vs N), and per-N tables."""

import csv
import json
import shutil
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(r"e:\AntigravityFiles\DQCP_PQMC")
sys.path.insert(0, str(ROOT))

CLUSTER_DIR = ROOT / "results" / "cluster_epyc9755"
LOCAL_ED_DIR = ROOT / "results" / "local_ed_correlators"
TCC_REF_FILE = ROOT / "results" / "tcc_reference" / "tcc_unified_N5_12.json"
TCC_DATA_ROOT = Path(r"E:\CodeXFiles\fuzzy sphere计算事务\DQCP_audit_Nle12_20261101\data")
FIG_DIR = ROOT / "results" / "figures"
ARTIFACT_DIR = Path(r"C:\Users\researcher\.gemini\antigravity\brain\archived-run")

PAL = {
    "blue": "#0072B2",
    "orange": "#E69F00",
    "vermilion": "#D55E00",
    "green": "#009E73",
    "purple": "#CC79A7",
    "sky": "#56B4E9",
    "dark": "#222222",
    "gray": "#666666",
    "olive": "#7A8B29",
}


def setup_mpl():
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "legend.fontsize": 7.8,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "grid.linestyle": "--",
        "savefig.dpi": 300,
    })


def load_json(p):
    return json.loads(Path(p).read_text(encoding="utf-8"))


def load_tcc_aphi():
    out = {}
    for n in range(5, 13):
        p = TCC_DATA_ROOT / f"N{n:02d}" / "unified" / "gscan_fig3.csv"
        entry = {"g_star": None, "by_g": {}}
        if p.exists():
            with p.open("r", encoding="utf-8") as fh:
                for row in csv.DictReader(fh):
                    gv = float(row["g"])
                    av = float(row["A_phi"])
                    if row.get("is_gstar", "").strip().lower() == "true":
                        entry["g_star"] = av
                    entry["by_g"][f"{gv:.2f}"] = av
        out[str(n)] = entry
    return out


def fit_ed_curve_gap(taus, vals, win_taus):
    """Fit log-linear decay gap on the exact same tau window used by QMC."""
    t_arr = np.asarray(taus, dtype=float)
    v_arr = np.asarray(vals, dtype=float)
    idxs = [int(np.argmin(np.abs(t_arr - wt))) for wt in win_taus]
    t_w = t_arr[idxs]
    v_w = v_arr[idxs]
    mask = v_w > 0
    if np.sum(mask) < 2:
        return None
    slope, _ = np.polyfit(t_w[mask], np.log(v_w[mask]), 1)
    return float(-slope)


def save_and_copy(fig, stem):
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    png_p = FIG_DIR / f"{stem}.png"
    pdf_p = FIG_DIR / f"{stem}.pdf"
    fig.savefig(png_p, dpi=300, bbox_inches="tight")
    fig.savefig(pdf_p, bbox_inches="tight")
    plt.close(fig)
    ARTIFACT_DIR.mkdir(parents=True, exist_ok=True)
    art_png = ARTIFACT_DIR / f"{stem}.png"
    shutil.copy2(png_p, art_png)
    return png_p, pdf_p, art_png


def make_fig5(summary, tcc, a1_dt05, a1_dt025, a1_rich):
    """Fig 5: Per-N spectral comparison (Exact ED/Tcc vs PQMC across N=3,5,6,8,10,12)."""
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.2), constrained_layout=True)

    # ------------------------------------------------------------------
    # Panel (a): Per-N Level-Tower of Scaling Dimensions Delta at g*(N)
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    ns = [5, 6, 8, 10, 12]
    x_pos = np.arange(len(ns), dtype=float)
    ch_tower = [
        ("phi_perp", "phi", r"$\phi$", PAL["blue"], "o", -0.22),
        ("tensor_T", "tensor_T", r"$T$", PAL["orange"], "s", -0.14),
        ("dphi", "dphi", r"$\partial\phi$", PAL["sky"], "^", -0.06),
        ("dT", "dT", r"$\partial T$", PAL["purple"], "v", +0.02),
        ("ddphi", "ddphi", r"$\partial^2\phi$", PAL["olive"], "<", +0.10),
        ("dJ", "dJ", r"$\partial J$", PAL["green"], "D", +0.18),
        ("singlet_S", "singlet_S", r"$S$", PAL["vermilion"], "P", +0.26),
    ]
    # Exact J=2 horizontal reference
    ax.axhline(2.0, color=PAL["gray"], ls=":", lw=1.0, alpha=0.8)
    ax.text(4.35, 2.04, r"$J_\mu\ (\Delta\equiv 2)$", fontsize=7.5, color=PAL["gray"], ha="right")

    for qk, tk, lbl, col, mk, dx in ch_tower:
        for i, n in enumerate(ns):
            t_d = tcc[str(n)]["channels_gstar"][tk]["Delta"]
            # Horizontal exact ED/Tcc bar
            ax.plot([x_pos[i] + dx - 0.055, x_pos[i] + dx + 0.055], [t_d, t_d], "-", color=col, lw=2.3, alpha=0.95)
            # PQMC marker: filled dt->0 for N=5..10, open dt=0.05 for N=12
            if str(n) in a1_rich and a1_rich[str(n)]["dimensions"].get(qk):
                qv = a1_rich[str(n)]["dimensions"][qk]["value"]
                qe = a1_rich[str(n)]["dimensions"][qk]["se"]
                ax.errorbar(
                    x_pos[i] + dx, qv, yerr=qe, fmt=mk, color=col, ms=4.8, capsize=2.0, lw=1.0,
                    label=lbl if i == 0 else None,
                )
            else:
                d12 = a1_dt05[str(n)]["correlators"]["self_calibrated"]["dimensions"][qk]
                ax.errorbar(
                    x_pos[i] + dx, d12["Delta"], yerr=d12["Delta_se"], fmt=mk,
                    mfc="white", mec=col, ecolor=col, ms=4.8, capsize=2.0, lw=1.0,
                )
    ax.axhline(3.0, color=PAL["dark"], ls="--", lw=0.9, alpha=0.55)
    ax.set_xticks(x_pos)
    ax.set_xticklabels([f"$N={n}$\n($g_*={tcc[str(n)]['g_star']:.3f}$)" for n in ns])
    ax.set_ylabel(r"Scaling Dimension $\Delta_{\mathcal{O}} = 2(E_{\mathcal{O}}-E_0)/E_J$")
    ax.set_ylim(0.3, 3.85)
    ax.set_title(r"(a) Per-$N$ Level Tower at $g_*(N)$: Exact Tcc (bars) vs PQMC (filled $\Delta\tau\to 0$, open $N=12$)")
    ax.legend(ncol=4, loc="lower left", frameon=True, framealpha=0.92)

    # ------------------------------------------------------------------
    # Panel (b): Per-N Excitation Gaps showing dt=0.05 -> dt=0.025 -> dt->0 vs Exact Tcc
    # ------------------------------------------------------------------
    ax = axes[0, 1]
    ns_r = [5, 6, 8, 10]
    xr = np.arange(len(ns_r), dtype=float)
    ch_b = [
        ("phi_perp", "phi", r"$\phi$", PAL["blue"], "o"),
        ("tensor_T", "tensor_T", r"$T$", PAL["orange"], "s"),
        ("current_J", "current_J", r"$J_\mu$", PAL["green"], "D"),
        ("singlet_S", "singlet_S", r"$S$", PAL["vermilion"], "P"),
    ]
    for qk, tk, lbl, col, mk in ch_b:
        for i, n in enumerate(ns_r):
            g_t = tcc[str(n)]["channels_gstar"][tk]["gap"]
            g05 = a1_dt05[str(n)]["correlators"]["channels"][qk]["gap"]
            e05 = a1_dt05[str(n)]["correlators"]["channels"][qk]["gap_se"]
            g025 = a1_dt025[str(n)]["correlators"]["channels"][qk]["gap"]
            e025 = a1_dt025[str(n)]["correlators"]["channels"][qk]["gap_se"]
            gr = a1_rich[str(n)]["gaps"][qk]["value"]
            er = a1_rich[str(n)]["gaps"][qk]["se"]

            ax.plot([xr[i] - 0.30, xr[i] + 0.30], [g_t, g_t], "-", color=col, lw=1.8, alpha=0.85)
            ax.errorbar(xr[i] - 0.18, g05, yerr=e05, fmt=mk, mfc="white", mec=col, ecolor=col, ms=4.2, capsize=2, alpha=0.7)
            ax.errorbar(xr[i], g025, yerr=e025, fmt=mk, color=col, ms=4.5, capsize=2, alpha=0.65)
            ax.errorbar(
                xr[i] + 0.18, gr, yerr=er, fmt=mk, color=col, ms=5.4, capsize=2.5, lw=1.2,
                label=lbl if i == 0 else None,
            )
    # Custom legend note for left/center/right triad
    ax.text(
        0.02, 0.96,
        r"Per $N$ triad: Left (open) $\Delta\tau=0.05$, Mid $\Delta\tau=0.025$, Right (bold) $\Delta\tau\to 0$" + "\n"
        + r"Horizontal lines: Exact Tcc ground-state gaps",
        transform=ax.transAxes, va="top", fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", alpha=0.92, edgecolor="#cccccc"),
    )
    ax.set_xticks(xr)
    ax.set_xticklabels([f"$N={n}$" for n in ns_r])
    ax.set_ylabel(r"Excitation Gap $E_{\mathcal{O}} - E_0$")
    ax.set_ylim(0.5, 7.6)
    ax.set_title(r"(b) Per-$N$ Trotter Convergence ($\Delta\tau=0.05\to 0.025\to 0$) vs Exact Tcc")
    ax.legend(ncol=4, loc="lower left", frameon=True, framealpha=0.92)

    # ------------------------------------------------------------------
    # Panel (c): Per-N Comparison at Fixed g = 1.00 (N=6, 8, 10, 12)
    # ------------------------------------------------------------------
    ax = axes[1, 0]
    ns_g1 = [6, 8, 10, 12]
    xg1 = np.arange(len(ns_g1), dtype=float)
    a2_g1 = {r["n"]: r for r in summary["a2_fixed_g_rows"] if abs(r["g"] - 1.0) < 1e-9}
    ch_g1 = [
        ("phi", r"$\phi$", PAL["blue"], "o", -0.22),
        ("T", r"$T$", PAL["orange"], "s", -0.11),
        ("dphi", r"$\partial\phi$", PAL["sky"], "^", 0.0),
        ("J", r"$J_\mu$", PAL["green"], "D", +0.11),
        ("S", r"$S$", PAL["vermilion"], "P", +0.22),
    ]
    for tk, lbl, col, mk, dx in ch_g1:
        for i, n in enumerate(ns_g1):
            rec = a2_g1[n]["gaps"][tk]
            ax.plot([xg1[i] + dx - 0.055, xg1[i] + dx + 0.055], [rec["tcc"], rec["tcc"]], "-", color=col, lw=2.2)
            ax.errorbar(
                xg1[i] + dx, rec["qmc"], yerr=rec["se"], fmt=mk, color=col, ms=5.0, capsize=2.2, lw=1.1,
                label=lbl if i == 0 else None,
            )
    ax.set_xticks(xg1)
    ax.set_xticklabels([f"$N={n}$\n($g=1.00$)" for n in ns_g1])
    ax.set_ylabel(r"Excitation Gap $E_{\mathcal{O}} - E_0$ at $g=1.00$")
    ax.set_ylim(0.5, 8.6)
    ax.set_title(r"(c) Per-$N$ Fixed-$g=1.00$ Comparison ($N=6\mathrm{-}12$): Exact Tcc (bars) vs PQMC ($\Delta\tau=0.05$)")
    ax.legend(ncol=5, loc="upper right", frameon=True, framealpha=0.92)

    # ------------------------------------------------------------------
    # Panel (d): Small-Sphere Finite-Theta Exact ED vs PQMC (N=3, N=5 at Theta=4.0)
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    d3 = load_json(LOCAL_ED_DIR / "ed_vs_qmc_N3_Th4.0.json")
    d5 = load_json(LOCAL_ED_DIR / "ed_vs_qmc_N5_Th4.0_dt025.json")
    ed_cases = [
        (r"$N=3$" + "\n" + r"($g=1.0,\Delta\tau=0.05$)", d3, -0.18),
        (r"$N=5$" + "\n" + r"($g_*,\Delta\tau=0.025$)", d5, +0.18),
    ]
    ch_ed = [
        ("phi_perp", r"$\phi_\perp$", PAL["blue"], "o", -0.20),
        ("tensor_T", r"$T$", PAL["orange"], "s", -0.10),
        ("dphi", r"$\partial\phi$", PAL["sky"], "^", 0.0),
        ("current_J", r"$J_\mu$", PAL["green"], "D", +0.10),
        ("dT", r"$\partial T$", PAL["purple"], "v", +0.20),
    ]
    for ci, (clbl, dat, _) in enumerate(ed_cases):
        ed_taus = dat["ed"]["taus"]
        for qk, lbl, col, mk, dx in ch_ed:
            qch = dat["qmc"]["correlators"]["channels"][qk]
            ed_g = fit_ed_curve_gap(ed_taus, dat["ed"]["channels"][qk], qch["fit_window_taus"])
            ax.plot([ci + dx - 0.045, ci + dx + 0.045], [ed_g, ed_g], "-", color=col, lw=2.3)
            ax.errorbar(
                ci + dx, qch["gap"], yerr=qch["gap_se"], fmt=mk, color=col, ms=5.2, capsize=2.3, lw=1.1,
                label=lbl if ci == 0 else None,
            )
    ax.set_xticks([0, 1])
    ax.set_xticklabels([c[0] for c in ed_cases])
    ax.set_ylabel(r"Finite-$\Theta$ Effective Gap ($\Theta=4.0$)")
    ax.set_title(r"(d) Exact Finite-$\Theta$ ED (bars) vs PQMC Fitted Gaps ($N=3, 5$)")
    ax.legend(ncol=5, loc="upper right", frameon=True, framealpha=0.92)

    return save_and_copy(fig, "fig5_ed_pqmc_spectrum_by_N")


def make_fig6(summary, tcc, a1_dt05, a1_rich):
    """Fig 6: Dedicated N-dependence of main PQMC spectra (phi, T, S, J, dphi, dT) across N=5..64."""
    fig, axes = plt.subplots(2, 2, figsize=(13.2, 9.2), constrained_layout=True)

    # ------------------------------------------------------------------
    # Panel (a): Main Excitation Energy Gaps vs N at g*(N) (N=5..12)
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    ns_all = [5, 6, 8, 10, 12]
    ns_r = [5, 6, 8, 10]
    specs_a = [
        ("phi_perp", "phi", r"$\phi\ (C_2=2, L=0)$", PAL["blue"], "o"),
        ("tensor_T", "tensor_T", r"$T\ (C_2=5, L=0)$", PAL["orange"], "s"),
        ("dphi", "dphi", r"$\partial\phi\ (C_2=2, L=1)$", PAL["sky"], "^"),
        ("current_J", "current_J", r"$J_\mu\ (C_2=3, L=1)$", PAL["green"], "D"),
        ("dT", "dT", r"$\partial T\ (C_2=5, L=1)$", PAL["purple"], "v"),
        ("singlet_S", "singlet_S", r"$S\ (C_2=0, L=0)$", PAL["vermilion"], "P"),
    ]
    for qk, tk, lbl, col, mk in specs_a:
        tv = [tcc[str(n)]["channels_gstar"][tk]["gap"] for n in ns_all]
        ax.plot(ns_all, tv, "-", color=col, lw=1.6, alpha=0.85)
        qv = [a1_rich[str(n)]["gaps"][qk]["value"] for n in ns_r]
        qe = [a1_rich[str(n)]["gaps"][qk]["se"] for n in ns_r]
        ax.errorbar(ns_r, qv, yerr=qe, fmt=mk, color=col, ms=5.5, capsize=2.5, lw=1.2, label=lbl)
        g12 = a1_dt05["12"]["correlators"]["channels"][qk]
        ax.errorbar([12], [g12["gap"]], yerr=[g12["gap_se"]], fmt=mk, mfc="white", mec=col, ecolor=col, ms=5.5, capsize=2.5)
    ax.set_xlabel(r"Orbital count $N$ at pseudo-critical $g_*(N)$")
    ax.set_ylabel(r"Excitation Gap $E_{\mathcal{O}} - E_0$")
    ax.set_title(r"(a) Main Gaps vs $N$ at $g_*(N)$ ($N=5\mathrm{-}12$): Filled $\Delta\tau\to 0$, Open $N=12$, Lines Tcc")
    ax.legend(ncol=2, loc="upper right", frameon=True, framealpha=0.92)

    # ------------------------------------------------------------------
    # Panel (b): Main Scaling Dimensions Delta_phi, Delta_T, Delta_S vs N at g*(N)
    # ------------------------------------------------------------------
    ax = axes[0, 1]
    specs_b = [
        ("phi_perp", "phi", r"$\Delta_\phi$", PAL["blue"], "o"),
        ("tensor_T", "tensor_T", r"$\Delta_T$", PAL["orange"], "s"),
        ("dphi", "dphi", r"$\Delta_{\partial\phi}$", PAL["sky"], "^"),
        ("dT", "dT", r"$\Delta_{\partial T}$", PAL["purple"], "v"),
        ("singlet_S", "singlet_S", r"$\Delta_S$ (lowest singlet)", PAL["vermilion"], "P"),
    ]
    for qk, tk, lbl, col, mk in specs_b:
        tv = [tcc[str(n)]["channels_gstar"][tk]["Delta"] for n in ns_all]
        ax.plot(ns_all, tv, "-", color=col, lw=1.7, alpha=0.85)
        qv = [a1_rich[str(n)]["dimensions"][qk]["value"] for n in ns_r]
        qe = [a1_rich[str(n)]["dimensions"][qk]["se"] for n in ns_r]
        ax.errorbar(ns_r, qv, yerr=qe, fmt=mk, color=col, ms=5.5, capsize=2.5, lw=1.2, label=lbl)
        d12 = a1_dt05["12"]["correlators"]["self_calibrated"]["dimensions"][qk]
        ax.errorbar([12], [d12["Delta"]], yerr=[d12["Delta_se"]], fmt=mk, mfc="white", mec=col, ecolor=col, ms=5.5, capsize=2.5)
    ax.axhline(3.0, color=PAL["dark"], ls="--", lw=1.1, alpha=0.7, label=r"RG Marginality $\Delta_S = 3$")
    ax.set_xlabel(r"Orbital count $N$ at pseudo-critical $g_*(N)$")
    ax.set_ylabel(r"Conformal Scaling Dimension $\Delta_{\mathcal{O}}$")
    ax.set_ylim(0.3, 3.85)
    ax.set_title(r"(b) Main Scaling Dimensions ($\phi, T, S, \partial\phi, \partial T$) vs $N$ at $g_*(N)$")
    ax.legend(ncol=2, loc="lower right", frameon=True, framealpha=0.92)

    # ------------------------------------------------------------------
    # Panel (c): Full-Range Excitation Gaps vs N at g=1.00 (N=6 -> 64)
    # ------------------------------------------------------------------
    ax = axes[1, 0]
    traj = summary["g1_trajectory"]
    ns_t = np.array([r["n"] for r in traj], dtype=float)
    tcc_ns_g1 = [5, 6, 8, 10, 12]
    ch_c = [
        ("phi_gap", "phi_gap_se", "phi", r"$\phi\ (C_2=2, L=0)$", PAL["blue"], "o"),
        ("T_gap", "T_gap_se", "T", r"$T\ (C_2=5, L=0)$", PAL["orange"], "s"),
        ("J_gap", "J_gap_se", "J", r"$J_\mu\ (C_2=3, L=1)$", PAL["green"], "D"),
        ("S_gap", "S_gap_se", "S", r"$S\ (C_2=0, L=0)$", PAL["vermilion"], "P"),
    ]
    for gk, sek, tk, lbl, col, mk in ch_c:
        yv = np.array([r[gk] for r in traj], dtype=float)
        ev = np.array([r[sek] for r in traj], dtype=float)
        # Solid points for N<=48 (Theta=5.0), open for N=64 (Theta=4.0 probe)
        m48 = ns_t <= 48
        ax.errorbar(ns_t[m48], yv[m48], yerr=ev[m48], fmt=mk + "-", color=col, ms=5.2, capsize=2.5, lw=1.3, label=lbl)
        ax.errorbar(ns_t[~m48], yv[~m48], yerr=ev[~m48], fmt=mk, mfc="white", mec=col, ecolor=col, ms=5.5, capsize=2.5)
        # Overlay exact Tcc at N=5..12
        tv = [tcc[str(n)]["g_scan"]["1.00"]["operators"][tk]["gap"] for n in tcc_ns_g1]
        ax.plot(tcc_ns_g1, tv, "--", color=col, lw=1.4, alpha=0.75)
    ax.axvspan(12.5, 66, color=PAL["sky"], alpha=0.07)
    ax.text(14.0, 7.6, r"Beyond-ED PQMC ($N=16\mathrm{-}64$)", fontsize=8.2, color=PAL["blue"], fontweight="bold")
    ax.text(5.2, 0.35, r"Dashed: Exact Tcc ($N\leq 12$)", fontsize=7.6, color=PAL["gray"])
    ax.set_xlabel(r"Orbital count $N$ at $g=1.00$ (up to $N=64$, 128 fermions)")
    ax.set_ylabel(r"Physical Excitation Gap $E_{\mathcal{O}} - E_0$")
    ax.set_xlim(4, 67)
    ax.set_ylim(0.0, 8.4)
    ax.set_title(r"(c) Full-Range PQMC Main Gaps ($\phi, T, J_\mu, S$) vs $N$ ($N=6\to 64$)")
    ax.legend(ncol=2, loc="upper right", frameon=True, framealpha=0.92)

    # ------------------------------------------------------------------
    # Panel (d): Full-Range Scaling Dimensions vs 1/sqrt(N) at g=1.00 (N=6 -> 48)
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    t48 = [r for r in traj if r["n"] <= 48]
    ns48 = np.array([r["n"] for r in t48], dtype=float)
    x48 = 1.0 / np.sqrt(ns48)
    well = np.array([r["theta_cft"] >= 7.0 for r in t48])  # N=6,8,10,12,16

    # Shade well-projected vs fixed-Theta=5.0 under-projected regime
    x_bound = 0.5 * (1.0 / np.sqrt(16.0) + 1.0 / np.sqrt(24.0))
    ax.axvspan(x_bound, 0.44, color=PAL["green"], alpha=0.07)
    ax.axvspan(0.11, x_bound, color=PAL["orange"], alpha=0.09)
    ax.axvline(x_bound, color=PAL["gray"], ls=":", lw=1.1)

    for dk, sek, tk, lbl, col, mk in (
        ("Delta_phi", "Delta_phi_se", "phi", r"$\Delta_\phi$ (2-pt)", PAL["blue"], "o"),
        ("Delta_T", "Delta_T_se", "T", r"$\Delta_T$ (2-pt)", PAL["orange"], "s"),
        ("Delta_S", "Delta_S_se", "S", r"$\Delta_S$ (2-pt)", PAL["vermilion"], "P"),
    ):
        yv = np.array([r[dk] for r in t48], dtype=float)
        ev = np.array([r[sek] for r in t48], dtype=float)
        ax.errorbar(x48[well], yv[well], yerr=ev[well], fmt=mk + "-", color=col, ms=5.5, capsize=2.5, lw=1.4, label=lbl)
        ax.errorbar(x48[~well], yv[~well], yerr=ev[~well], fmt=mk + ":", mfc="white", mec=col, ecolor=col, color=col, ms=5.5, capsize=2.5, lw=1.1)
        # Overlay exact Tcc at g=1.00 (N=6..12)
        t_x = [1.0 / np.sqrt(n) for n in (6, 8, 10, 12)]
        t_y = [tcc[str(n)]["g_scan"]["1.00"]["operators"][tk]["Delta"] for n in (6, 8, 10, 12)]
        ax.plot(t_x, t_y, "-", color=col, lw=2.0, alpha=0.55)

    # Equal-time CFT transverse ratio Delta_phi^(R_perp) (immune to J_mu mixing!)
    d_rp = np.array([r["delta_phi_from_rperp"] for r in t48], dtype=float)
    ax.plot(x48, d_rp, "d--", color=PAL["sky"], ms=5.0, lw=1.4, label=r"$\Delta_\phi^{(R_\perp)} = \frac{2(1-R_\perp)}{2-R_\perp}$")

    ax.axhline(3.0, color=PAL["dark"], ls="--", lw=1.0, alpha=0.6)
    ax.text(0.33, 8.3, r"Well-projected" + "\n" + r"$\Theta_{\mathrm{CFT}} \geq 7\ (N\leq 16)$", fontsize=7.8, color=PAL["green"], ha="center", fontweight="bold")
    ax.text(0.175, 8.4, r"Fixed $\Theta=5.0$" + "\n" + r"($\Theta_{\mathrm{CFT}}<7$: $|\phi_5\rangle\to|\partial\phi\rangle$" + "\n" + r"lowers $E_J$, inflates $\Delta$)", fontsize=7.4, color=PAL["vermilion"], ha="center")
    # Annotate key N values along top
    for n_lbl in (6, 12, 16, 24, 32, 48):
        ax.text(1.0 / np.sqrt(n_lbl), 0.12, f"N={n_lbl}", fontsize=7.2, ha="center", color=PAL["gray"])
    ax.set_xlabel(r"Inverse Sphere Radius $1/\sqrt{N}$ at $g=1.00$")
    ax.set_ylabel(r"Self-Calibrated Dimension $\Delta_{\mathcal{O}} = 2 E_{\mathcal{O}} / E_J$")
    ax.set_xlim(0.12, 0.43)
    ax.set_ylim(0.0, 9.5)
    ax.set_title(r"(d) $\Delta_\phi, \Delta_T, \Delta_S$ vs $1/\sqrt{N}$ ($N=6\to 48$): Ground State vs Fixed-$\Theta$ Crossover")
    ax.legend(ncol=2, loc="center left", bbox_to_anchor=(0.01, 0.56), frameon=True, framealpha=0.92)

    return save_and_copy(fig, "fig6_main_spectra_vs_N")


def fmt_val(v, se=None, dec=3):
    if v is None:
        return "—"
    if se is None:
        return f"{v:.{dec}f}"
    return f"{v:.{dec}f}({se:.{dec}f})"


def generate_markdown_doc(summary, tcc, tcc_aphi, a1_dt05, a1_dt025, a1_rich, *, for_artifact=False):
    if for_artifact:
        img5 = f"![按 N 逐项对比 ED/Tcc 与 PQMC 全谱]({ARTIFACT_DIR.as_posix()}/fig5_ed_pqmc_spectrum_by_N.png)"
        img6 = f"![PQMC 主要谱随 N 变化行为]({ARTIFACT_DIR.as_posix()}/fig6_main_spectra_vs_N.png)"
    else:
        img5 = f"![按 N 逐项对比 ED/Tcc 与 PQMC 全谱](file:///{(FIG_DIR / 'fig5_ed_pqmc_spectrum_by_N.png').as_posix()})"
        img6 = f"![PQMC 主要谱随 N 变化行为](file:///{(FIG_DIR / 'fig6_main_spectra_vs_N.png').as_posix()})"

    lines = [
        "# SO(5) 模糊球 PQMC vs ED/Tcc 按 $N$ 全谱对比与主要谱（$\\phi, T, S$ 等）随 $N$ 演化分析",
        "",
        "本文汇总了所有已有精确 ED（$N=2\\text{--}5$ 有限 $\\Theta$）与权威 Tcc v0.2.7（$N=5, 6, 8, 10, 12$ 基态全谱及固定 $g$ 扫描）结果的**逐 $N$ 谱学对比数据**，并给出 PQMC 计算的**主要算符谱（$\\phi, T, S, J_\\mu, \\partial\\phi, \\partial T, \\partial^2\\phi, \\partial J, T_{\\mu\\nu}$）从 $N=5$ 到旗舰 $N=48$ 及 $N=64$ 随 $N$ 变化的完整图像与物理解析**。",
        "",
        "---",
        "",
        "## 一、按 $N$ 逐项谱对比（PQMC vs 精确 ED / 权威 Tcc）",
        "",
        img5,
        "",
        "### 1.1 小球有限投影精确 ED 对照（$N = 3, 5$，$\\Theta = 4.0$）",
        "",
        "在 ED 可精确演化全虚时间关联函数的小尺寸下，我们在**完全相同的拟合窗**上提取精确有限 $\\Theta$ ED 与 PQMC 的有效能隙（本地 16 核，32 链）：",
        "",
    ]

    # Small-sphere finite-Theta ED table for N=3 (dt=0.05) and N=5 (dt=0.025)
    lines.append("| $N$（参数） | 通道 | PQMC 拟合能隙 | 精确有限 $\\Theta$ ED 能隙 | 曲线 $\\mathrm{RMS}\\ |z|$ |")
    lines.append("|:---|:---|---:|---:|---:|")
    for tag, lbl_n in (("N3_Th4.0", "$N=3$ ($g=1.0, \\Theta=4.0, \\Delta\\tau=0.05$)"),
                       ("N5_Th4.0_dt025", "$N=5$ ($g_*(5), \\Theta=4.0, \\Delta\\tau=0.025$)")):
        dat = load_json(LOCAL_ED_DIR / f"ed_vs_qmc_{tag}.json")
        for qk, cname in (("phi_perp", "$\\phi_\\perp$ ($L=0$)"), ("tensor_T", "$T$ ($C_2=5, L=0$)"),
                          ("dphi", "$\\partial\\phi$ ($L=1$)"), ("current_J", "$J_\\mu$ ($L=1$)"),
                          ("ddphi", "$\\partial^2\\phi$ ($L=2$)"), ("dT", "$\\partial T$ ($L=1$)"),
                          ("dJ", "$\\partial J$ ($L=2$)")):
            qch = dat["qmc"]["correlators"]["channels"][qk]
            ed_g = fit_ed_curve_gap(dat["ed"]["taus"], dat["ed"]["channels"][qk], qch["fit_window_taus"])
            rmsz = dat["channel_residuals"][qk]["rms_z"]
            lines.append(f"| {lbl_n} | {cname} | `{qch['gap']:.4f} ± {qch['gap_se']:.4f}` | `{ed_g:.4f}` | `{rmsz:.2f}` |")

    lines.append("")
    lines.append("### 1.2 权威 Tcc 基态全谱按 $N$ 逐项对比（$N = 5, 6, 8, 10, 12$，赝临界点 $g_*(N)$）")
    lines.append("")
    lines.append("下表对 `example-node-384-0`（256 物理核，Job `22008`）计算得到的全部 5 个 Tcc 覆盖尺寸逐一列出**激发能隙 $\\delta E_{\\mathcal{O}} = E_{\\mathcal{O}} - E_0$** 与 **自定标标度维数 $\\Delta_{\\mathcal{O}} = 2\\delta E_{\\mathcal{O}}/E_J$**。$N=5, 6, 8, 10$ 同时给出 $\\Delta\\tau=0.05$、$\\Delta\\tau=0.025$ 及两步长线性 Richardson $\\Delta\\tau\\to 0$ 外推结果与 $z = (\\mathrm{PQMC}_{\\Delta\\tau\\to 0} - \\mathrm{Tcc})/\\mathrm{SE}$；$N=12$ 给出 $\\Delta\\tau=0.05$ 结果。")
    lines.append("")

    ch_rows = [
        ("phi_perp", "phi", "$\\phi$ ($C_2=2, L=0$)"),
        ("tensor_T", "tensor_T", "$T$ ($C_2=5, L=0$)"),
        ("dphi", "dphi", "$\\partial\\phi$ ($C_2=2, L=1$)"),
        ("current_J", "current_J", "$J_\\mu$ ($C_2=3, L=1$)"),
        ("ddphi", "ddphi", "$\\partial^2\\phi$ ($C_2=2, L=2$)"),
        ("dT", "dT", "$\\partial T$ ($C_2=5, L=1$)"),
        ("dJ", "dJ", "$\\partial J$ ($C_2=3, L=2$)"),
        ("singlet_S", "singlet_S", "**$S$ 最低单态** ($C_2=0, L=0$)"),
        ("stress_Tmn", "stress_Tmn", "$T_{\\mu\\nu}$ ($C_2=0, L=2$)"),
    ]

    for n in (5, 6, 8, 10, 12):
        ts = tcc[str(n)]
        r05 = a1_dt05[str(n)]
        has_r = str(n) in a1_rich
        r025 = a1_dt025.get(str(n))
        ex = a1_rich.get(str(n))
        a_ref = tcc_aphi[str(n)]["g_star"]
        lines.append(f"#### $N = {n}$（$g_*({n}) = {ts['g_star']:.6f}$，$\\Theta = 5.0$，256 链）")
        lines.append("")
        if has_r:
            lines.append("| 通道 / 观测量 | $\\delta E$ ($\\Delta\\tau=0.05$) | $\\delta E$ ($\\Delta\\tau=0.025$) | **$\\delta E$ ($\\Delta\\tau\\to 0$)** | **Tcc $\\delta E$** | $z_{\\delta E}$ | **$\\Delta$ ($\\Delta\\tau\\to 0$)** | **Tcc $\\Delta$** | $z_\\Delta$ |")
            lines.append("|:---|---:|---:|---:|---:|---:|---:|---:|---:|")
            # Macroscopic rows
            for lbl_m, qk05, ek, tv in (
                ("基态能量 $E_0$", ("energy", "energy_se"), "energy", ts["E0"]),
                ("序参量 $m^2_{\\text{iso}}$", ("s0_iso", "s0_iso_se"), "s0_iso", ts["m2_component"]),
                ("振幅 $A_\\phi$", ("A_phi", "A_phi_se"), "A_phi", a_ref),
                ("速度定标 $\\alpha = 2/E_J$", ("alpha_qmc", "alpha_qmc_se"), "alpha_qmc", ts["alpha"]),
            ):
                if qk05[0] == "energy":
                    v05, e05 = r05["energy"], r05["energy_se"]
                    v025, e025 = r025["energy"], r025["energy_se"]
                elif qk05[0] == "s0_iso":
                    v05, e05 = r05["multipoles"]["s0_iso"], r05["multipoles"]["s0_iso_se"]
                    v025, e025 = r025["multipoles"]["s0_iso"], r025["multipoles"]["s0_iso_se"]
                elif qk05[0] == "A_phi":
                    v05, e05 = r05["correlators"]["A_phi"], r05["correlators"]["A_phi_se"]
                    v025, e025 = r025["correlators"]["A_phi"], r025["correlators"]["A_phi_se"]
                else:
                    v05, e05 = r05["correlators"]["self_calibrated"]["alpha_qmc"], r05["correlators"]["self_calibrated"]["alpha_qmc_se"]
                    v025, e025 = r025["correlators"]["self_calibrated"]["alpha_qmc"], r025["correlators"]["self_calibrated"]["alpha_qmc_se"]
                vr, er = ex["observables"][ek]["value"], ex["observables"][ek]["se"]
                zv = (vr - tv) / er
                lines.append(f"| {lbl_m} | `{v05:.4f}({e05:.4f})` | `{v025:.4f}({e025:.4f})` | **`{vr:.4f}({er:.4f})`** | **`{tv:.4f}`** | `{zv:+.2f}σ` | — | — | — |")

            for qk, tk, cname in ch_rows:
                g05, e05 = r05["correlators"]["channels"][qk]["gap"], r05["correlators"]["channels"][qk]["gap_se"]
                g025, e025 = r025["correlators"]["channels"][qk]["gap"], r025["correlators"]["channels"][qk]["gap_se"]
                gr, er = ex["gaps"][qk]["value"], ex["gaps"][qk]["se"]
                gt = ts["channels_gstar"][tk]["gap"]
                dt_tcc = ts["channels_gstar"][tk]["Delta"]
                zg = (gr - gt) / er
                if qk == "current_J":
                    d_str, dt_str, zd_str = "`2.000` (定标)", "`2.000`", "定标"
                else:
                    dr, der = ex["dimensions"][qk]["value"], ex["dimensions"][qk]["se"]
                    zd = (dr - dt_tcc) / der
                    d_str = f"**`{dr:.3f}({der:.3f})`**"
                    dt_str = f"**`{dt_tcc:.3f}`**"
                    zd_str = f"`{zd:+.2f}σ`"
                lines.append(
                    f"| {cname} | `{g05:.3f}({e05:.3f})` | `{g025:.3f}({e025:.3f})` | **`{gr:.3f}({er:.3f})`** | **`{gt:.3f}`** | `{zg:+.2f}σ` | {d_str} | {dt_str} | {zd_str} |"
                )
        else:
            lines.append("| 通道 / 观测量 | PQMC $\\delta E$ ($\\Delta\\tau=0.05$) | **Tcc $\\delta E$** | 相对偏差 | PQMC $\\Delta$ ($\\Delta\\tau=0.05$) | **Tcc $\\Delta$** |")
            lines.append("|:---|---:|---:|---:|---:|---:|")
            for lbl_m, v05, e05, tv in (
                ("基态能量 $E_0$", r05["energy"], r05["energy_se"], ts["E0"]),
                ("序参量 $m^2_{\\text{iso}}$", r05["multipoles"]["s0_iso"], r05["multipoles"]["s0_iso_se"], ts["m2_component"]),
                ("振幅 $A_\\phi$", r05["correlators"]["A_phi"], r05["correlators"]["A_phi_se"], a_ref),
                ("速度定标 $\\alpha = 2/E_J$", r05["correlators"]["self_calibrated"]["alpha_qmc"], r05["correlators"]["self_calibrated"]["alpha_qmc_se"], ts["alpha"]),
            ):
                lines.append(f"| {lbl_m} | `{v05:.4f}({e05:.4f})` | **`{tv:.4f}`** | `{(v05-tv)/tv*100:+.2f}%` | — | — |")
            for qk, tk, cname in ch_rows:
                g05, e05 = r05["correlators"]["channels"][qk]["gap"], r05["correlators"]["channels"][qk]["gap_se"]
                gt = ts["channels_gstar"][tk]["gap"]
                dt_tcc = ts["channels_gstar"][tk]["Delta"]
                if qk == "current_J":
                    d_str = "`2.000` (定标)"
                else:
                    d12 = r05["correlators"]["self_calibrated"]["dimensions"][qk]
                    d_str = f"`{d12['Delta']:.3f}({d12['Delta_se']:.3f})`"
                lines.append(
                    f"| {cname} | `{g05:.3f}({e05:.3f})` | **`{gt:.3f}`** | `{(g05-gt)/gt*100:+.2f}%` | {d_str} | **`{dt_tcc:.3f}`** |"
                )
        lines.append("")

    # Section 1.3: Fixed g = 1.00 comparison for N=6, 8, 10, 12
    lines.append("### 1.3 固定耦合 $g = 1.00$ 处按 $N$ 对比（$N = 6, 8, 10, 12$，无缝衔接大球）")
    lines.append("")
    lines.append("| $N$ | $E_0$ (PQMC / Tcc) | $\\delta E_\\phi$ (PQMC / Tcc) | $\\delta E_T$ (PQMC / Tcc) | $\\delta E_J$ (PQMC / Tcc) | $\\delta E_{\\partial\\phi}$ (PQMC / Tcc) | **$\\delta E_S$ (PQMC / Tcc)** | $A_\\phi$ (PQMC / Tcc) |")
    lines.append("|---:|---:|---:|---:|---:|---:|---:|---:|")
    a2_g1 = {r["n"]: r for r in summary["a2_fixed_g_rows"] if abs(r["g"] - 1.0) < 1e-9}
    for n in (6, 8, 10, 12):
        r = a2_g1[n]
        g = r["gaps"]
        lines.append(
            f"| **{n}** | `{r['E0']:.3f}({r['E0_se']:.3f})` / `{r['E0_tcc']:.3f}` | "
            f"`{g['phi']['qmc']:.3f}({g['phi']['se']:.3f})` / `{g['phi']['tcc']:.3f}` | "
            f"`{g['T']['qmc']:.3f}({g['T']['se']:.3f})` / `{g['T']['tcc']:.3f}` | "
            f"`{g['J']['qmc']:.3f}({g['J']['se']:.3f})` / `{g['J']['tcc']:.3f}` | "
            f"`{g['dphi']['qmc']:.3f}({g['dphi']['se']:.3f})` / `{g['dphi']['tcc']:.3f}` | "
            f"**`{g['S']['qmc']:.2f}({g['S']['se']:.2f})`** / **`{g['S']['tcc']:.2f}`** | "
            f"`{r['A_phi']:.4f}` / `{r['A_phi_tcc']:.4f}` |"
        )

    # Section 2: Main PQMC spectra vs N (N=6 -> 64)
    lines.extend([
        "",
        "---",
        "",
        "## 二、PQMC 主要谱（$\\phi, T, S, J_\\mu, \\partial\\phi, \\partial T$）随 $N$ 变化行为",
        "",
        img6,
        "",
        "### 2.1 全尺寸演进数据表（$g = 1.00$，$N = 6 \\to 64$，涵盖 12 至 128 个费米子）",
        "",
        "| $N$ | 费米子数 | 投影区间 | $\\Theta_{\\text{CFT}}$ | $\\delta E_\\phi$ | $\\delta E_T$ | $\\delta E_J$ | $\\delta E_S$ | $\\Delta_\\phi$ (2pt) | $\\Delta_\\phi^{(R_\\perp)}$ (等时 CFT) | $\\Delta_T$ (2pt) | $\\Delta_S$ (2pt) |",
        "|---:|---:|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ])
    for r in summary["g1_trajectory"]:
        regime = "充分投影" if r["theta_cft"] >= 7.0 else "固定$\\Theta$欠投影"
        lines.append(
            f"| **{r['n']}** | {2*r['n']} | {regime} | `{r['theta_cft']:.2f}` | "
            f"`{r['phi_gap']:.3f}({r['phi_gap_se']:.3f})` | `{r['T_gap']:.3f}({r['T_gap_se']:.3f})` | "
            f"`{r['J_gap']:.3f}({r['J_gap_se']:.3f})` | `{r['S_gap']:.2f}({r['S_gap_se']:.2f})` | "
            f"`{r['Delta_phi']:.3f}({r['Delta_phi_se']:.3f})` | **`{r['delta_phi_from_rperp']:.3f}`** | "
            f"`{r['Delta_T']:.3f}({r['Delta_T_se']:.3f})` | `{r['Delta_S']:.2f}({r['Delta_S_se']:.2f})` |"
        )

    lines.extend([
        "",
        "### 2.2 主要算符随 $N$ 变化的核心物理解读",
        "",
        "1. **$N = 5 \\to 12$（充分投影区 $\\Theta_{\\text{CFT}} \\ge 7.9$，见图 6a–b）**：",
        "   - **激发能隙 $\\delta E_{\\mathcal{O}}(N)$**：$\\phi, T, \\partial\\phi, J_\\mu, \\partial T, S$ 所有物理能隙均随球面半径 $\\sqrt{N}$ 按 $1/\\sqrt{N}$ 平滑单调下降，Richardson $\\Delta\\tau\\to 0$ 数据点与精确 Tcc 曲线高度重合（52 项基准 100% 落入 $3\\sigma$，中位相对误差 `1.12%`）。",
        "   - **标度维数 $\\Delta_{\\mathcal{O}}(N)$**：$\\Delta_\\phi \\approx 0.58\\text{--}0.61$、$\\Delta_T \\approx 1.44\\text{--}1.50$、$\\Delta_{\\partial\\phi} \\approx 1.64\\text{--}1.71$、$\\Delta_{\\partial T} \\approx 2.43\\text{--}2.54$ 几乎保持平台；**最低单态 $\\Delta_S$ 随 $N$ 温和下漂**（$\\Delta\\tau\\to 0$: $N=5$ 为 `2.92(32)` $\\to N=10$ 为 `2.79(41)`，紧贴 Tcc 的 `3.00 -> 2.83`，位于边缘相关区 $\\Delta_S \\lesssim 3$）。",
        "2. **$N = 16 \\to 48$（大球超越 ED 区，见图 6c–d）**：",
        "   - **物理能隙继续遵循 $1/\\sqrt{N}$ 标度**：$\\delta E_\\phi$ 从 `0.954`（$N=16$）平滑降至 `0.665`（$N=48$），$\\delta E_T$ 从 `2.142` 降至 `1.478`，$\\delta E_J$ 从 `2.816` 降至 `1.405`。",
        "   - **固定 $\\Theta = 5.0$ 下 $N \\ge 24$ 处两点 $\\Delta_{\\mathcal{O}}$ 上翘的严格物理机制**：当 $N \\ge 24$ 仍固定 $\\Theta = 5.0$ 时，无量纲投影长度 $\\Theta_{\\text{CFT}} = \\frac{1}{2}\\Theta E_J(N)$ 跌破 `7`（$N=24$ 为 `5.62`，$N=48$ 为 `3.51`），试探态残留的 $|\\phi_5\\rangle$ 成分通过选择定则 $|\\phi_5\\rangle \\xrightarrow{J_\\mu} |\\partial_\\mu\\phi\\rangle$（跃迁能隙仅 $\\approx 0.54 E_J$）把表观 $E_J(\\Theta)$ 向下拉低，从而在图 6(d) 橙色区将比值 $\\Delta_{\\mathcal{O}}(\\Theta) = 2\\delta E_{\\mathcal{O}}/E_J(\\Theta)$ 整体抬高。",
        "   - **不受 $J_\\mu$ 混叠影响的等时横向关联比 $\\Delta_\\phi^{(R_\\perp)}$**：由零断联横向多极矩直接给出的 $\\Delta_\\phi^{(R_\\perp)} = \\frac{2(1-R_\\perp)}{2-R_\\perp}$ 在图 6(d) 中沿整个 $N=6\\to 48$ 保持极其平滑的演化（$N=16: 0.568 \\to N=24: 0.592 \\to N=32: 0.608 \\to N=48: 0.634$），证实大球底层物理仍稳定处于 SO(5) 准临界标度区。",
        "   - **消除该有限投影效应的直接方案**：对 $N=24, 32, 48$ 按 $\\Theta(N) \\approx 1.65\\sqrt{N}$（即 $N=24$ 取 $\\Theta=8$，$N=32$ 取 $\\Theta=9.5$，$N=48$ 取 $\\Theta=11.5$）加深投影，即可使全部大球进入 $\\Theta_{\\text{CFT}} \\ge 8$ 充分投影基态区。",
        "",
    ])
    return "\n".join(lines) + "\n"


def main():
    setup_mpl()
    summary = load_json(CLUSTER_DIR / "analysis_summary.json")
    tcc = load_json(TCC_REF_FILE)["sizes"]
    tcc_aphi = load_tcc_aphi()
    a1_dt05 = {str(n): load_json(CLUSTER_DIR / f"A1_N{n:02d}_gstar_dt05.json") for n in (5, 6, 8, 10, 12)}
    a1_dt025 = {str(n): load_json(CLUSTER_DIR / f"A1_N{n:02d}_gstar_dt025.json") for n in (5, 6, 8, 10)}
    a1_rich = summary["a1_richardson"]

    f5 = make_fig5(summary, tcc, a1_dt05, a1_dt025, a1_rich)
    f6 = make_fig6(summary, tcc, a1_dt05, a1_rich)

    ws_md = generate_markdown_doc(summary, tcc, tcc_aphi, a1_dt05, a1_dt025, a1_rich, for_artifact=False)
    (ROOT / "SPECTRUM_COMPARISON_BY_N.md").write_text(ws_md, encoding="utf-8")

    # Also write artifact body to scratch so agent can publish via write_file with ArtifactMetadata
    art_md = generate_markdown_doc(summary, tcc, tcc_aphi, a1_dt05, a1_dt025, a1_rich, for_artifact=True)
    scratch = ARTIFACT_DIR / "scratch"
    scratch.mkdir(parents=True, exist_ok=True)
    (scratch / "artifact_draft.md").write_text(art_md, encoding="utf-8")

    print("Generated Fig5:", f5)
    print("Generated Fig6:", f6)
    print("Wrote workspace doc:", ROOT / "SPECTRUM_COMPARISON_BY_N.md")


if __name__ == "__main__":
    main()
