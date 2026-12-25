"""Generate a 6-panel main-spectrum comparison of New Deep-Theta PQMC vs Exact ED
(with Old Job 22121 benchmark overlay on key improved metrics).

Honest encoding rules:
- Primary deep-Theta points (N=5 Richardson dt->0; N=6,7,8,10 primary dt=0.04) use filled markers.
- Diagnostic shorter-Theta points (N=9 Th=5.44, N=11 Th=6.00, dt=0.04) use hollow markers.
- Missing N=12 (stability-guard aborted) is explicitly marked, never silently interpolated.
- Error bars denote 1-sigma delete-one-chain jackknife standard errors (SE).
"""

import json
import shutil
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from so5_sphere_qmc.critical_analysis import richardson_extrapolate_dt

TCC_REF = ROOT / "results" / "tcc_reference" / "tcc_unified_N5_12.json"
NEW_DIR = ROOT / "results" / "n5_12_projection_scaled"
OLD_DIR = ROOT / "results" / "n5_12_ed_benchmark"

# Okabe-Ito colorblind-safe palette
PAL = {
    "phi": "#0072B2",        # blue
    "tensor_T": "#E69F00",   # orange
    "dphi": "#009E73",       # bluish green
    "current_J": "#D55E00",  # vermillion
    "ddphi": "#56B4E9",      # sky blue
    "dT": "#CC79A7",         # reddish purple
    "dJ": "#666600",         # dark olive (high contrast on white)
    "singlet_S": "#222222",  # charcoal
    "stress_Tmn": "#8C564B", # brown
}

CH_META = [
    ("phi_perp", "phi", r"$\phi$"),
    ("tensor_T", "tensor_T", r"$T$"),
    ("dphi", "dphi", r"$\partial\phi$"),
    ("current_J", "current_J", r"$J_\mu$"),
    ("ddphi", "ddphi", r"$\partial^2\phi$"),
    ("dT", "dT", r"$\partial T$"),
    ("dJ", "dJ", r"$\partial J$"),
    ("singlet_S", "singlet_S", r"$S$"),
    ("stress_Tmn", "stress_Tmn", r"$T_{\mu\nu}$"),
]


def load_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def collect_data():
    tcc = load_json(TCC_REF)["sizes"]
    new_points = {}
    # N=5 has full Richardson (dt=0.04 & dt=0.02)
    c04_5 = load_json(NEW_DIR / "N05_gstar_dt04.json")
    c02_5 = load_json(NEW_DIR / "N05_gstar_dt02.json")
    rx5 = richardson_extrapolate_dt(c04_5, c02_5)
    new_points[5] = {
        "kind": "primary_rich",
        "theta": c02_5["theta"],
        "raw": c02_5,
        "raw04": c04_5,
        "rx": rx5,
    }
    for n in (6, 7, 8):
        p = NEW_DIR / f"N{n:02d}_gstar_dt04.json"
        new_points[n] = {"kind": "primary_dt04", "theta": load_json(p)["theta"], "raw": load_json(p)}
    # N=9 diag
    p9 = NEW_DIR / "N09_gstar_Th0544_dt04.json"
    new_points[9] = {"kind": "diag_dt04", "theta": load_json(p9)["theta"], "raw": load_json(p9)}
    # N=10 primary shard 1
    p10 = NEW_DIR / "shards" / "N10_gstar_dt04_s1of2.json"
    new_points[10] = {"kind": "primary_dt04", "theta": load_json(p10)["theta"], "raw": load_json(p10)}
    # N=11 diag
    p11 = NEW_DIR / "N11_gstar_Th0600_dt04.json"
    new_points[11] = {"kind": "diag_dt04", "theta": load_json(p11)["theta"], "raw": load_json(p11)}

    # Also load all diag points for panel (e)
    diag_aniso = {}
    prim_aniso = {}
    old_points = {}
    for n in range(5, 13):
        old_points[n] = load_json(OLD_DIR / f"N{n:02d}_gstar_dt04.json")
        diags = sorted(NEW_DIR.glob(f"N{n:02d}_gstar_Th*_dt04.json"))
        if diags:
            diag_aniso[n] = 100.0 * load_json(diags[0])["multipoles"]["so5_rel_anisotropy"]
        if n in new_points and new_points[n]["kind"].startswith("primary"):
            r04 = new_points[n].get("raw04", new_points[n]["raw"])
            prim_aniso[n] = 100.0 * r04["multipoles"]["so5_rel_anisotropy"]

    return tcc, new_points, old_points, prim_aniso, diag_aniso


def get_gap(entry, pk, prefer_rich=True):
    if prefer_rich and "rx" in entry:
        g = entry["rx"]["gaps"].get(pk, {})
        if g.get("status") == "ok" and g.get("value") is not None:
            return g["value"], g["se"]
    ch = entry["raw"]["correlators"]["channels"].get(pk, {})
    return ch.get("gap"), ch.get("gap_se")


def get_dim(entry, pk, prefer_rich=True):
    if prefer_rich and "rx" in entry:
        dm = entry["rx"]["dimensions"].get(pk, {})
        if dm.get("status") == "ok" and dm.get("value") is not None:
            return dm["value"], dm["se"]
    dm = entry["raw"]["correlators"]["self_calibrated"]["dimensions"].get(pk, {})
    return dm.get("Delta"), dm.get("Delta_se")


def plot_figure():
    tcc, new_pts, old_pts, prim_aniso, diag_aniso = collect_data()
    ns_all = list(range(5, 13))

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.0,
        "axes.titlesize": 10.2,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.2,
        "legend.fontsize": 7.4,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "grid.linestyle": "--",
        "savefig.dpi": 300,
    })

    fig, axes = plt.subplots(2, 3, figsize=(15.5, 9.0), layout="constrained")

    def mark_missing_n12(ax):
        ax.axvspan(11.6, 12.4, color="#E5E7EB", alpha=0.55, zorder=0)
        ax.text(
            12.0, 0.97, "N=12\npending",
            transform=ax.get_xaxis_transform(),
            ha="center", va="top", fontsize=7.0, color="#6B7280", style="italic",
        )

    # ------------------------------------------------------------------
    # (a) Low-lying primary & current gaps: phi, T, dphi, J
    # ------------------------------------------------------------------
    ax = axes[0, 0]
    mark_missing_n12(ax)
    low_ch = [
        ("phi_perp", "phi", r"$\phi$", "o"),
        ("tensor_T", "tensor_T", r"$T$", "s"),
        ("dphi", "dphi", r"$\partial\phi$", "^"),
        ("current_J", "current_J", r"$J_\mu$", "D"),
    ]
    for pk, ek, lbl, mk in low_ch:
        col = PAL[ek]
        ed_y = [tcc[str(n)]["channels_gstar"][ek]["gap"] for n in ns_all]
        ax.plot(ns_all, ed_y, "-", color=col, lw=1.6, alpha=0.9, label=f"{lbl} ED")

        # Primary filled points (N=5,6,7,8,10)
        px, py, pe = [], [], []
        dx, dy, de = [], [], []
        for n in range(5, 12):
            val, se = get_gap(new_pts[n], pk, prefer_rich=True)
            if val is None:
                continue
            if new_pts[n]["kind"].startswith("primary"):
                px.append(n); py.append(val); pe.append(se)
            else:
                dx.append(n); dy.append(val); de.append(se)
        ax.errorbar(px, py, yerr=pe, fmt=mk, color=col, ms=5.2, capsize=2.5, lw=1.1, zorder=4)
        ax.errorbar(dx, dy, yerr=de, fmt=mk, color=col, mfc="white", mew=1.4, ms=5.4, capsize=2.5, lw=1.1, zorder=4)

    # Overlay OLD Job 22121 J_mu to highlight dramatic fix
    old_j = [old_pts[n]["correlators"]["channels"]["current_J"]["gap"] for n in ns_all]
    ax.plot(ns_all, old_j, "--x", color=PAL["current_J"], alpha=0.42, ms=4.5, lw=1.1, label=r"$J_\mu$ Old (22121)")

    ax.set_title(r"(a) Low-Lying Gaps $E_\alpha - E_0$ (Solid: ED; Filled/Open: New)")
    ax.set_xlabel(r"$N$ ($2N$ fermions)")
    ax.set_ylabel(r"Energy gap $E_\alpha - E_0$")
    ax.set_xticks(ns_all)
    ax.set_xlim(4.6, 12.4)
    ax.set_ylim(0.75, 4.45)
    ax.legend(ncol=2, loc="center left", bbox_to_anchor=(0.01, 0.34), frameon=True, framealpha=0.94)

    # ------------------------------------------------------------------
    # (b) Higher-lying gaps: ddphi, dT, dJ, S, Tmn
    # ------------------------------------------------------------------
    ax = axes[0, 1]
    mark_missing_n12(ax)
    hi_ch = [
        ("ddphi", "ddphi", r"$\partial^2\phi$", "o"),
        ("dT", "dT", r"$\partial T$", "s"),
        ("dJ", "dJ", r"$\partial J$", "D"),
        ("singlet_S", "singlet_S", r"$S$", "^"),
    ]
    for pk, ek, lbl, mk in hi_ch:
        col = PAL[ek]
        ed_y = [tcc[str(n)]["channels_gstar"][ek]["gap"] for n in ns_all]
        ax.plot(ns_all, ed_y, "-", color=col, lw=1.6, alpha=0.9, label=f"{lbl} ED")
        px, py, pe = [], [], []
        dx, dy, de = [], [], []
        for n in range(5, 12):
            val, se = get_gap(new_pts[n], pk, prefer_rich=True)
            if val is None:
                continue
            off = 0.08 if ek == "singlet_S" else (-0.06 if ek == "ddphi" else 0.0)
            if new_pts[n]["kind"].startswith("primary"):
                px.append(n + off); py.append(val); pe.append(se)
            else:
                dx.append(n + off); dy.append(val); de.append(se)
        alpha_pt = 0.72 if ek == "singlet_S" else 0.95
        ax.errorbar(px, py, yerr=pe, fmt=mk, color=col, ms=4.8, capsize=2.2, lw=1.0, alpha=alpha_pt, zorder=4)
        ax.errorbar(dx, dy, yerr=de, fmt=mk, color=col, mfc="white", mew=1.3, ms=5.0, capsize=2.2, lw=1.0, alpha=alpha_pt, zorder=4)

    ax.set_title(r"(b) Higher Gaps ($\partial^2\phi, \partial T, \partial J, S$) vs ED")
    ax.set_xlabel(r"$N$ ($2N$ fermions)")
    ax.set_ylabel(r"Energy gap $E_\alpha - E_0$")
    ax.set_xticks(ns_all)
    ax.set_xlim(4.6, 12.4)
    ax.set_ylim(3.7, 8.2)
    ax.legend(ncol=2, loc="upper right", frameon=True, framealpha=0.92)

    # ------------------------------------------------------------------
    # (c) Self-calibrated CFT scaling dimensions Delta_alpha
    # ------------------------------------------------------------------
    ax = axes[0, 2]
    mark_missing_n12(ax)
    dim_ch = [
        ("phi_perp", "phi", r"$\Delta_\phi$", "o"),
        ("tensor_T", "tensor_T", r"$\Delta_T$", "s"),
        ("dphi", "dphi", r"$\Delta_{\partial\phi}$", "^"),
        ("dT", "dT", r"$\Delta_{\partial T}$", "v"),
        ("dJ", "dJ", r"$\Delta_{\partial J}$", "D"),
    ]
    for pk, ek, lbl, mk in dim_ch:
        col = PAL[ek]
        ed_y = [tcc[str(n)]["channels_gstar"][ek]["Delta"] for n in ns_all]
        ax.plot(ns_all, ed_y, "-", color=col, lw=1.5, alpha=0.9, label=f"{lbl} ED")
        px, py, pe = [], [], []
        dx, dy, de = [], [], []
        for n in range(5, 12):
            val, se = get_dim(new_pts[n], pk, prefer_rich=True)
            if val is None:
                continue
            if new_pts[n]["kind"].startswith("primary"):
                px.append(n); py.append(val); pe.append(se)
            else:
                dx.append(n); dy.append(val); de.append(se)
        ax.errorbar(px, py, yerr=pe, fmt=mk, color=col, ms=4.8, capsize=2.2, lw=1.0, zorder=4)
        ax.errorbar(dx, dy, yerr=de, fmt=mk, color=col, mfc="white", mew=1.3, ms=5.0, capsize=2.2, lw=1.0, zorder=4)

    # Old Job 22121 Delta_phi overlay
    old_dphi = [old_pts[n]["correlators"]["self_calibrated"]["dimensions"]["phi_perp"]["Delta"] for n in ns_all]
    ax.plot(ns_all, old_dphi, "--x", color=PAL["phi"], alpha=0.45, ms=4.5, lw=1.1, label=r"$\Delta_\phi$ Old (22121)")

    ax.set_title(r"(c) Self-Calibrated Dimensions $\Delta_\alpha = 2 E_\alpha / E_J$")
    ax.set_xlabel(r"$N$ ($2N$ fermions)")
    ax.set_ylabel(r"Scaling dimension $\Delta_\alpha$")
    ax.set_xticks(ns_all)
    ax.set_xlim(4.6, 12.4)
    ax.set_ylim(0.45, 3.20)
    ax.legend(ncol=3, loc="center", bbox_to_anchor=(0.48, 0.27), frameon=True, framealpha=0.94)

    # ------------------------------------------------------------------
    # (d) Relative Deviation (%) vs ED: Old vs New on J, Delta_phi, T, dJ
    # ------------------------------------------------------------------
    ax = axes[1, 0]
    mark_missing_n12(ax)
    ax.axhline(0.0, color="#111111", lw=1.0, ls="-")
    ax.axhspan(-2.0, 2.0, color="#D1FAE5", alpha=0.45, zorder=0, label=r"$\pm 2\%$ band")

    # Old J & Old Delta_phi
    old_j_pct = [
        100.0 * (old_pts[n]["correlators"]["channels"]["current_J"]["gap"] - tcc[str(n)]["channels_gstar"]["current_J"]["gap"])
        / tcc[str(n)]["channels_gstar"]["current_J"]["gap"]
        for n in ns_all
    ]
    old_dp_pct = [
        100.0 * (old_pts[n]["correlators"]["self_calibrated"]["dimensions"]["phi_perp"]["Delta"] - tcc[str(n)]["channels_gstar"]["phi"]["Delta"])
        / tcc[str(n)]["channels_gstar"]["phi"]["Delta"]
        for n in ns_all
    ]
    ax.plot(ns_all, old_j_pct, "--x", color=PAL["current_J"], alpha=0.45, lw=1.2, ms=4.5, label=r"$J_\mu$ Old (22121)")
    ax.plot(ns_all, old_dp_pct, "--x", color=PAL["phi"], alpha=0.45, lw=1.2, ms=4.5, label=r"$\Delta_\phi$ Old (22121)")

    # New J, dJ, T, Delta_phi (filled primary vs hollow diag, no misleading line across missing)
    for key, mode, col, mk, lbl in [
        (("current_J", "current_J"), "gap", PAL["current_J"], "D", r"$J_\mu$ New"),
        (("dJ", "dJ"), "gap", PAL["dJ"], "v", r"$\partial J$ New"),
        (("tensor_T", "tensor_T"), "gap", PAL["tensor_T"], "s", r"$T$ New"),
        (("phi_perp", "phi"), "dim", PAL["phi"], "o", r"$\Delta_\phi$ New"),
    ]:
        pk, ek = key
        xs_all, ys_all = [], []
        px, py, pe = [], [], []
        dx, dy, de = [], [], []
        for n in range(5, 12):
            ref = tcc[str(n)]["channels_gstar"][ek]["gap" if mode == "gap" else "Delta"]
            val, se = get_gap(new_pts[n], pk, True) if mode == "gap" else get_dim(new_pts[n], pk, True)
            if val is None:
                continue
            pct = 100.0 * (val - ref) / ref
            pct_se = 100.0 * se / ref
            xs_all.append(n); ys_all.append(pct)
            if new_pts[n]["kind"].startswith("primary"):
                px.append(n); py.append(pct); pe.append(pct_se)
            else:
                dx.append(n); dy.append(pct); de.append(pct_se)
        ax.plot(xs_all, ys_all, "-", color=col, lw=1.3, alpha=0.75)
        ax.errorbar(px, py, yerr=pe, fmt=mk, color=col, ms=5.2, capsize=2.3, lw=1.1, label=lbl, zorder=5)
        ax.errorbar(dx, dy, yerr=de, fmt=mk, color=col, mfc="white", mew=1.4, ms=5.4, capsize=2.3, lw=1.1, zorder=5)

    ax.set_title(r"(d) Relative Error vs ED: Old (22121) vs New Deep-$\Theta$")
    ax.set_xlabel(r"$N$ ($2N$ fermions)")
    ax.set_ylabel(r"$(\mathrm{PQMC} - \mathrm{ED}) / \mathrm{ED}$ (%)")
    ax.set_xticks(ns_all)
    ax.set_xlim(4.6, 12.4)
    ax.set_ylim(-18.0, 46.0)
    ax.legend(ncol=2, loc="upper left", frameon=True, framealpha=0.94)

    # ------------------------------------------------------------------
    # (e) Residual SO(5) Anisotropy (finite-Theta convergence check)
    # ------------------------------------------------------------------
    ax = axes[1, 1]
    mark_missing_n12(ax)
    ax.axhline(1.0, color="#059669", lw=1.0, ls=":", label="1% target")
    old_an = [100.0 * old_pts[n]["multipoles"]["so5_rel_anisotropy"] for n in ns_all]
    ax.plot(ns_all, old_an, "--x", color="#DC2626", lw=1.4, ms=5.2, label=r"Old Job 22121 ($\Theta=4.8/4.0/3.6$)")

    dn = sorted(diag_aniso.keys())
    ax.plot(dn, [diag_aniso[n] for n in dn], "-s", color="#E69F00", mfc="white", mew=1.4, lw=1.3, ms=5.5,
            label=r"New Diag ($\Theta = 1.80\sqrt{N}$)")
    # Do not silently connect across missing primary N=9
    pn_left = [n for n in sorted(prim_aniso.keys()) if n <= 8]
    pn_right = [n for n in sorted(prim_aniso.keys()) if n >= 10]
    ax.plot(pn_left, [prim_aniso[n] for n in pn_left], "-o", color="#0072B2", lw=1.6, ms=5.8,
            label=r"New Primary ($\Theta = 2.30\sqrt{N}$)")
    if pn_right:
        ax.plot(pn_right, [prim_aniso[n] for n in pn_right], "o", color="#0072B2", ms=5.8)

    ax.set_title(r"(e) Residual $SO(5)$ Anisotropy $(S_0^\parallel - S_0^\perp)/S_0^{\rm iso}$")
    ax.set_xlabel(r"$N$ ($2N$ fermions)")
    ax.set_ylabel("Relative anisotropy (%)")
    ax.set_xticks(ns_all)
    ax.set_xlim(4.6, 12.4)
    ax.set_ylim(-0.5, 34.0)
    ax.legend(loc="upper left", frameon=True, framealpha=0.94)

    # ------------------------------------------------------------------
    # (f) N=5 Full Spectrum (Audited Richardson dt->0 vs Exact ED)
    # ------------------------------------------------------------------
    ax = axes[1, 2]
    n5_ch = [
        ("phi_perp", "phi", r"$\phi$"),
        ("tensor_T", "tensor_T", r"$T$"),
        ("dphi", "dphi", r"$\partial\phi$"),
        ("current_J", "current_J", r"$J_\mu$"),
        ("ddphi", "ddphi", r"$\partial^2\phi$"),
        ("dT", "dT", r"$\partial T$"),
        ("dJ", "dJ", r"$\partial J$"),
        ("singlet_S", "singlet_S", r"$S$"),
        ("stress_Tmn", "stress_Tmn", r"$T_{\mu\nu}$*"),
    ]
    y_pos = np.arange(len(n5_ch))
    ed_vals = [tcc["5"]["channels_gstar"][ek]["gap"] for _, ek, _ in n5_ch]
    q_vals, q_ses, is_rich = [], [], []
    for pk, ek, _ in n5_ch:
        g_rx = new_pts[5]["rx"]["gaps"].get(pk, {})
        if g_rx.get("status") == "ok" and g_rx.get("value") is not None:
            q_vals.append(g_rx["value"]); q_ses.append(g_rx["se"]); is_rich.append(True)
        else:
            ch = new_pts[5]["raw"]["correlators"]["channels"][pk]
            q_vals.append(ch["gap"]); q_ses.append(ch["gap_se"]); is_rich.append(False)

    ax.scatter(ed_vals, y_pos, marker="|", s=140, linewidths=2.2, color="#111111", label="Exact ED", zorder=5)
    for i, (yv, qv, qse, rflag) in enumerate(zip(y_pos, q_vals, q_ses, is_rich)):
        ax.errorbar(
            qv, yv, xerr=qse,
            fmt="o" if rflag else "s",
            color="#0072B2" if rflag else "#D55E00",
            mfc="#0072B2" if rflag else "white",
            ms=5.2, capsize=2.8, lw=1.2,
            label=("New PQMC Rich. (dt->0)" if (i == 0) else (r"*$T_{\mu\nu}$ dt=0.02 only" if not rflag else None)),
            zorder=4,
        )
    ax.set_yticks(y_pos)
    ax.set_yticklabels([lbl for _, _, lbl in n5_ch])
    ax.invert_yaxis()
    ax.set_title(r"(f) $N=5$ Complete Spectrum ($\Theta=5.20$, Richardson vs ED)")
    ax.set_xlabel(r"Energy gap $E_\alpha - E_0$")
    ax.set_xlim(0.5, 8.2)
    ax.legend(loc="upper right", frameon=True, framealpha=0.94)

    fig.suptitle(
        r"New Deep-$\Theta$ PQMC vs Exact ED/Tcc Main Spectrum ($N=5\text{–}11$; Filled = Primary, Hollow = Diag $\Theta$, Shaded = Pending $N=12$)",
        fontsize=11.5, fontweight="bold",
    )

    out_png = NEW_DIR / "fig_new_pqmc_vs_ed_spectrum.png"
    out_pdf = NEW_DIR / "fig_new_pqmc_vs_ed_spectrum.pdf"
    fig.savefig(out_png)
    fig.savefig(out_pdf)
    plt.close(fig)

    art_png = Path(r"C:\Users\researcher\.gemini\antigravity\brain\archived-run\fig_new_pqmc_vs_ed_spectrum.png")
    shutil.copy2(out_png, art_png)
    print(f"Saved {out_png}, {out_pdf}, and copied to {art_png}")


if __name__ == "__main__":
    plot_figure()
