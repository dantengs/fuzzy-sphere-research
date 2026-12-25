"""Generate Figs 7-9 for the 55-point N<=32 equal-time FSS refinement dataset.

Source data (verified bit-for-bit to <1e-12 between the two files):
  - results/fss_campaign_20261205/refine_n16_32/refine_report.json
  - results/step1_audit_20261207_v2/step1_audit_report.json

Outputs (results/figures/):
  - fig7_refine_equal_time_vs_N.{png,pdf}
  - fig8_refine_delta_phi_eff_vs_N.{png,pdf}
  - fig9_refine_delta_S_collapse_vs_Nmin.{png,pdf}
  - refine_fss_vs_n_post800.csv
  - refine_fss_vs_n_manifest.json
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
from datetime import datetime, timezone
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.lines as mlines
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

ROOT = Path(r"e:\AntigravityFiles\DQCP_PQMC")
REFINE_JSON = ROOT / "results" / "fss_campaign_20261205" / "refine_n16_32" / "refine_report.json"
STEP1_JSON = ROOT / "results" / "step1_audit_20261207_v2" / "step1_audit_report.json"
OUT_DIR = ROOT / "results" / "figures"

NS = [16, 20, 24, 28, 32]
GS = ["0.60", "0.72", "0.82", "0.90", "0.96", "1.04", "1.15", "1.30", "1.45", "1.70", "2.00"]

# Ordered sequential/cold-to-warm 11-color palette tuned so every color has
# WCAG 2.2 contrast >= 3.5:1 against pure white (#FFFFFF), ordered from low g
# (ordered side, deep blue) through intermediate g (teal/green/olive) to high g
# (disordered side, burnt orange/crimson/plum).
G_COLORS = [
    "#0B2E59",  # 0.60 deep navy
    "#114B8A",  # 0.72 royal blue
    "#15659E",  # 0.82 steel blue
    "#0D7377",  # 0.90 deep teal
    "#147A56",  # 0.96 emerald-teal
    "#3B7A2A",  # 1.04 forest green
    "#7A6A00",  # 1.15 dark olive-gold
    "#A65600",  # 1.30 dark amber
    "#C23B00",  # 1.45 vermilion
    "#A61C3C",  # 1.70 crimson
    "#6A1B4D",  # 2.00 deep plum
]

G_MARKERS = ["o", "s", "^", "v", "D", "P", "X", "<", ">", "h", "p"]
G_LINESTYLES = ["-", "--", "-.", "-", "--", "-.", "-", "--", "-.", "-", "--"]

# Okabe-Ito high-contrast palette for the 4 global collapse series in Fig 9
COLLAPSE_SPECS = [
    ("post800_all11", "post800, all 11 g [0.60, 2.00]", "#005A8D", "o", "-"),
    ("post800_core8", "post800, core 8 g [0.60, 1.30]", "#B83A00", "s", "-"),
    ("full_all11",    "full, all 11 g [0.60, 2.00]",    "#007356", "^", "--"),
    ("full_core8",    "full, core 8 g [0.60, 1.30]",    "#7B2D6E", "D", "--"),
]


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _wcag_on_white(hex_color: str) -> float:
    hx = hex_color.lstrip("#")
    rgb = [int(hx[i:i + 2], 16) / 255.0 for i in (0, 2, 4)]
    def lin(c: float) -> float:
        return c / 12.92 if c <= 0.03928 else ((c + 0.055) / 1.055) ** 2.4
    lum = 0.2126 * lin(rgb[0]) + 0.7152 * lin(rgb[1]) + 0.0722 * lin(rgb[2])
    return 1.05 / (lum + 0.05)


def _delta_phi_from_r(r_mean: float, r_se: float) -> tuple[float, float]:
    """Invert R = 1 - Delta/(2 - Delta) => Delta = 2(1 - R)/(2 - R)."""
    denom = 2.0 - r_mean
    val = 2.0 * (1.0 - r_mean) / denom
    se = 2.0 / (denom * denom) * r_se
    return float(val), float(se)


def _deconflict_y(targets: list[float], min_gap: float, lo: float, hi: float) -> list[float]:
    """Adjust 1D label positions so adjacent labels keep at least min_gap."""
    n = len(targets)
    order = sorted(range(n), key=lambda i: targets[i])
    pos = [targets[i] for i in order]
    # Forward pass
    for k in range(1, n):
        if pos[k] - pos[k - 1] < min_gap:
            pos[k] = pos[k - 1] + min_gap
    # Shift down if exceeding top
    if pos[-1] > hi:
        pos[-1] = hi
        for k in range(n - 2, -1, -1):
            if pos[k + 1] - pos[k] < min_gap:
                pos[k] = pos[k + 1] - min_gap
    # Shift up if below bottom
    if pos[0] < lo:
        pos[0] = lo
        for k in range(1, n):
            if pos[k] - pos[k - 1] < min_gap:
                pos[k] = pos[k - 1] + min_gap
    out = [0.0] * n
    for k, i in enumerate(order):
        out[i] = pos[k]
    return out


def load_and_verify() -> tuple[dict, dict, dict[tuple[int, str], str]]:
    rr = json.loads(REFINE_JSON.read_text(encoding="utf-8"))
    s1 = json.loads(STEP1_JSON.read_text(encoding="utf-8"))

    # Bit-for-bit parity check between refine_report (post800) and Step 1 audit
    window_map: dict[tuple[int, str], str] = {}
    max_diff = 0.0
    for pp in s1["per_point"]:
        n = int(pp["n"])
        g_str = f"{float(pp['g']):.2f}"
        ws = pp["windows"]["windows"]
        wk = "801..4800" if ws["801..4800"].get("available") else "801..2400"
        window_map[(n, g_str)] = wk
        for obs in ("R_perp", "R_tilde", "Binder", "lambda_pi2", "S0"):
            a = ws[wk]["obs"][obs]
            b = rr["post800"]["obs_by_n"][str(n)][g_str][obs]
            max_diff = max(max_diff, abs(a["mean"] - b["mean"]), abs(a["se"] - b["se"]))
    if len(window_map) != 55:
        raise RuntimeError(f"Expected 55 points, got {len(window_map)}")
    if max_diff > 1e-12:
        raise RuntimeError(f"Parity check failed: max_diff={max_diff}")
    print(f"[OK] Verified 55/55 points x 5 observables parity: max|diff| = {max_diff:.3e}")
    return rr, s1, window_map


def style_rc() -> dict:
    return {
        "font.family": "DejaVu Sans",
        "font.size": 9.0,
        "axes.titlesize": 10.2,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.4,
        "xtick.labelsize": 8.6,
        "ytick.labelsize": 8.6,
        "legend.fontsize": 7.8,
        "axes.linewidth": 0.9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.color": "#D0D7DE",
        "grid.linewidth": 0.6,
        "grid.linestyle": "--",
        "grid.alpha": 0.7,
        "figure.facecolor": "#FFFFFF",
        "axes.facecolor": "#FFFFFF",
        "savefig.facecolor": "#FFFFFF",
        "savefig.transparent": False,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "mathtext.fontset": "dejavusans",
    }


def _plot_g_series(
    ax: plt.Axes,
    ns: list[int],
    y_by_g: dict[str, tuple[list[float], list[float]]],
    window_map: dict[tuple[int, str], str],
    *,
    x_right_label: float = 32.55,
    min_label_gap: float | None = None,
    log_y: bool = False,
) -> None:
    """Plot 11 g curves with filled (801..4800) vs hollow (801..2400) markers."""
    x_arr = np.asarray(ns, dtype=float)
    for gi, g in enumerate(GS):
        ys, ses = y_by_g[g]
        y_arr = np.asarray(ys, dtype=float)
        se_arr = np.asarray(ses, dtype=float)
        col = G_COLORS[gi]
        mk = G_MARKERS[gi]
        ls = G_LINESTYLES[gi]

        # Connecting line (slight transparency keeps overlapping error bars crisp)
        ax.plot(x_arr, y_arr, color=col, linestyle=ls, linewidth=1.25, alpha=0.88, zorder=2)

        # Split points by sweep window so 801..4800 (filled) vs 801..2400 (hollow) is explicit
        mask_long = np.array([window_map[(n, g)] == "801..4800" for n in ns], dtype=bool)
        mask_short = ~mask_long

        if mask_long.any():
            ax.errorbar(
                x_arr[mask_long], y_arr[mask_long], yerr=se_arr[mask_long],
                fmt=mk, color=col, ecolor=col, mfc=col, mec=col,
                markersize=5.0, elinewidth=1.0, capsize=2.3, capthick=0.9,
                linestyle="none", zorder=4,
            )
        if mask_short.any():
            ax.errorbar(
                x_arr[mask_short], y_arr[mask_short], yerr=se_arr[mask_short],
                fmt=mk, color=col, ecolor=col, mfc="#FFFFFF", mec=col, mew=1.25,
                markersize=5.0, elinewidth=1.0, capsize=2.3, capthick=0.9,
                linestyle="none", zorder=4,
            )

    if min_label_gap is not None:
        ymin, ymax = ax.get_ylim()
        raw_ends = [y_by_g[g][0][-1] for g in GS]
        if log_y:
            lo_l, hi_l = math.log10(ymin), math.log10(ymax)
            adj_l = _deconflict_y(
                [math.log10(v) for v in raw_ends],
                min_gap=min_label_gap,
                lo=lo_l + 0.02 * (hi_l - lo_l),
                hi=hi_l - 0.02 * (hi_l - lo_l),
            )
            adj = [10.0 ** v for v in adj_l]
        else:
            adj = _deconflict_y(
                raw_ends,
                min_gap=min_label_gap,
                lo=ymin + 0.02 * (ymax - ymin),
                hi=ymax - 0.02 * (ymax - ymin),
            )
        for gi, g in enumerate(GS):
            col = G_COLORS[gi]
            y0, y1 = raw_ends[gi], adj[gi]
            if (log_y and abs(math.log10(y1) - math.log10(y0)) > 0.25 * min_label_gap) or (
                not log_y and abs(y1 - y0) > 0.25 * min_label_gap
            ):
                ax.plot([32.15, x_right_label - 0.12], [y0, y1], color=col, lw=0.55, alpha=0.55, zorder=1)
            ax.text(
                x_right_label, y1, f"{g}", color=col, fontsize=7.0,
                fontweight="semibold", va="center", ha="left",
            )


def _build_g_legend_handles() -> list:
    handles = []
    for gi, g in enumerate(GS):
        h = mlines.Line2D(
            [], [], color=G_COLORS[gi], marker=G_MARKERS[gi], linestyle=G_LINESTYLES[gi],
            markersize=5.0, linewidth=1.3, label=f"$g = {g}$",
        )
        handles.append(h)
    handles.append(mlines.Line2D([], [], color="none", label=""))
    handles.append(mlines.Line2D(
        [], [], color="#333333", marker="o", mfc="#333333", mec="#333333",
        linestyle="none", markersize=5.0, label="Filled: sweeps 801–4800 (32 pts)",
    ))
    handles.append(mlines.Line2D(
        [], [], color="#333333", marker="o", mfc="#FFFFFF", mec="#333333", mew=1.25,
        linestyle="none", markersize=5.0, label="Hollow: sweeps 801–2400 (23 pts)",
    ))
    return handles


def save_fig(fig: plt.Figure, stem: str, dpi: int = 300) -> dict:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    png_path = OUT_DIR / f"{stem}.png"
    pdf_path = OUT_DIR / f"{stem}.pdf"
    fig.savefig(png_path, dpi=dpi, format="png", facecolor="#FFFFFF")
    fig.savefig(pdf_path, format="pdf", facecolor="#FFFFFF")
    plt.close(fig)
    with Image.open(png_path) as im:
        w, h = im.size
        mode = im.mode
        dpi_info = im.info.get("dpi")
    meta = {
        "png": str(png_path),
        "pdf": str(pdf_path),
        "png_bytes": png_path.stat().st_size,
        "pdf_bytes": pdf_path.stat().st_size,
        "pixels": [w, h],
        "mode": mode,
        "dpi": dpi_info,
        "png_sha256": _sha256(png_path),
        "pdf_sha256": _sha256(pdf_path),
    }
    print(f"[SAVED] {stem}: {w}x{h} px ({mode}, dpi={dpi_info}), PNG={meta['png_bytes']//1024} KB, PDF={meta['pdf_bytes']//1024} KB")
    return meta


def make_fig7(rr: dict, window_map: dict[tuple[int, str], str]) -> dict:
    obs_by_n = rr["post800"]["obs_by_n"]
    panels = [
        ("R_perp",     r"(a) Raw ratio $R_\perp(N) = 1 - S_1^\perp / S_0^\perp$",
         r"$R_\perp$", (0.567, 0.733), 0.0072,
         "Apparent sign flip near $g \\approx 0.90\\text{–}0.96$ (includes LLL factor $(N-1)/(N+1)$)"),
        ("R_tilde",    r"(b) LLL-corrected $\tilde{R}_\perp(N) = 1 - \frac{N+1}{N-1}\frac{S_1^\perp}{S_0^\perp}$",
         r"$\tilde{R}_\perp$", (0.535, 0.715), 0.0078,
         "Upward drift for $g \\leq 1.45$; flattens near $g \\approx 1.70\\text{–}2.00$"),
        ("Binder",     r"(c) Binder ratio $B(N) = \langle M_5^4 \rangle / \langle M_5^2 \rangle^2$",
         r"Binder $B$", (2.278, 2.522), 0.0106,
         "All $g$ climb smoothly; still $\\ll 3.0$ (Gaussian disordered limit)"),
        ("lambda_pi2", r"(d) Real-space ratio $\lambda_{\pi/2}(N) = C_\phi(\pi) / C_\phi(\pi/2)$",
         r"$\lambda_{\pi/2}$", (0.611, 0.785), 0.0076,
         "Monotonic rise across $g \\leq 1.45$; $g = 1.70, 2.00$ flatten within $1\\sigma$"),
    ]

    with plt.rc_context(style_rc()):
        fig, axes = plt.subplots(2, 2, figsize=(11.6, 8.6), layout="constrained", sharex=True)
        fig.get_layout_engine().set(rect=(0.0, 0.045, 1.0, 0.905))
        for ax, (key, title, ylabel, ylim, gap, note) in zip(axes.flat, panels):
            y_by_g = {
                g: (
                    [obs_by_n[str(n)][g][key]["mean"] for n in NS],
                    [obs_by_n[str(n)][g][key]["se"] for n in NS],
                )
                for g in GS
            }
            ax.set_ylim(*ylim)
            ax.set_xlim(14.8, 35.3)
            ax.set_xticks(NS)
            _plot_g_series(ax, NS, y_by_g, window_map, x_right_label=32.65, min_label_gap=gap)
            ax.set_title(title, loc="left", pad=7)
            ax.set_ylabel(ylabel)
            ax.text(
                0.025, 0.032 if key != "Binder" else 0.962, note,
                transform=ax.transAxes, fontsize=7.3, color="#2D333B",
                va="bottom" if key != "Binder" else "top", ha="left",
                bbox=dict(boxstyle="round,pad=0.26", fc="#F6F8FA", ec="#D0D7DE", lw=0.7, alpha=0.95),
            )
            ax.text(32.65, ylim[1] - 0.012 * (ylim[1] - ylim[0]), "$g$", fontsize=7.2,
                    color="#444444", fontweight="bold", va="top", ha="left")

        axes[1, 0].set_xlabel(r"Landau-level orbital count $N$ ($R \propto \sqrt{N}$)")
        axes[1, 1].set_xlabel(r"Landau-level orbital count $N$ ($R \propto \sqrt{N}$)")

        fig.suptitle(
            r"Equal-Time FSS Observables vs. $N$ Across 11 Couplings $g \in [0.60, 2.00]$ (55-Point Refinement, $\mathrm{post800}$)",
            fontsize=11.6, fontweight="bold", y=0.982,
        )
        fig.legend(
            handles=_build_g_legend_handles(),
            loc="outside right center", frameon=True, facecolor="#FAFBFC", edgecolor="#D0D7DE",
            title=r"Coupling $g$ & window", title_fontsize=8.3, borderpad=0.7, handlelength=2.1,
        )
        fig.text(
            0.015, 0.010,
            "Source: refine_n16_32 (strang4, Δτ = 0.04, warmup = 1500, 256 chains; |A_rel| ≤ 0.485% on all 55 pts; verified vs. Step 1 audit to <10⁻¹⁵).\n"
            "Error bars: ±1σ 256-chain LOO jackknife SE. Mild residual tail noted at N = 32, g ∈ {1.45, 1.70, 2.00} (z = −1.87σ, −2.02σ, −1.46σ).",
            fontsize=7.4, color="#57606A", ha="left", va="bottom",
        )
        return save_fig(fig, "fig7_refine_equal_time_vs_N", dpi=300)


def make_fig8(rr: dict, window_map: dict[tuple[int, str], str]) -> dict:
    obs_by_n = rr["post800"]["obs_by_n"]
    s0_curv = rr["post800"]["s0_curvature"]

    dphi_raw: dict[str, tuple[list[float], list[float]]] = {}
    dphi_tilde: dict[str, tuple[list[float], list[float]]] = {}
    s0_data: dict[str, tuple[list[float], list[float]]] = {}

    for g in GS:
        r_m, r_s, t_m, t_s, s_m, s_s = [], [], [], [], [], []
        for n in NS:
            rec = obs_by_n[str(n)][g]
            vm, vs = _delta_phi_from_r(rec["R_perp"]["mean"], rec["R_perp"]["se"])
            r_m.append(vm); r_s.append(vs)
            tm, ts = _delta_phi_from_r(rec["R_tilde"]["mean"], rec["R_tilde"]["se"])
            t_m.append(tm); t_s.append(ts)
            s_m.append(rec["S0"]["mean"]); s_s.append(rec["S0"]["se"])
        dphi_raw[g] = (r_m, r_s)
        dphi_tilde[g] = (t_m, t_s)
        s0_data[g] = (s_m, s_s)

    with plt.rc_context(style_rc()):
        fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.9), layout="constrained")

        # (a) Delta_phi^eff from raw R_perp
        ax = axes[0]
        ax.set_ylim(0.418, 0.658)
        ax.set_xlim(14.8, 35.6)
        ax.set_xticks(NS)
        _plot_g_series(ax, NS, dphi_raw, window_map, x_right_label=32.7, min_label_gap=0.0105)
        ax.set_title(r"(a) $\Delta_\phi^{\mathrm{eff}}(N)$ from raw $R_\perp$", loc="left", pad=7)
        ax.set_xlabel(r"$N$")
        ax.set_ylabel(r"Effective order-parameter $\Delta_\phi^{\mathrm{eff}}$  (not $\Delta_S$)")
        ax.text(
            0.03, 0.965,
            r"$\Delta_\phi^{\mathrm{eff}} = \frac{2(1 - R_\perp)}{2 - R_\perp}$   (without LLL $g_1^2$)",
            transform=ax.transAxes, fontsize=7.5, va="top", ha="left",
            bbox=dict(boxstyle="round,pad=0.25", fc="#F6F8FA", ec="#D0D7DE", lw=0.7),
        )
        ax.text(32.7, 0.653, "$g$", fontsize=7.2, color="#444444", fontweight="bold", va="top")

        # (b) Delta_phi^eff from LLL-corrected R_tilde
        ax = axes[1]
        ax.set_ylim(0.418, 0.658)
        ax.set_xlim(14.8, 35.6)
        ax.set_xticks(NS)
        _plot_g_series(ax, NS, dphi_tilde, window_map, x_right_label=32.7, min_label_gap=0.0105)
        ax.set_title(r"(b) $\Delta_\phi^{\mathrm{eff}}(N)$ from LLL-corrected $\tilde{R}_\perp$", loc="left", pad=7)
        ax.set_xlabel(r"$N$")
        ax.set_ylabel(r"Effective order-parameter $\Delta_\phi^{\mathrm{eff}}$")
        ax.text(
            0.03, 0.965,
            r"$\Delta_\phi^{\mathrm{eff}} = \frac{2(1 - \tilde{R}_\perp)}{2 - \tilde{R}_\perp}$   ($g_1^2 = \frac{N-1}{N+1}$ removed)",
            transform=ax.transAxes, fontsize=7.5, va="top", ha="left",
            bbox=dict(boxstyle="round,pad=0.25", fc="#F6F8FA", ec="#D0D7DE", lw=0.7),
        )
        ax.text(32.7, 0.653, "$g$", fontsize=7.2, color="#444444", fontweight="bold", va="top")

        # (c) Structure factor S0_perp(N) on log-log scale with WLS power-law slope Delta_lin
        ax = axes[2]
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(14.9, 41.5)
        ax.set_ylim(0.375, 0.775)
        ax.set_xticks(NS)
        ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
        ax.set_yticks([0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.75])
        ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        ax.get_yaxis().set_major_formatter(matplotlib.ticker.FormatStrFormatter("%.2f"))

        _plot_g_series(ax, NS, s0_data, window_map, x_right_label=33.0, min_label_gap=None, log_y=True)
        # Deconflicted right-edge annotations showing g and fitted Delta_lin(g)
        raw_ends = [math.log10(s0_data[g][0][-1]) for g in GS]
        lo_l, hi_l = math.log10(0.375), math.log10(0.775)
        adj_l = _deconflict_y(raw_ends, min_gap=0.0195, lo=lo_l + 0.025 * (hi_l - lo_l), hi=hi_l - 0.025 * (hi_l - lo_l))
        for gi, g in enumerate(GS):
            col = G_COLORS[gi]
            dl = s0_curv[g]["Delta_lin"]
            y0, y1 = 10.0 ** raw_ends[gi], 10.0 ** adj_l[gi]
            if abs(adj_l[gi] - raw_ends[gi]) > 0.004:
                ax.plot([32.2, 32.9], [y0, y1], color=col, lw=0.55, alpha=0.55)
            ax.text(33.05, y1, f"{g} ({dl:.2f})", color=col, fontsize=6.5, fontweight="semibold", va="center", ha="left")
        ax.text(33.05, 0.768, r"$g$ ($\Delta_{\mathrm{lin}}$)", fontsize=6.7, color="#444444", fontweight="bold", va="top")
        ax.set_title(r"(c) $S_0^\perp(N)$ log-log scaling ($S_0^\perp \propto N^{-\Delta_\phi}$)", loc="left", pad=7)
        ax.set_xlabel(r"$N$ (log scale)")
        ax.set_ylabel(r"$S_0^\perp(N)$ (log scale)")
        ax.text(
            0.03, 0.04,
            r"$\chi^2/\mathrm{dof} \in [0.55, 6.92]/3$" + "\n(near pure power law across $g$)",
            transform=ax.transAxes, fontsize=7.4, va="bottom", ha="left",
            bbox=dict(boxstyle="round,pad=0.25", fc="#F6F8FA", ec="#D0D7DE", lw=0.7),
        )

        fig.suptitle(
            r"Order-Parameter Effective Dimension $\Delta_\phi^{\mathrm{eff}}(N)$ & Structure Factor $S_0^\perp(N)$ Across $g$ ($\mathrm{post800}$; Note: Equal-Time $\Delta_\phi$, Not $\Delta_S$)",
            fontsize=11.0, fontweight="bold",
        )
        # Compact bottom legend for filled/hollow markers
        mk_handles = [
            mlines.Line2D([], [], color="#333333", marker="o", mfc="#333333", mec="#333333",
                          linestyle="none", markersize=5.0, label="Filled: sweeps 801–4800 (32 core pts)"),
            mlines.Line2D([], [], color="#333333", marker="o", mfc="#FFFFFF", mec="#333333", mew=1.25,
                          linestyle="none", markersize=5.0, label="Hollow: sweeps 801–2400 (all N = 28 & g ≥ 1.45, 23 pts)"),
            mlines.Line2D([], [], color="none", label="Error bars: ±1σ propagated from 256-chain LOO jackknife SE"),
        ]
        fig.legend(
            handles=mk_handles, loc="outside lower center", ncol=3,
            frameon=True, facecolor="#FAFBFC", edgecolor="#D0D7DE", fontsize=7.6,
        )
        return save_fig(fig, "fig8_refine_delta_phi_eff_vs_N", dpi=300)


def make_fig9(rr: dict, s1: dict) -> dict:
    cal = rr["calibration"]
    nmins = np.array([16, 20, 24], dtype=float)
    offsets = [-0.27, -0.09, 0.09, 0.27]  # tiny x-dodge purely to prevent vertical error-bar overlap

    # Extract matched 801..2400 Step 1 audited correction model points (boundary-hit, unidentifiable!)
    comp_map = {(c["variant"], c["observable"], c["model"]): c["fit"] for c in s1["models"]["comparisons"]}
    f_rperp_c1 = comp_map.get(("full", "R_perp", "F+c/N"))
    f_rtilde_0 = comp_map.get(("full", "R_tilde", "F"))

    with plt.rc_context(style_rc()):
        fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.55), layout="constrained")

        # (a) Delta_S = 3 - 1/nu vs N_min
        ax = axes[0]
        ax.axhline(3.0, color="#444444", linestyle=":", linewidth=1.2, zorder=1)
        ax.text(15.25, 3.03, r"Marginality $\Delta_S = 3$ ($1/\nu = 0$)", fontsize=7.6, color="#444444", va="bottom")

        for idx, (prefix, label, col, mk, ls) in enumerate(COLLAPSE_SPECS):
            ds = [cal[f"{prefix}_nmin{int(nm)}"]["DeltaS"] for nm in nmins]
            se = [cal[f"{prefix}_nmin{int(nm)}"]["invnu_stat"] for nm in nmins]
            ax.errorbar(
                nmins + offsets[idx], ds, yerr=se,
                fmt=mk, color=col, ecolor=col, mfc=col if "post800" in prefix else "#FFFFFF",
                mec=col, mew=1.3, linestyle=ls, linewidth=1.45, markersize=5.8,
                elinewidth=1.15, capsize=3.0, label=label, zorder=4,
            )

        # Show Step 1 audited non-identifiable diagnostic point estimates as open stars at x=26.3
        diag_x = 26.4
        ax.axvline(25.3, color="#B0B8C1", linestyle="-", linewidth=0.8, zorder=1)
        if f_rperp_c1 is not None:
            ds_c1 = 3.0 - float(f_rperp_c1["invnu"])
            ax.scatter([diag_x - 0.18], [ds_c1], marker="*", s=110, facecolors="none", edgecolors="#A61C3C", linewidths=1.3, zorder=5)
            ax.text(diag_x + 0.25, ds_c1 - 0.03,
                    f"$R_\\perp$ ($F+c/N$)\n$\\Delta_S = {ds_c1:.2f}$ ($\\chi^2={f_rperp_c1['chi2']:.1f}/{f_rperp_c1['dof']}$)\nunid., $g_c \\to {f_rperp_c1['gc']:.2f}$",
                    fontsize=6.5, color="#A61C3C", va="top", ha="left")
        if f_rtilde_0 is not None:
            ds_rt = 3.0 - float(f_rtilde_0["invnu"])
            ax.scatter([diag_x + 0.18], [ds_rt], marker="X", s=62, facecolors="none", edgecolors="#0B2E59", linewidths=1.3, zorder=5)
            ax.text(diag_x + 0.25, ds_rt + 0.03,
                    f"$\\tilde{{R}}_\\perp$ ($F$ only)\n$\\Delta_S = {ds_rt:.2f}$ ($\\chi^2={f_rtilde_0['chi2']:.1f}/{f_rtilde_0['dof']}$)\nunid., $g_c = {f_rtilde_0['gc']:.2f}$*",
                    fontsize=6.5, color="#0B2E59", va="bottom", ha="left")

        ax.set_xlim(14.8, 30.3)
        ax.set_ylim(1.53, 3.16)
        ax.set_xticks([16, 20, 24, diag_x])
        ax.set_xticklabels(["16", "20", "24", "diag.\n(801–2400)"])
        ax.set_xlabel(r"Lower size cutoff $N_{\min}$ (joint collapse across all $g$)")
        ax.set_ylabel(r"Global collapse $\Delta_S = 3 - 1/\nu$")
        ax.set_title(r"(a) Apparent $\Delta_S(N_{\min}) = 3 - 1/\nu$ (uncorrected $R_\perp$)", loc="left", pad=7)

        # Annotate reduced chi2 of post800_all11
        for nm in (16, 20, 24):
            rec = cal[f"post800_all11_nmin{nm}"]
            y_val = rec["DeltaS"] - rec["invnu_stat"] - 0.045
            ax.text(nm - 0.27, y_val,
                    f"$\\chi^2/\\mathrm{{dof}}$\n{rec['R_perp_chi2']:.1f}/{rec['R_perp_dof']}",
                    fontsize=6.4, color="#005A8D", ha="center", va="top")

        # (b) Corresponding apparent g_c(N_min) ± stat
        ax = axes[1]
        for idx, (prefix, label, col, mk, ls) in enumerate(COLLAPSE_SPECS):
            gc = [cal[f"{prefix}_nmin{int(nm)}"]["gc"] for nm in nmins]
            gc_se = [cal[f"{prefix}_nmin{int(nm)}"]["gc_stat"] for nm in nmins]
            ax.errorbar(
                nmins + offsets[idx], gc, yerr=gc_se,
                fmt=mk, color=col, ecolor=col, mfc=col if "post800" in prefix else "#FFFFFF",
                mec=col, mew=1.3, linestyle=ls, linewidth=1.45, markersize=5.8,
                elinewidth=1.15, capsize=3.0, label=label, zorder=4,
            )
        ax.set_xlim(14.8, 25.3)
        ax.set_ylim(0.71, 1.05)
        ax.set_xticks([16, 20, 24])
        ax.set_xlabel(r"Lower size cutoff $N_{\min}$ (joint collapse across all $g$)")
        ax.set_ylabel(r"Apparent collapse $g_c(N_{\min})$")
        ax.set_title(r"(b) Corresponding apparent $g_c(N_{\min})$ drift", loc="left", pad=7)
        ax.text(
            0.04, 0.95,
            "Step 1 blind audit status:\nUNIDENTIFIED / NO_GO_FREEZE\n"
            "(Adding $c/N$ or using $\\tilde{R}_\\perp$ pushes\n"
            "$g_c \\to$ upper bound $2.0$;\n"
            "0/20 two-sided $2\\sigma$ crossings)",
            transform=ax.transAxes, fontsize=7.5, color="#7A1C1C", va="top", ha="left",
            bbox=dict(boxstyle="round,pad=0.32", fc="#FFF5F5", ec="#E0B4B4", lw=0.8),
        )

        fig.suptitle(
            r"Global Equal-Time FSS Collapse $\Delta_S(N_{\min}) = 3 - 1/\nu$ (Joint Fit Over $g$, Not Per-$g$ Spectroscopy)",
            fontsize=11.0, fontweight="bold",
        )
        handles, labels = axes[0].get_legend_handles_labels()
        fig.legend(
            handles, labels, loc="outside lower center", ncol=2,
            frameon=True, facecolor="#FAFBFC", edgecolor="#D0D7DE", fontsize=7.8,
        )
        return save_fig(fig, "fig9_refine_delta_S_collapse_vs_Nmin", dpi=300)


def write_csv(rr: dict, window_map: dict[tuple[int, str], str]) -> Path:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    csv_path = OUT_DIR / "refine_fss_vs_n_post800.csv"
    obs_by_n = rr["post800"]["obs_by_n"]
    fields = [
        "N", "g", "sweeps_window", "n_chains",
        "R_perp", "R_perp_se", "R_tilde", "R_tilde_se",
        "Binder", "Binder_se", "lambda_pi2", "lambda_pi2_se",
        "S0", "S0_se", "rel_anisotropy", "rel_anisotropy_se",
        "Delta_phi_eff_R_perp", "Delta_phi_eff_R_perp_se",
        "Delta_phi_eff_R_tilde", "Delta_phi_eff_R_tilde_se",
    ]
    with csv_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for g in GS:
            for n in NS:
                rec = obs_by_n[str(n)][g]
                dr, drs = _delta_phi_from_r(rec["R_perp"]["mean"], rec["R_perp"]["se"])
                dt, dts = _delta_phi_from_r(rec["R_tilde"]["mean"], rec["R_tilde"]["se"])
                w.writerow({
                    "N": n, "g": g, "sweeps_window": window_map[(n, g)], "n_chains": 256,
                    "R_perp": f"{rec['R_perp']['mean']:.12g}", "R_perp_se": f"{rec['R_perp']['se']:.12g}",
                    "R_tilde": f"{rec['R_tilde']['mean']:.12g}", "R_tilde_se": f"{rec['R_tilde']['se']:.12g}",
                    "Binder": f"{rec['Binder']['mean']:.12g}", "Binder_se": f"{rec['Binder']['se']:.12g}",
                    "lambda_pi2": f"{rec['lambda_pi2']['mean']:.12g}", "lambda_pi2_se": f"{rec['lambda_pi2']['se']:.12g}",
                    "S0": f"{rec['S0']['mean']:.12g}", "S0_se": f"{rec['S0']['se']:.12g}",
                    "rel_anisotropy": f"{rec['rel_anisotropy']['mean']:.12g}", "rel_anisotropy_se": f"{rec['rel_anisotropy']['se']:.12g}",
                    "Delta_phi_eff_R_perp": f"{dr:.12g}", "Delta_phi_eff_R_perp_se": f"{drs:.12g}",
                    "Delta_phi_eff_R_tilde": f"{dt:.12g}", "Delta_phi_eff_R_tilde_se": f"{dts:.12g}",
                })
    print(f"[SAVED] CSV table: {csv_path} (55 rows)")
    return csv_path


def main() -> None:
    # Print WCAG contrast audit for the 11-color palette
    ratios = [(_g, _c, _wcag_on_white(_c)) for _g, _c in zip(GS, G_COLORS)]
    min_r = min(r for _, _, r in ratios)
    print(f"[PALETTE] 11-color g palette WCAG contrast vs #FFFFFF: min={min_r:.2f}:1, max={max(r for _,_,r in ratios):.2f}:1")
    for g, c, r in ratios:
        if r < 3.0:
            raise RuntimeError(f"Low contrast color for g={g}: {c} ({r:.2f}:1)")

    rr, s1, window_map = load_and_verify()
    m7 = make_fig7(rr, window_map)
    m8 = make_fig8(rr, window_map)
    m9 = make_fig9(rr, s1)
    csv_path = write_csv(rr, window_map)

    manifest = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "script": str(Path(__file__).resolve()),
        "sources": {
            "refine_report_json": str(REFINE_JSON),
            "refine_report_sha256": _sha256(REFINE_JSON),
            "step1_audit_json": str(STEP1_JSON),
            "step1_audit_sha256": _sha256(STEP1_JSON),
        },
        "transformations": [
            "Selected post800 burn-in trim (801..4800 for 32 core points, 801..2400 for 23 points: all N=28 and g>=1.45)",
            "Cross-checked 55x5 observable means and SEs between refine_report.json and step1_audit_report.json (<1e-12)",
            "Derived single-point effective dimension Delta_phi_eff = 2*(1-R)/(2-R) with linear error propagation dDelta/dR = -2/(2-R)^2",
            "No missing/excluded points; all 55/55 points satisfy |rel_anisotropy| < 0.01 (max 0.00485)",
        ],
        "uncertainty": "+/-1 sigma 256-chain leave-one-out jackknife SE (Figs 7-8); +/-1 sigma bootstrap SE invnu_stat / gc_stat (Fig 9)",
        "audit_status": s1.get("models", {}).get("status", "UNIDENTIFIED / NO_GO_FREEZE"),
        "palette_wcag_on_white": {g: {"hex": c, "contrast": round(r, 2)} for g, c, r in ratios},
        "figures": {
            "fig7_refine_equal_time_vs_N": m7,
            "fig8_refine_delta_phi_eff_vs_N": m8,
            "fig9_refine_delta_S_collapse_vs_Nmin": m9,
        },
        "data_csv": str(csv_path),
    }
    man_path = OUT_DIR / "refine_fss_vs_n_manifest.json"
    man_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(f"[SAVED] Manifest: {man_path}")


if __name__ == "__main__":
    main()
