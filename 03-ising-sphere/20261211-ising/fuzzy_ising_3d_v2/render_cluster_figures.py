"""Render comparison plots from downloaded ResearchCluster JSON summary (no simulation)."""

from __future__ import annotations

import json
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np


def render_all(report_path, out_dir):
    data = json.loads(Path(report_path).read_text(encoding="utf-8"))
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)

    fss = data["fss_records"]
    n_vals = sorted({r["n"] for r in fss})
    colors = {6: "#6c757d", 8: "#1f77b4", 10: "#2ca02c", 12: "#d62728", 14: "#9467bd"}

    # Figure 1: Reproduction of arXiv:2310.19880 Fig. 1 & Fig. 2
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 9.5), dpi=160)

    # Panel (a): Binder cumulant U_4(h, N) [Fig. 1a]
    ax = axes[0, 0]
    for n in (8, 10, 12, 14):
        pts = sorted([r for r in fss if r["n"] == n], key=lambda r: r["h"])
        ax.errorbar(
            [r["h"] for r in pts],
            [r["u4"] for r in pts],
            yerr=[r["u4_err"] for r in pts],
            marker="s",
            ms=4.5,
            lw=1.4,
            capsize=2.5,
            color=colors[n],
            label=f"N={n}",
        )
    ax.axvline(0.2129, color="k", ls="--", lw=1.0, alpha=0.6, label="Paper $h_c=0.2129$")
    ax.set_xlabel("Transverse field $h$")
    ax.set_ylabel("Binder cumulant $U_4$")
    ax.set_title("(a) Binder cumulant $U_4$ [cf. arXiv:2310.19880 Fig. 1a]")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8.5)

    # Panel (b): Rescaled magnetization <M^2> / N^{2 - Delta_sigma} [Fig. 1b]
    ax = axes[0, 1]
    for n in (8, 10, 12, 14):
        pts = sorted(
            [r for r in fss if r["n"] == n and r["h"] >= 0.189],
            key=lambda r: r["h"],
        )
        ax.errorbar(
            [r["h"] for r in pts],
            [r["m2_rescaled_ising"] for r in pts],
            yerr=[r["m2_rescaled_ising_err"] for r in pts],
            marker="s",
            ms=4.5,
            lw=1.4,
            capsize=2.5,
            color=colors[n],
            label=f"N={n}",
        )
    col = data["scaling_collapse_fixed_ising"]
    ax.axvline(
        col["hc"],
        color="#111111",
        ls=":",
        lw=1.3,
        label=f"Our collapse $h_c={col['hc']:.4f}({int(round(col['hc_err']*1e4))})$",
    )
    ax.axvline(0.2129, color="gray", ls="--", lw=1.0, label="Paper $h_c=0.2129(8)$")
    ax.set_xlabel("Transverse field $h$")
    ax.set_ylabel(r"$\langle M^2 \rangle / N^{2 - \Delta_\sigma}$  ($\Delta_\sigma=0.518$)")
    ax.set_title("(b) Rescaled magnetization crossing [cf. Fig. 1b,c]")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8.5)

    # Panel (c): Two-point proxy extrapolation vs 1/sqrt(N) [Fig. 2b]
    ax = axes[1, 0]
    fine_colors = {
        0.215: "#1f77b4",
        0.212: "#2ca02c",
        0.209: "#d62728",
        0.206: "#9467bd",
        0.203: "#bcbd22",
    }
    extrap = data["twopoint_extrapolation_inv_sqrtn"]
    x_line = np.linspace(0.0, 0.45, 50)
    for h_val in (0.215, 0.212, 0.209, 0.206, 0.203):
        pts = sorted(
            [r for r in fss if abs(r["h"] - h_val) < 1e-7 and r["n"] in n_vals],
            key=lambda r: r["n"],
        )
        inv_sn = [1.0 / np.sqrt(r["n"]) for r in pts]
        ax.errorbar(
            inv_sn,
            [r["delta_sigma_proxy"] for r in pts],
            yerr=[r["delta_sigma_proxy_err"] for r in pts],
            fmt="o",
            ms=5.0,
            capsize=2.5,
            color=fine_colors[h_val],
            label=f"h={h_val:.3f}",
        )
        key = f"{h_val:.3f}"
        if key in extrap:
            e = extrap[key]
            ax.plot(
                x_line,
                e["delta_sigma_inf"] + e["slope_inv_sqrtn"] * x_line,
                lw=1.3,
                color=fine_colors[h_val],
            )
    ax.axhline(0.51815, color="k", ls="--", lw=1.2, label=r"3D Ising $\Delta_\sigma=0.51815$")
    ax.set_xlim(0.0, 0.45)
    ax.set_xlabel(r"$1 / \sqrt{N}$")
    ax.set_ylabel(r"$\Delta_\sigma^{\mathrm{proxy}}$")
    ax.set_title(r"(c) $N\to\infty$ extrapolation of $\Delta_\sigma^{\mathrm{proxy}}$ [cf. Fig. 2b]")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8.2, ncol=2)

    # Panel (d): State-operator CFT spectrum at N=8, h=0.212 [Fig. 3]
    ax = axes[1, 1]
    spec = data["cft_spectrum_N8_h0212"]["rescaled_scaling_dimensions"]
    paper_fig3 = data["paper_reference_values"]["fig3_N8_h0212_approx"]

    # 3D Ising CFT reference bars
    cft_sigma = [(0, 0.51815), (1, 1.51815), (2, 2.51815)]
    cft_eps = [(0, 1.41263), (1, 2.41263), (2, 3.41263)]
    cft_t = [(2, 3.0), (2, 4.0)]
    for idx, (ell, val) in enumerate(cft_sigma):
        ax.hlines(val, ell - 0.14, ell + 0.14, colors="#1f77b4", lw=2.2,
                  label=r"3D Ising CFT $\sigma$ tower" if idx == 0 else None)
    for idx, (ell, val) in enumerate(cft_eps):
        ax.hlines(val, ell - 0.14, ell + 0.14, colors="#2ca02c", lw=2.2,
                  label=r"3D Ising CFT $\epsilon$ tower" if idx == 0 else None)
    for idx, (ell, val) in enumerate(cft_t):
        ax.hlines(val, ell - 0.14, ell + 0.14, colors="#d62728", lw=2.2,
                  label=r"3D Ising CFT $T_{\mu\nu}$ & $\partial T$" if idx == 0 else None)

    z_pts = [(ell, spec[f"nz_{ell}0"]["delta"], spec[f"nz_{ell}0"]["delta_err"]) for ell in (0, 1, 2)]
    x_pts = [(ell, spec[f"nx_{ell}0"]["delta"], spec[f"nx_{ell}0"]["delta_err"]) for ell in (0, 1, 2)]
    ax.errorbar(
        [p[0] - 0.03 for p in z_pts],
        [p[1] for p in z_pts],
        yerr=[p[2] for p in z_pts],
        fmt="o",
        ms=6.5,
        capsize=3,
        color="#1f77b4",
        label=r"Our PQMC $\mathbb{Z}_2$-odd ($n^z_l$)",
    )
    ax.errorbar(
        [p[0] + 0.03 for p in x_pts],
        [p[1] for p in x_pts],
        yerr=[p[2] for p in x_pts],
        fmt="o",
        ms=6.5,
        capsize=3,
        color="#2ca02c",
        label=r"Our PQMC $\mathbb{Z}_2$-even ($n^x_l$)",
    )
    ax.errorbar(
        [2.0],
        [spec["n0_20"]["delta"]],
        yerr=[spec["n0_20"]["delta_err"]],
        fmt="o",
        ms=6.5,
        capsize=3,
        color="#d62728",
        label=r"Normalized $n^0_2 \equiv 4$",
    )
    # Paper Fig. 3 approximate markers
    ax.scatter(
        [0, 1, 2, 0, 1, 2],
        [paper_fig3["nz_00"], paper_fig3["nz_10"], paper_fig3["nz_20"],
         paper_fig3["nx_00"], paper_fig3["nx_10"], paper_fig3["nx_20"]],
        marker="x",
        s=45,
        color="black",
        zorder=5,
        label="Paper Fig. 3 QMC points",
    )
    ax.set_xticks([0, 1, 2])
    ax.set_xlabel("Angular momentum $l$")
    ax.set_ylabel(r"Rescaled scaling dimension $\Delta$")
    ax.set_ylim(0.25, 4.35)
    ax.set_title("(d) State-operator spectrum at $N=8, h=0.212$ [cf. Fig. 3]")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.6, loc="upper left")

    fig.suptitle(
        "Pure 3D Ising Transition on the Fuzzy Sphere (4-Flavor LLL PQMC vs arXiv:2310.19880)",
        fontsize=12.5,
        fontweight="bold",
    )
    fig.tight_layout()
    out_png = out / "cluster_fuzzy_3d_ising_validation.png"
    fig.savefig(out_png)
    plt.close(fig)
    return str(out_png)


if __name__ == "__main__":
    p = render_all(
        "fuzzy_ising_3d_v2/results/cluster_fuzzy_3d_ising_report.json",
        "fuzzy_ising_3d_v2/results",
    )
    print("Rendered:", p)
