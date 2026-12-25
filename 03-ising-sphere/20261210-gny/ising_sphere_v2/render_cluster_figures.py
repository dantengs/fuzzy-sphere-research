"""Render comparison figures from downloaded ResearchCluster report JSON (zero simulation)."""

import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    res_dir = Path(__file__).resolve().parent / "results"
    rep = json.loads((res_dir / "cluster_ising_benchmark_report.json").read_text(encoding="utf8"))

    plt.rcParams.update({
        "font.size": 10,
        "axes.labelsize": 11,
        "axes.titlesize": 11,
        "legend.fontsize": 8.5,
        "figure.dpi": 180,
    })

    # Figure 1: Paper Fig. S1 (64-chain cluster dt scan vs Exact ED) + MALA vs SlicePCN up to N0=110
    exact = rep["exact_ed_N0_6_g15.1_tproj0.6"]
    s1_rows = sorted(rep["fig_s1_dt_scan"], key=lambda r: r["dt"])
    dts = [r["dt"] for r in s1_rows]
    es = [r["central"]["energy"] for r in s1_rows]
    eses = [r["se"]["energy"] for r in s1_rows]
    s0s = [r["central"]["S0"] for r in s1_rows]
    s0ses = [r["se"]["S0"] for r in s1_rows]

    fig, axes = plt.subplots(1, 3, figsize=(14.2, 4.1))
    axes[0].errorbar(dts, es, yerr=eses, fmt="o", capsize=3, color="#1f6aa5", label="Cluster PQMC (64 chains)")
    axes[0].axhline(exact["energy"], ls="--", color="#444444", lw=1.5, label=f"Exact ED: {exact['energy']:.6f}")
    axes[0].set_xscale("log")
    axes[0].set_xlabel(r"$\Delta\tau$")
    axes[0].set_ylabel("Total energy")
    axes[0].set_title(r"(a) Fig. S1a: $N_0=6, g=15.1$ Energy vs $\Delta\tau$")
    axes[0].legend()

    axes[1].errorbar(dts, s0s, yerr=s0ses, fmt="o", capsize=3, color="#1f6aa5", label="Cluster PQMC (64 chains)")
    axes[1].axhline(exact["S0"], ls="--", color="#444444", lw=1.5, label=f"Exact ED: {exact['S0']:.6f}")
    axes[1].set_xscale("log")
    axes[1].set_xlabel(r"$\Delta\tau$")
    axes[1].set_ylabel(r"$S_0$")
    axes[1].set_title(r"(b) Fig. S1b: $N_0=6, g=15.1$ $S_0$ vs $\Delta\tau$")
    axes[1].legend()

    cmp_rows = list(rep["mala_vs_slice_pcn_comparison"])
    labels = [
        f"$N_0={r['N0']}$\n($L={r['slices']}$)" if r["N0"] == 6 else f"$N_0={r['N0']}$"
        for r in cmp_rows
    ]
    max_abs_z = max(abs(r["z_diff_r_mass"]) for r in cmp_rows)
    x_pos = np.arange(len(cmp_rows))
    axes[2].errorbar(
        x_pos - 0.1,
        [r["mala"]["r_mass"] for r in cmp_rows],
        yerr=[r["mala"]["r_mass_se"] for r in cmp_rows],
        fmt="o",
        capsize=3,
        color="#d95f02",
        label="Joint-Layer MALA (Paper)",
    )
    axes[2].errorbar(
        x_pos + 0.1,
        [r["slice_pcn"]["r_mass"] for r in cmp_rows],
        yerr=[r["slice_pcn"]["r_mass_se"] for r in cmp_rows],
        fmt="s",
        capsize=3,
        color="#1b9e77",
        label="Joint-Layer SlicePCN (Single-Det)",
    )
    axes[2].set_xticks(x_pos)
    axes[2].set_xticklabels(labels)
    axes[2].set_ylabel(r"$r_{\mathrm{mass}} = 1 - S_1/S_0$")
    axes[2].set_title(rf"(c) All 6 MALA vs SlicePCN Pairs ($g=15.1$, $|z|\leq {max_abs_z:.2f}$)")
    axes[2].legend()

    fig.tight_layout()
    fig.savefig(res_dir / "cluster_fig_s1_and_samplers.png", bbox_inches="tight")
    plt.close(fig)

    # Figure 2: 6-panel matching Paper Fig. 1(a,b), Fig. 3(a,b), Fig. 4, and Fig. S2
    pts = rep["critical_scan_points"]
    win = rep["global_collapse_windows"]["asymp_110_210_g12_18"]
    gc, inu, eta_phi, eta_psi = win["g_c"], win["inv_nu"], win["eta_phi"], win["eta_psi"]

    fig, axes = plt.subplots(2, 3, figsize=(15.5, 9.2))
    asymp_sizes = [110, 132, 156, 182, 210]
    cmap_a = plt.cm.YlOrRd(np.linspace(0.35, 0.92, len(asymp_sizes)))

    # (a) Fig. 1a: r_mass vs g for 110 <= N_0 <= 210
    for col, n0 in zip(cmap_a, asymp_sizes):
        sub = sorted([p for p in pts if p["N0"] == n0], key=lambda x: x["g"])
        axes[0, 0].errorbar(
            [p["g"] for p in sub],
            [p["central"]["r_mass"] for p in sub],
            yerr=[p["se"]["r_mass"] for p in sub],
            fmt="o-",
            ms=4.5,
            lw=1.3,
            capsize=2,
            color=col,
            label=f"$N_0={n0}$",
        )
    axes[0, 0].axvline(15.07, ls=":", color="black", lw=1.2, label="Paper $g_c=15.07$")
    axes[0, 0].set_xlabel(r"$g$")
    axes[0, 0].set_ylabel(r"$r_{\mathrm{mass}}$")
    axes[0, 0].set_title(r"(a) Mass ratio $r_{\mathrm{mass}}$ ($110\leq N_0\leq 210$, cf. Fig. 1a)")
    axes[0, 0].legend(fontsize=8)

    # (b) Fig. 1b: r_mass collapse vs (g - g_c) R^{1/nu}
    for col, n0 in zip(cmap_a, asymp_sizes):
        sub = sorted([p for p in pts if p["N0"] == n0], key=lambda x: x["g"])
        xs = [(p["g"] - gc) * (p["R"] ** inu) for p in sub]
        axes[0, 1].errorbar(
            xs,
            [p["central"]["r_mass"] for p in sub],
            yerr=[p["se"]["r_mass"] for p in sub],
            fmt="o",
            ms=4.8,
            capsize=2,
            color=col,
            label=f"$N_0={n0}$",
        )
    axes[0, 1].axvline(0.0, ls=":", color="black", lw=1.1)
    axes[0, 1].set_xlabel(r"$(g - g_c) R^{1/\nu}$")
    axes[0, 1].set_ylabel(r"$r_{\mathrm{mass}}$")
    axes[0, 1].set_title(rf"(b) Collapse: $g_c={gc:.2f}(10), 1/\nu={inu:.2f}(12)$ (cf. Fig. 1b)")
    axes[0, 1].legend(fontsize=8)

    # (c) Fig. 3a: R^{1 + eta_phi} S_0 / N_0^2 vs (g - g_c) R^{1/nu}
    for col, n0 in zip(cmap_a, asymp_sizes):
        sub = sorted([p for p in pts if p["N0"] == n0], key=lambda x: x["g"])
        xs = [(p["g"] - gc) * (p["R"] ** inu) for p in sub]
        scale = [p["R"] ** (1.0 + eta_phi) / (n0 ** 2) for p in sub]
        axes[0, 2].errorbar(
            xs,
            [s * p["central"]["S0"] for s, p in zip(scale, sub)],
            yerr=[s * p["se"]["S0"] for s, p in zip(scale, sub)],
            fmt="o",
            ms=4.8,
            capsize=2,
            color=col,
            label=f"$N_0={n0}$",
        )
    axes[0, 2].axvline(0.0, ls=":", color="black", lw=1.1)
    axes[0, 2].set_xlabel(r"$(g - g_c) R^{1/\nu}$")
    axes[0, 2].set_ylabel(r"$R^{1+\eta_\phi} S_0 / N_0^2$")
    axes[0, 2].set_title(rf"(c) Scalar collapse: $\eta_\phi={eta_phi:.3f}(15)$ (cf. Fig. 3a)")
    axes[0, 2].legend(fontsize=8)

    # (d) Fig. 3b: R^{eta_psi} Z_1 vs (g - g_c) R^{1/nu}
    for col, n0 in zip(cmap_a, asymp_sizes):
        sub = sorted([p for p in pts if p["N0"] == n0], key=lambda x: x["g"])
        xs = [(p["g"] - gc) * (p["R"] ** inu) for p in sub]
        scale = [p["R"] ** eta_psi for p in sub]
        axes[1, 0].errorbar(
            xs,
            [s * p["central"]["Z1"] for s, p in zip(scale, sub)],
            yerr=[s * p["se"]["Z1"] for s, p in zip(scale, sub)],
            fmt="o",
            ms=4.8,
            capsize=2,
            color=col,
            label=f"$N_0={n0}$",
        )
    axes[1, 0].axvline(0.0, ls=":", color="black", lw=1.1)
    axes[1, 0].set_xlabel(r"$(g - g_c) R^{1/\nu}$")
    axes[1, 0].set_ylabel(r"$R^{\eta_\psi} Z_1$")
    axes[1, 0].set_title(rf"(d) Fermion collapse: $\eta_\psi={eta_psi:.3f}(10)$ (cf. Fig. 3b)")
    axes[1, 0].legend(fontsize=8)

    # (e) Fig. 4: Real-space eta_phi^eff(theta) across exact 10 radii (20..210)
    rs = rep["fig4_realspace_g15.1_angle_fits"]
    rs_cols = ["#440154", "#3b528b", "#21918c", "#5ec962", "#95d840"]
    for col, k_str in zip(rs_cols, ("20", "42", "56", "72", "90")):
        if k_str not in rs:
            continue
        ent = rs[k_str]
        th = np.asarray(ent["theta_deg"])
        ye = np.asarray(ent["eta_phi_eff"])
        se = np.asarray(ent["eta_phi_se"])
        axes[1, 1].plot(th, ye, lw=1.6, color=col, label=rf"$N_{{0,\min}}={k_str}$ ({ent['mean_90_270']:.2f})")
        axes[1, 1].fill_between(th, ye - se, ye + se, color=col, alpha=0.12)
    axes[1, 1].axhline(0.37, ls=":", color="#333333", lw=1.4, label="Paper 0.37(2)")
    axes[1, 1].axhline(0.31, ls="--", color="#1f77b4", lw=1.2, label="SLAC 0.31(1)")
    axes[1, 1].set_xlim(0, 360)
    axes[1, 1].set_ylim(-0.6, 1.1)
    axes[1, 1].set_xlabel(r"$\theta$ (degrees)")
    axes[1, 1].set_ylabel(r"$\eta_\phi^{\mathrm{eff}}(\theta)$")
    axes[1, 1].set_title(r"(e) Real-space $\eta_\phi^{\mathrm{eff}}(\theta)$ ($N_0=20\dots 210$, cf. Fig. 4)")
    axes[1, 1].legend(fontsize=7.5, loc="lower center", ncol=2)

    # (f) Fig. S2: Mean phase Re(Phi) vs N_0 across g in [12, 18]
    g_show = [12.0, 13.0, 14.0, 14.5, 15.0, 15.1, 15.5, 16.0, 17.0, 18.0]
    g_cols = plt.cm.turbo(np.linspace(0.08, 0.94, len(g_show)))
    for col, gv in zip(g_cols, g_show):
        sub = sorted([p for p in pts if abs(p["g"] - gv) < 1e-6], key=lambda x: x["N0"])
        if len(sub) < 3:
            continue
        axes[1, 2].errorbar(
            [p["N0"] for p in sub],
            [p["central"]["mean_phase_real"] for p in sub],
            yerr=[p["se"]["mean_phase_real"] for p in sub],
            fmt="o-",
            ms=3.8,
            lw=1.2,
            capsize=2,
            color=col,
            label=f"$g={gv:g}$",
        )
    axes[1, 2].set_xscale("log")
    axes[1, 2].set_yscale("log")
    axes[1, 2].set_xlabel(r"System size $N_0$")
    axes[1, 2].set_ylabel(r"$\mathrm{Re}\,\Phi$")
    axes[1, 2].set_title(r"(f) Mean phase $\mathrm{Re}\,\Phi$ vs $N_0$ (cf. Fig. S2)")
    axes[1, 2].legend(ncol=2, fontsize=7.5)

    fig.tight_layout()
    fig.savefig(res_dir / "cluster_fig_critical_scaling.png", bbox_inches="tight")
    plt.close(fig)
    print("Rendered cluster comparison figures.")


if __name__ == "__main__":
    main()
