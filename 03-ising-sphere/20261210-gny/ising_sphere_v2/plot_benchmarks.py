"""Generate comparison figures matching arXiv:2611.37075 benchmarks."""

import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from ising_sphere_v2.run_critical_scaling_campaign import _rehydrate_run
from ising_sphere_v2.scaling import bootstrap_global_exponents


def make_plots():
    res_dir = Path(__file__).resolve().parent / "results"
    ed_path = res_dir / "ed_timestep_and_sampler_benchmark.json"
    raw_path = res_dir / "scaling_campaign_raw.json"
    sum_path = res_dir / "scaling_analysis_summary.json"

    plt.rcParams.update({
        "font.size": 10,
        "axes.labelsize": 11,
        "axes.titlesize": 11,
        "legend.fontsize": 8.5,
        "figure.dpi": 180,
    })

    if ed_path.exists():
        ed_data = json.loads(ed_path.read_text(encoding="utf8"))
        exact = ed_data["exact_ed_N0_6_g15.1_tproj0.6"]
        rows = sorted(ed_data["fig_s1_dt_scan_mala"], key=lambda r: r["dt"])
        dts = [r["dt"] for r in rows]
        es = [r["central"]["energy"] for r in rows]
        e_ses = [r["se"]["energy"] for r in rows]
        s0s = [r["central"]["S0"] for r in rows]
        s0_ses = [r["se"]["S0"] for r in rows]

        fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.0))
        axes[0].errorbar(dts, es, yerr=e_ses, fmt="o", capsize=3, color="#1f6aa5", label="PQMC (MALA)")
        axes[0].axhline(exact["energy"], ls="--", color="#555555", lw=1.5, label=f"Exact ED: {exact['energy']:.6f}")
        axes[0].set_xscale("log")
        axes[0].set_xlabel(r"$\Delta\tau$")
        axes[0].set_ylabel("Total energy")
        axes[0].set_title(r"(a) $N_0=6, g=15.1, t_{\mathrm{proj}}=0.6$ Energy vs $\Delta\tau$")
        axes[0].legend()

        axes[1].errorbar(dts, s0s, yerr=s0_ses, fmt="o", capsize=3, color="#1f6aa5", label="PQMC (MALA)")
        axes[1].axhline(exact["S0"], ls="--", color="#555555", lw=1.5, label=f"Exact ED: {exact['S0']:.6f}")
        axes[1].set_xscale("log")
        axes[1].set_xlabel(r"$\Delta\tau$")
        axes[1].set_ylabel(r"$S_0$")
        axes[1].set_title(r"(b) $N_0=6, g=15.1, t_{\mathrm{proj}}=0.6$ $S_0$ vs $\Delta\tau$")
        axes[1].legend()

        fig.tight_layout()
        fig.savefig(res_dir / "fig_s1_ed_convergence.png", bbox_inches="tight")
        plt.close(fig)

    if raw_path.exists() and sum_path.exists():
        raw_runs = json.loads(raw_path.read_text(encoding="utf8"))["runs"]
        sum_data = json.loads(sum_path.read_text(encoding="utf8"))
        hydrated = [_rehydrate_run(r) for r in raw_runs]

        # Four-panel summary matching Figs. 1(a,b), Fig. 3(a,b) / Fig. 4 / Fig. S2
        sub_collapse = [r for r in hydrated if r["N0"] >= 56]
        boot = bootstrap_global_exponents(sub_collapse, n_boot=200, seed=202611, n_internal_knots=3)
        gc, inu = boot["g_c"], boot["inv_nu"]
        eta_phi, eta_psi = boot["eta_phi"], boot["eta_psi"]

        fig, axes = plt.subplots(2, 2, figsize=(11.2, 8.6))
        sizes_all = sorted({r["N0"] for r in hydrated if r["N0"] >= 42})
        cmap = plt.cm.plasma(np.linspace(0.15, 0.88, len(sizes_all)))

        # (a) r_mass vs g crossing
        for color, n0 in zip(cmap, sizes_all):
            pts = sorted([r for r in hydrated if r["N0"] == n0], key=lambda x: x["g"])
            if len(pts) < 3:
                continue
            gs = [p["g"] for p in pts]
            ys = [p["central"]["r_mass"] for p in pts]
            ses = [p["se"]["r_mass"] for p in pts]
            axes[0, 0].errorbar(gs, ys, yerr=ses, fmt="o-", ms=4.5, lw=1.2, capsize=2, color=color, label=f"$N_0={n0}$")
        axes[0, 0].axvline(15.07, ls=":", color="black", lw=1.2, label="Paper $g_c=15.07$")
        axes[0, 0].set_xlabel(r"$g$")
        axes[0, 0].set_ylabel(r"$r_{\mathrm{mass}} = 1 - S_1/S_0$")
        axes[0, 0].set_title(r"(a) Mass-ratio crossing ($t_{\mathrm{proj}}=0.6$)")
        axes[0, 0].legend(ncol=2, fontsize=8)

        # (b) Collapse of r_mass vs (g - g_c) R^{1/nu}
        for color, n0 in zip(cmap, sizes_all):
            if n0 < 56:
                continue
            pts = sorted([r for r in hydrated if r["N0"] == n0], key=lambda x: x["g"])
            xs = [(p["g"] - gc) * (p["R"] ** inu) for p in pts]
            ys = [p["central"]["r_mass"] for p in pts]
            ses = [p["se"]["r_mass"] for p in pts]
            axes[0, 1].errorbar(xs, ys, yerr=ses, fmt="o", ms=5, capsize=2, color=color, label=f"$N_0={n0}$")
        axes[0, 1].axvline(0.0, ls=":", color="black", lw=1.1)
        axes[0, 1].set_xlabel(r"$(g - g_c) R^{1/\nu}$")
        axes[0, 1].set_ylabel(r"$r_{\mathrm{mass}}$")
        axes[0, 1].set_title(
            rf"(b) Collapse ($N_0\geq 56$): $g_c={gc:.2f}$, $1/\nu={inu:.2f}\pm{boot['inv_nu_se']:.2f}$"
        )
        axes[0, 1].legend(fontsize=8)

        # (c) Real-space eta_phi^eff(theta) at g = 15.1 (Fig. 4)
        rs = sum_data["realspace_g15.1_angle_fits"]
        rs_colors = ["#440154", "#3b528b", "#21918c", "#5ec962", "#95d840"]
        for col, k_str in zip(rs_colors, sorted(rs.keys(), key=int)):
            entry = rs[k_str]
            th = np.asarray(entry["theta_deg"])
            ye = np.asarray(entry["eta_phi_eff"])
            se = np.asarray(entry["eta_phi_se"])
            axes[1, 0].plot(th, ye, lw=1.6, color=col, label=rf"$N_{{0,\min}}={k_str}$ (avg={entry['mean_90_270']:.2f})")
            axes[1, 0].fill_between(th, ye - se, ye + se, color=col, alpha=0.14)
        axes[1, 0].axhline(0.37, ls=":", color="#444444", lw=1.5, label="Paper PQMC 0.37(2)")
        axes[1, 0].axhline(0.31, ls="--", color="#1f77b4", lw=1.2, label="SLAC 0.31(1)")
        axes[1, 0].set_xlim(0, 360)
        axes[1, 0].set_ylim(-0.6, 1.1)
        axes[1, 0].set_xlabel(r"$\theta$ (degrees)")
        axes[1, 0].set_ylabel(r"$\eta_\phi^{\mathrm{eff}}(\theta)$")
        axes[1, 0].set_title(r"(c) Real-space $\eta_\phi^{\mathrm{eff}}(\theta)$ at $g=15.1$ (cf. Paper Fig. 4)")
        axes[1, 0].legend(fontsize=7.5, loc="lower center")

        # (d) Mean phase Re(Phi) vs N_0 across g (cf. Paper Fig. S2)
        g_curves = sorted({r["g"] for r in hydrated})
        g_cmap = plt.cm.turbo(np.linspace(0.1, 0.9, len(g_curves)))
        for col, gv in zip(g_cmap, g_curves):
            pts = sorted([r for r in hydrated if abs(r["g"] - gv) < 1e-6], key=lambda x: x["N0"])
            if len(pts) < 2:
                continue
            n0s = [p["N0"] for p in pts]
            phis = [p["central"]["mean_phase_real"] for p in pts]
            pses = [p["se"]["mean_phase_real"] for p in pts]
            axes[1, 1].errorbar(n0s, phis, yerr=pses, fmt="o-", ms=4, lw=1.2, capsize=2, color=col, label=f"$g={gv:g}$")
        axes[1, 1].set_xscale("log")
        axes[1, 1].set_yscale("log")
        axes[1, 1].set_xlabel(r"System size $N_0$")
        axes[1, 1].set_ylabel(r"$\mathrm{Re}\,\Phi$")
        axes[1, 1].set_title(r"(d) Mean phase $\mathrm{Re}\,\Phi$ vs $N_0$ (cf. Paper Fig. S2)")
        axes[1, 1].legend(ncol=2, fontsize=8)

        fig.tight_layout()
        fig.savefig(res_dir / "fig_critical_scaling_and_phase.png", bbox_inches="tight")
        plt.close(fig)


if __name__ == "__main__":
    make_plots()
    print("Plots generated successfully.")
