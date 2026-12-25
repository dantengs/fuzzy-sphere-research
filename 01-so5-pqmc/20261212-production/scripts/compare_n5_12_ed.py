"""Portable N=5..12 PQMC vs ED/Tcc spectrum comparison, Markdown report, and plots.

Reads results/n5_12_ed_benchmark/N{05..12}_gstar_dt{04,02}.json (plus optional
N{05..12}_gstar_Th*_dt04.json finite-Theta diagnostics) and compares them against
results/tcc_reference/tcc_unified_N5_12.json using audited richardson_extrapolate_dt.
"""

import argparse
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from so5_sphere_qmc.critical_analysis import richardson_extrapolate_dt

DEFAULT_DATA_DIR = ROOT / "results" / "n5_12_ed_benchmark"
DEFAULT_TCC_REF = ROOT / "results" / "tcc_reference" / "tcc_unified_N5_12.json"

# (pqmc_channel_key, tcc_ed_channel_key, display_label)
CHANNEL_MAP = [
    ("phi_perp", "phi", "phi"),
    ("tensor_T", "tensor_T", "T"),
    ("dphi", "dphi", "dphi"),
    ("current_J", "current_J", "J"),
    ("ddphi", "ddphi", "ddphi"),
    ("dT", "dT", "dT"),
    ("dJ", "dJ", "dJ"),
    ("singlet_S", "singlet_S", "S"),
    ("stress_Tmn", "stress_Tmn", "Tmn"),
    ("rho_odd_L2", "rho_odd_L2", "rho_odd"),
]


def _load_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def _z_score(val, se, ref):
    if val is None or se is None or ref is None or se <= 0.0:
        return None
    z = (val - ref) / se
    return float(z) if math.isfinite(z) else None


def _rel_diff_pct(val, ref):
    if val is None or ref is None or abs(ref) < 1e-15:
        return None
    r = 100.0 * (val - ref) / ref
    return float(r) if math.isfinite(r) else None


def _fmt_pm(val, se, digits=4):
    if val is None:
        return "—"
    if se is None:
        return f"{val:.{digits}f}"
    return f"{val:.{digits}f} ± {se:.{digits}f}"


def _fmt_z(z):
    if z is None:
        return "—"
    return f"{z:+.2f}σ"


def _fmt_pct(pct):
    if pct is None:
        return "—"
    return f"{pct:+.2f}%"


def _extract_channel_row(pqmc_key, ed_key, c04, c02, rx, ed_ch):
    e04 = (c04.get("correlators", {}).get("channels", {}).get(pqmc_key) or {}) if c04 else {}
    e02 = (c02.get("correlators", {}).get("channels", {}).get(pqmc_key) or {}) if c02 else {}
    d04 = (c04.get("correlators", {}).get("self_calibrated", {}).get("dimensions", {}).get(pqmc_key) or {}) if c04 else {}
    d02 = (c02.get("correlators", {}).get("self_calibrated", {}).get("dimensions", {}).get(pqmc_key) or {}) if c02 else {}
    rx_g = (rx.get("gaps", {}).get(pqmc_key) or {}) if rx else {}
    rx_d = (rx.get("dimensions", {}).get(pqmc_key) or {}) if rx else {}

    ed_gap = float(ed_ch[ed_key]["gap"])
    ed_delta = float(ed_ch[ed_key]["Delta"])

    best_gap = rx_g.get("value") if rx_g.get("status") == "ok" else e02.get("gap", e04.get("gap"))
    best_gap_se = rx_g.get("se") if rx_g.get("status") == "ok" else e02.get("gap_se", e04.get("gap_se"))
    best_src = "richardson" if rx_g.get("status") == "ok" else ("dt02" if e02.get("gap") is not None else "dt04")

    best_del = rx_d.get("value") if rx_d.get("status") == "ok" else d02.get("Delta", d04.get("Delta"))
    best_del_se = rx_d.get("se") if rx_d.get("status") == "ok" else d02.get("Delta_se", d04.get("Delta_se"))

    return {
        "pqmc_channel": pqmc_key,
        "ed_channel": ed_key,
        "ed_gap": ed_gap,
        "ed_Delta": ed_delta,
        "dt04_gap": e04.get("gap"),
        "dt04_gap_se": e04.get("gap_se"),
        "dt04_window": e04.get("fit_window_taus"),
        "dt04_Delta": d04.get("Delta"),
        "dt04_Delta_se": d04.get("Delta_se"),
        "dt02_gap": e02.get("gap"),
        "dt02_gap_se": e02.get("gap_se"),
        "dt02_window": e02.get("fit_window_taus"),
        "dt02_Delta": d02.get("Delta"),
        "dt02_Delta_se": d02.get("Delta_se"),
        "richardson_gap": rx_g.get("value"),
        "richardson_gap_se": rx_g.get("se"),
        "richardson_gap_status": rx_g.get("status"),
        "richardson_Delta": rx_d.get("value"),
        "richardson_Delta_se": rx_d.get("se"),
        "richardson_Delta_status": rx_d.get("status"),
        "best_gap_source": best_src,
        "gap_diff": (best_gap - ed_gap) if best_gap is not None else None,
        "gap_rel_pct": _rel_diff_pct(best_gap, ed_gap),
        "gap_z": _z_score(best_gap, best_gap_se, ed_gap),
        "Delta_diff": (best_del - ed_delta) if best_del is not None else None,
        "Delta_rel_pct": _rel_diff_pct(best_del, ed_delta),
        "Delta_z": _z_score(best_del, best_del_se, ed_delta),
        "singlet_method_dt04": e04.get("gap_method"),
        "singlet_method_dt02": e02.get("gap_method"),
    }


def collect_comparison(data_dir, tcc_ref_path):
    tcc_sizes = _load_json(tcc_ref_path)["sizes"]
    summary = {"sizes": {}, "available_ns": []}

    for n in range(5, 13):
        p04 = data_dir / f"N{n:02d}_gstar_dt04.json"
        p02 = data_dir / f"N{n:02d}_gstar_dt02.json"
        if not (p04.exists() or p02.exists()):
            continue

        c04 = _load_json(p04) if p04.exists() else None
        c02 = _load_json(p02) if p02.exists() else None
        rx = richardson_extrapolate_dt(c04, c02) if (c04 is not None and c02 is not None) else None
        ed = tcc_sizes[str(n)]
        ed_ch = ed["channels_gstar"]

        # Optional secondary Theta diagnostic
        diag_files = sorted(data_dir.glob(f"N{n:02d}_gstar_Th*_dt04.json"))
        diag = _load_json(diag_files[0]) if diag_files else None

        obs = {}
        for name, ed_val, q_fn, rx_key in (
            ("E0", float(ed["E0"]), lambda r: (r.get("energy"), r.get("energy_se")), "energy"),
            ("m2_iso", float(ed["m2_component"]), lambda r: (r["multipoles"].get("s0_iso"), r["multipoles"].get("s0_iso_se")), "s0_iso"),
            ("alpha", float(ed["alpha"]), lambda r: (r["correlators"]["self_calibrated"].get("alpha_qmc"), r["correlators"]["self_calibrated"].get("alpha_qmc_se")), "alpha_qmc"),
        ):
            v04, e04 = q_fn(c04) if c04 else (None, None)
            v02, e02 = q_fn(c02) if c02 else (None, None)
            rx_e = (rx.get("observables", {}).get(rx_key) or {}) if rx else {}
            best_v = rx_e.get("value") if rx_e.get("status") == "ok" else (v02 if v02 is not None else v04)
            best_se = rx_e.get("se") if rx_e.get("status") == "ok" else (e02 if v02 is not None else e04)
            obs[name] = {
                "ed": ed_val,
                "dt04": v04, "dt04_se": e04,
                "dt02": v02, "dt02_se": e02,
                "richardson": rx_e.get("value"),
                "richardson_se": rx_e.get("se"),
                "richardson_status": rx_e.get("status"),
                "rel_pct": _rel_diff_pct(best_v, ed_val),
                "z": _z_score(best_v, best_se, ed_val),
            }

        channels = {}
        for pqmc_k, ed_k, _ in CHANNEL_MAP:
            channels[ed_k] = _extract_channel_row(pqmc_k, ed_k, c04, c02, rx, ed_ch)

        ref_run = c02 or c04
        mp_ref = ref_run["multipoles"]
        theta_diag = None
        if diag is not None and c04 is not None:
            theta_diag = {
                "theta_primary": float(c04["theta"]),
                "theta_diag": float(diag["theta"]),
                "E0_primary_dt04": c04["energy"],
                "E0_diag_dt04": diag["energy"],
                "phi_primary_dt04": c04["correlators"]["channels"]["phi_perp"].get("gap"),
                "phi_diag_dt04": diag["correlators"]["channels"]["phi_perp"].get("gap"),
                "rel_aniso_primary_dt04": c04["multipoles"]["so5_rel_anisotropy"],
                "rel_aniso_diag_dt04": diag["multipoles"]["so5_rel_anisotropy"],
            }

        summary["sizes"][str(n)] = {
            "N": n,
            "g_star": float(ed["g_star"]),
            "theta": float(ref_run["theta"]),
            "has_dt04": c04 is not None,
            "has_dt02": c02 is not None,
            "so5_rel_anisotropy_dt04": c04["multipoles"]["so5_rel_anisotropy"] if c04 else None,
            "so5_rel_anisotropy_dt02": c02["multipoles"]["so5_rel_anisotropy"] if c02 else None,
            "so5_rel_anisotropy": mp_ref["so5_rel_anisotropy"],
            "observables": obs,
            "channels": channels,
            "finite_theta_diag": theta_diag,
        }
        summary["available_ns"].append(n)

    return summary


def write_markdown(summary, out_md):
    ns = summary["available_ns"]
    lines = [
        "# Audited PQMC vs Exact ED/Tcc Spectrum Comparison (N = 5–12)",
        "",
        f"- **Available sizes**: `{ns}`",
        "- **Discretization**: `dt = 0.04` & `dt = 0.02`, matching even `tau_steps` (`taus = 0.00, 0.08, ..., 0.56`), `n_anchors = 3`, `min_buffer = 0`, Richardson `dt -> 0` via audited fail-closed `richardson_extrapolate_dt`.",
        "",
        "## 1. Ground-State Observables & SO(5) Symmetry Restoration",
        "",
        "| N | g* | Theta | E0 (dt=0.04) | E0 (dt=0.02) | E0 (Rich. dt->0) | E0 (ED) | z(E0) | m2_iso (Rich./Fine) | m2 (ED) | alpha (Rich./Fine) | alpha (ED) | rel_aniso |",
        "|---:|---:|---:|---|---|---|---|---:|---|---|---|---|---:|",
    ]
    for n in ns:
        s = summary["sizes"][str(n)]
        e0 = s["observables"]["E0"]
        m2 = s["observables"]["m2_iso"]
        al = s["observables"]["alpha"]
        m2_v, m2_e = (m2["richardson"], m2["richardson_se"]) if m2["richardson_status"] == "ok" else (m2["dt02"], m2["dt02_se"])
        al_v, al_e = (al["richardson"], al["richardson_se"]) if al["richardson_status"] == "ok" else (al["dt02"], al["dt02_se"])
        lines.append(
            f"| {n} | {s['g_star']:.6f} | {s['theta']:.1f} | "
            f"{_fmt_pm(e0['dt04'], e0['dt04_se'])} | {_fmt_pm(e0['dt02'], e0['dt02_se'])} | "
            f"{_fmt_pm(e0['richardson'], e0['richardson_se'])} | {e0['ed']:.4f} | {_fmt_z(e0['z'])} | "
            f"{_fmt_pm(m2_v, m2_e)} | {m2['ed']:.4f} | {_fmt_pm(al_v, al_e)} | {al['ed']:.4f} | "
            f"{s['so5_rel_anisotropy']:.4f} |"
        )

    lines.extend([
        "",
        "## 2. Primary Channel Gaps (E_O - E_0): Richardson dt->0 vs ED",
        "",
        "| N | Theta | Channel | dt=0.04 | dt=0.02 | Richardson dt->0 (status) | ED | Rel Diff | z-score |",
        "|---:|---:|---|---|---|---|---:|---:|---:|",
    ])
    for n in ns:
        s = summary["sizes"][str(n)]
        for _, ed_k, label in CHANNEL_MAP:
            c = s["channels"][ed_k]
            r_str = (
                _fmt_pm(c["richardson_gap"], c["richardson_gap_se"])
                if c["richardson_gap_status"] == "ok"
                else f"— ({c['richardson_gap_status'] or 'pending'})"
            )
            lines.append(
                f"| {n} | {s['theta']:.1f} | `{label}` | "
                f"{_fmt_pm(c['dt04_gap'], c['dt04_gap_se'])} | {_fmt_pm(c['dt02_gap'], c['dt02_gap_se'])} | "
                f"{r_str} | {c['ed_gap']:.4f} | {_fmt_pct(c['gap_rel_pct'])} | {_fmt_z(c['gap_z'])} |"
            )

    lines.extend([
        "",
        "## 3. Self-Calibrated Scaling Dimensions Delta_O = 2 * gap_O / gap_J vs ED",
        "",
        "| N | Channel | Delta (dt=0.04) | Delta (dt=0.02) | Delta (Rich. dt->0) | Delta (ED) | Rel Diff | z-score |",
        "|---:|---|---|---|---|---:|---:|---:|",
    ])
    for n in ns:
        s = summary["sizes"][str(n)]
        for _, ed_k, label in CHANNEL_MAP:
            if ed_k == "current_J":
                continue
            c = s["channels"][ed_k]
            r_str = (
                _fmt_pm(c["richardson_Delta"], c["richardson_Delta_se"])
                if c["richardson_Delta_status"] == "ok"
                else f"— ({c['richardson_Delta_status'] or 'pending'})"
            )
            lines.append(
                f"| {n} | `{label}` | "
                f"{_fmt_pm(c['dt04_Delta'], c['dt04_Delta_se'])} | {_fmt_pm(c['dt02_Delta'], c['dt02_Delta_se'])} | "
                f"{r_str} | {c['ed_Delta']:.4f} | {_fmt_pct(c['Delta_rel_pct'])} | {_fmt_z(c['Delta_z'])} |"
            )

    out_md.write_text("\n".join(lines) + "\n", encoding="utf-8")


def plot_comparison(summary, out_prefix):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import numpy as np
    except Exception as exc:
        print(f"Skipping plots (matplotlib unavailable: {exc})", flush=True)
        return

    ns = summary["available_ns"]
    if not ns:
        return

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.0,
        "axes.titlesize": 10.0,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.0,
        "legend.fontsize": 7.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "grid.linestyle": "--",
        "savefig.dpi": 300,
    })

    pal = {
        "phi": "#0072B2",
        "tensor_T": "#E69F00",
        "dphi": "#009E73",
        "current_J": "#D55E00",
        "ddphi": "#56B4E9",
        "dT": "#CC79A7",
        "dJ": "#7A8B29",
        "singlet_S": "#222222",
        "stress_Tmn": "#8C564B",
    }

    fig, axes = plt.subplots(2, 3, figsize=(14.5, 8.2), constrained_layout=True)

    # (a) Ground-state energy E0 vs ED
    ax = axes[0, 0]
    ed_e0 = [summary["sizes"][str(n)]["observables"]["E0"]["ed"] for n in ns]
    ax.plot(ns, ed_e0, "k-o", ms=5, lw=1.6, label="ED exact")
    q_e0, q_e0_se = [], []
    for n in ns:
        e = summary["sizes"][str(n)]["observables"]["E0"]
        if e["richardson_status"] == "ok":
            q_e0.append(e["richardson"])
            q_e0_se.append(e["richardson_se"])
        else:
            q_e0.append(e["dt02"] if e["dt02"] is not None else e["dt04"])
            q_e0_se.append(e["dt02_se"] if e["dt02"] is not None else e["dt04_se"])
    ax.errorbar(ns, q_e0, yerr=q_e0_se, fmt="s", color="#0072B2", ms=5, capsize=3, label="PQMC (Rich./fine)")
    ax.set_title("(a) Ground-State Energy E0(N)")
    ax.set_xlabel("N (2N fermions)")
    ax.set_ylabel("E0")
    ax.legend()

    # (b) Low-lying gaps: phi, T, dphi, J
    ax = axes[0, 1]
    for ed_k, lbl in (("phi", r"$\phi$"), ("tensor_T", r"$T$"), ("dphi", r"$\partial\phi$"), ("current_J", r"$J_\mu$")):
        col = pal[ed_k]
        ed_y = [summary["sizes"][str(n)]["channels"][ed_k]["ed_gap"] for n in ns]
        ax.plot(ns, ed_y, "-", color=col, lw=1.5, alpha=0.85)
        xs, ys, es = [], [], []
        for n in ns:
            c = summary["sizes"][str(n)]["channels"][ed_k]
            v, e = (
                (c["richardson_gap"], c["richardson_gap_se"])
                if c["richardson_gap_status"] == "ok"
                else (c["dt02_gap"], c["dt02_gap_se"])
            )
            if v is not None:
                xs.append(n); ys.append(v); es.append(e or 0.0)
        ax.errorbar(xs, ys, yerr=es, fmt="o", color=col, ms=4.5, capsize=2.5, label=lbl)
    ax.set_title("(b) Low-Lying Gaps (lines=ED, pts=PQMC)")
    ax.set_xlabel("N")
    ax.set_ylabel(r"$E_{\mathcal{O}} - E_0$")
    ax.legend(ncol=2)

    # (c) Higher gaps: ddphi, dT, dJ, S, Tmn
    ax = axes[0, 2]
    for ed_k, lbl in (("ddphi", r"$\partial^2\phi$"), ("dT", r"$\partial T$"), ("dJ", r"$\partial J$"), ("singlet_S", r"$S$"), ("stress_Tmn", r"$T_{\mu\nu}$")):
        col = pal[ed_k]
        ed_y = [summary["sizes"][str(n)]["channels"][ed_k]["ed_gap"] for n in ns]
        ax.plot(ns, ed_y, "-", color=col, lw=1.4, alpha=0.8)
        xs, ys, es = [], [], []
        for n in ns:
            c = summary["sizes"][str(n)]["channels"][ed_k]
            v, e = (
                (c["richardson_gap"], c["richardson_gap_se"])
                if c["richardson_gap_status"] == "ok"
                else (c["dt02_gap"], c["dt02_gap_se"])
            )
            if v is not None:
                xs.append(n); ys.append(v); es.append(e or 0.0)
        ax.errorbar(xs, ys, yerr=es, fmt="o", color=col, ms=4.2, capsize=2.5, label=lbl)
    ax.set_title("(c) Higher-Energy & Singlet Gaps")
    ax.set_xlabel("N")
    ax.set_ylabel(r"$E_{\mathcal{O}} - E_0$")
    ax.legend(ncol=2)

    # (d) Scaling dimensions Delta vs N
    ax = axes[1, 0]
    for ed_k, lbl in (("phi", r"$\Delta_\phi$"), ("tensor_T", r"$\Delta_T$"), ("singlet_S", r"$\Delta_S$"), ("stress_Tmn", r"$\Delta_{T_{\mu\nu}}$")):
        col = pal[ed_k]
        ed_y = [summary["sizes"][str(n)]["channels"][ed_k]["ed_Delta"] for n in ns]
        ax.plot(ns, ed_y, "-", color=col, lw=1.5, alpha=0.85)
        xs, ys, es = [], [], []
        for n in ns:
            c = summary["sizes"][str(n)]["channels"][ed_k]
            v, e = (
                (c["richardson_Delta"], c["richardson_Delta_se"])
                if c["richardson_Delta_status"] == "ok"
                else (c["dt02_Delta"], c["dt02_Delta_se"])
            )
            if v is not None:
                xs.append(n); ys.append(v); es.append(e or 0.0)
        ax.errorbar(xs, ys, yerr=es, fmt="s", color=col, ms=4.5, capsize=2.5, label=lbl)
    ax.set_title("(d) Self-Calibrated Scaling Dimensions")
    ax.set_xlabel("N")
    ax.set_ylabel(r"$\Delta_{\mathcal{O}} = 2\,\Delta E_{\mathcal{O}}/\Delta E_J$")
    ax.legend(ncol=2)

    # (e) Relative gap deviation (%) vs N
    ax = axes[1, 1]
    ax.axhline(0.0, color="#333333", lw=1.0, ls=":")
    for ed_k, lbl in (("phi", r"$\phi$"), ("tensor_T", r"$T$"), ("dphi", r"$\partial\phi$"), ("current_J", r"$J_\mu$"), ("singlet_S", r"$S$")):
        col = pal[ed_k]
        xs, ys = [], []
        for n in ns:
            pct = summary["sizes"][str(n)]["channels"][ed_k]["gap_rel_pct"]
            if pct is not None:
                xs.append(n); ys.append(pct)
        if xs:
            ax.plot(xs, ys, "-o", color=col, ms=4.5, lw=1.3, label=lbl)
    ax.set_title("(e) Relative Gap Deviation (PQMC - ED) / ED")
    ax.set_xlabel("N")
    ax.set_ylabel("Relative deviation (%)")
    ax.legend(ncol=2)

    # (f) SO(5) relative anisotropy & finite-Theta convergence
    ax = axes[1, 2]
    ax.axhline(0.0, color="#333333", lw=1.0, ls=":")
    aniso_p = [100.0 * summary["sizes"][str(n)]["so5_rel_anisotropy"] for n in ns]
    ax.plot(ns, aniso_p, "-o", color="#0072B2", ms=5, lw=1.5, label=r"Primary $\Theta_{\max}(N)$")
    d_ns, d_an = [], []
    for n in ns:
        td = summary["sizes"][str(n)].get("finite_theta_diag")
        if td is not None and td.get("rel_aniso_diag_dt04") is not None:
            d_ns.append(n); d_an.append(100.0 * td["rel_aniso_diag_dt04"])
    if d_ns:
        ax.plot(d_ns, d_an, "--s", color="#D55E00", ms=4.5, lw=1.3, label=r"Secondary smaller $\Theta$")
    ax.set_title("(f) Residual SO(5) Anisotropy (Finite-Theta Proxy)")
    ax.set_xlabel("N")
    ax.set_ylabel(r"$(S_0^\parallel - S_0^\perp)/S_0^{\rm iso}$ (%)")
    ax.legend()

    for ext in ("png", "pdf"):
        fig.savefig(f"{out_prefix}.{ext}", bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description="Compare N=5..12 PQMC benchmark against ED/Tcc reference.")
    parser.add_argument("--data-dir", type=Path, default=DEFAULT_DATA_DIR)
    parser.add_argument("--tcc-ref", type=Path, default=DEFAULT_TCC_REF)
    parser.add_argument("--no-fail-empty", action="store_true")
    args = parser.parse_args()

    summary = collect_comparison(args.data_dir, args.tcc_ref)
    if not summary["available_ns"]:
        msg = f"No N=5..12 benchmark JSON files found in {args.data_dir}"
        print(msg, flush=True)
        if not args.no_fail_empty:
            sys.exit(1)
        return

    args.data_dir.mkdir(parents=True, exist_ok=True)
    out_json = args.data_dir / "ed_comparison_summary.json"
    out_md = args.data_dir / "ED_COMPARISON_N5_12.md"
    out_json.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    write_markdown(summary, out_md)
    plot_comparison(summary, args.data_dir / "fig_n5_12_pqmc_vs_ed")
    print(f"Wrote {out_json}, {out_md}, and fig_n5_12_pqmc_vs_ed.(png|pdf) for N={summary['available_ns']}", flush=True)


if __name__ == "__main__":
    main()
