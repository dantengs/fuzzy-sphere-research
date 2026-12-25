"""Analyze the 55-point N <= 32 refinement matrix (N in {16,20,24,28,32} x 11 g in [0.60, 2.00]).

Evaluates BOTH:
  - core8 window (g in [0.60, 1.30]) and full11 window (g in [0.60, 2.00])
  - full cumulative sweeps (4800 for continued N in {16,20,24,32} core; 2400 for N=28 & high-g)
  - post800 exact dyadic burn-in trimmed sweeps ([801..max_sweeps])
  - N_min in {16, 20, 24} at thr = 0.01 (and 0.03 if any point exceeds 0.01)

Reports full 5x11 tables, pairwise crossings (including 24->28 and 28->32!),
log-quadratic S0_perp curvature c(g), and stationarity/tau_exp diagnostics.
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from cluster import fss_g_cal_analysis as fa
from cluster.analyze_fss_phase_a import (
    _extract_exact,
    _paired_diff_summary,
    _subtract_exact,
    jackknife_from_exact,
)
from cluster.fss_step1_windows import analyze_staged_windows
from cluster.analyze_fss_core_therm import (
    _find_crossings,
    _fit_s0_curvature,
    _synthetic_result_from_exact,
)

ALL_NS = (16, 20, 24, 28, 32)
CORE_GS = (0.60, 0.72, 0.82, 0.90, 0.96, 1.04, 1.15, 1.30)
ALL_GS = (0.60, 0.72, 0.82, 0.90, 0.96, 1.04, 1.15, 1.30, 1.45, 1.70, 2.00)
ALL_STAGES = (800, 1600, 2400, 3200, 4000, 4800)


def _load_bundle(refine_dir: Path, n: int, g: float, bootstrap: int = 1000):
    pref = f"rf_N{n:02d}_g{g:.2f}_strang4_dt0.04"
    raw_by_st = {}
    for st in ALL_STAGES:
        p = refine_dir / f"{pref}_cum{st:04d}.json"
        if p.exists():
            raw_by_st[st] = json.loads(p.read_text(encoding="utf-8"))
    if not raw_by_st:
        return None
    avail = sorted(raw_by_st.keys())
    hi = avail[-1]
    full_raw = raw_by_st[hi]
    full_obs, _ = jackknife_from_exact(*_extract_exact(full_raw), n)

    post_raw = None
    post_obs = None
    if 800 in raw_by_st and hi > 800:
        post_ex = _subtract_exact(raw_by_st[800], raw_by_st[hi])
        post_obs, _ = jackknife_from_exact(*post_ex, n)
        post_raw = _synthetic_result_from_exact(full_raw, post_ex, f"post800_{hi}")

    step1 = analyze_staged_windows(raw_by_st, n, bootstrap=bootstrap)
    tau_est = step1["tau"].get("observables", {}).get("R_perp", {}).get("tau_exp")

    return {
        "n": n, "g": g, "stages": avail, "max_sweeps": hi,
        "full_raw": full_raw, "full_obs": full_obs,
        "post_raw": post_raw, "post_obs": post_obs,
        "step1_windows": step1, "tau_exp_est": tau_est,
    }


def _run_cal_grid(rows: list, out_dir: Path, tag: str, bootstrap: int) -> dict:
    out = {}
    for n_min in (16, 20, 24):
        key = f"{tag}_nmin{n_min}"
        try:
            rep = fa.analyze_calibration(rows, bootstrap=bootstrap, anisotropy_threshold=0.01, collapse_n_min=n_min)
            (out_dir / f"frozen_{key}.json").write_text(json.dumps(rep, indent=2), encoding="utf-8")
            s = rep.get("summary", {})
            rp = rep.get("methods", {}).get("R_perp", {})
            rt = rep.get("methods", {}).get("R_tilde", {})
            lm = rep.get("methods", {}).get("lambda_pi2", {})
            bi = rep.get("methods", {}).get("Binder", {})
            rg = rep.get("methods", {}).get("rg_zero_drift", {})
            out[key] = {
                "status": s.get("status"),
                "gc": s.get("gc"), "gc_stat": s.get("gc_stat"), "dg": s.get("dg"),
                "invnu": s.get("invnu"), "invnu_stat": s.get("invnu_stat"),
                "DeltaS": s.get("DeltaS"), "DeltaPhi": s.get("DeltaPhi"),
                "n_valid": len(rep.get("points", [])),
                "n_total": len(rep.get("points", [])) + len(rep.get("excluded", [])),
                "families": s.get("consensus", {}).get("families") if isinstance(s.get("consensus"), dict) else None,
                "R_perp_chi2": rp.get("chi2_penalized"), "R_perp_dof": rp.get("dof"),
                "R_perp_cross_gc": (rp.get("crossings") or {}).get("gc"),
                "R_tilde_status": rt.get("status"), "R_tilde_gc": rt.get("gc"),
                "R_tilde_cross_gc": (rt.get("crossings") or {}).get("gc"),
                "lambda_status": lm.get("status"), "lambda_gc": lm.get("gc"),
                "Binder_status": bi.get("status"), "Binder_gc": bi.get("gc"),
                "rg_status": rg.get("status"), "rg_gc": rg.get("gc"),
            }
        except Exception as exc:
            out[key] = {"status": "error", "error": str(exc)}
    return out


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--refine-dir", type=Path, required=True)
    p.add_argument("--out-dir", type=Path, required=True)
    p.add_argument("--bootstrap", type=int, default=200)
    a = p.parse_args(argv)
    a.out_dir.mkdir(parents=True, exist_ok=True)

    bundles = {}
    missing = []
    for n in ALL_NS:
        for g in ALL_GS:
            b = _load_bundle(a.refine_dir, n, g, a.bootstrap)
            if b is None:
                missing.append(f"N{n:02d}_g{g:.2f}")
            else:
                bundles[(n, g)] = b

    full_all = [b["full_raw"] for b in bundles.values()]
    full_core = [b["full_raw"] for b in bundles.values() if b["g"] <= 1.301]
    post_all = [b["post_raw"] for b in bundles.values() if b["post_raw"] is not None]
    post_core = [b["post_raw"] for b in bundles.values() if b["post_raw"] is not None and b["g"] <= 1.301]

    cal = {}
    for tag, rows in (("full_all11", full_all), ("full_core8", full_core),
                      ("post800_all11", post_all), ("post800_core8", post_core)):
        if len(rows) >= 8:
            cal.update(_run_cal_grid(rows, a.out_dir, tag, a.bootstrap))

    def mode_tables(use_post: bool):
        ob = {n: {} for n in ALL_NS}
        for (n, g), b in bundles.items():
            o = b["post_obs"] if use_post else b["full_obs"]
            if o is not None:
                ob[n][g] = o
        cross = {}
        for pair in ((16, 20), (20, 24), (24, 28), (28, 32), (24, 32), (20, 32), (16, 32)):
            cross[f"{pair[0]}->{pair[1]}"] = {
                k: _find_crossings(list(ALL_GS), ob[pair[0]], ob[pair[1]], k)
                for k in ("R_perp", "R_tilde", "Binder", "lambda_pi2")
            }
        curv = {}
        for g in ALL_GS:
            ns_g = [n for n in ALL_NS if g in ob[n]]
            if len(ns_g) >= 3:
                curv[f"{g:.2f}"] = _fit_s0_curvature(
                    ns_g, [ob[n][g]["S0"]["mean"] for n in ns_g], [ob[n][g]["S0"]["se"] for n in ns_g]
                )
        return {
            "obs_by_n": {str(n): {f"{g:.2f}": v for g, v in d.items()} for n, d in ob.items()},
            "crossings": cross, "s0_curvature": curv,
        }

    m_full = mode_tables(False)
    m_post = mode_tables(True)
    report = {
        "schema": 2,
        "campaign": "refine_n16_32_5x11",
        "completed_points": len(bundles),
        "expected_points": len(ALL_NS) * len(ALL_GS),
        "missing_points": missing,
        "diagnostics": {
            f"N{n:02d}_g{g:.2f}": {
                "max_sweeps": b["max_sweeps"],
                "half_z": b["step1_windows"]["diagnostics"]["half_z"],
                "tail_block_z": b["step1_windows"]["diagnostics"]["tail_block_z"],
                "matched_block_z": b["step1_windows"]["diagnostics"]["matched_block_z"],
                "windows": b["step1_windows"]["windows"],
                "tau": b["step1_windows"]["tau"],
                "tau_exp_est": b["tau_exp_est"],
            }
            for (n, g), b in sorted(bundles.items())
        },
        "calibration": cal,
        "full": m_full,
        "post800": m_post,
    }
    (a.out_dir / "refine_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")

    lines = [
        "# Focused `N ≤ 32` Refinement Report (`5 × 11`: `N ∈ {16,20,24,28,32}`, `g ∈ [0.60, 2.00]`)",
        "",
        f"- Completed points: **{len(bundles)} / {len(ALL_NS) * len(ALL_GS)}**",
        f"- Missing points: `{missing}`",
        "",
        "## 1. `analyze_calibration` Summary (`|A_rel| < 1%`)",
        "",
        "| Run | Valid | Status | `g_c ± stat` (`dg`) | `1/ν` | `Δ_S` | `R_perp χ²/dof` | `R_perp` cross | `R_tilde` cross | `lambda` / `rg` |",
        "|---|---:|---|---|---:|---:|---|---|---|---|",
    ]
    for k, v in cal.items():
        if v.get("status") == "error":
            lines.append(f"| `{k}` | — | ERROR: {v.get('error')} | — | — | — | — | — | — | — |")
            continue
        gcs = f"{v['gc']:.4f}±{v['gc_stat']:.4f} (`{v['dg']:.4f}`)" if v.get("gc") is not None else "None"
        ivs = f"{v['invnu']:.3f}±{v['invnu_stat']:.3f}" if (v.get("invnu") is not None and v.get("invnu_stat") is not None) else "—"
        dss = f"{v['DeltaS']:.3f}" if v.get("DeltaS") is not None else "—"
        c2 = f"{v['R_perp_chi2']:.2f}/{v['R_perp_dof']}" if v.get("R_perp_chi2") is not None else "—"
        rpc = f"{v['R_perp_cross_gc']:.4f}" if v.get("R_perp_cross_gc") is not None else "—"
        rtc = f"{v['R_tilde_cross_gc']:.4f}" if v.get("R_tilde_cross_gc") is not None else "—"
        lr = f"λ:{v.get('lambda_status')}, rg:{v.get('rg_status')}"
        lines.append(f"| `{k}` | {v['n_valid']}/{v['n_total']} | `{v['status']}` | {gcs} | {ivs} | {dss} | `{c2}` | {rpc} | {rtc} | {lr} |")

    for mlabel, mdata in (("full (max sweeps)", m_full), ("post800 (exact burn-in trim)", m_post)):
        lines += ["", f"## 2. Mode: {mlabel}", ""]
        ob = mdata["obs_by_n"]
        for qty in ("R_perp", "R_tilde", "Binder", "lambda_pi2", "rel_anisotropy"):
            lines += [f"### `{qty}`", "", "| `g` | `N=16` | `N=20` | `N=24` | `N=28` | `N=32` | `24→32` (`z`) |", "|---:|---|---|---|---|---|---|"]
            for g in ALL_GS:
                gs = f"{g:.2f}"
                row = [gs]
                for n in ALL_NS:
                    ent = ob[str(n)].get(gs, {}).get(qty)
                    if ent is None:
                        row.append("—")
                    elif qty == "rel_anisotropy":
                        row.append(f"{ent['mean']:.2e}")
                    else:
                        row.append(f"{ent['mean']:.5f}±{ent['se']:.5f}")
                e24, e32 = ob["24"].get(gs, {}).get(qty), ob["32"].get(gs, {}).get(qty)
                if e24 and e32:
                    d = e32["mean"] - e24["mean"]
                    sd = math.hypot(e32["se"], e24["se"])
                    row.append(f"{d:+.5f} (`{d/sd:+.2f}σ`)" if sd > 0 else "—")
                else:
                    row.append("—")
                lines.append("| " + " | ".join(row) + " |")
            lines.append("")

        lines += ["### `S0_perp` Curvature `c(g)` (`ln S0 = a - Δ ln(N/24) + c [ln(N/24)]²`)", "", "| `g` | `Δ_lin` | `χ²/dof` | `c_quad` (`z`) |", "|---:|---|---|---|"]
        for g in ALL_GS:
            cv = mdata["s0_curvature"].get(f"{g:.2f}")
            if cv and cv.get("status") != "insufficient_sizes":
                lines.append(f"| {g:.2f} | `{cv['Delta_lin']:.4f}±{cv['Delta_lin_se']:.4f}` | `{cv['chi2_lin']:.2f}/{cv['dof_lin']}` | `{cv['c_quad']:+.4f}±{cv['c_quad_se']:.4f}` (`{cv['c_quad_z']:+.2f}σ`) |")
            else:
                lines.append(f"| {g:.2f} | — | — | — |")

        lines += ["", "### Pairwise Linear Crossings `g_×(N_1 → N_2)`", "", "| Pair | Obs | Bracket | `g_× ± SE` | `z_L → z_R` | Dir |", "|---|---|---|---|---|---|"]
        for pair, by_obs in mdata["crossings"].items():
            for k, lst in by_obs.items():
                for c in lst:
                    lines.append(f"| `{pair}` | `{k}` | `[{c['bracket'][0]:.2f},{c['bracket'][1]:.2f}]` | `{c['gx']:.4f}±{c['se']:.4f}` | `{c['z_left']:+.2f}→{c['z_right']:+.2f}` | `{c['direction']}` |")

    (a.out_dir / "refine_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Wrote {a.out_dir / 'refine_report.json'} and {a.out_dir / 'refine_report.md'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
