"""Analyze the 32-point long-thermalized core-window FSS matrix (N in {16,20,24,32} x 8 g).

Combines the 28 new core-therm points (g in {0.60,0.72,0.82,0.90,0.96,1.04,1.30})
with the 4 completed thermalized g = 1.15 runs (Phase A2 N=16,20,24 + Phase A ctrl4 N=32).

Evaluates BOTH:
  - full    : [1..2400] (and [1..3200] for ctrl4) after wu=1000/1500
  - post800 : [801..2400] (and [801..3200] for ctrl4) via exact dyadic subtraction

Reports:
  1. Full 4x8 tables for R_perp, R_tilde, Binder, lambda_pi2, S0_perp, A_rel, stationarity z, tau_exp
  2. Exact pairwise crossings g_x(N1, N2) with SEs for R_perp, R_tilde, Binder, lambda_pi2
  3. Effective dimension Delta_phi^eff(N1->N2; g) & log-quadratic curvature c(g)
  4. Full fss_g_cal_analysis.analyze_calibration across thr in {0.01, 0.03} x n_min in {16, 20}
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
    _diff_summary,
    _extract_exact,
    _paired_diff_summary,
    _subtract_exact,
    jackknife_from_exact,
)
from cluster.analyze_fss_phase_a2 import _chain_rperp_s0, estimate_tau_exp_from_r1
from so5_sphere_qmc._xfloat import xf_div, xf_from_dyadic, xf_to_float

ALL_NS = (16, 20, 24, 32)
ALL_GS = (0.60, 0.72, 0.82, 0.90, 0.96, 1.04, 1.15, 1.30)


def _synthetic_result_from_exact(template: dict, ex, label_suffix: str) -> dict:
    """Build a valid fss_g_cal_analysis result row from exact subtracted dyadic sums."""
    wi, we, yi, ye, width = ex
    c = len(wi)
    s_para = np.empty((c, width), dtype=float)
    s_perp = np.empty((c, width), dtype=float)
    s_curr = np.empty((c, width), dtype=float)
    m2 = np.empty(c, dtype=float)
    m5_pow4 = np.empty(c, dtype=float)
    w_max = max(wi)
    weights = [float(v / w_max) for v in wi]
    for i in range(c):
        den = xf_from_dyadic(wi[i], we)
        vals = [xf_to_float(xf_div(xf_from_dyadic(yi[i][k], ye), den)) for k in range(3 * width + 1)]
        s_para[i] = vals[:width]
        s_perp[i] = vals[width : 2 * width]
        s_curr[i] = vals[2 * width : 3 * width]
        m2[i] = vals[0]
        m5_pow4[i] = vals[-1]
    cfg = dict(template.get("provenance", {}).get("task", {}))
    tid = f"{cfg.get('task_id', template.get('task_id', 'row'))}_{label_suffix}"
    cfg["task_id"] = tid
    return {
        "task_id": tid,
        "status": "completed",
        "provenance": {"task": cfg},
        "fss_chain_means": {
            "s_para": s_para.tolist(),
            "s_perp": s_perp.tolist(),
            "s_curr": s_curr.tolist(),
            "m2": m2.tolist(),
            "m5_pow4": m5_pow4.tolist(),
            "weights": weights,
            "exact_dyadic": {
                "weight_terms": [int(v) for v in wi],
                "weight_exponent": int(we),
                "wy_terms": [[int(x) for x in row] for row in yi],
                "wy_exponent": int(ye),
            },
        },
    }


def _find_crossings(gs: list, obs_n1: dict, obs_n2: dict, key: str) -> list:
    """Linearly interpolate sign changes in O(N2, g) - O(N1, g) with propagated SEs."""
    common = [g for g in gs if g in obs_n1 and g in obs_n2]
    found = []
    for g1, g2 in zip(common[:-1], common[1:]):
        o1_a, o1_b = obs_n1[g1][key], obs_n1[g2][key]
        o2_a, o2_b = obs_n2[g1][key], obs_n2[g2][key]
        d1 = o2_a["mean"] - o1_a["mean"]
        s1 = math.hypot(o2_a["se"], o1_a["se"])
        d2 = o2_b["mean"] - o1_b["mean"]
        s2 = math.hypot(o2_b["se"], o1_b["se"])
        if not all(math.isfinite(x) for x in (d1, s1, d2, s2)):
            continue
        if d1 * d2 < 0.0:
            denom = d1 - d2
            t = d1 / denom
            gx = g1 + t * (g2 - g1)
            # Propagate d1, d2 errors to gx = g1 + (g2-g1)*d1/(d1-d2)
            dg_dd1 = (g2 - g1) * (-d2) / (denom ** 2)
            dg_dd2 = (g2 - g1) * d1 / (denom ** 2)
            se_gx = math.hypot(dg_dd1 * s1, dg_dd2 * s2)
            found.append({
                "bracket": [g1, g2],
                "gx": float(gx),
                "se": float(se_gx),
                "z_left": float(d1 / s1) if s1 > 0 else float("nan"),
                "z_right": float(d2 / s2) if s2 > 0 else float("nan"),
                "direction": "+to-" if d1 > 0 else "-to+",
            })
    return found


def _fit_s0_curvature(ns: list, s0_means: list, s0_ses: list) -> dict:
    """Weighted fit of ln S0 = a - Delta * x + c * x^2 with x = ln(N / 24)."""
    if len(ns) < 3:
        return {"status": "insufficient_sizes"}
    x = np.array([math.log(n / 24.0) for n in ns], dtype=float)
    y = np.array([math.log(m) for m in s0_means], dtype=float)
    sy = np.array([s / m for m, s in zip(s0_means, s0_ses)], dtype=float)
    w = 1.0 / (sy ** 2)
    # Linear fit
    X1 = np.column_stack([np.ones_like(x), -x])
    cov1 = np.linalg.inv((X1.T * w) @ X1)
    p1 = cov1 @ ((X1.T * w) @ y)
    r1 = (y - X1 @ p1) / sy
    chi2_lin = float(np.sum(r1 ** 2))
    # Quadratic fit
    X2 = np.column_stack([np.ones_like(x), -x, x ** 2])
    cov2 = np.linalg.inv((X2.T * w) @ X2)
    p2 = cov2 @ ((X2.T * w) @ y)
    r2 = (y - X2 @ p2) / sy
    chi2_quad = float(np.sum(r2 ** 2))
    c_val = float(p2[2])
    c_se = float(math.sqrt(cov2[2, 2]))
    return {
        "n_sizes": len(ns),
        "Delta_lin": float(p1[1]),
        "Delta_lin_se": float(math.sqrt(cov1[1, 1])),
        "chi2_lin": chi2_lin,
        "dof_lin": len(ns) - 2,
        "Delta_quad_at_24": float(p2[1]),
        "Delta_quad_se": float(math.sqrt(cov2[1, 1])),
        "c_quad": c_val,
        "c_quad_se": c_se,
        "c_quad_z": float(c_val / c_se) if c_se > 0 else float("nan"),
        "chi2_quad": chi2_quad,
        "dof_quad": len(ns) - 3,
    }


def _load_point_bundle(core_dir: Path, pa_dir: Path, pa2_dir: Path, n: int, g: float):
    if abs(g - 1.15) < 1e-9:
        if n == 32:
            d = pa_dir
            pref = "ctrl4_N32_g1.15_long_therm"
            stages = [800, 1600, 2400, 3200]
        else:
            d = pa2_dir
            pref = f"a2_N{n}_g1.15_long_therm"
            stages = [800, 1600, 2400]
    else:
        d = core_dir
        pref = f"ct_N{n:02d}_g{g:.2f}_strang4_dt0.04"
        stages = [800, 1600, 2400]

    raw_by_st = {}
    for st in stages:
        p = d / f"{pref}_cum{st:04d}.json"
        if p.exists():
            raw_by_st[st] = json.loads(p.read_text(encoding="utf-8"))
    if not raw_by_st:
        return None
    avail = sorted(raw_by_st.keys())
    hi = avail[-1]
    full_raw = raw_by_st[hi]
    full_ex = _extract_exact(full_raw)
    full_obs, _ = jackknife_from_exact(*full_ex, n)

    post_raw = None
    post_obs = None
    if 800 in raw_by_st and hi > 800:
        post_ex = _subtract_exact(raw_by_st[800], raw_by_st[hi])
        post_obs, _ = jackknife_from_exact(*post_ex, n)
        post_raw = _synthetic_result_from_exact(full_raw, post_ex, f"post800_{hi}")

    # Tail stationarity & late lag-1 correlation
    tail_z = float("nan")
    tau_est = None
    if len(avail) >= 2:
        seg_ex = []
        prev = None
        for st in avail:
            cur = raw_by_st[st]
            seg_ex.append(_extract_exact(cur) if prev is None else _subtract_exact(prev, cur))
            prev = cur
        oa, la = jackknife_from_exact(*seg_ex[-1], n)
        ob, lb = jackknife_from_exact(*seg_ex[-2], n)
        pd = _paired_diff_summary(oa, la, ob, lb)
        tail_z = float(pd["R_perp"]["z_paired"])
        rps = [_chain_rperp_s0(e)[0] for e in seg_ex]
        r1s = [float(np.corrcoef(rps[i], rps[i + 1])[0, 1]) for i in range(len(rps) - 1)]
        late_r1 = float(np.mean(r1s[1:] if len(r1s) >= 2 else r1s))
        tau_est = estimate_tau_exp_from_r1(late_r1, 800)

    return {
        "n": n,
        "g": g,
        "available_stages": avail,
        "full_raw": full_raw,
        "full_obs": full_obs,
        "post_raw": post_raw,
        "post_obs": post_obs,
        "tail_R_perp_z": tail_z,
        "tau_exp_est": tau_est,
    }


def _summarize_calibration(rows: list, out_dir: Path, tag: str, bootstrap: int) -> dict:
    out = {}
    for thr in (0.01, 0.03):
        for n_min in (16, 20):
            key = f"thr{int(round(thr * 100)):02d}_nmin{n_min}"
            try:
                rep = fa.analyze_calibration(
                    rows, bootstrap=bootstrap, anisotropy_threshold=thr, collapse_n_min=n_min
                )
                (out_dir / f"frozen_{tag}_{key}.json").write_text(json.dumps(rep, indent=2), encoding="utf-8")
                summ = rep.get("summary", {})
                fams = {}
                for fname, fdata in rep.get("families", {}).items():
                    fit = fdata.get("collapse", {}) if isinstance(fdata, dict) else {}
                    fams[fname] = {
                        "status": fdata.get("status"),
                        "gc": fdata.get("gc"),
                        "gc_se": fdata.get("gc_se"),
                        "invnu": fdata.get("invnu"),
                        "DeltaS": fdata.get("DeltaS"),
                        "chi2_pen": fit.get("chi2_penalized"),
                        "dof": fit.get("dof"),
                    }
                out[key] = {
                    "status": summ.get("status"),
                    "gc": summ.get("gc"),
                    "gc_se": summ.get("gc_se"),
                    "invnu": summ.get("invnu"),
                    "DeltaPhi": summ.get("DeltaPhi"),
                    "DeltaS": summ.get("DeltaS"),
                    "n_valid_points": sum(1 for pt in rep.get("points", []) if pt.get("projection_valid")),
                    "n_total_points": len(rep.get("points", [])),
                    "families": fams,
                }
            except Exception as exc:
                out[key] = {"status": "error", "error": str(exc)}
    return out


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--core-dir", type=Path, required=True)
    p.add_argument("--phase-a-dir", type=Path, required=True)
    p.add_argument("--phase-a2-dir", type=Path, required=True)
    p.add_argument("--out-dir", type=Path, required=True)
    p.add_argument("--bootstrap", type=int, default=200)
    a = p.parse_args(argv)
    a.out_dir.mkdir(parents=True, exist_ok=True)

    bundles = {}
    missing = []
    for n in ALL_NS:
        for g in ALL_GS:
            b = _load_point_bundle(a.core_dir, a.phase_a_dir, a.phase_a2_dir, n, g)
            if b is None:
                missing.append(f"N{n:02d}_g{g:.2f}")
            else:
                bundles[(n, g)] = b

    full_rows = [b["full_raw"] for b in bundles.values()]
    post_rows = [b["post_raw"] for b in bundles.values() if b["post_raw"] is not None]

    cal_full = _summarize_calibration(full_rows, a.out_dir, "full", a.bootstrap) if len(full_rows) >= 6 else {}
    cal_post = _summarize_calibration(post_rows, a.out_dir, "post800", a.bootstrap) if len(post_rows) >= 6 else {}

    def build_mode_analysis(use_post: bool) -> dict:
        obs_by_n = {n: {} for n in ALL_NS}
        for (n, g), b in bundles.items():
            o = b["post_obs"] if (use_post and b["post_obs"] is not None) else (None if use_post else b["full_obs"])
            if o is not None:
                obs_by_n[n][g] = o

        crossings = {}
        for pair in ((16, 20), (20, 24), (24, 32), (16, 24), (16, 32)):
            pstr = f"{pair[0]}->{pair[1]}"
            crossings[pstr] = {
                k: _find_crossings(list(ALL_GS), obs_by_n[pair[0]], obs_by_n[pair[1]], k)
                for k in ("R_perp", "R_tilde", "Binder", "lambda_pi2")
            }

        curv = {}
        for g in ALL_GS:
            ns_g = [n for n in ALL_NS if g in obs_by_n[n]]
            if len(ns_g) >= 3:
                curv[f"{g:.2f}"] = _fit_s0_curvature(
                    ns_g,
                    [obs_by_n[n][g]["S0"]["mean"] for n in ns_g],
                    [obs_by_n[n][g]["S0"]["se"] for n in ns_g],
                )
        return {"obs_by_n": {str(n): {f"{g:.2f}": v for g, v in d.items()} for n, d in obs_by_n.items()},
                "crossings": crossings, "s0_curvature": curv}

    mode_full = build_mode_analysis(False)
    mode_post = build_mode_analysis(True)

    summary = {
        "schema": 1,
        "campaign": "core_therm_n16_32",
        "completed_points": len(bundles),
        "expected_points": len(ALL_NS) * len(ALL_GS),
        "missing_points": missing,
        "diagnostics": {
            f"N{n:02d}_g{g:.2f}": {
                "stages": b["available_stages"],
                "tail_R_perp_z": b["tail_R_perp_z"],
                "tau_exp_est": b["tau_exp_est"],
            }
            for (n, g), b in sorted(bundles.items())
        },
        "full": {**mode_full, "calibration": cal_full},
        "post800": {**mode_post, "calibration": cal_post},
    }
    (a.out_dir / "core_therm_report.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    # Readable Markdown summary
    lines = [
        "# Core-Window Long-Thermalization FSS Report (`N ∈ {16, 20, 24, 32}`, `g ∈ [0.60, 1.30]`)",
        "",
        f"- Completed matrix points: **{len(bundles)} / {len(ALL_NS) * len(ALL_GS)}**",
        f"- Missing points: `{missing}`",
        "",
    ]

    for mode_name, mode_data, cal_data in (
        ("post800 (`[801..2400]` / `[801..3200]`, conservative burn-in)", mode_post, cal_post),
        ("full (`[1..2400]` / `[1..3200]`)", mode_full, cal_full),
    ):
        lines += [f"## Mode: {mode_name}", ""]
        ob = mode_data["obs_by_n"]
        for qty in ("R_perp", "Binder", "lambda_pi2", "rel_anisotropy"):
            lines.append(f"### `{qty}`")
            lines.append("")
            lines.append("| `g` | `N=16` | `N=20` | `N=24` | `N=32` | `24→32` (`z`) |")
            lines.append("|---:|---|---|---|---|---|")
            for g in ALL_GS:
                gs = f"{g:.2f}"
                row = [gs]
                for n in ALL_NS:
                    ent = ob[str(n)].get(gs, {}).get(qty)
                    if ent is None:
                        row.append("—")
                    elif qty == "rel_anisotropy":
                        row.append(f"{ent['mean']:.3e}")
                    else:
                        row.append(f"{ent['mean']:.5f}±{ent['se']:.5f}")
                e24 = ob["24"].get(gs, {}).get(qty)
                e32 = ob["32"].get(gs, {}).get(qty)
                if e24 and e32:
                    d = e32["mean"] - e24["mean"]
                    sd = math.hypot(e32["se"], e24["se"])
                    z = d / sd if sd > 0 else float("nan")
                    row.append(f"{d:+.5f} (`{z:+.2f}σ`)")
                else:
                    row.append("—")
                lines.append("| " + " | ".join(row) + " |")
            lines.append("")

        lines += ["### Pairwise Crossings `g_×(N_1 → N_2)`", ""]
        lines.append("| Pair | Observable | Bracket | `g_×` ± SE | `z_left` → `z_right` | Dir |")
        lines.append("|---|---|---|---|---|---|")
        any_x = False
        for pair, by_obs in mode_data["crossings"].items():
            for k, lst in by_obs.items():
                for c in lst:
                    any_x = True
                    lines.append(
                        f"| `{pair}` | `{k}` | `[{c['bracket'][0]:.2f}, {c['bracket'][1]:.2f}]` | "
                        f"`{c['gx']:.4f}±{c['se']:.4f}` | `{c['z_left']:+.2f}σ → {c['z_right']:+.2f}σ` | `{c['direction']}` |"
                    )
        if not any_x:
            lines.append("| (none) | — | — | — | — | — |")
        lines.append("")

        lines += ["### `S0_perp` Power-Law & Log-Quadratic Curvature `c(g)` (`ln S0 = a - Δ ln(N/24) + c [ln(N/24)]²`)", ""]
        lines.append("| `g` | `Δ_lin` | `χ²_lin / dof` | `c_quad` (`z`) |")
        lines.append("|---:|---|---|---|")
        for g in ALL_GS:
            cv = mode_data["s0_curvature"].get(f"{g:.2f}")
            if not cv or cv.get("status") == "insufficient_sizes":
                lines.append(f"| {g:.2f} | — | — | — |")
            else:
                lines.append(
                    f"| {g:.2f} | `{cv['Delta_lin']:.4f}±{cv['Delta_lin_se']:.4f}` | "
                    f"`{cv['chi2_lin']:.2f}/{cv['dof_lin']}` | "
                    f"`{cv['c_quad']:+.4f}±{cv['c_quad_se']:.4f}` (`{cv['c_quad_z']:+.2f}σ`) |"
                )
        lines.append("")

        lines += ["### `analyze_calibration` Summary", ""]
        lines.append("| Setting | Valid | Status | `g_c` | `1/ν` | `Δ_φ` | `Δ_S` |")
        lines.append("|---|---:|---|---|---|---|---|")
        for key, info in cal_data.items():
            if info.get("status") == "error":
                lines.append(f"| `{key}` | — | ERROR: {info.get('error')} | — | — | — | — |")
            else:
                gc_s = f"{info['gc']:.4f}±{info['gc_se']:.4f}" if info.get("gc") is not None else "None"
                iv_s = f"{info['invnu']:.3f}" if info.get("invnu") is not None else "—"
                dp_s = f"{info['DeltaPhi']:.4f}" if info.get("DeltaPhi") is not None else "—"
                ds_s = f"{info['DeltaS']:.3f}" if info.get("DeltaS") is not None else "—"
                lines.append(
                    f"| `{key}` | {info.get('n_valid_points')}/{info.get('n_total_points')} | "
                    f"`{info.get('status')}` | {gc_s} | {iv_s} | {dp_s} | {ds_s} |"
                )
        lines.append("")

    (a.out_dir / "core_therm_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Wrote {a.out_dir / 'core_therm_report.json'} and {a.out_dir / 'core_therm_report.md'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
