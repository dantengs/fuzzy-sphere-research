"""Analyze Phase A controlled systematics runs against fss_production baselines.

Computes exact delete-one-chain jackknife means/SEs (reusing exact_dyadic sums),
control-minus-baseline differences and z-scores, Theta-2x N=32->48 jump comparison,
bit-exact cumulative dyadic segment subtraction (quarters & halves) for ctrl4,
and chain-distribution KS / variance checks for ctrl5 (workers=96 vs 256).
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys
import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from cluster import fss_g_cal_analysis as fa
from cluster.run_cpp_fss_phase_a import build_phase_a_specs
from so5_sphere_qmc._xfloat import xf_div, xf_from_dyadic, xf_to_float

OBS_KEYS = (
    "R_perp",
    "R_iso",
    "R_tilde",
    "Binder",
    "U4_single",
    "lambda_pi2",
    "lambda_2pi3",
    "S0",
    "S0_para",
    "S_curr0",
    "rel_anisotropy",
    "DeltaJ",
)


def _means_from_totals(w_int: int, we: int, y_row, ye: int, width: int) -> dict:
    denom = xf_from_dyadic(int(w_int), int(we))
    vals = np.array(
        [xf_to_float(xf_div(xf_from_dyadic(int(v), int(ye)), denom)) for v in y_row],
        dtype=float,
    )
    return {
        "s_para": vals[:width],
        "s_perp": vals[width : 2 * width],
        "s_curr": vals[2 * width : 3 * width],
        "m2": float(vals[0]),
        "m5_pow4": float(vals[-1]),
    }


def _obs_extended(means: dict, n: int) -> dict:
    o = fa.observables(means, n)
    o["S0_para"] = float(means["s_para"][0])
    o["S_curr0"] = float(means["s_curr"][0])
    return o


def jackknife_from_exact(wi, we: int, yi, ye: int, width: int, n: int) -> dict:
    """Fast O(C) exact-dyadic delete-one-chain jackknife."""
    c = len(wi)
    if c < 2:
        raise ValueError("need >= 2 chains")
    w_tot = 0
    for v in wi:
        w_tot += int(v)
    y_tot = [0] * (3 * width + 1)
    for row in yi:
        for k, v in enumerate(row):
            y_tot[k] += int(v)

    full = _obs_extended(_means_from_totals(w_tot, we, y_tot, ye, width), n)
    loo_vals = {k: np.empty(c, dtype=float) for k in OBS_KEYS}
    for i in range(c):
        wi_loo = w_tot - int(wi[i])
        yi_loo = [y_tot[k] - int(yi[i][k]) for k in range(3 * width + 1)]
        oi = _obs_extended(_means_from_totals(wi_loo, we, yi_loo, ye, width), n)
        for k in OBS_KEYS:
            loo_vals[k][i] = oi[k]

    out = {}
    for k in OBS_KEYS:
        arr = loo_vals[k]
        if np.all(np.isfinite(arr)):
            mu_j = float(np.mean(arr))
            se = float(math.sqrt((c - 1.0) / c * float(np.sum((arr - mu_j) ** 2))))
        else:
            se = float("nan")
        out[k] = {"mean": float(full[k]), "se": se}
    return out, loo_vals


def _extract_exact(result: dict):
    cd = fa.chain_data(result)
    if "exact" not in cd:
        raise ValueError(f"result {result.get('task_id')} missing exact_dyadic")
    wi, we, yi, ye, width = cd["exact"]
    return [int(v) for v in wi], int(we), [[int(x) for x in r] for r in yi], int(ye), int(width)


def _subtract_exact(prev_res: dict, cur_res: dict):
    w0, we0, y0, ye0, width0 = _extract_exact(prev_res)
    w1, we1, y1, ye1, width1 = _extract_exact(cur_res)
    if width0 != width1 or len(w0) != len(w1):
        raise ValueError("incompatible exact_dyadic shapes between cumulative stages")
    we_min = min(we0, we1)
    ye_min = min(ye0, ye1)
    sw0, sw1 = we0 - we_min, we1 - we_min
    sy0, sy1 = ye0 - ye_min, ye1 - ye_min
    dw = [(b << sw1) - (a << sw0) for a, b in zip(w0, w1)]
    if any(v <= 0 for v in dw):
        raise ValueError("non-positive incremental chain weight in cumulative stage subtraction")
    dy = [
        [(int(b) << sy1) - (int(a) << sy0) for a, b in zip(rb, ra)]
        for rb, ra in zip(y0, y1)
    ]
    return dw, we_min, dy, ye_min, width0


def _diff_summary(a: dict, b: dict) -> dict:
    """Return a - b with independent standard error and z-score."""
    out = {}
    for k in OBS_KEYS:
        ma, sa = a[k]["mean"], a[k]["se"]
        mb, sb = b[k]["mean"], b[k]["se"]
        d = ma - mb
        sd = math.hypot(sa, sb) if (math.isfinite(sa) and math.isfinite(sb)) else float("nan")
        z = d / sd if (math.isfinite(sd) and sd > 0) else float("nan")
        out[k] = {"a": ma, "se_a": sa, "b": mb, "se_b": sb, "diff": d, "se_diff": sd, "z": z}
    return out


def _paired_diff_summary(full_a: dict, loo_a: dict, full_b: dict, loo_b: dict) -> dict:
    """Return a - b using whole-chain paired delete-one jackknife (same chains)."""
    out = {}
    for k in OBS_KEYS:
        d = full_a[k]["mean"] - full_b[k]["mean"]
        la, lb = loo_a[k], loo_b[k]
        c = len(la)
        if np.all(np.isfinite(la)) and np.all(np.isfinite(lb)):
            ld = la - lb
            mu = float(np.mean(ld))
            sd = float(math.sqrt((c - 1.0) / c * float(np.sum((ld - mu) ** 2))))
        else:
            sd = float("nan")
        z = d / sd if (math.isfinite(sd) and sd > 0) else float("nan")
        out[k] = {
            "a": full_a[k]["mean"],
            "se_a": full_a[k]["se"],
            "b": full_b[k]["mean"],
            "se_b": full_b[k]["se"],
            "diff": d,
            "se_diff_paired": sd,
            "z_paired": z,
        }
    return out


def _meta_diag(res: dict) -> dict:
    cfg = res.get("provenance", {}).get("task", {})
    return {
        "n": cfg.get("n", res.get("n")),
        "g": cfg.get("g", res.get("g")),
        "dt": cfg.get("dt", res.get("dt")),
        "theta": cfg.get("theta", res.get("theta")),
        "slices": cfg.get("slices", res.get("slices")),
        "warmup": cfg.get("warmup", res.get("warmup")),
        "sweeps": cfg.get("sweeps", res.get("sweeps")),
        "chains": cfg.get("chains", res.get("chains")),
        "workers": cfg.get("workers", res.get("workers")),
        "seed": cfg.get("seed", res.get("seed")),
        "energy": res.get("energy"),
        "energy_se": res.get("energy_se"),
        "tau_int_m2": res.get("tau_int_m2"),
        "tau_int_energy": res.get("tau_int_energy"),
        "acceptance": res.get("acceptance"),
        "reweight_ess_fraction": res.get("reweight_ess_fraction"),
        "wall_seconds": res.get("wall_seconds"),
        "peak_rss_sum_gib": res.get("resources", {}).get("workers_aggregate", {}).get("sum_worker_peak_rss_gib"),
        "hostname": res.get("resources", {}).get("host", {}).get("hostname"),
    }


def _fmt_pm(val: float, se: float, digits: int = 5) -> str:
    if not (math.isfinite(val) and math.isfinite(se)):
        return "nan"
    return f"{val:.{digits}f}±{se:.{digits}f}"


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--base-dir", type=Path, required=True, help="fss_production dir with N32/N48 g=1.15 JSONs")
    p.add_argument("--phase-a-dir", type=Path, required=True, help="Phase A output directory")
    p.add_argument("--out-dir", type=Path, required=True, help="Report output directory")
    a = p.parse_args(argv)

    a.out_dir.mkdir(parents=True, exist_ok=True)
    specs = sorted(build_phase_a_specs(), key=lambda s: s["order"])

    baselines = {}
    for tid in ("N32_g1.15_strang4_dt0.04", "N48_g1.15_strang4_dt0.04"):
        bp = a.base_dir / f"{tid}.json"
        if not bp.exists():
            raise FileNotFoundError(f"missing baseline file: {bp}")
        raw = json.loads(bp.read_text(encoding="utf-8"))
        n, _ = fa.result_config(raw)
        obs, _ = jackknife_from_exact(*_extract_exact(raw), n)
        baselines[tid] = {"raw": raw, "meta": _meta_diag(raw), "obs": obs}

    report = {
        "schema": 1,
        "campaign": "phase_a_systematics_g1.15",
        "baselines": {k: {"meta": v["meta"], "obs": v["obs"]} for k, v in baselines.items()},
        "controls": {},
        "missing_controls": [],
        "jump_32_to_48": {},
        "ctrl4_segments": None,
        "ctrl5_distribution_tests": None,
    }

    loaded_ctrl = {}
    for s in specs:
        tid = s["task_id"]
        cp = a.phase_a_dir / f"{tid}.json"
        if not cp.exists():
            report["missing_controls"].append(tid)
            continue
        raw = json.loads(cp.read_text(encoding="utf-8"))
        n, _ = fa.result_config(raw)
        obs, _ = jackknife_from_exact(*_extract_exact(raw), n)
        meta = _meta_diag(raw)
        base = baselines[s["baseline_task_id"]]
        diff = _diff_summary(obs, base["obs"])
        e_diff = float(raw["energy"] - base["raw"]["energy"])
        e_se = math.hypot(float(raw["energy_se"]), float(base["raw"]["energy_se"]))
        diff["energy"] = {
            "a": float(raw["energy"]),
            "se_a": float(raw["energy_se"]),
            "b": float(base["raw"]["energy"]),
            "se_b": float(base["raw"]["energy_se"]),
            "diff": e_diff,
            "se_diff": e_se,
            "z": e_diff / e_se if e_se > 0 else float("nan"),
        }
        report["controls"][tid] = {
            "order": s["order"],
            "control_knob": s["control_knob"],
            "baseline_task_id": s["baseline_task_id"],
            "meta": meta,
            "obs": obs,
            "minus_baseline": diff,
        }
        loaded_ctrl[tid] = {"raw": raw, "obs": obs}

    # Compare N=32 -> 48 jump at baseline Theta vs Theta x 2
    base_jump = _diff_summary(
        baselines["N48_g1.15_strang4_dt0.04"]["obs"],
        baselines["N32_g1.15_strang4_dt0.04"]["obs"],
    )
    report["jump_32_to_48"]["baseline_theta"] = base_jump
    if "ctrl2_N32_g1.15_theta2x" in loaded_ctrl and "ctrl3_N48_g1.15_theta2x" in loaded_ctrl:
        th2_jump = _diff_summary(
            loaded_ctrl["ctrl3_N48_g1.15_theta2x"]["obs"],
            loaded_ctrl["ctrl2_N32_g1.15_theta2x"]["obs"],
        )
        dd = {}
        for k in OBS_KEYS:
            d = th2_jump[k]["diff"] - base_jump[k]["diff"]
            sd = math.hypot(th2_jump[k]["se_diff"], base_jump[k]["se_diff"])
            dd[k] = {"diff_of_jumps": d, "se": sd, "z": d / sd if sd > 0 else float("nan")}
        report["jump_32_to_48"]["theta2x"] = th2_jump
        report["jump_32_to_48"]["theta2x_minus_baseline_jump"] = dd

    # Exact dyadic segment subtraction for ctrl4
    c4_tid = "ctrl4_N32_g1.15_long_therm"
    stage_nums = [800, 1600, 2400, 3200]
    stage_raw = {}
    for st in stage_nums:
        sp = a.phase_a_dir / f"{c4_tid}_cum{st:04d}.json"
        if sp.exists():
            stage_raw[st] = json.loads(sp.read_text(encoding="utf-8"))
    if stage_raw:
        quarters = {}
        q_exact = []
        avail = sorted(stage_raw.keys())
        prev = None
        prev_st = 0
        for st in avail:
            cur = stage_raw[st]
            if prev is None:
                ex = _extract_exact(cur)
            else:
                ex = _subtract_exact(prev, cur)
            q_exact.append(ex)
            q_obs, _ = jackknife_from_exact(*ex, 32)
            quarters[f"{prev_st + 1}..{st}"] = q_obs
            prev = cur
            prev_st = st

        seg_info = {"available_cumulative_stages": avail, "quarters": quarters}

        if set(stage_nums).issubset(stage_raw.keys()):
            # Verify exact integer conservation: Q1+Q2+Q3+Q4 == cum3200
            wf, wef, yf, yef, widthf = _extract_exact(stage_raw[3200])
            we_min = min([wef] + [e[1] for e in q_exact])
            ye_min = min([yef] + [e[3] for e in q_exact])
            w_sum = [sum(e[0][c] << (e[1] - we_min) for e in q_exact) for c in range(len(wf))]
            w_ref = [wf[c] << (wef - we_min) for c in range(len(wf))]
            y_sum = [
                [sum(e[2][c][k] << (e[3] - ye_min) for e in q_exact) for k in range(3 * widthf + 1)]
                for c in range(len(wf))
            ]
            y_ref = [
                [yf[c][k] << (yef - ye_min) for k in range(3 * widthf + 1)]
                for c in range(len(wf))
            ]
            seg_info["exact_dyadic_sum_verified"] = (w_sum == w_ref and y_sum == y_ref)

            # Split halves H1 [1..1600] vs H2 [1601..3200] with paired whole-chain jackknife
            h1_ex = _extract_exact(stage_raw[1600])
            h2_ex = _subtract_exact(stage_raw[1600], stage_raw[3200])
            h1_obs, h1_loo = jackknife_from_exact(*h1_ex, 32)
            h2_obs, h2_loo = jackknife_from_exact(*h2_ex, 32)
            seg_info["halves"] = {
                "H1_1..1600": h1_obs,
                "H2_1601..3200": h2_obs,
                "H2_minus_H1_paired": _paired_diff_summary(h2_obs, h2_loo, h1_obs, h1_loo),
            }
        report["ctrl4_segments"] = seg_info

    # Chain-level distributional tests for ctrl5 (workers=96 vs 256)
    c5_tid = "ctrl5_N32_g1.15_workers96"
    if c5_tid in loaded_ctrl:
        r_c5 = loaded_ctrl[c5_tid]["raw"]
        r_b = baselines["N32_g1.15_strang4_dt0.04"]["raw"]
        dist = {}
        pairs = {
            "energy": (np.asarray(r_c5["energy_chain_means"], float), np.asarray(r_b["energy_chain_means"], float)),
            "m2": (np.asarray(r_c5["m2_chain_means"], float), np.asarray(r_b["m2_chain_means"], float)),
            "s_perp_0": (
                np.asarray(r_c5["fss_chain_means"]["s_perp"], float)[:, 0],
                np.asarray(r_b["fss_chain_means"]["s_perp"], float)[:, 0],
            ),
            "s_perp_1": (
                np.asarray(r_c5["fss_chain_means"]["s_perp"], float)[:, 1],
                np.asarray(r_b["fss_chain_means"]["s_perp"], float)[:, 1],
            ),
            "m5_pow4": (
                np.asarray(r_c5["fss_chain_means"]["m5_pow4"], float),
                np.asarray(r_b["fss_chain_means"]["m5_pow4"], float),
            ),
        }
        for name, (xa, xb) in pairs.items():
            ks = stats.ks_2samp(xa, xb)
            tt = stats.ttest_ind(xa, xb, equal_var=False)
            lv = stats.levene(xa, xb)
            dist[name] = {
                "mean_w96": float(np.mean(xa)),
                "std_w96": float(np.std(xa, ddof=1)),
                "mean_w256": float(np.mean(xb)),
                "std_w256": float(np.std(xb, ddof=1)),
                "std_ratio_96_over_256": float(np.std(xa, ddof=1) / np.std(xb, ddof=1)),
                "ks_stat": float(ks.statistic),
                "ks_pvalue": float(ks.pvalue),
                "welch_t": float(tt.statistic),
                "welch_pvalue": float(tt.pvalue),
                "levene_stat": float(lv.statistic),
                "levene_pvalue": float(lv.pvalue),
            }
        report["ctrl5_distribution_tests"] = dist

    out_json = a.out_dir / "phase_a_report.json"
    out_json.write_text(json.dumps(report, indent=2), encoding="utf-8")

    # Concise Markdown summary
    lines = [
        "# Phase A Controlled Systematics Report (g = 1.15)",
        "",
        f"- Completed controls: **{len(report['controls'])} / {len(specs)}**",
        f"- Missing controls: `{report['missing_controls']}`",
        "",
        "## 1. Control vs Baseline (exact delete-one-chain jackknife)",
        "",
        "| Task | Knob | `R_perp` (z) | `Binder` (z) | `lambda_pi2` (z) | `S0_perp` (z) | `A_rel` | `E0` (z) | Wall (min) |",
        "|---|---|---|---|---|---|---|---|---:|",
    ]
    for tid, binfo in report["baselines"].items():
        bo, bm = binfo["obs"], binfo["meta"]
        lines.append(
            f"| `{tid}` | baseline (`dt={bm['dt']}, Θ={bm['theta']}, w={bm['workers']}`) | "
            f"{_fmt_pm(bo['R_perp']['mean'], bo['R_perp']['se'])} | "
            f"{_fmt_pm(bo['Binder']['mean'], bo['Binder']['se'])} | "
            f"{_fmt_pm(bo['lambda_pi2']['mean'], bo['lambda_pi2']['se'])} | "
            f"{_fmt_pm(bo['S0']['mean'], bo['S0']['se'])} | "
            f"{bo['rel_anisotropy']['mean']:.3e} | "
            f"{_fmt_pm(bm['energy'], bm['energy_se'], 4)} | "
            f"{(bm['wall_seconds'] or 0)/60:.1f} |"
        )
    for s in specs:
        tid = s["task_id"]
        if tid not in report["controls"]:
            lines.append(f"| `{tid}` | {s['control_knob']} | MISSING | — | — | — | — | — | — |")
            continue
        ci = report["controls"][tid]
        co, cm, cd = ci["obs"], ci["meta"], ci["minus_baseline"]
        lines.append(
            f"| `{tid}` | {ci['control_knob']} | "
            f"{_fmt_pm(co['R_perp']['mean'], co['R_perp']['se'])} (`{cd['R_perp']['z']:+.2f}σ`) | "
            f"{_fmt_pm(co['Binder']['mean'], co['Binder']['se'])} (`{cd['Binder']['z']:+.2f}σ`) | "
            f"{_fmt_pm(co['lambda_pi2']['mean'], co['lambda_pi2']['se'])} (`{cd['lambda_pi2']['z']:+.2f}σ`) | "
            f"{_fmt_pm(co['S0']['mean'], co['S0']['se'])} (`{cd['S0']['z']:+.2f}σ`) | "
            f"{co['rel_anisotropy']['mean']:.3e} | "
            f"{_fmt_pm(cm['energy'], cm['energy_se'], 4)} (`{cd['energy']['z']:+.2f}σ`) | "
            f"{(cm['wall_seconds'] or 0)/60:.1f} |"
        )

    lines += ["", "## 2. `N = 32 → 48` Jump Stability (`g = 1.15`)", ""]
    lines.append("| Observable | Baseline `Θ` (`13.6 → 16.64`) | Doubled `Θ` (`27.2 → 33.28`) | Shift `(Θ×2 − base)` |")
    lines.append("|---|---|---|---|")
    for k in ("R_perp", "R_tilde", "Binder", "lambda_pi2", "S0", "rel_anisotropy"):
        bj = report["jump_32_to_48"]["baseline_theta"][k]
        bstr = f"{bj['diff']:+.5f}±{bj['se_diff']:.5f} (`{bj['z']:+.2f}σ`)"
        if "theta2x" in report["jump_32_to_48"]:
            tj = report["jump_32_to_48"]["theta2x"][k]
            dj = report["jump_32_to_48"]["theta2x_minus_baseline_jump"][k]
            tstr = f"{tj['diff']:+.5f}±{tj['se_diff']:.5f} (`{tj['z']:+.2f}σ`)"
            dstr = f"{dj['diff_of_jumps']:+.5f}±{dj['se']:.5f} (`{dj['z']:+.2f}σ`)"
        else:
            tstr = dstr = "PENDING"
        lines.append(f"| `{k}` | {bstr} | {tstr} | {dstr} |")

    if report["ctrl4_segments"]:
        si = report["ctrl4_segments"]
        lines += [
            "",
            "## 3. `ctrl4` Exact Dyadic Segment History (`warmup=1000`, `sweeps=3200`)",
            "",
            f"- Available cumulative stages: `{si['available_cumulative_stages']}`",
            f"- Exact integer conservation (`Q1+Q2+Q3+Q4 == cum3200`): `{si.get('exact_dyadic_sum_verified')}`",
            "",
            "| Segment | `R_perp` | `Binder` | `lambda_pi2` | `S0_perp` | `A_rel` |",
            "|---|---|---|---|---|---|",
        ]
        for label, qo in si["quarters"].items():
            lines.append(
                f"| `{label}` | {_fmt_pm(qo['R_perp']['mean'], qo['R_perp']['se'])} | "
                f"{_fmt_pm(qo['Binder']['mean'], qo['Binder']['se'])} | "
                f"{_fmt_pm(qo['lambda_pi2']['mean'], qo['lambda_pi2']['se'])} | "
                f"{_fmt_pm(qo['S0']['mean'], qo['S0']['se'])} | "
                f"{qo['rel_anisotropy']['mean']:.3e} |"
            )
        if "halves" in si:
            pd = si["halves"]["H2_minus_H1_paired"]
            lines += ["", "**Split-half paired whole-chain jackknife (`H2 [1601..3200] − H1 [1..1600]`)**:", ""]
            for k in ("R_perp", "Binder", "lambda_pi2", "S0", "rel_anisotropy"):
                pk = pd[k]
                lines.append(
                    f"- `{k}`: `H1 = {pk['b']:.5f}±{pk['se_b']:.5f}`, `H2 = {pk['a']:.5f}±{pk['se_a']:.5f}`, "
                    f"`Δ = {pk['diff']:+.5f}±{pk['se_diff_paired']:.5f}` (**`{pk['z_paired']:+.2f}σ`**)"
                )

    if report["ctrl5_distribution_tests"]:
        lines += [
            "",
            "## 4. `ctrl5` Workers Distribution Test (`workers=96` vs `256`, same seed `83838007`)",
            "",
            "| Chain Qty | `std(96)/std(256)` | Welch `t` (`p`) | KS `D` (`p`) | Levene `p` |",
            "|---|---:|---|---|---:|",
        ]
        for name, dt in report["ctrl5_distribution_tests"].items():
            lines.append(
                f"| `{name}` | {dt['std_ratio_96_over_256']:.4f} | "
                f"{dt['welch_t']:+.3f} (`{dt['welch_pvalue']:.3g}`) | "
                f"{dt['ks_stat']:.4f} (`{dt['ks_pvalue']:.3g}`) | "
                f"{dt['levene_pvalue']:.3g} |"
            )

    out_md = a.out_dir / "phase_a_report.md"
    out_md.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Wrote {out_json} and {out_md}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
