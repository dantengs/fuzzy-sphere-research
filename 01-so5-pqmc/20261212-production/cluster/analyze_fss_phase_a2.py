"""Analyze Phase A2 long-thermalization curve and post-warmup dt / Theta checks.

Combines:
  - fss_production baselines (N = 12, 16, 20, 24, 32, 48 at g = 1.15, wu=250, sw=800)
  - Phase A ctrl4 (N = 32, wu=1000, stages 800/1600/2400/3200)
  - Phase A2 fresh long-thermalization runs (N = 16, 20, 24, 48)
  - Phase A2 checkpoint continuations for ctrl1 (dt=0.02) and ctrl2 (Theta=27.20)
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from cluster.analyze_fss_phase_a import (
    OBS_KEYS,
    _diff_summary,
    _extract_exact,
    _fmt_pm,
    _paired_diff_summary,
    _subtract_exact,
    jackknife_from_exact,
)
from so5_sphere_qmc._xfloat import xf_div, xf_from_dyadic, xf_to_float


def _log_block_r1(log_x: float) -> float:
    """Log of the continuous exponential block-correlation model, x=L/tau."""
    if log_x > 40.0:
        return -math.log(2.0) - log_x - math.log1p(-math.exp(-log_x))
    x = math.exp(log_x)
    if x < 0.01:
        # Divide the denominator by x**2 before taking logs.  The series
        # avoids cancellation in x + expm1(-x), even one ulp below r=1.
        den_minus_one = x * (-1/3 + x * (1/12 + x * (-1/60 + x *
                         (1/360 + x * (-1/2520 + x/20160)))))
        return -x + x*x/12 - x**4/1440 + x**6/90720 - math.log1p(den_minus_one)
    return 2 * math.log(-math.expm1(-x)) - math.log(2.0) - math.log(x + math.expm1(-x))


def _block_r1_model(x: float) -> float:
    """Lag-one correlation of adjacent length-L block averages, x=L/tau.

    The limit at x=0 is 1, and the limit at +infinity is 0. Negative
    or NaN x is outside the model domain and raises ValueError.
    """
    if math.isnan(x) or x < 0:
        raise ValueError("x must be nonnegative")
    if x == 0:
        return 1.0
    if math.isinf(x):
        return 0.0
    return math.exp(_log_block_r1(math.log(x)))


def estimate_tau_exp_from_r1(r1: float, block_len: int = 800):
    """Invert the single-exponential block model, preserving the scalar API.

    Every representable 0 < r1 < 1 has a finite positive solution for
    ordinary block lengths. r1 == 1 returns infinity; nonfinite, nonpositive
    and r1 > 1 inputs return None (not a positive exponential correlation).
    A nonfinite or nonpositive block length raises ValueError. This is a
    model-dependent diagnostic, not an integrated autocorrelation time.
    """
    if not math.isfinite(block_len) or block_len <= 0:
        raise ValueError("block_len must be positive and finite")
    if not math.isfinite(r1) or r1 <= 0 or r1 > 1:
        return None
    if r1 == 1:
        return float("inf")
    target = math.log(r1)
    log_x = brentq(lambda v: _log_block_r1(v) - target, -750.0, 750.0,
                   xtol=1e-12, rtol=4*np.finfo(float).eps)
    log_tau = math.log(block_len) - log_x
    return math.exp(log_tau) if log_tau <= math.log(sys.float_info.max) else float("inf")


def _chain_rperp_s0(ex):
    wi, we, yi, ye, width = ex
    c = len(wi)
    rp = np.empty(c, dtype=float)
    s0 = np.empty(c, dtype=float)
    ar = np.empty(c, dtype=float)
    for i in range(c):
        den = xf_from_dyadic(wi[i], we)
        p0 = xf_to_float(xf_div(xf_from_dyadic(yi[i][0], ye), den))
        t0 = xf_to_float(xf_div(xf_from_dyadic(yi[i][width], ye), den))
        t1 = xf_to_float(xf_div(xf_from_dyadic(yi[i][width + 1], ye), den))
        rp[i] = 1.0 - t1 / t0
        s0[i] = t0
        ar[i] = (p0 - t0) / ((p0 + 4.0 * t0) / 5.0)
    return rp, s0, ar


def _load_staged_segments(directory: Path, prefix: str, stages: list, n: int):
    raw = {}
    for st in stages:
        p = directory / f"{prefix}_cum{st:04d}.json"
        if p.exists():
            raw[st] = json.loads(p.read_text(encoding="utf-8"))
    if not raw:
        return None
    avail = sorted(raw.keys())
    segs = {}
    seg_ex = []
    seg_labels = []
    prev = None
    prev_st = 0
    for st in avail:
        cur = raw[st]
        ex = _extract_exact(cur) if prev is None else _subtract_exact(prev, cur)
        obs, loo = jackknife_from_exact(*ex, n)
        lbl = f"{prev_st + 1}..{st}"
        segs[lbl] = {"obs": obs, "sweeps": st - prev_st}
        seg_ex.append(ex)
        seg_labels.append(lbl)
        prev = cur
        prev_st = st

    # Inter-block lag-1 correlations on equal-length 800-sweep blocks
    lag1 = {}
    if len(seg_ex) >= 2:
        rps = [_chain_rperp_s0(e) for e in seg_ex]
        rp_l1 = [float(np.corrcoef(rps[i][0], rps[i + 1][0])[0, 1]) for i in range(len(rps) - 1)]
        s0_l1 = [float(np.corrcoef(rps[i][1], rps[i + 1][1])[0, 1]) for i in range(len(rps) - 1)]
        ar_l1 = [float(np.corrcoef(rps[i][2], rps[i + 1][2])[0, 1]) for i in range(len(rps) - 1)]
        late_rp = rp_l1[1:] if len(rp_l1) >= 2 else rp_l1
        mean_late_rp = float(np.mean(late_rp))
        lag1 = {
            "pair_labels": [f"({seg_labels[i]},{seg_labels[i+1]})" for i in range(len(rps) - 1)],
            "R_perp_lag1": rp_l1,
            "S0_lag1": s0_l1,
            "A_rel_lag1": ar_l1,
            "tau_exp_est_R_perp_late": estimate_tau_exp_from_r1(mean_late_rp, 800),
        }

    # Cumulative post-first-block window (drop first 800 sweeps as extra burn-in)
    post800 = None
    if 800 in raw and max(avail) > 800:
        hi = max(avail)
        ex_p = _subtract_exact(raw[800], raw[hi])
        obs_p, loo_p = jackknife_from_exact(*ex_p, n)
        post800 = {"window": f"801..{hi}", "obs": obs_p, "loo": loo_p}

    # Full cumulative window
    hi = max(avail)
    full_obs, full_loo = jackknife_from_exact(*_extract_exact(raw[hi]), n)
    tau_hist = {
        str(st): {
            "tau_int_m2": raw[st].get("tau_int_m2"),
            "tau_int_energy": raw[st].get("tau_int_energy"),
            "tuned_step_mean": raw[st].get("tuned_step_mean"),
            "acceptance": raw[st].get("acceptance"),
            "energy": raw[st].get("energy"),
            "energy_se": raw[st].get("energy_se"),
        }
        for st in avail
    }

    # Last two blocks paired diff (stationarity test)
    tail_diff = None
    if len(seg_ex) >= 2:
        oa, la = jackknife_from_exact(*seg_ex[-1], n)
        ob, lb = jackknife_from_exact(*seg_ex[-2], n)
        tail_diff = {
            "label": f"[{seg_labels[-1]}] - [{seg_labels[-2]}]",
            "paired": _paired_diff_summary(oa, la, ob, lb),
        }

    return {
        "available_stages": avail,
        "segments": segs,
        "full": {"window": f"1..{hi}", "obs": full_obs},
        "post800": {"window": post800["window"], "obs": post800["obs"]} if post800 else None,
        "lag1_correlations": lag1,
        "tail_paired_diff": tail_diff,
        "stage_diag": tau_hist,
    }


def _eff_delta(s0_1, se_1, n1, s0_2, se_2, n2):
    lr = math.log(n2 / n1)
    d = -math.log(s0_2 / s0_1) / lr
    se = math.hypot(se_1 / s0_1, se_2 / s0_2) / lr
    return float(d), float(se)


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--base-dir", type=Path, required=True)
    p.add_argument("--phase-a-dir", type=Path, required=True)
    p.add_argument("--phase-a2-dir", type=Path, required=True)
    p.add_argument("--out-dir", type=Path, required=True)
    a = p.parse_args(argv)
    a.out_dir.mkdir(parents=True, exist_ok=True)

    # Load baselines N = 12, 16, 20, 24, 32, 48
    base_obs = {}
    for n in (12, 16, 20, 24, 32, 48):
        bp = a.base_dir / f"N{n}_g1.15_strang4_dt0.04.json"
        if bp.exists():
            raw = json.loads(bp.read_text(encoding="utf-8"))
            obs, _ = jackknife_from_exact(*_extract_exact(raw), n)
            base_obs[n] = obs

    # Load long-thermalization staged runs across N = 16, 20, 24, 32 (ctrl4), 48
    long_specs = [
        (16, a.phase_a2_dir, "a2_N16_g1.15_long_therm", [800, 1600, 2400]),
        (20, a.phase_a2_dir, "a2_N20_g1.15_long_therm", [800, 1600, 2400]),
        (24, a.phase_a2_dir, "a2_N24_g1.15_long_therm", [800, 1600, 2400]),
        (32, a.phase_a_dir, "ctrl4_N32_g1.15_long_therm", [800, 1600, 2400, 3200]),
        (48, a.phase_a2_dir, "a2_N48_g1.15_long_therm", [800, 1600, 2400, 3200]),
    ]
    long_runs = {}
    for n, ddir, pref, sts in long_specs:
        info = _load_staged_segments(ddir, pref, sts, n)
        if info is not None:
            long_runs[n] = info

    # Load ctrl1 (dt=0.02) and ctrl2 (Theta=27.20) continuations
    cont_dt = _load_staged_segments(a.phase_a2_dir, "a2_ctrl1_N32_g1.15_dt0.02_cont", [800, 1600, 2400], 32)
    cont_th = _load_staged_segments(a.phase_a2_dir, "a2_ctrl2_N32_g1.15_theta2x_cont", [800, 1600, 2400], 32)

    # Compare post-warmup dt=0.02 and Theta=27.20 against ctrl4 post800 [801..3200] and full [1..3200]
    post_sys = {}
    if 32 in long_runs and long_runs[32]["post800"] is not None:
        c4_post = long_runs[32]["post800"]["obs"]
        c4_full = long_runs[32]["full"]["obs"]
        for name, cinfo in (("dt0.02_vs_ctrl4", cont_dt), ("theta2x_vs_ctrl4", cont_th)):
            if cinfo and cinfo["post800"] is not None:
                post_sys[name] = {
                    "window_ctrl": cinfo["post800"]["window"],
                    "vs_ctrl4_post800": _diff_summary(cinfo["post800"]["obs"], c4_post),
                    "vs_ctrl4_full": _diff_summary(cinfo["post800"]["obs"], c4_full),
                }

    # Build adjacent-size flow table (preferring post800 [wu+800..] for N>=16, baseline for N=12)
    curve_post = {12: ("base_wu250", base_obs[12])} if 12 in base_obs else {}
    for n in (16, 20, 24, 32, 48):
        if n in long_runs:
            if long_runs[n]["post800"] is not None:
                curve_post[n] = (f"long_{long_runs[n]['post800']['window']}", long_runs[n]["post800"]["obs"])
            else:
                curve_post[n] = (f"long_{long_runs[n]['full']['window']}", long_runs[n]["full"]["obs"])

    adj_flows = []
    ns_sorted = sorted(curve_post.keys())
    for n1, n2 in zip(ns_sorted[:-1], ns_sorted[1:]):
        o1, o2 = curve_post[n1][1], curve_post[n2][1]
        df = _diff_summary(o2, o1)
        dphi, sdphi = _eff_delta(o1["S0"]["mean"], o1["S0"]["se"], n1, o2["S0"]["mean"], o2["S0"]["se"], n2)
        adj_flows.append({
            "pair": f"{n1}->{n2}",
            "R_perp_diff": df["R_perp"],
            "Binder_diff": df["Binder"],
            "lambda_pi2_diff": df["lambda_pi2"],
            "Delta_phi_eff": {"mean": dphi, "se": sdphi},
        })

    report = {
        "schema": 1,
        "campaign": "phase_a2_long_therm_g1.15",
        "baselines": {str(k): v for k, v in base_obs.items()},
        "long_runs": {str(k): v for k, v in long_runs.items()},
        "ctrl1_dt0.02_cont": cont_dt,
        "ctrl2_theta2x_cont": cont_th,
        "post_warmup_systematics_N32": post_sys,
        "adjacent_size_flows_post800": adj_flows,
    }
    (a.out_dir / "phase_a2_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")

    # Markdown report
    lines = [
        "# Phase A2 Long-Thermalization & Post-Warmup Systematics Report (`g = 1.15`)",
        "",
        "## 1. Size Curve at `g = 1.15`: Old `wu=250` vs Long-Thermalized (`post800` drops first 800 sweeps after `wu=1000`)",
        "",
        "| `N` | Source | `R_perp` (`z` vs old) | `Binder` (`z`) | `lambda_pi2` (`z`) | `S0_perp` (`z`) | `A_rel` (`z`) | `τ_exp` est (late `r_1`) |",
        "|---:|---|---|---|---|---|---|---:|",
    ]
    for n in (12, 16, 20, 24, 32, 48):
        bo = base_obs.get(n)
        if bo is not None:
            lines.append(
                f"| {n} | old `wu=250, sw=800` | {_fmt_pm(bo['R_perp']['mean'], bo['R_perp']['se'])} | "
                f"{_fmt_pm(bo['Binder']['mean'], bo['Binder']['se'])} | "
                f"{_fmt_pm(bo['lambda_pi2']['mean'], bo['lambda_pi2']['se'])} | "
                f"{_fmt_pm(bo['S0']['mean'], bo['S0']['se'])} | {bo['rel_anisotropy']['mean']:.3e} | — |"
            )
        if n in long_runs:
            lr = long_runs[n]
            entry = lr["post800"] if lr["post800"] is not None else lr["full"]
            lo = entry["obs"]
            tag = f"**long** `wu=1000` `{entry['window']}`"
            tau_e = lr["lag1_correlations"].get("tau_exp_est_R_perp_late")
            tau_s = f"{tau_e:.0f} sw" if isinstance(tau_e, float) and math.isfinite(tau_e) else ("inf" if tau_e else "≤0")
            if bo is not None:
                df = _diff_summary(lo, bo)
                lines.append(
                    f"| {n} | {tag} | {_fmt_pm(lo['R_perp']['mean'], lo['R_perp']['se'])} (`{df['R_perp']['z']:+.2f}σ`) | "
                    f"{_fmt_pm(lo['Binder']['mean'], lo['Binder']['se'])} (`{df['Binder']['z']:+.2f}σ`) | "
                    f"{_fmt_pm(lo['lambda_pi2']['mean'], lo['lambda_pi2']['se'])} (`{df['lambda_pi2']['z']:+.2f}σ`) | "
                    f"{_fmt_pm(lo['S0']['mean'], lo['S0']['se'])} (`{df['S0']['z']:+.2f}σ`) | "
                    f"{lo['rel_anisotropy']['mean']:.3e} (`{df['rel_anisotropy']['z']:+.2f}σ`) | {tau_s} |"
                )

    lines += ["", "## 2. Adjacent-Size Flow (Thermalized `post800`, `g = 1.15`)", ""]
    lines.append("| Pair | `ΔR_perp` (`z`) | `ΔBinder` (`z`) | `Δlambda_pi2` (`z`) | `Δ_φ^eff` |")
    lines.append("|---|---|---|---|---|")
    for row in adj_flows:
        rp, bi, lm, dp = row["R_perp_diff"], row["Binder_diff"], row["lambda_pi2_diff"], row["Delta_phi_eff"]
        lines.append(
            f"| `{row['pair']}` | `{rp['diff']:+.5f}±{rp['se_diff']:.5f}` (`{rp['z']:+.2f}σ`) | "
            f"`{bi['diff']:+.5f}±{bi['se_diff']:.5f}` (`{bi['z']:+.2f}σ`) | "
            f"`{lm['diff']:+.5f}±{lm['se_diff']:.5f}` (`{lm['z']:+.2f}σ`) | "
            f"`{dp['mean']:.4f}±{dp['se']:.4f}` |"
        )

    lines += ["", "## 3. Clean Post-Thermalization `dt` & `Θ` Systematics at `N = 32, g = 1.15`", ""]
    lines.append("| Control (window after dropping `[1..800]`) | `R_perp` (`z` vs `ctrl4 [801..3200]`) | `Binder` (`z`) | `lambda_pi2` (`z`) | `S0_perp` (`z`) | `A_rel` (`z`) |")
    lines.append("|---|---|---|---|---|---|")
    if 32 in long_runs and long_runs[32]["post800"]:
        co = long_runs[32]["post800"]["obs"]
        lines.append(
            f"| `ctrl4` `dt=0.04, Θ=13.6` (`801..3200`) | {_fmt_pm(co['R_perp']['mean'], co['R_perp']['se'])} | "
            f"{_fmt_pm(co['Binder']['mean'], co['Binder']['se'])} | "
            f"{_fmt_pm(co['lambda_pi2']['mean'], co['lambda_pi2']['se'])} | "
            f"{_fmt_pm(co['S0']['mean'], co['S0']['se'])} | {co['rel_anisotropy']['mean']:.3e} |"
        )
    for label, key, cinfo in (
        ("`ctrl1` `dt=0.02, Θ=13.6`", "dt0.02_vs_ctrl4", cont_dt),
        ("`ctrl2` `dt=0.04, Θ=27.2`", "theta2x_vs_ctrl4", cont_th),
    ):
        if key in post_sys and cinfo and cinfo["post800"]:
            co = cinfo["post800"]["obs"]
            df = post_sys[key]["vs_ctrl4_post800"]
            lines.append(
                f"| {label} (`{cinfo['post800']['window']}`) | "
                f"{_fmt_pm(co['R_perp']['mean'], co['R_perp']['se'])} (`{df['R_perp']['z']:+.2f}σ`) | "
                f"{_fmt_pm(co['Binder']['mean'], co['Binder']['se'])} (`{df['Binder']['z']:+.2f}σ`) | "
                f"{_fmt_pm(co['lambda_pi2']['mean'], co['lambda_pi2']['se'])} (`{df['lambda_pi2']['z']:+.2f}σ`) | "
                f"{_fmt_pm(co['S0']['mean'], co['S0']['se'])} (`{df['S0']['z']:+.2f}σ`) | "
                f"{co['rel_anisotropy']['mean']:.3e} (`{df['rel_anisotropy']['z']:+.2f}σ`) |"
            )
        else:
            lines.append(f"| {label} | PENDING | — | — | — | — |")

    lines += ["", "## 4. Per-Block Segment Histories (`800`-sweep non-overlapping exact dyadic blocks)", ""]
    all_hist = [(f"N={n} long_therm", long_runs[n]) for n in sorted(long_runs.keys())]
    if cont_dt:
        all_hist.append(("N=32 ctrl1 dt=0.02 cont", cont_dt))
    if cont_th:
        all_hist.append(("N=32 ctrl2 theta=27.2 cont", cont_th))
    for title, info in all_hist:
        lines.append(f"### {title} (`stages={info['available_stages']}`)")
        lines.append("")
        lines.append("| Block | `R_perp` | `Binder` | `lambda_pi2` | `S0_perp` | `A_rel` |")
        lines.append("|---|---|---|---|---|---|")
        for lbl, sinfo in info["segments"].items():
            so = sinfo["obs"]
            lines.append(
                f"| `{lbl}` | {_fmt_pm(so['R_perp']['mean'], so['R_perp']['se'])} | "
                f"{_fmt_pm(so['Binder']['mean'], so['Binder']['se'])} | "
                f"{_fmt_pm(so['lambda_pi2']['mean'], so['lambda_pi2']['se'])} | "
                f"{_fmt_pm(so['S0']['mean'], so['S0']['se'])} | {so['rel_anisotropy']['mean']:.3e} |"
            )
        l1 = info["lag1_correlations"]
        if l1:
            rp_s = ", ".join(f"{p}={v:+.3f}" for p, v in zip(l1["pair_labels"], l1["R_perp_lag1"]))
            lines.append(f"- Lag-1 block corr (`R_perp`): {rp_s}; `tau_exp_est_late = {l1['tau_exp_est_R_perp_late']}`")
        td = info["tail_paired_diff"]
        if td:
            trp = td["paired"]["R_perp"]
            lines.append(f"- Tail paired diff `{td['label']}`: `ΔR_perp = {trp['diff']:+.5f}±{trp['se_diff_paired']:.5f}` (`{trp['z_paired']:+.2f}σ`)")
        lines.append("")

    (a.out_dir / "phase_a2_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Wrote {a.out_dir / 'phase_a2_report.json'} and {a.out_dir / 'phase_a2_report.md'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
