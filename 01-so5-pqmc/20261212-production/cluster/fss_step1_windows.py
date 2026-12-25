"""Pure staged-window summaries for the blinded Step 1 thermalization audit.

Intervals are inclusive, measured after the original warmup. Stage k stores
1..k. Chain ordering must already have been checked by the caller's provenance
audit. Structure-factor windows use the original exact-dyadic accumulators.
Energy numerators reconstruct weight * stored chain energy exactly as dyadics;
the stored energy mean itself has already been rounded to binary64.
"""
from __future__ import annotations

import math
import numpy as np

from cluster.analyze_fss_phase_a import (
    _extract_exact, _subtract_exact, jackknife_from_exact,
    _means_from_totals, _obs_extended,
)
from cluster.analyze_fss_phase_a2 import estimate_tau_exp_from_r1
from so5_sphere_qmc._xfloat import xf_div, xf_from_dyadic, xf_to_float

OBSERVABLES = ("R_perp", "R_tilde", "R_iso", "Binder", "lambda_pi2",
               "S0", "A_rel", "S_curr0", "energy")
WINDOWS = ((801, 2400), (1601, 2400), (801, 4800), (2401, 4800))
SINGLE_EXP_WARNING = (
    "Single-exponential, stationary, continuous-time block-average approximation; "
    "not tau_int. Across-chain heterogeneity and multiple slow modes can bias it. "
    "Bootstrap resamples the same chain indices in every block and observable."
)


def _json_safe(value):
    if isinstance(value, dict):
        return {k: _json_safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_safe(v) for v in value]
    if isinstance(value, np.ndarray):
        return _json_safe(value.tolist())
    if isinstance(value, (float, np.floating)):
        return float(value) if math.isfinite(value) else None
    if isinstance(value, np.integer):
        return int(value)
    return value


def _ratio(a, ae, b, be):
    return xf_to_float(xf_div(xf_from_dyadic(int(a), int(ae)),
                              xf_from_dyadic(int(b), int(be))))


def _energy_exact(raw, exact):
    wi, we = exact[:2]
    values = raw.get("energy_chain_means")
    if values is None:
        raise ValueError("missing energy_chain_means")
    if np.asarray(values).shape != (len(wi),):
        raise ValueError("energy_chain_means must have one scalar per chain")
    if not all(math.isfinite(float(v)) for v in values):
        raise ValueError("nonfinite energy_chain_means")
    pairs = [float(v).as_integer_ratio() for v in values]
    exps = [we - (den.bit_length() - 1) for _, den in pairs]
    ee = min(exps)
    return [w * num << (e - ee) for w, (num, _), e in zip(wi, pairs, exps)], ee


def _se(loo):
    c = len(loo)
    return math.sqrt((c-1)/c * float(np.sum((loo-np.mean(loo))**2)))


def summarize_window(raw_by_stage, n, start, end):
    """Return internal exact sums, pooled estimates and delete-one replicates.

    Unavailable interval endpoints raise ValueError; missing energy only marks
    that observable unavailable, leaving exact structure factors usable.
    """
    raw_by_stage = {int(k): v for k, v in raw_by_stage.items()}
    if start < 1 or end < start:
        raise ValueError("invalid inclusive interval")
    required = [end] + ([start-1] if start > 1 else [])
    missing = [k for k in required if k not in raw_by_stage]
    if missing:
        raise ValueError("missing cumulative stages: " + str(missing))
    hi = raw_by_stage[end]
    exact_hi = _extract_exact(hi)
    exact = exact_hi if start == 1 else _subtract_exact(raw_by_stage[start-1], hi)
    obs, loo = jackknife_from_exact(*exact, n)
    obs["A_rel"] = dict(obs["rel_anisotropy"])
    loo["A_rel"] = loo["rel_anisotropy"].copy()
    energy_totals = None
    try:
        ei, ee = _energy_exact(hi, exact_hi)
        if start > 1:
            low = raw_by_stage[start-1]
            e0, ee0 = _energy_exact(low, _extract_exact(low))
            if len(e0) != len(ei):
                raise ValueError("energy chain counts differ")
            common = min(ee, ee0)
            ei = [(b << (ee-common)) - (a << (ee0-common)) for a, b in zip(e0, ei)]
            ee = common
        wi, we = exact[:2]
        esum, wsum = sum(ei), sum(wi)
        loo["energy"] = np.array([_ratio(esum-e, ee, wsum-w, we) for e, w in zip(ei, wi)])
        obs["energy"] = {"mean": _ratio(esum, ee, wsum, we), "se": _se(loo["energy"])}
        energy_totals = (ei, ee)
    except (ValueError, TypeError, OverflowError) as exc:
        obs["energy"] = {"available": False, "reason": str(exc), "mean": None, "se": None}
    for key, values in loo.items():
        finite = bool(math.isfinite(obs[key]["mean"]) and math.isfinite(obs[key]["se"])
                      and np.isfinite(values).all())
        obs[key].update(available=finite, loo_mean=float(np.mean(values)),
                        jackknife_bias_corrected_mean=float(len(values)*obs[key]["mean"] -
                                                           (len(values)-1)*np.mean(values)))
        if not finite:
            obs[key]["reason"] = "nonfinite pooled or delete-one estimate"
    return {"window": f"{start}..{end}", "start": start, "end": end,
            "n_chains": len(exact[0]), "exact": exact, "obs": obs,
            "loo": loo, "energy_totals": energy_totals}


def paired_window_diagnostics(a, b):
    """Paired whole-chain delete-one uncertainty of a minus b, all observables."""
    if a["n_chains"] != b["n_chains"]:
        raise ValueError("paired windows require identical chain counts and order")
    out = {}
    for key in OBSERVABLES:
        if key not in a["loo"] or key not in b["loo"]:
            out[key] = {"available": False, "reason": "observable unavailable in a paired window"}
            continue
        la, lb = a["loo"][key], b["loo"][key]
        diff = a["obs"][key]["mean"] - b["obs"][key]["mean"]
        sd = _se(la-lb)
        finite = math.isfinite(diff) and math.isfinite(sd)
        out[key] = {"available": finite, "a": a["obs"][key]["mean"],
                    "b": b["obs"][key]["mean"], "diff": diff,
                    "loo_diff_mean": float(np.mean(la-lb)), "se_diff_paired": sd,
                    "z_paired": diff/sd if finite and sd > 0 else None,
                    "z_available": finite and sd > 0}
        if not finite or sd == 0:
            out[key]["reason"] = "nonfinite estimate" if not finite else "zero paired standard error"
    out["rel_anisotropy"] = dict(out["A_rel"])
    return {"available": True, "label": f"[{a['window']}] - [{b['window']}]",
            "a_window": a["window"], "b_window": b["window"], "observables": out}


def _chain_observables(window, n):
    wi, we, yi, ye, width = window["exact"]
    rows = [_obs_extended(_means_from_totals(w, we, y, ye, width), n) for w, y in zip(wi, yi)]
    out = {key: np.asarray([r["rel_anisotropy" if key == "A_rel" else key] for r in rows])
           for key in OBSERVABLES if key != "energy"}
    if window["energy_totals"] is not None:
        ei, ee = window["energy_totals"]
        out["energy"] = np.asarray([_ratio(e, ee, w, we) for e, w in zip(ei, wi)])
    return out


def _correlation(a, b):
    good = np.isfinite(a) & np.isfinite(b)
    x, y = a[good], b[good]
    if len(x) < 3 or np.ptp(x) == 0 or np.ptp(y) == 0:
        return None, int(len(x))
    return float(np.corrcoef(x, y)[0, 1]), int(len(x))


def tau_from_blocks(blocks, n, bootstrap=1000, seed=0):
    """Bootstrap late lag-one correlations using synchronized chain indices.

    Only genuinely adjacent 800-sweep windows contribute. Late pairs exclude
    the initial block 1..800; no fallback silently reintroduces that block.
    CI transforms the unconditional r1 percentile interval. A nonpositive
    endpoint is reported as an unavailable tau bound, never discarded to
    create a conditional positive-correlation interval.
    """
    if bootstrap < 0:
        raise ValueError("bootstrap must be nonnegative")
    blocks = sorted(blocks, key=lambda b: b["start"])
    pairs = [(i, i+1) for i in range(len(blocks)-1)
             if blocks[i]["end"]-blocks[i]["start"] == 799
             and blocks[i+1]["end"]-blocks[i+1]["start"] == 799
             and blocks[i]["end"]+1 == blocks[i+1]["start"]]
    late = [(i, j) for i, j in pairs if blocks[i]["start"] > 800]
    report = {"available": bool(late), "warning": SINGLE_EXP_WARNING,
              "block_len": 800, "pair_count": len(pairs), "late_pair_count": len(late),
              "bootstrap_requested": bootstrap, "seed": seed, "observables": {}}
    if not late:
        report["reason"] = "no adjacent late 800-sweep block pair"
        return report
    chain_counts = {b["n_chains"] for b in blocks}
    if len(chain_counts) != 1:
        raise ValueError("all blocks must preserve chain count and order")
    c = chain_counts.pop()
    data = [_chain_observables(b, n) for b in blocks]
    draws = np.random.default_rng(seed).integers(0, c, size=(bootstrap, c))
    for key in OBSERVABLES:
        if any(key not in data[i] or key not in data[j] for i, j in late):
            report["observables"][key] = {"available": False, "reason": "observable missing in late blocks"}
            continue
        stats = [_correlation(data[i][key], data[j][key]) for i, j in late]
        correlations = [r for r, _ in stats]
        if any(r is None for r in correlations):
            report["observables"][key] = {"available": False, "reason": "undefined block correlation",
                                           "pair_chain_counts": [count for _, count in stats]}
            continue
        r1 = float(np.mean(correlations))
        boot = []
        for idx in draws:
            vals = [_correlation(data[i][key][idx], data[j][key][idx])[0] for i, j in late]
            if all(v is not None for v in vals):
                boot.append(float(np.mean(vals)))
        ci = np.quantile(boot, [0.025, 0.975]).tolist() if len(boot) >= 2 else None
        tau = estimate_tau_exp_from_r1(r1)
        tau_ci = [estimate_tau_exp_from_r1(v) for v in ci] if ci is not None else None
        report["observables"][key] = {
            "available": True, "r1": r1, "tau_exp": tau,
            "tau_status": "finite" if tau is not None and math.isfinite(tau) else
                          "infinite_boundary" if tau is not None else "outside_positive_model",
            "late_pair_r1": correlations,
            "pair_labels": [[blocks[i]["window"], blocks[j]["window"]] for i, j in late],
            "pair_chain_counts": [count for _, count in stats],
            "r1_ci95": ci, "tau_exp_ci95": tau_ci,
            "tau_ci95_status": ["outside_positive_model" if v is None else
                                 "infinite_boundary" if math.isinf(v) else "finite" for v in tau_ci]
                                if tau_ci is not None else None,
            "bootstrap_valid_r1": len(boot),
            "bootstrap_positive_model": sum(0 < r < 1 for r in boot),
        }
    report["observables"]["rel_anisotropy"] = dict(report["observables"]["A_rel"])
    return _json_safe(report)


def analyze_staged_windows(raw_by_stage, n, bootstrap=1000, seed=0, return_internal=False):
    """Return a JSON-safe report, optionally paired with exact internal arrays."""
    raw = {int(k): v for k, v in raw_by_stage.items()}
    cache = {}

    def get(start, end):
        key = f"{start}..{end}"
        if key not in cache:
            cache[key] = summarize_window(raw, n, start, end)
        return cache[key]

    report = {"available_stages": sorted(raw), "windows": {}, "diagnostics": {},
              "energy_method": "exact dyadic weight times rounded energy_chain_means; subtract cumulative numerators"}
    for start, end in WINDOWS:
        key = f"{start}..{end}"
        try:
            w = get(start, end)
            report["windows"][key] = {"available": True, "window": key,
                                        "n_chains": w["n_chains"], "obs": w["obs"]}
        except ValueError as exc:
            report["windows"][key] = {"available": False, "reason": str(exc)}
    hi = max(raw, default=0)
    comparisons = {"half_z": ((2401, 4800), (1, 2400)),
                   "tail_block_z": ((hi-799, hi), (hi-1599, hi-800)),
                   "matched_block_z": ((1601, 2400), (801, 1600))}
    for name, (a, b) in comparisons.items():
        try:
            report["diagnostics"][name] = paired_window_diagnostics(get(*a), get(*b))
        except ValueError as exc:
            report["diagnostics"][name] = {"available": False, "reason": str(exc),
                                            "a_window": f"{a[0]}..{a[1]}", "b_window": f"{b[0]}..{b[1]}"}
    blocks, missing = [], []
    for end in range(800, hi+1, 800):
        try:
            blocks.append(get(end-799, end))
        except ValueError as exc:
            missing.append({"window": f"{end-799}..{end}", "reason": str(exc)})
    report["tau"] = tau_from_blocks(blocks, n, bootstrap, seed)
    report["tau"]["unavailable_blocks"] = missing
    report = _json_safe(report)
    return (report, {"windows": cache}) if return_internal else report
