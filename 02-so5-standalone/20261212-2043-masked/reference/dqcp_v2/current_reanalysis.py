"""Reanalyse current correlators from weighted chain sums without rerunning Monte Carlo."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path, PureWindowsPath

import numpy as np

from . import analysis


def _digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(4 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def _curves(numerators, weights):
    total = numerators.sum(axis=0)
    den = weights.sum()
    return total / den, (total - numerators) / (den - weights)[:, None]


def _block_slopes(times, nums, weights, window):
    mask = (times >= window[0] - 1e-10) & (times <= window[1] + 1e-10)
    c, loo = _curves(nums, weights)
    data = np.vstack((c, loo))[:, mask]
    if mask.sum() < 3 or np.any(data <= 0):
        return None
    t = times[mask] - times[mask].mean()
    return -np.log(data) @ t / (t @ t)


def analyze_manifest(path, candidate_window=None):
    doc = json.loads(path.read_text(encoding="utf8"))
    plan = doc["plan"]
    pairs = np.asarray(plan["pairs"], dtype=int)
    dt = float(plan["dt"])
    lag = pairs[:, 1] - pairs[:, 0]
    steps = np.unique(lag)
    times = steps * dt
    result = {"manifest": str(path), "manifest_sha256": _digest(path), "N": plan["N"], "g": plan["g"],
              "dt": dt, "theta": plan["theta"], "planned": len(doc["planned_chain_ids"]),
              "completed": 0, "status": "NO_CHECKPOINTS", "checkpoint_hashes": [],
              "seed": doc.get("seed", doc.get("root_seed")), "task_id": doc.get("task_id")}
    result["sampling"] = {key: doc.get(key) for key in (
        "schema", "point", "arm", "propagator_kind", "sampler", "field_dist", "init_mode", "bridge_weight",
        "bridge_theta0", "bridge_geometry", "collective_step", "source_sha256")}
    weights, nums, ids = [], [], []
    for rec in doc["checkpoint_files"]:
        cp = Path(rec["path"])
        if not cp.is_file():
            cp = path.with_name(path.stem + "_raw") / PureWindowsPath(rec["path"]).name
        digest = _digest(cp)
        if digest != rec["sha256"]:
            raise ValueError(f"SHA-256 mismatch: {cp}")
        with np.load(cp, allow_pickle=False) as z:
            file_ids = z["chain_ids"].tolist()
            if file_ids != rec["chain_ids"] or len(file_ids) != len(set(file_ids)) or set(ids).intersection(file_ids):
                raise ValueError(f"chain identity mismatch: {cp}")
            w = np.stack([z[f"B{i}_weight_numerator"] for i in (1, 2, 3)])
            v = np.stack([z[f"B{i}_channel_current_J"] for i in (1, 2, 3)])
        if (w.shape != (3, len(file_ids)) or v.shape != (3, len(file_ids), len(pairs))
                or not np.isfinite(v).all() or not np.isfinite(w).all() or np.any(w <= 0)):
            raise ValueError(f"invalid current accumulators: {cp}")
        ids.extend(file_ids)
        weights.append(w)
        # Same real, equal-anchor estimator as production, before the ratio of weighted sums.
        nums.append(np.stack([v.real[:, :, lag == ell].mean(axis=2) for ell in steps], axis=2))
        result["checkpoint_hashes"].append(digest)
    if set(ids) != set(doc["completed_chain_ids"]) or not set(ids).issubset(doc["planned_chain_ids"]):
        raise ValueError(f"inconsistent completion record: {path}")
    result["completed"] = len(ids)
    if len(ids) < 3:
        return result
    w = np.concatenate(weights, axis=1)
    v = np.concatenate(nums, axis=1)
    c, loo = _curves(v.sum(axis=0), w.sum(axis=0))
    result.update(status="ANALYZED", taus=times.tolist(), curve=c.tolist(), curve_se=analysis.jackknife(loo)[1].tolist())
    candidates = {}
    if "multiplet_fit_window" in plan:
        candidates["original"] = plan["multiplet_fit_window"]
    if candidate_window is not None:
        candidates["current"] = candidate_window
    elif "current_fit_window" in plan:
        candidates["current"] = plan["current_fit_window"]
    result["fits"] = {}
    for name, window in candidates.items():
        if not (times[0]-1e-10 <= window[0] < window[1] <= times[-1]+1e-10) or sum(
            (times >= window[0]-1e-10) & (times <= window[1]+1e-10)) < 3:
            result["fits"][name] = {"window": list(window), "status": "UNRESOLVED_MISSING_LAGS"}
            continue
        fit = analysis.current_gap_plateau(times, c, loo, window)
        first = _block_slopes(times, v[0], w[0], window)
        last = _block_slopes(times, v[2], w[2], window)
        if first is not None and last is not None:
            delta = last - first
            se = float(analysis.jackknife(delta[1:])[1])
            fit["B3_minus_B1"] = {"difference": float(delta[0]), "se": se,
                                  "consistent": bool(abs(delta[0]) <= 2.5 * se + 1e-12)}
        result["fits"][name] = fit
    return result


def confirm(records, arms):
    """Certification requires independent completed controls on identical physical lag and anchor grids."""
    flags, controls = {}, {}
    main = records.get("main", {})
    for arm in arms:
        r = records.get(arm, {})
        fit = r.get("fits", {}).get("current", {})
        sampler = r.get("sampling", {})
        required = {"schema": "dqcp-v2-current-arm-v1", "arm": arm, "sampler": "slice_pcn",
                    "propagator_kind": "quadrature_strang2", "field_dist": "gaussian", "init_mode": "gaussian"}
        flags[arm + "_sampling"] = (all(sampler.get(k) == value for k, value in required.items())
                                      and bool(sampler.get("source_sha256")))
        flags[arm + "_plateau"] = (r.get("status") == "ANALYZED" and r["completed"] == r["planned"]
            and fit.get("status") == "CONDITIONAL_PASS" and "following_minus_full" in fit.get("comparisons", {})
            and fit.get("B3_minus_B1", {}).get("consistent") is True)
        if arm == "main":
            continue
        m = main.get("fits", {}).get("current", {})
        if m.get("value") is None or fit.get("value") is None:
            flags[arm + "_agreement"] = False
            continue
        mp = json.loads(Path(main["manifest"]).read_text(encoding="utf8"))["plan"]
        ap = json.loads(Path(r["manifest"]).read_text(encoding="utf8"))["plan"]
        def centered(p):
            return np.array(sorted(tuple(row) for row in np.asarray(p["pairs"]) * p["dt"] - p["theta"]/2))
        mc, ac = centered(mp), centered(ap)
        provenance_keys = ("point", "bridge_weight", "bridge_theta0", "bridge_geometry", "collective_step", "source_sha256")
        matched = (all(sampler.get(k) is not None and sampler[k] == main["sampling"].get(k) for k in provenance_keys)
                   and np.allclose(m["window"], fit["window"], rtol=0, atol=1e-10)
                   and mc.shape == ac.shape and np.allclose(mc, ac, rtol=0, atol=1e-10)
                   and r["N"] == main["N"] and r["g"] == main["g"]
                   and (r["task_id"], r["seed"]) != (main["task_id"], main["seed"]))
        if arm == "dt_half":
            matched = matched and np.isclose(r["dt"] * 2, main["dt"]) and np.isclose(r["theta"], main["theta"])
        if arm == "theta_deep":
            matched = matched and np.isclose(r["dt"], main["dt"]) and r["theta"] > main["theta"]
        diff = fit["value"] - m["value"]
        se = float(np.hypot(fit["se"], m["se"]))
        budget = m["relative_budget"] * m["value"]
        bound = abs(diff) + 2*se
        controls[arm] = {"difference": diff, "se": se, "bound": bound, "budget": budget,
                         "matched": bool(matched), "independent_statistical_agreement": abs(diff) <= 2.5*se}
        flags[arm + "_agreement"] = bool(matched and bound <= budget and abs(diff) <= 2.5*se)
    passed = bool(flags) and all(flags.values()) and {"main", "dt_half", "theta_deep"}.issubset(arms)
    return {"status": "PASS_CURRENT_CONTROLS" if passed else "UNRESOLVED_CURRENT_CONTROLS", "flags": flags,
            "controls": controls, "E_J": main["fits"]["current"]["value"] if passed else None,
            "se": main["fits"]["current"]["se"] if passed else None}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--manifests", type=Path, nargs="+", help="archived data, diagnostic only")
    group.add_argument("--campaign-root", type=Path, help="prospective current-only campaign")
    parser.add_argument("--point", help="e.g. N12_g1.0")
    parser.add_argument("--window", nargs=2, type=float, help="archive-only diagnostic physical time window")
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if args.manifests:
        results = {str(p): analyze_manifest(p, args.window) for p in args.manifests}
        out = {"role": "retrospective_diagnostic", "records": results}
    else:
        if not args.point or args.window:
            parser.error("a prospective campaign requires --point and uses its registered window")
        arms = ("main", "dt_half", "theta_deep")
        results = {}
        for arm in arms:
            p = args.campaign_root / "points" / args.point / f"{args.point}_{arm}.json"
            if p.exists():
                try:
                    results[arm] = analyze_manifest(p)
                except (OSError, ValueError, KeyError) as exc:
                    results[arm] = {"status": "INVALID_CHECKPOINT_OR_MANIFEST", "reason": str(exc)}
            else:
                results[arm] = {"status": "MISSING_MANIFEST"}
        out = {"role": "prospective_confirmation", "records": results, "current": confirm(results, arms)}
        main_record = results["main"]
        estimate = main_record.get("fits", {}).get("current", {})
        out["ed_validated_E_J"] = None
        out["benchmark_status"] = "UNRESOLVED"
        if estimate.get("value") is not None and estimate.get("se", 0) > 0:
            from .cluster_stage1_campaign import STAGE1_EXACT_ED
            ref = STAGE1_EXACT_ED.get((main_record["N"], main_record["g"]), {})
            if "E_J" in ref:
                diff = estimate["value"] - ref["E_J"]
                z = diff / estimate["se"]
                out["ed_diagnostic"] = {
                    "E_J": ref["E_J"], "source": ref["source"], "difference": diff, "z": z,
                    "statistically_consistent": abs(z) <= 2.5,
                    "within_five_percent_with_two_se": abs(diff)+2*estimate["se"] <= 0.05*ref["E_J"],
                    "fit_and_controls_passed": out["current"]["status"] == "PASS_CURRENT_CONTROLS",
                }
                ed = out["ed_diagnostic"]
                if ed["statistically_consistent"] and ed["within_five_percent_with_two_se"] and ed["fit_and_controls_passed"]:
                    out["benchmark_status"] = "PASS_CURRENT_ED"
                    out["ed_validated_E_J"] = estimate["value"]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    tmp = args.output.with_suffix(".tmp")
    tmp.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf8")
    tmp.replace(args.output)
    print(f"{args.output} {out.get('current', {}).get('status', out['role'])}", flush=True)
    if any(r.get("status") == "INVALID_CHECKPOINT_OR_MANIFEST" for r in results.values()):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
