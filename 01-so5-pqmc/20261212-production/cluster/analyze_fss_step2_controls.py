"""Data-only Step 2 control audit; no simulation, external exponent or gc fit.

Control contrasts use independent-arm errors. Within-arm temporal contrasts use
paired delete-one errors. A shared baseline is reused in synchronized bootstrap
contrasts, so correlations across control axes are retained.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from cluster.analyze_fss_phase_a import _extract_exact, _subtract_exact, _means_from_totals, _obs_extended
from cluster.fss_step1_windows import (OBSERVABLES, summarize_window,
                                       paired_window_diagnostics, _ratio)

REQUIRED = ("R_perp", "R_tilde", "Binder", "lambda_pi2")
AXES = ("baseline", "dt_half", "theta_long", "init_zeros")
PRIMARY = "801..2400"
SECONDARY = "1601..2400"
BLOCK2 = "801..1600"
POLICY = {"axis_delta_g_budget": {"dt": .003, "theta": .003, "thermal": .003},
          "single_curve_total_budget": .009, "cross_size_total_budget": .01,
          "confidence_z": 2., "projection_bound": .01,
          "required_metrics": list(REQUIRED), "required_sizes": [24, 32],
          "required_couplings": [.96, 1.15],
          "R_tilde_independent_evidence": False,
          "interpretation": "Predeclared control-shift budgets, not convergence or coverage certificates."}


def _safe(value):
    if isinstance(value, dict):
        return {str(k): _safe(v) for k, v in value.items() if not str(k).startswith("_")}
    if isinstance(value, (list, tuple, np.ndarray)):
        return [_safe(v) for v in value]
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    if isinstance(value, (int, np.integer)):
        return int(value)
    if isinstance(value, (float, np.floating)):
        return float(value) if math.isfinite(value) else None
    return value


def _allowed(path):
    path = Path(path).resolve()
    if any(part.lower() in ("tcc_reference", "cpp_cpu", "so5_sphere_qmc") for part in path.parts):
        raise ValueError("prohibited reference/source-tree path")
    return path


def _read(path):
    content = _allowed(path).read_bytes()
    return json.loads(content), hashlib.sha256(content).hexdigest()


def _valid_stat(stat):
    return (isinstance(stat, dict) and stat.get("available", True) and
            all(isinstance(stat.get(k), (int, float, np.number)) and
                math.isfinite(float(stat[k])) for k in ("mean", "se")) and stat["se"] >= 0)


def independent_difference(a, b):
    """Independent arm/size a-b; identical row ordering does not create pairing."""
    if not _valid_stat(a) or not _valid_stat(b):
        return {"available": False, "reason": "missing/nonfinite independent estimate"}
    diff, se = float(a["mean"]-b["mean"]), float(math.hypot(a["se"], b["se"]))
    return {"available": True, "mean": diff, "se": se,
            "absolute_difference_upper_2se": abs(diff)+2*se,
            "error_model": "independent delete-one arm variances added"}


def _difference_from_paired(diag):
    if not diag.get("available"):
        return {"available": False, "reason": "paired window diagnostic unavailable"}
    out = {"available": True, "mean": diag.get("diff"), "se": diag.get("se_diff_paired"),
           "error_model": "paired whole-chain delete-one window difference"}
    if not _valid_stat(out):
        return {"available": False, "reason": "nonfinite paired window difference"}
    out["absolute_difference_upper_2se"] = abs(out["mean"])+2*out["se"]
    return out


def _slope(rows, n, g, observable):
    matches = [r for r in rows if r.get("n") == n and r.get("target_g") == g and
               r.get("observable") == observable]
    out = {"n": n, "g": g, "observable": observable, "available": False,
           "status": "UNCONSTRAINED", "lower": None, "absolute": None}
    if len(matches) != 1:
        out["reason"] = "missing or ambiguous fixed Step 1 local derivative"
        return out
    row = matches[0]
    s, se = row.get("derivative"), row.get("derivative_se")
    pvalue, reduced = row.get("gof_p"), row.get("reduced_chi2")
    if reduced is None and isinstance(row.get("dof"), (int, float)) and row["dof"] > 0:
        reduced = row.get("chi2", math.inf)/row["dof"]
    finite = all(isinstance(v, (int, float)) and math.isfinite(v) for v in (s, se, pvalue, reduced))
    if not finite or se < 0 or pvalue < .01 or reduced > 2 or row.get("status") != "accepted":
        out["reason"] = "Step 1 derivative uncertainty or goodness-of-fit gate failed"
        return out
    lower = abs(s)-2*se
    out.update(derivative=s, derivative_se=se, absolute=abs(s), lower=max(0., lower),
               gof_p=pvalue, reduced_chi2=reduced)
    if lower <= 0:
        out["reason"] = "abs(slope)-2*SE is not positive"
        return out
    out.update(available=True, status="resolved")
    return out


def _propagate(stat, slope):
    out = {"status": "UNCONSTRAINED", "delta_g_upper": None, "point_slope_bound": None}
    if not _valid_stat(stat) or not slope.get("available"):
        out["reason"] = "contrast or lower-confidence derivative unavailable"
        return out
    numerator = abs(stat["mean"])+2*stat["se"]
    bound = numerator/slope["lower"]
    nominal = numerator/slope["absolute"]
    if not math.isfinite(bound) or not math.isfinite(nominal):
        out["reason"] = "nonfinite derivative propagation"
        return out
    return {"status": "resolved", "delta_g_upper": bound, "point_slope_bound": nominal,
            "contrast_upper_2se": numerator, "point_shift": abs(stat["mean"])/slope["absolute"]}


def _thermal_components(arms, observable):
    out = {"init_contrast": independent_difference(arms.get("init_zeros", {}).get("windows", {}).get(PRIMARY, {}).get("obs", {}).get(observable),
                                                   arms.get("baseline", {}).get("windows", {}).get(PRIMARY, {}).get("obs", {}).get(observable))}
    for axis in AXES:
        for label in ("tail_drift", "window_shift"):
            diag = arms.get(axis, {}).get("paired", {}).get(label, {}).get("observables", {}).get(observable, {})
            out[axis+":"+label] = _difference_from_paired(diag)
    return out


def _contrast(arms, axis, observable, window=PRIMARY):
    def stat(label):
        return arms.get(label, {}).get("windows", {}).get(window, {}).get("obs", {}).get(observable)
    return independent_difference(stat(axis), stat("baseline"))


def _maximum_bound(components, slope):
    propagated = {key: dict(stat, propagation=_propagate(stat, slope)) for key, stat in components.items()}
    valid = bool(propagated) and all(v["propagation"]["status"] == "resolved" for v in propagated.values())
    return {"components": propagated,
            "delta_g_upper": max(v["propagation"]["delta_g_upper"] for v in propagated.values()) if valid else None,
            "status": "resolved" if valid else "UNCONSTRAINED"}


def evaluate_controls(arms, sensitivity_rows, completeness=True, failure_free=True):
    """Pure-data screen with explicit missing rows and no silent metric selection.

    Arms are dictionaries containing n,g,axis, windows[interval].obs and paired
    tail_drift/window_shift diagnostics. Optional _draws retain bootstrap arrays.
    """
    groups = {}
    duplicates = []
    for arm in arms:
        key = (arm["n"], arm["g"])
        if arm["axis"] in groups.setdefault(key, {}):
            duplicates.append([*key, arm["axis"]])
        groups[key][arm["axis"]] = arm
    expected = [(n, g) for n in POLICY["required_sizes"] for g in POLICY["required_couplings"]]
    missing = [[n, g, axis] for n, g in expected for axis in AXES if axis not in groups.get((n, g), {})]
    complete = bool(completeness and not missing and not duplicates and len(arms) == 16)
    contrasts, curve_gates, projections, covariance = [], [], [], []
    bootstrap_contrasts = {}
    for n, g in expected:
        group = groups.get((n, g), {})
        for axis in AXES:
            for window in (PRIMARY, SECONDARY):
                stat = group.get(axis, {}).get("windows", {}).get(window, {}).get("obs", {}).get("A_rel")
                upper = abs(stat["mean"])+2*stat["se"] if _valid_stat(stat) else None
                projections.append({"n": n, "g": g, "axis": axis, "window": window,
                                    "absolute_A_rel_upper_2se": upper,
                                    "passed": upper is not None and upper < POLICY["projection_bound"]})
        for observable in OBSERVABLES:
            for window in (PRIMARY, SECONDARY):
                axis_draws = []
                for axis in AXES[1:]:
                    stat = _contrast(group, axis, observable, window)
                    row = {"n": n, "g": g, "axis": axis, "observable": observable,
                           "window": window, "difference": stat, "sign": "control minus baseline",
                           "bootstrap_se": None, "bootstrap_valid_fraction": None}
                    a = group.get(axis, {}).get("_draws", {}).get(window, {}).get(observable)
                    b = group.get("baseline", {}).get("_draws", {}).get(window, {}).get(observable)
                    if a is not None and b is not None and len(a) == len(b):
                        draws = np.asarray(a)-np.asarray(b)
                        valid = np.isfinite(draws)
                        row.update(bootstrap_total=len(draws), bootstrap_valid=int(valid.sum()),
                                   bootstrap_valid_fraction=float(np.mean(valid)) if len(draws) else None,
                                   bootstrap_se=float(np.std(draws[valid], ddof=1)) if valid.sum() >= 2 else None,
                                   bootstrap_ci95=np.percentile(draws[valid], [2.5, 97.5]).tolist() if valid.sum() >= 2 else None)
                        axis_draws.append(draws)
                    contrasts.append(row)
                if len(axis_draws) == 3:
                    samples = np.column_stack(axis_draws)
                    bootstrap_contrasts[n, g, observable, window] = samples
                    valid = np.isfinite(samples).all(axis=1)
                    covariance.append({"n": n, "g": g, "observable": observable, "window": window,
                                       "axes": list(AXES[1:]), "bootstrap_valid": int(valid.sum()),
                                       "covariance": np.cov(samples[valid], rowvar=False, ddof=1).tolist() if valid.sum() >= 2 else None,
                                       "shared_baseline_preserved": True})
        for observable in REQUIRED:
            slope = _slope(sensitivity_rows, n, g, observable)
            dt = _propagate(_contrast(group, "dt_half", observable), slope)
            theta = _propagate(_contrast(group, "theta_long", observable), slope)
            thermal = _maximum_bound(_thermal_components(group, observable), slope)
            bounds = {"dt": dt["delta_g_upper"], "theta": theta["delta_g_upper"], "thermal": thermal["delta_g_upper"]}
            resolved = all(v is not None for v in bounds.values())
            total = sum(bounds.values()) if resolved else None
            checks = {key: value is not None and value <= POLICY["axis_delta_g_budget"][key] for key, value in bounds.items()}
            checks["total"] = total is not None and total <= POLICY["single_curve_total_budget"]
            curve_gates.append({"n": n, "g": g, "observable": observable, "sensitivity": slope,
                                "dt": dt, "theta": theta, "thermal": thermal, "axis_bounds": bounds,
                                "total_delta_g_upper": total, "checks": checks,
                                "status": "GO" if all(checks.values()) else "NO_GO" if resolved else "UNCONSTRAINED"})
    cross_gates = []
    for g in POLICY["required_couplings"]:
        a, b = groups.get((32, g), {}), groups.get((24, g), {})
        for observable in REQUIRED:
            sa, sb = _slope(sensitivity_rows, 32, g, observable), _slope(sensitivity_rows, 24, g, observable)
            cross_slope = {"available": False, "status": "UNCONSTRAINED"}
            if sa.get("available") and sb.get("available"):
                value = sa["derivative"]-sb["derivative"]
                se = math.hypot(sa["derivative_se"], sb["derivative_se"])
                lower = abs(value)-2*se
                cross_slope.update(absolute=abs(value), derivative=value, derivative_se=se,
                                   lower=max(0., lower), available=lower > 0,
                                   status="resolved" if lower > 0 else "UNCONSTRAINED")
            components = {}
            for label, axis in (("dt", "dt_half"), ("theta", "theta_long")):
                stat = independent_difference(_contrast(a, axis, observable), _contrast(b, axis, observable))
                components[label] = dict(stat, propagation=_propagate(stat, cross_slope))
            ta, tb = _thermal_components(a, observable), _thermal_components(b, observable)
            thermal = _maximum_bound({key: independent_difference(ta[key], tb[key]) for key in ta}, cross_slope)
            values = [components[key]["propagation"]["delta_g_upper"] for key in ("dt", "theta")]+[thermal["delta_g_upper"]]
            total = sum(values) if all(v is not None for v in values) else None
            passed = total is not None and total <= POLICY["cross_size_total_budget"]
            cross_gates.append({"sizes": [24, 32], "g": g, "observable": observable,
                                "slope_difference": cross_slope, "contrasts": components, "thermal": thermal,
                                "total_delta_g_upper": total, "budget": POLICY["cross_size_total_budget"],
                                "status": "GO" if passed else "NO_GO" if total is not None else "UNCONSTRAINED"})
    for g in POLICY["required_couplings"]:
        for observable in OBSERVABLES:
            for window in (PRIMARY, SECONDARY):
                a = bootstrap_contrasts.get((32, g, observable, window))
                b = bootstrap_contrasts.get((24, g, observable, window))
                if a is not None and b is not None and a.shape == b.shape:
                    samples = a-b
                    valid = np.isfinite(samples).all(axis=1)
                    covariance.append({"sizes": [24, 32], "g": g, "observable": observable, "window": window,
                                       "axes": list(AXES[1:]), "bootstrap_valid": int(valid.sum()),
                                       "covariance": np.cov(samples[valid], rowvar=False, ddof=1).tolist() if valid.sum() >= 2 else None,
                                       "scope": "cross-size difference of arm-minus-baseline contrasts",
                                       "shared_baseline_preserved": True})
    projection_pass = bool(projections) and all(r["passed"] for r in projections)
    single_pass = all(r["status"] == "GO" for r in curve_gates)
    cross_pass = all(r["status"] == "GO" for r in cross_gates)
    checks = {"complete_independent_controls": complete, "projection_screen": projection_pass,
              "all_four_single_curve_metrics": single_pass, "all_four_cross_size_metrics": cross_pass,
              "numerical_stability_failure_free": bool(failure_free)}
    return {"status": "GO_STEP2_CONTROLS" if all(checks.values()) else "NO_GO",
            "tuning_frozen": False, "checks": checks, "policy": POLICY,
            "missing_arms": missing, "duplicate_arms": duplicates, "projection": projections,
            "control_screen": {"status": "GO" if complete and projection_pass and single_pass and failure_free else "NO_GO",
                               "scope": "Completeness, projection and single-curve shifts only; excludes cross-size slope resolution."},
            "single_curve_gates": curve_gates, "cross_size_gates": cross_gates,
            "independent_arm_contrasts": contrasts, "bootstrap_axis_covariance": covariance,
            "interpretation": "A GO is conditional control-screen evidence; no critical point or asymptotic convergence is certified."}


def _bootstrap_arm(windows, n, count, seed):
    c = next(iter(windows.values()))["n_chains"]
    rng = np.random.default_rng(seed)
    out = {label: {key: [] for key in OBSERVABLES} for label in windows}
    for _ in range(count):
        indices = rng.integers(0, c, size=c)
        for label, window in windows.items():
            wi, we, yi, ye, width = window["exact"]
            w = sum(wi[int(i)] for i in indices)
            y = [sum(yi[int(i)][k] for i in indices) for k in range(3*width+1)]
            obs = _obs_extended(_means_from_totals(w, we, y, ye, width), n)
            obs["A_rel"] = obs["rel_anisotropy"]
            energy = window["energy_totals"]
            obs["energy"] = _ratio(sum(energy[0][int(i)] for i in indices), energy[1], w, we) if energy is not None else math.nan
            for key in OBSERVABLES:
                out[label][key].append(obs[key])
    return out


def _validate_stage(raw, spec, stage, expected_provenance):
    if not isinstance(raw, dict):
        raise ValueError("stage output must be a JSON object")
    cfg = expected_provenance["task"]
    if raw.get("status") != "completed":
        raise ValueError("stage output not completed")
    if raw.get("provenance") != expected_provenance:
        raise ValueError("stage provenance/plan/fingerprint mismatch")
    # Not every runner-only config field is echoed at the top level; all are
    # covered by exact provenance equality above. Scientific metadata is echoed.
    echoed = ("task_id", "init_mode", "n", "g", "theta", "slices", "dt", "chains", "workers", "warmup", "sweeps",
              "seed", "method", "backend", "engine", "step", "auto_tune_step", "propagator",
              "bridge_weight", "bridge_theta0", "fss_lmax")
    for key in echoed:
        if key == "dt":
            value = raw.get(key)
            if not isinstance(value, (int, float)) or abs(value-cfg[key]) > math.ulp(float(cfg[key])):
                raise ValueError("nominal/effective dt mismatch beyond one ULP")
        elif raw.get(key) != cfg[key]:
            raise ValueError("top-level planned metadata mismatch: "+key)
    if not math.isclose(raw["theta"], raw["slices"]*raw["dt"], rel_tol=0, abs_tol=1e-11):
        raise ValueError("inconsistent projection geometry")
    exact = _extract_exact(raw)
    wi, we, yi, ye, width = exact
    if len(wi) != cfg["chains"] or width != cfg["n"] or any(w <= 0 for w in wi):
        raise ValueError("chain count, spectrum width, or positive exact weight mismatch")
    shown = raw.get("fss_chain_means", {})
    packed = np.column_stack([shown[key] for key in ("s_para", "s_perp", "s_curr", "m5_pow4")])
    for index, (w, y) in enumerate(zip(wi, yi)):
        means = _means_from_totals(w, we, y, ye, width)
        values = np.r_[means["s_para"], means["s_perp"], means["s_curr"], means["m5_pow4"]]
        if not np.isfinite(values).all() or not np.allclose(values, packed[index], rtol=3e-13, atol=1e-15):
            raise ValueError("authoritative exact/presentation mismatch")
    energy = np.asarray(raw.get("energy_chain_means", []), dtype=float)
    if energy.shape != (len(wi),) or not np.isfinite(energy).all():
        raise ValueError("missing/nonfinite chain energy")
    return exact


def inspect_task(raw_dir, spec):
    """Report every expected stage/manifest failure before deciding eligibility."""
    from cluster.run_cpp_fss_step2_controls import stage_provenance, hr
    root = _allowed(raw_dir)
    tid = spec["task_id"]
    stages = spec["sweep_stages"]
    record = {"task_id": tid, "axis": spec["axis"], "n": spec["cfg"]["n"], "g": spec["cfg"]["g"],
              "planned_config": spec["cfg"], "errors": [], "stages": [],
              "reported_failures": [], "reported_prior_failures": [], "passed": False}
    manifest_path = root/("step2_manifest_"+tid+".json")
    try:
        manifest, digest = _read(manifest_path)
        record["manifest_sha256"] = digest
        if not isinstance(manifest, dict):
            raise ValueError("manifest must be a JSON object")
        failures = manifest.get("failures")
        if not isinstance(failures, list):
            raise ValueError("manifest failures is not a list")
        record["reported_failures"] = failures
        prior = manifest.get("prior_failures", [])
        if not isinstance(prior, list):
            raise ValueError("manifest prior_failures is not a list")
        record["reported_prior_failures"] = prior
        expected_files = [tid+"_cum%04d.json" % stage for stage in stages]
        valid = (manifest.get("campaign") == "fss_step2_controls" and manifest.get("task_id") == tid and
                 manifest.get("axis") == spec["axis"] and manifest.get("init_mode") == spec["init_mode"] and
                 manifest.get("cfg_fingerprint") == hr.fingerprint(spec["cfg"], []) and
                 manifest.get("completed") == [tid] and manifest.get("completed_stages") == stages and
                 manifest.get("stage_files") == expected_files and not failures)
        if not valid:
            raise ValueError("manifest incomplete, failed, or does not match planned task")
    except (OSError, ValueError, KeyError, TypeError, IndexError) as exc:
        record["errors"].append({"kind": "manifest", "error": str(exc)})
    raw_stages = {}
    for stage in stages:
        path = root/(tid+"_cum%04d.json" % stage)
        evidence = {"stage": stage, "path": str(path), "passed": False}
        record["stages"].append(evidence)
        try:
            raw, digest = _read(path)
            evidence["sha256"] = digest
            _validate_stage(raw, spec, stage, stage_provenance(spec, stage))
            raw_stages[stage] = raw
            evidence["passed"] = True
        except (OSError, ValueError, KeyError, TypeError, OverflowError, IndexError) as exc:
            evidence["error"] = str(exc)
            record["errors"].append({"kind": "stage", "stage": stage, "error": str(exc)})
    if len(raw_stages) == len(stages):
        try:
            for a, b in zip(stages, stages[1:]):
                increment = _subtract_exact(raw_stages[a], raw_stages[b])
                if any(w <= 0 for w in increment[0]):
                    raise ValueError("nonpositive exact chain increment")
                if raw_stages[a].get("tuned_step_by_chain") != raw_stages[b].get("tuned_step_by_chain"):
                    raise ValueError("tuned chain steps changed during production")
            record["exact_positive_increments"] = True
        except (ValueError, KeyError, TypeError, OverflowError) as exc:
            record["errors"].append({"kind": "continuity", "error": str(exc)})
    record["passed"] = not record["errors"]
    record["unresolved_bare_cut_count"] = sum(isinstance(f, dict) and f.get("unresolved_bare_cut") is True
                                                for f in record["reported_failures"])
    record["geometry"] = {"theta": spec["cfg"]["theta"], "dt": spec["cfg"]["dt"],
                          "g_theta": spec["cfg"]["g"]*spec["cfg"]["theta"],
                          "outside_empirical_gTheta_19_84": spec["cfg"]["g"]*spec["cfg"]["theta"] > 19.84,
                          "certified_convergence": False}
    return record, raw_stages


def analyze_dataset(raw_dir, step1_report, bootstrap=400, seed=20261207, smoke_only=False):
    from cluster.run_cpp_fss_step2_controls import build_control_specs, build_control_plan
    if type(bootstrap) is not int or bootstrap < 2:
        raise ValueError("bootstrap must be integer >=2")
    root = _allowed(raw_dir)
    if not root.is_dir():
        raise ValueError("raw-dir is not a directory")
    step1_path = _allowed(step1_report)
    step1, digest = _read(step1_path)
    if not isinstance(step1, dict) or not isinstance(step1.get("local_sensitivities"), dict):
        raise ValueError("Step 1 source must contain local_sensitivities object")
    if step1.get("ed_used") is not False or step1.get("integrity_passed") is not True:
        raise ValueError("Step 1 source must explicitly establish ed_used=false and integrity_passed=true")
    rows = step1.get("local_sensitivities", {}).get("results")
    if not isinstance(rows, list):
        raise ValueError("fixed Step 1 report has no local_sensitivities.results")
    specs = build_control_specs(smoke=smoke_only)
    plan = build_control_plan(specs)
    plan_digest = hashlib.sha256(json.dumps(plan, sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    seeds = [s["cfg"]["seed"] for s in specs]
    independent = len(set(seeds)) == len(seeds)
    expected = {s["task_id"]+"_cum%04d.json" % st for s in specs for st in s["sweep_stages"]}
    expected_manifests = {"step2_manifest_"+s["task_id"]+".json" for s in specs}
    observed = {p.name for p in root.glob("*_cum*.json")}
    manifests = {p.name for p in root.glob("step2_manifest_*.json")}
    inventory = {"expected_tasks": len(specs), "expected_stages": len(expected),
                 "missing_stages": sorted(expected-observed), "unexpected_stages": sorted(observed-expected),
                 "missing_manifests": sorted(expected_manifests-manifests), "unexpected_manifests": sorted(manifests-expected_manifests)}
    records, arms = [], []
    for spec in specs:
        record, raw = inspect_task(root, spec)
        records.append(record)
        if not record["passed"]:
            continue
        try:
            n, g = spec["cfg"]["n"], spec["cfg"]["g"]
            if smoke_only:
                continue
            windows = {label: summarize_window(raw, n, start, end) for label, start, end in
                       ((PRIMARY, 801, 2400), (SECONDARY, 1601, 2400), (BLOCK2, 801, 1600))}
            if any(not _valid_stat(w["obs"].get(key)) for w in windows.values() for key in OBSERVABLES):
                raise ValueError("one or more required slow observables unavailable")
            arm_seed = int(hashlib.sha256((str(seed)+spec["task_id"]).encode()).hexdigest()[:14], 16)
            arms.append({"n": n, "g": g, "axis": spec["axis"], "task_id": spec["task_id"],
                         "seed": spec["cfg"]["seed"], "bootstrap_seed": arm_seed,
                         "windows": {label: {"window": label, "obs": data["obs"], "n_chains": data["n_chains"]}
                                     for label, data in windows.items()},
                         "paired": {"tail_drift": paired_window_diagnostics(windows[SECONDARY], windows[BLOCK2]),
                                    "window_shift": paired_window_diagnostics(windows[SECONDARY], windows[PRIMARY])},
                         "_draws": _bootstrap_arm(windows, n, bootstrap, arm_seed)})
        except (ValueError, KeyError, TypeError, OverflowError) as exc:
            record["passed"] = False
            record["errors"].append({"kind": "summary", "error": str(exc)})
    complete = independent and all(r["passed"] for r in records) and not any(inventory[k] for k in
                    ("missing_stages", "unexpected_stages", "missing_manifests", "unexpected_manifests"))
    failures = {"failed_or_incomplete_tasks": sum(not r["passed"] for r in records),
                "failed_stage_validations": sum(not s["passed"] for r in records for s in r["stages"]),
                "reported_failure_events": sum(len(r["reported_failures"]) for r in records),
                "reported_prior_failure_events": sum(len(r["reported_prior_failures"]) for r in records),
                "unresolved_bare_cut_events": sum(r["unresolved_bare_cut_count"] for r in records),
                "missing_stage_files": len(inventory["missing_stages"]),
                "missing_task_manifests": len(inventory["missing_manifests"])}
    failures["prior_unresolved_bare_cut_events"] = sum(isinstance(f, dict) and f.get("unresolved_bare_cut") is True
        for r in records for f in r["reported_prior_failures"])
    failures["total_reported_failure_events"] = failures["reported_failure_events"]+failures["reported_prior_failure_events"]
    failures["total_bare_cut_events"] = failures["unresolved_bare_cut_events"]+failures["prior_unresolved_bare_cut_events"]
    failure_free = failures["total_reported_failure_events"] == 0
    controls = evaluate_controls(arms, rows, completeness=complete and not smoke_only, failure_free=failure_free)
    if smoke_only:
        controls["status"] = "SMOKE_VALIDATION_ONLY" if complete and failure_free else "NO_GO"
    report = {"schema": 1, "analysis": "step2_independent_control_audit", "ed_used": False,
              "raw_dir": str(root), "step1_report": {"path": str(step1_path), "sha256": digest,
              "gate": step1.get("gate"), "derivatives_reestimated": False},
              "status": controls["status"], "tuning_frozen": False, "smoke_only": smoke_only,
              "frozen_plan_sha256": plan_digest,
              "observable_aliases": {"J0": "S_curr0", "lambda": "lambda_pi2"},
              "bootstrap": bootstrap, "seed": seed, "independent_task_seeds": independent,
              "inventory": inventory, "failure_counts": failures, "tasks": records, "arms": arms,
              "controls": controls,
              "limitations": ["dt evidence is the measured O(dt=0.02)-O(dt=0.04) control-minus-baseline contrast; no Richardson/O(dt^2) inference.",
                 "Longer Theta is an empirical control, not certified projection convergence; gTheta above 19.84 is explicitly flagged.",
                 "Thermal budget takes the maximum of initialization contrast, within-arm B3-B2 drift and secondary-primary shift.",
                 "All nine slow observables are reported; all four predeclared derivative metrics, including Binder, are required.",
                 "R_tilde is algebraically related to R_perp and is never counted as independent evidence.",
                 "Energy dyadic products reconstruct already rounded chain energy means, not original exact energy accumulators.",
                 "Distinct task seeds support arm independence; JSON does not independently certify unlogged RNG execution history.",
                 "Budget gates use delete-one-chain errors; bootstrap percentiles/covariances are additional diagnostics, not coverage guarantees.",
                 "Step 1 derivatives are conditional on their matched time window and local polynomial; other window audits may disagree, so no universal derivative certification is claimed.",
                 "Step 1 remains the fixed derivative source; no gc fit, Step 3 design or tuning freeze is performed."]}
    return _safe(report)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-dir", type=Path, required=True)
    parser.add_argument("--step1-report", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--bootstrap", type=int, default=400)
    parser.add_argument("--seed", type=int, default=20261207)
    parser.add_argument("--smoke-only", action="store_true")
    args = parser.parse_args(argv)
    out, raw, source = _allowed(args.out_dir), _allowed(args.raw_dir), _allowed(args.step1_report)
    historical = ("fss_campaign_20261205", "fss_core_therm_n16_32", "fss_refine_n16_32",
                  "fss_phase_a_g1.15", "fss_phase_a2_g1.15")
    if (any(any(tag in part.lower() for tag in historical) for part in out.parts) or
            out == raw or out in raw.parents or out == source or out in source.parents
            or (out.exists() and (not out.is_dir() or any(out.iterdir())))):
        parser.error("output must be new/empty, not an input ancestor, and outside immutable historical campaign")
    report = analyze_dataset(raw, source, args.bootstrap, args.seed, args.smoke_only)
    text = json.dumps(report, indent=2, allow_nan=False)+"\n"
    out.mkdir(parents=True, exist_ok=True)
    markdown = ("# Step 2 control audit\n\nStatus: **"+report["status"]+"**. Tuning frozen: **false**.\n\n"
        "Failure counts: `"+json.dumps(report["failure_counts"])+"`\n\n"
        "Detailed per-metric budgets, cross-size derivatives, nine-observable contrasts and input hashes are in the JSON.\n\n"
        +"\n".join("- "+item for item in report["limitations"])+"\n")
    for name, content in (("step2_control_report.json", text), ("step2_control_report.md", markdown)):
        temporary = out/(name+".tmp")
        temporary.write_text(content, encoding="utf-8")
        temporary.replace(out/name)
    print(json.dumps({"status": report["status"], "failure_counts": report["failure_counts"], "tuning_frozen": False}))
    return 0 if report["status"] in ("GO_STEP2_CONTROLS", "SMOKE_VALIDATION_ONLY") else 2


if __name__ == "__main__":
    raise SystemExit(main())
