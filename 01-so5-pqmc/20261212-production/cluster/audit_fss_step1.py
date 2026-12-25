"""Blind Step 1 audit of staged PQMC chains; never performs QMC or reads ED.

Only explicit rf_*_cum*.json, their manifests and named parent cumulative
files are read. Historical reports are not inputs. Output must be a new,
empty directory. GO means eligibility to design Step 2, not a certified gc.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np
import scipy
from scipy.stats import norm

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from cluster import fss_g_cal_analysis as fa
from cluster.analyze_fss_phase_a import _extract_exact, _subtract_exact
from cluster.fss_step1_windows import analyze_staged_windows, OBSERVABLES
from so5_sphere_qmc._xfloat import xf_from_dyadic, xf_div, xf_to_float

SIZES = (16, 20, 24, 28, 32)
COUPLINGS = (.60, .72, .82, .90, .96, 1.04, 1.15, 1.30, 1.45, 1.70, 2.00)
FIT_OBSERVABLES = ("R_perp", "R_tilde", "Binder", "lambda_pi2")
IDENTITY_FIELDS = ("n", "g", "theta", "slices", "dt", "warmup", "workers", "chains",
                   "seed", "step", "auto_tune_step", "bridge_weight", "bridge_theta0",
                   "method", "backend", "engine", "propagator", "fss_lmax")
POLICY = {
    "version": 1, "delta_g_budget": .03, "existence_probability_min": .90,
    "fit_pvalue_min": .01, "fit_reduced_chi2_max": 2.,
    "familywise_alpha": .05, "equivalence_sigma": 2.,
    "thermal_absolute_budgets": {"R_perp": .003, "R_tilde": .003, "R_iso": .003,
        "Binder": .01, "lambda_pi2": .003, "A_rel": .001, "S_curr0": 1e-5},
    "thermal_S0_relative_budget": .01, "thermal_energy_per_N_budget": .005,
    "model_policy": "Conservative full-model certification: every declared correction model/window/observable and nuisance profile must pass; an unidentified nuisance is not proof that gc itself is unidentified.",
    "required_independent_families": ["dimensionless", "realspace_or_Binder"],
    "interpretation": "Predeclared engineering error budgets, not critical exponent priors or confidence coverage guarantees.",
}


def _safe(value):
    if isinstance(value, dict):
        return {str(k): _safe(v) for k, v in value.items()}
    if isinstance(value, (tuple, list, np.ndarray)):
        return [_safe(v) for v in value]
    if isinstance(value, (float, np.floating)):
        return float(value) if math.isfinite(value) else None
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.bool_):
        return bool(value)
    return value


def _allowed(path):
    path = Path(path).resolve()
    # A hard input guard, applied before traversal or opening files.
    if any(part.lower() == "tcc_reference" for part in path.parts):
        raise ValueError("forbidden reference input")
    return path


def _read(path):
    path = _allowed(path)
    data = path.read_bytes()
    return json.loads(data), hashlib.sha256(data).hexdigest()


def _fingerprint(task, operators):
    payload = {"schema": 1, "task": task, "operators": operators}
    return hashlib.sha256(json.dumps(payload, sort_keys=True, separators=(",", ":"),
                                     allow_nan=False).encode("utf-8")).hexdigest()


def expected_specs():
    specs = []
    for n in SIZES:
        for g in COUPLINGS:
            continued = n != 28 and g <= 1.30
            parent = None
            if continued:
                parent = ("ctrl4_N32_g1.15_long_therm" if n == 32 else
                          "a2_N%d_g1.15_long_therm" % n) if g == 1.15 else (
                              "ct_N%02d_g%.2f_strang4_dt0.04" % (n, g))
            specs.append({"n": n, "g": g, "task_id": "rf_N%02d_g%.2f_strang4_dt0.04" % (n, g),
                          "continued": continued, "parent": parent,
                          "stages": list(range(800, 4801 if continued else 2401, 800))})
    return specs


def exact_equal(a, b):
    """Compare dyadic values without requiring identical integer encodings."""
    wa, ea, ya, fa_exp, width_a = a
    wb, eb, yb, fb_exp, width_b = b
    if width_a != width_b or len(wa) != len(wb):
        return False
    if len(ya) != len(wa) or len(yb) != len(wb) or any(
            len(r) != 3*width_a+1 for r in list(ya)+list(yb)):
        return False
    ew, ey = min(ea, eb), min(fa_exp, fb_exp)
    return (all((int(x) << (ea-ew)) == (int(y) << (eb-ew)) for x, y in zip(wa, wb))
            and all((int(x) << (fa_exp-ey)) == (int(y) << (fb_exp-ey))
                    for ra, rb in zip(ya, yb) for x, y in zip(ra, rb)))


def exact_sum(parts):
    if not parts:
        raise ValueError("no cumulative segments")
    width, count = parts[0][4], len(parts[0][0])
    ew, ey = min(p[1] for p in parts), min(p[3] for p in parts)
    weights = [0]*count
    numerators = [[0]*(3*width+1) for _ in range(count)]
    for w, we, y, ye, size in parts:
        if size != width or len(w) != count:
            raise ValueError("segment chain or spectral width mismatch")
        for c in range(count):
            weights[c] += int(w[c]) << (we-ew)
            for k in range(3*width+1):
                numerators[c][k] += int(y[c][k]) << (ye-ey)
    return weights, ew, numerators, ey, width


def validate_cumulative(raw, spec, stage):
    """Validate metadata, fingerprints and authoritative/presentation parity."""
    if raw.get("status") != "completed":
        raise ValueError("cumulative output not completed")
    cfg = raw.get("provenance", {}).get("task", {})
    # Output dt is computed from theta/slices; the plan stores the requested
    # decimal dt. Permit only verified arithmetic roundoff, not mesh changes.
    dt_roundoff = False
    for key in IDENTITY_FIELDS + ("sweeps",):
        if key == "dt" and key in raw and key in cfg and raw[key] != cfg[key]:
            planned, actual = float(cfg[key]), float(raw[key])
            dt_roundoff = (math.isfinite(planned) and planned > 0 and
                raw.get("slices", 0) > 0 and actual == raw.get("theta", float("nan"))/raw["slices"]
                and abs(actual-planned) <= 2*math.ulp(planned))
            if dt_roundoff:
                continue
        if key not in raw or key not in cfg or raw[key] != cfg[key]:
            raise ValueError("top-level/provenance mismatch: " + key)
    if raw["n"] != spec["n"] or raw["g"] != spec["g"] or raw["sweeps"] != stage:
        raise ValueError("filename grid/stage does not match contents")
    if raw["propagator"] != "strang4" or cfg["dt"] != .04 or raw["fss_lmax"] != spec["n"]-1:
        raise ValueError("campaign propagator/mesh/spectrum mismatch")
    if not math.isclose(raw["theta"], raw["slices"]*raw["dt"], rel_tol=0, abs_tol=1e-11):
        raise ValueError("projection geometry mismatch")
    prov = raw["provenance"]
    if prov.get("fingerprint") != _fingerprint(cfg, prov.get("operators")):
        raise ValueError("task fingerprint mismatch")
    sampling = prov.get("sampling")
    if not isinstance(sampling, dict) or sampling.get("mode") != "unsharded":
        raise ValueError("missing/unexpected sampling provenance")
    if sampling.get("seeds") != [raw["seed"]] or sampling.get("chains") != [raw["chains"]]:
        raise ValueError("sampling seed/chain mismatch")
    if prov.get("sampling_fingerprint") != _fingerprint(dict(cfg, sampling=sampling), prov.get("operators")):
        raise ValueError("sampling fingerprint mismatch")
    ex = _extract_exact(raw)
    wi, we, yi, ye, width = ex
    if len(wi) != raw["chains"] or width != spec["n"] or any(w <= 0 for w in wi):
        raise ValueError("chain count, spectrum width or positive weights failed")
    shown = raw["fss_chain_means"]
    packed = np.column_stack([shown[k] for k in ("s_para", "s_perp", "s_curr", "m5_pow4")])
    discrepancy = 0.
    for c, (w, row) in enumerate(zip(wi, yi)):
        denominator = xf_from_dyadic(w, we)
        means = np.array([xf_to_float(xf_div(xf_from_dyadic(v, ye), denominator)) for v in row])
        if not np.isfinite(means).all() or not np.allclose(means, packed[c], rtol=3e-13, atol=1e-15):
            raise ValueError("exact/presentation chain mean mismatch")
        discrepancy = max(discrepancy, float(np.max(abs(means-packed[c]))))
    if raw.get("fss", {}).get("fss_chain_means") is not None and raw["fss"]["fss_chain_means"] != shown:
        raise ValueError("duplicate FSS chain records disagree")
    energies = np.asarray(raw.get("energy_chain_means", []), dtype=float)
    if energies.shape != (len(wi),) or not np.isfinite(energies).all():
        raise ValueError("missing/nonfinite per-chain energy")
    return ex, {"stage": stage, "chains": len(wi), "presentation_max_error": discrepancy,
                "dt_arithmetic_roundoff": dt_roundoff,
                "dt_actual_hex": float(raw["dt"]).hex(), "dt_planned_hex": float(cfg["dt"]).hex()}


def parent_index(parent_dir):
    """Index only the named PQMC parents; unrelated JSON is never opened."""
    index = {}
    if parent_dir is None:
        return index
    root = _allowed(parent_dir)
    if not root.is_dir():
        raise ValueError("parent-dir is not a directory")
    for pattern in ("ct_N*_strang4_dt0.04_cum*.json", "a2_N*_g1.15_long_therm_cum*.json",
                    "ctrl4_N32_g1.15_long_therm_cum*.json"):
        for path in root.rglob(pattern):
            if path.name in index:
                raise ValueError("ambiguous duplicate parent: " + path.name)
            index[path.name] = _allowed(path)
    return index


def audit_point(raw_dir, spec, parents, require_parent=True):
    """Load one point only; copied ancestor identity is checked independently."""
    root = _allowed(raw_dir)
    tid = spec["task_id"]
    manifest_path = root/("refine_manifest_"+tid+".json")
    manifest, manifest_hash = _read(manifest_path)
    if manifest.get("completed") != [tid] or manifest.get("failures") != []:
        raise ValueError("manifest does not certify exactly this completed task")
    if manifest.get("campaign") != "refine_n16_32_5x11":
        raise ValueError("unexpected manifest campaign")
    raw_by_stage, records, parts, ancestor = {}, [], [], []
    identity = None
    for stage in spec["stages"]:
        path = root/(tid+"_cum%04d.json" % stage)
        raw, digest = _read(path)
        ex, record = validate_cumulative(raw, spec, stage)
        current = {k: raw[k] for k in IDENTITY_FIELDS}
        if identity is not None and current != identity:
            raise ValueError("continuation sampling/physical identity changed")
        identity = current
        if raw_by_stage:
            previous = raw_by_stage[max(raw_by_stage)]
            parts.append(_subtract_exact(previous, raw))
            if raw.get("tuned_step_by_chain") != previous.get("tuned_step_by_chain"):
                raise ValueError("tuned per-chain steps changed after warmup")
        else:
            parts.append(ex)
        raw_by_stage[stage] = raw
        # A prefix telescope alone cannot prove real simulation continuity.
        if not exact_equal(exact_sum(parts), ex):
            raise ValueError("exact integer cumulative closure failed")
        record.update(path=str(path), sha256=digest, closure=True, positive_increment=True)
        records.append(record)
        prior = spec["continued"] and (stage <= 2400 or (spec["n"] == 32 and spec["g"] == 1.15 and stage == 3200))
        if prior:
            name = spec["parent"]+"_cum%04d.json" % stage
            p = parents.get(name)
            if p is None:
                ancestor.append({"stage": stage, "status": "missing_parent", "expected": name})
            else:
                parent, phash = _read(p)
                if not exact_equal(ex, _extract_exact(parent)):
                    raise ValueError("parent exact chain accumulators mismatch")
                if any(parent.get(k) != raw.get(k) for k in IDENTITY_FIELDS):
                    raise ValueError("parent sampling identity mismatch")
                if parent.get("energy_chain_means") != raw.get("energy_chain_means"):
                    raise ValueError("parent chain energy mismatch")
                ancestor.append({"stage": stage, "status": "verified", "path": str(p),
                                 "sha256": phash, "byte_identical": phash == digest,
                                 "exact_chain_accumulators_equal": True})
    ancestor_ok = all(p["status"] == "verified" for p in ancestor)
    record = {"task_id": tid, "n": spec["n"], "g": spec["g"], "continued": spec["continued"],
              "status": "verified" if ancestor_ok else "parent_unverified", "identity": identity,
              "files": records, "manifest_sha256": manifest_hash, "ancestors": ancestor,
              "passed": bool(ancestor_ok or not require_parent),
              "continuation_evidence_limit": "JSON proves copied cumulative chain identity and internal consistency, not unlogged RNG/checkpoint execution history; later stages have no independent chain-ID certificate."}
    return record, raw_by_stage


def _point_from_window(window, n, g):
    obs = window["obs"]
    out = {"n": n, "g": g}
    for key in ("R_perp", "R_iso", "R_tilde", "Binder", "lambda_pi2", "S0"):
        out[key] = obs[key]["mean"]
    out["rel_anisotropy"] = obs["A_rel"]["mean"]
    out["errors"] = {key: obs[key]["se"] for key in out if key in obs}
    out["projection_valid"] = abs(out["rel_anisotropy"]) < .01
    return out


def bootstrap_windows(windows, n, g, bootstrap, seed):
    """One chain-index vector carries every observable AND every time window."""
    c = next(iter(windows.values()))["n_chains"]
    rng = np.random.default_rng(seed)
    central = {label: _point_from_window(w, n, g) for label, w in windows.items()}
    exact_arrays = {}
    for label, window in windows.items():
        wi, we, yi, ye, width = window["exact"]
        exact_arrays[label] = (np.asarray(wi, dtype=object), we,
                               np.asarray(yi, dtype=object), ye, width)
    draws = {label: [] for label in windows}
    for _ in range(bootstrap):
        indices = rng.integers(c, size=c)
        for label, window in windows.items():
            d = {"weights": np.ones(c), "exact": exact_arrays[label]}
            values = fa.observables(fa.weighted_means(d, indices), n)
            draws[label].append(dict(central[label], **values))
    return central, draws


def _fit_grid(points):
    """Ineligible measured slots remain barriers, never interpolated over."""
    return [p if p.get("projection_valid", False) else
            {"n": p["n"], "g": p["g"], "projection_valid": False} for p in points]


def crossing_audit(points, draws):
    out = {}
    central_grid = _fit_grid(points)
    for key in FIT_OBSERVABLES:
        result = fa.crossing_analysis(central_grid, key)
        samples = []
        for sample in draws:
            samples.append(fa.crossing_analysis(_fit_grid(sample), key,
                min_pvalue=0., max_reduced_chi2=float("inf"), reference=result))
        if draws:
            fa.attach_crossing_bootstrap(result, samples, len(draws),
                                         POLICY["existence_probability_min"])
        for row in result.get("pairs", []):
            row["uncertainty_warning"] = "Root CI is conditional on root existence; missing/nonunique draws count against existence. Central GOF is fixed, not re-gated on bootstrap noise."
        # Direct brackets are independent diagnostics, with no smoothing rescue.
        linear = []
        sizes = sorted({p["n"] for p in central_grid})
        for n1, n2 in zip(sizes, sizes[1:]):
            a = {p["g"]: p for p in central_grid if p["n"] == n1}
            b = {p["g"]: p for p in central_grid if p["n"] == n2}
            grid = sorted(set(a) | set(b))
            for gl, gh in zip(grid, grid[1:]):
                rows = [a.get(gl, {}), b.get(gl, {}), a.get(gh, {}), b.get(gh, {})]
                if any(key not in p for p in rows):
                    continue
                dl, dh = rows[1][key]-rows[0][key], rows[3][key]-rows[2][key]
                sl = math.hypot(rows[0]["errors"][key], rows[1]["errors"][key])
                sh = math.hypot(rows[2]["errors"][key], rows[3]["errors"][key])
                if dl*dh < 0 and sl > 0 and sh > 0:
                    linear.append({"sizes": [n1, n2], "bracket": [gl, gh],
                        "gc": gl+(gh-gl)*dl/(dl-dh), "z_left": dl/sl, "z_right": dh/sh,
                        "opposite_2sigma": abs(dl/sl) >= 2 and abs(dh/sh) >= 2})
        result["linear_brackets"] = linear
        result["linear_opposite_2sigma_count"] = sum(p["opposite_2sigma"] for p in linear)
        out[key] = result
    return out


def stationarity_summary(point_reports, policy=None):
    policy = POLICY if policy is None else policy
    tests, unavailable = [], []
    for point in point_reports:
        for metric in ("matched_block_z", "tail_block_z", "half_z"):
            d = point["windows"]["diagnostics"].get(metric, {})
            if not d.get("available"):
                if metric != "half_z" or point["continued"]:
                    unavailable.append({"task_id": point["task_id"], "metric": metric})
                continue
            for key in OBSERVABLES:
                v = d["observables"].get(key, {})
                if not v.get("available") or v.get("se_diff_paired") is None:
                    unavailable.append({"task_id": point["task_id"], "metric": metric, "observable": key})
                    continue
                diff, se = float(v["diff"]), float(v["se_diff_paired"])
                z = abs(diff)/se if se > 0 else (0. if diff == 0 else float("inf"))
                margin = policy["thermal_absolute_budgets"].get(key)
                if key == "energy":
                    margin = policy["thermal_energy_per_N_budget"]*point["n"]
                elif key == "S0":
                    margin = policy["thermal_S0_relative_budget"]*abs(v["b"])
                tests.append({"task_id": point["task_id"], "n": point["n"], "g": point["g"],
                    "metric": metric, "observable": key, "diff": diff, "se": se,
                    "z": z, "pvalue": float(2*norm.sf(z)), "equivalence_margin": margin,
                    "difference_upper_2se": abs(diff)+policy["equivalence_sigma"]*se,
                    "equivalent": abs(diff)+policy["equivalence_sigma"]*se < margin})
    ordered = sorted(tests, key=lambda v: v["pvalue"])
    maximum = 0.
    for i, row in enumerate(ordered):
        maximum = max(maximum, (len(ordered)-i)*row["pvalue"])
        row["holm_adjusted_p"] = min(1., maximum)
        row["holm_rejected"] = row["holm_adjusted_p"] < policy["familywise_alpha"]
    counts = {metric: {key: {"tests": sum(t["metric"] == metric and t["observable"] == key for t in tests),
        "abs_z_ge_2": sum(t["metric"] == metric and t["observable"] == key and t["z"] >= 2 for t in tests),
        "holm_rejected": sum(t["metric"] == metric and t["observable"] == key and t["holm_rejected"] for t in tests)}
        for key in OBSERVABLES} for metric in ("half_z", "tail_block_z", "matched_block_z")}
    return {"tests": tests, "unavailable": unavailable, "counts": counts,
            "passed": bool(tests) and not unavailable and all(t["equivalent"] for t in tests),
            "multiple_testing": "Holm familywise correction across all available point/observable/window tests; dependent tests allowed. No rejection alone does not establish equivalence.",
            "equivalence_policy": "All planned thermal diagnostics must bound changes below explicit budgets; not a test that the bias is exactly zero."}


def evaluate_gate(integrity, stationarity, crossings, model_gate, window_gate):
    """Fail closed; success authorizes Step 2 design only, never auto-freezes gc."""
    def cross_pass(key):
        pairs = crossings.get(key, {}).get("pairs", [])
        return bool(pairs) and all(p.get("existence_status") == "GO" for p in pairs)
    checks = {"input_identity_and_completeness": bool(integrity),
              "thermal_equivalence": stationarity.get("passed") is True,
              "crossing_dimensionless": cross_pass("R_perp"),
              "crossing_independent_family": cross_pass("Binder") or cross_pass("lambda_pi2"),
              "model_gof_loso_identifiability": model_gate is True,
              "window_shift_budget": window_gate is True}
    passed = all(checks.values())
    return {"status": "GO_STEP2_DESIGN" if passed else "UNIDENTIFIED",
            "freeze_status": "NO_GO_FREEZE", "tuning_frozen": False,
            "checks": checks, "failed": [k for k, v in checks.items() if not v],
            "interpretation": "Step 1 alone cannot certify time-step or projection convergence; gc freezing awaits Step 2 evidence."}


def audit_dataset(raw_dir, parent_dir=None, bootstrap=400, seed=20261207, specs=None, progress=None):
    if type(bootstrap) is not int or bootstrap < 2:
        raise ValueError("bootstrap must be an integer >=2")
    raw_dir = _allowed(raw_dir)
    if not raw_dir.is_dir():
        raise ValueError("raw-dir is not a directory")
    specs = expected_specs() if specs is None else specs
    parents = parent_index(parent_dir)
    expected = {s["task_id"]+"_cum%04d.json" % st for s in specs for st in s["stages"]}
    observed = {p.name for p in raw_dir.glob("rf_*_cum*.json")}
    expected_manifests = {"refine_manifest_"+s["task_id"]+".json" for s in specs}
    observed_manifests = {p.name for p in raw_dir.glob("refine_manifest_rf_*.json")}
    inventory = {"expected_points": len(specs), "expected_cumulative": len(expected),
        "observed_cumulative": len(observed), "missing_files": sorted(expected-observed),
        "unexpected_files": sorted(observed-expected), "expected_manifests": len(specs),
        "observed_manifests": len(observed_manifests),
        "missing_manifests": sorted(expected_manifests-observed_manifests),
        "unexpected_manifests": sorted(observed_manifests-expected_manifests)}
    point_reports, errors, all_points, all_draws, seen_seeds = [], [], {}, {}, {}
    for index, spec in enumerate(specs):
        if progress:
            progress("point %d/%d %s" % (index+1, len(specs), spec["task_id"]))
        try:
            record, raw = audit_point(raw_dir, spec, parents)
            top_seed = record["identity"]["seed"]
            if top_seed in seen_seeds:
                raise ValueError("reused task seed: " + seen_seeds[top_seed])
            seen_seeds[top_seed] = spec["task_id"]
            point_seed = int(hashlib.sha256((str(seed)+spec["task_id"]).encode()).hexdigest()[:12], 16)
            win, internal = analyze_staged_windows(raw, spec["n"], bootstrap=bootstrap,
                                                   seed=point_seed, return_internal=True)
            record["windows"] = win
            point_reports.append(record)
            selected = {label: data for label, data in internal["windows"].items()
                        if label in ("801..2400", "1601..2400", "801..4800", "2401..4800")}
            central, draws = bootstrap_windows(selected, spec["n"], spec["g"], bootstrap, point_seed+1)
            for label, point in central.items():
                all_points.setdefault(label, []).append(point)
                target = all_draws.setdefault(label, [[] for _ in range(bootstrap)])
                for b, draw in enumerate(draws[label]):
                    target[b].append(draw)
            del raw, internal
        except (OSError, ValueError, KeyError, TypeError, OverflowError) as exc:
            errors.append({"task_id": spec["task_id"], "error": str(exc)})
    if progress:
        progress("paired-chain crossing bootstrap and correction/LOSO profiles")
    primary = all_points.get("801..2400", [])
    primary_draws = all_draws.get("801..2400", [])
    cross = crossing_audit(primary, primary_draws)
    from cluster.fss_step1_models import analyze_models, local_sensitivities
    models = analyze_models(_fit_grid(primary), budget_gc=POLICY["delta_g_budget"])
    sensitivity_rows = []
    for g in sorted({p["g"] for p in primary}):
        sensitivity_rows.extend(local_sensitivities(_fit_grid(primary), target_g=g)["results"])
    sensitivities = {"results": sensitivity_rows,
        "policy": "Fixed nearest-five quadratic windows at every measured g, independently within each N; positive residual dof and nonzero lower slope bound required."}
    stationarity = stationarity_summary(point_reports)
    # Common chain indices allow paired window changes, not independent-error sums.
    shifts = []
    for label in ("1601..2400", "801..4800", "2401..4800"):
        byid = {(p["n"], p["g"]): p for p in all_points.get(label, [])}
        for i, base in enumerate(primary):
            identity = (base["n"], base["g"])
            if identity not in byid:
                continue
            other = byid[identity]
            j = next(j for j, p in enumerate(all_points[label]) if (p["n"], p["g"]) == identity)
            for key in FIT_OBSERVABLES:
                reps = [all_draws[label][b][j][key]-primary_draws[b][i][key] for b in range(bootstrap)]
                shifts.append({"n": base["n"], "g": base["g"], "observable": key,
                    "window": label, "reference_window": "801..2400",
                    "difference": other[key]-base[key], "paired_bootstrap_se": float(np.std(reps, ddof=1)),
                    "paired_difference_ci95": np.percentile(reps, [2.5, 97.5]).tolist()})
    complete = not any(inventory[k] for k in ("missing_files", "unexpected_files", "missing_manifests", "unexpected_manifests"))
    integrity = complete and not errors and len(point_reports) == len(specs) and all(p["passed"] for p in point_reports)
    # Adapter consumes explicit aggregate model status; no missing field passes.
    model_gate = (models.get("all_models_and_variants_pass") is True
                  and models.get("model_spread_within_budget") is True)
    window_gate = False  # Set only by quantitative sensitivity propagation below.
    propagation = propagate_shifts(shifts, sensitivities, POLICY["delta_g_budget"])
    window_gate = propagation["passed"]
    gate = evaluate_gate(integrity, stationarity, cross, model_gate, window_gate)
    return _safe({"schema": 1, "campaign": "step1_blind_chain_audit", "ed_used": False,
        "tuning_frozen": False, "policy": POLICY, "bootstrap": bootstrap, "seed": seed,
        "runtime": {"python": sys.version, "numpy": np.__version__, "scipy": scipy.__version__},
        "source_sha256": {name: hashlib.sha256((ROOT/"cluster"/name).read_bytes()).hexdigest()
            for name in ("audit_fss_step1.py", "fss_step1_windows.py", "fss_step1_models.py",
                         "fss_g_cal_analysis.py", "analyze_fss_phase_a2.py")},
        "raw_dir": str(raw_dir), "parent_dir": str(_allowed(parent_dir)) if parent_dir else None,
        "inventory": inventory, "integrity_passed": integrity, "input_errors": errors,
        "per_point": point_reports, "window_points": all_points,
        "stationarity": stationarity, "crossings": cross, "models": models,
        "local_sensitivities": sensitivities, "window_shifts": shifts,
        "window_shift_propagation": propagation, "gate": gate,
        "limitations": ["Exact telescoping verifies representation consistency, not an independent simulation history certificate.",
            "Energy differences use exact dyadic products of already rounded chain means, not original energy accumulators.",
            "Whole-chain bootstrap cannot remove common initialization bias or certify an unobserved slower mode.",
            "Projection eligibility and crossing-window selection are fixed from central data in bootstrap; intervals are conditional on this selection.",
            "LOSO prediction errors here use full-parameter local covariance, not the optional expensive bootstrap-refit path; no coverage claim is made.",
            "Binder denotes <M5^4>/<M5^2>^2 throughout these analysis diagnostics; U4_single=1-Binder/3.",
            "Correction/LOSO models are conditional diagnostics; no external exponent or gc is supplied.",
            "No Step 2 dt/Theta validation or physical tuning freeze is performed here."]})


def propagate_shifts(shifts, sensitivities, budget):
    """Use a lower confidence sensitivity, never divide by an unresolved slope."""
    rows = sensitivities.get("results", []) if isinstance(sensitivities, dict) else sensitivities
    index = {(r.get("n"), r.get("target_g"), r.get("observable")): r for r in rows}
    out = []
    for shift in shifts:
        row = index.get((shift["n"], shift["g"], shift["observable"]), {})
        lower = row.get("lower_confidence_sensitivity")
        bound = None
        if row.get("status") == "accepted" and isinstance(lower, (float, int)) and lower > 0:
            bound = (abs(shift["difference"])+2*shift["paired_bootstrap_se"])/lower
        out.append(dict(shift, delta_g_upper=bound,
                        passed=bound is not None and bound <= budget))
    return {"rows": out, "budget": budget, "passed": bool(out) and all(r["passed"] for r in out),
            "interpretation": "Conditional local derivative propagation, conservatively using |slope|-2*SE; curvature/fit failures remain unidentified."}


def markdown_report(report):
    gate = report["gate"]
    lines = ["# Blind Step 1 chain audit", "", "- Status: **%s / %s**" % (gate["status"], gate["freeze_status"]),
             "- No ED/reference inputs; no QMC jobs; no historical report overwritten.",
             "- Policy: `"+json.dumps(report["policy"], ensure_ascii=False)+"`", "",
             "## Gates", "", "| Check | Passed |", "|---|---|"]
    lines += ["| %s | %s |" % (k, v) for k, v in gate["checks"].items()]
    lines += ["", "## Input integrity", "", "```json", json.dumps(report["inventory"], indent=2), "```",
              "", "Input errors: `"+json.dumps(report["input_errors"])+"`", "",
              "## Thermal diagnostics", "", "Exact paired windows; Holm-adjusted tests are not equivalence certificates.",
              "", "| Metric | Observable | Tests | abs(z)>=2 | Holm rejected |", "|---|---|---:|---:|---:|"]
    for metric, groups in report["stationarity"]["counts"].items():
        for key, v in groups.items():
            lines.append("| %s | %s | %d | %d | %d |" % (metric, key, v["tests"], v["abs_z_ge_2"], v["holm_rejected"]))
    lines += ["", "## Crossings", "", "| Observable | Sizes | Central status | Existence | Gate |", "|---|---|---|---|---|"]
    for key, result in report["crossings"].items():
        for row in result.get("pairs", []):
            lines.append("| %s | %s | %s | %s | %s |" % (key, row["sizes"], row["status"], row.get("existence_probability"), row.get("existence_status")))
    lines += ["", "## Models, sensitivities and raw evidence", "",
              "The JSON contains complete point windows, paired diagnostics, tau CIs, correction profiles, LOSO and sensitivity propagation. No rejected or missing gate is silently treated as passing.",
              "", "## Limitations", ""] + ["- "+v for v in report["limitations"]]
    return "\n".join(lines)+"\n"


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-dir", type=Path, required=True)
    parser.add_argument("--parent-dir", type=Path)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--bootstrap", type=int, default=400)
    parser.add_argument("--seed", type=int, default=20261207)
    args = parser.parse_args(argv)
    out = _allowed(args.out_dir)
    raw = _allowed(args.raw_dir)
    parents = _allowed(args.parent_dir) if args.parent_dir else None
    if any(source == out or source in out.parents or out in source.parents for source in (raw, parents) if source):
        parser.error("output must be disjoint from raw and parent inputs")
    if "fss_campaign_20261205" in out.parts or (out.exists() and any(out.iterdir())):
        parser.error("out-dir must be a new empty directory outside immutable historical campaigns")
    report = audit_dataset(raw, parents, args.bootstrap, args.seed,
                           progress=lambda s: print(s, file=sys.stderr, flush=True))
    out.mkdir(parents=True, exist_ok=True)
    for name, text in (("step1_audit_report.json", json.dumps(report, indent=2, allow_nan=False)+"\n"),
                       ("step1_audit_report.md", markdown_report(report))):
        temporary = out/(name+".tmp")
        temporary.write_text(text, encoding="utf-8")
        temporary.replace(out/name)
    print(json.dumps(report["gate"], allow_nan=False))
    return 0 if report["gate"]["status"] == "GO_STEP2_DESIGN" else 2


if __name__ == "__main__":
    raise SystemExit(main())
