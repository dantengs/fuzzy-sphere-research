#!/usr/bin/env python3
"""Independent dimension-accuracy gate; does not alter solver/strict validation.

python scripts/check_dimensions.py --run RUN [--run OTHER] --ed TCC_ED --out REPORT.json
Exit 0 only for dimension_converged_against_ED; incomplete/failed audits exit 2.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import itertools
import json
import math
from pathlib import Path
import re
import sys
import tomllib

ROOT = Path(__file__).resolve().parents[1]
TARGETS = {
    "vacuum": (0, 0.0, (0, 0, 0), 1.0, 2.0),
    "V": (0, 2.0, (0, 1, 1), -1.0, 2.0),
    "S": (0, 0.0, (0, 0, 0), 1.0, 2.0),
    "T14": (0, 5.0, (0, 2, 2), 1.0, 2.0),
    "current": (1, 3.0, (2, 2, 0), None, 4.0),
    "stress": (2, 0.0, (4, 0, 0), None, 6.0),
}
DIMENSION_TOL = 1e-4
DUPLICATE_TOL = 1e-10
CRITERIA_VERSION = "dimension-ED-v3-PSD-moment-consistency-2026-10-16"
COMPLETED_STATUSES = {"computed_validation_required", "validation_failed", "validated_at_recorded_tolerances",
                      "dimension_diagnostics_recorded"}


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def finite(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def read_result(directory):
    path = Path(directory).resolve()
    path = path if path.is_file() else path / "results.toml"
    raw = path.read_bytes()
    return {"path": path, "directory": path.parent,
            "sha256": hashlib.sha256(raw).hexdigest(), "data": tomllib.loads(raw.decode("utf-8-sig"))}


def scaled_dimensions(energies):
    e0 = energies["vacuum"]
    gj = energies["current"] - e0
    gt = energies["stress"] - e0
    if not all(finite(v) for v in energies.values()) or gj <= 0 or gt <= 0:
        raise ValueError("Nonfinite energies or nonpositive calibration gaps")
    return {"current_gap": gj, "stress_gap": gt,
            "targets": {name: {"delta_current": 2 * (energies[name] - e0) / gj,
                                "delta_stress": 3 * (energies[name] - e0) / gt}
                        for name in ("V", "S", "T14")}}


def psd_moment_bound(mean, residual, target, gamma, raw_variance=None):
    shift = mean - target
    residual_second = residual ** 2 + shift ** 2
    second_raw = (raw_variance + shift ** 2) if raw_variance is not None else residual_second
    m1 = 1e-10 * max(1.0, abs(mean), abs(target))
    m2 = 1e-10 * max(1.0, mean ** 2, target ** 2, residual_second)
    first = (max(0.0, shift) + m1) / gamma
    # For D>=0 with nonzero spectrum>=gamma, <D^2>>=gamma<D>.
    # Keep a clipped negative raw variance visible and reject an inconsistent
    # second-moment candidate rather than treating its clipped residual as zero.
    second_usable = (second_raw >= gamma * shift - (m2 + gamma * m1)
                     and (raw_variance is None or raw_variance >= -m2))
    second = (max(0.0, second_raw) + m2) / gamma ** 2
    return {"mean": mean, "target": target, "mean_shift": shift, "residual": residual,
            "gamma": gamma, "raw_first_moment_bound": shift / gamma,
            "raw_second_moment_bound": second_raw / gamma ** 2,
            "raw_variance": raw_variance, "raw_second_from_residual": residual_second,
            "first_moment_margin": m1, "second_moment_margin": m2,
            "bounded_first_moment": first, "bounded_second_moment": second,
            "second_moment_usable": second_usable,
            "second_moment_consistency_slack": second_raw - gamma * shift,
            "second_moment_consistency_tolerance": m2 + gamma * m1,
            "bound_source": "min_first_and_second" if second_usable else "first_only_second_inconsistent",
            "bound": min(first, second) if second_usable else first,
            "PSD_shift_consistent": shift >= -m1}


def identity_bound(diag, name):
    ell, casimir, _, parity_expected, gamma = TARGETS[name]
    needed = ("C2", "C2_residual", "L2", "L2_residual")
    if not all(finite(diag.get(k)) for k in needed):
        raise ValueError("Missing/nonfinite fresh Casimir or angular diagnostics")
    if diag["C2_residual"] < 0 or diag["L2_residual"] < 0:
        raise ValueError("Negative residual norm")
    for key in ("C2_variance_raw", "L2_variance_raw"):
        if key in diag and not finite(diag[key]):
            raise ValueError("Nonfinite raw variance")
    cb = psd_moment_bound(diag["C2"], diag["C2_residual"], casimir, 1.0, diag.get("C2_variance_raw"))
    lb = psd_moment_bound(diag["L2"], diag["L2_residual"], ell * (ell + 1), gamma, diag.get("L2_variance_raw"))
    pc, pl = cb["bound"], lb["bound"]
    pp = 0.0
    parity_ok = True
    parity_raw = None
    if parity_expected is not None:
        physical = diag.get("parity", {}).get("physical")
        if not finite(physical):
            raise ValueError("Missing/nonfinite fresh parity expectation")
        parity_ok = abs(physical) <= 1 + 1e-8
        parity_raw = (1 - parity_expected * physical) / 2
        pp = (max(0.0, 1 - parity_expected * physical) + 1e-10) / 2
    consistent = cb["PSD_shift_consistent"] and lb["PSD_shift_consistent"] and parity_ok
    return {"p_C2": pc, "p_L2": pl, "p_parity": pp, "p_bad": pc + pl + pp,
            "C2_moment_bounds": cb, "L2_moment_bounds": lb,
            "raw_parity_bound": parity_raw, "parity_margin_numerator": 1e-10 if parity_expected is not None else 0.0,
            "parity_expectation_consistent": parity_ok,
            "C2_spacing_assumed": 1.0, "gamma_L": gamma,
            "parity_expected": parity_expected, "passed": consistent and pc + pl + pp <= 1e-4,
            "bound_status": "conservative floating-point estimate, not an interval certificate"}


def select_validation(data, name, actual_hash, current_sources):
    dim = data.get("dimension_validation", {})
    diag = dim.get("fresh_diagnostics", {}).get(name, {})
    if (dim.get("complete") is True and dim.get("measurements_bound") is True
            and dim.get("source_sha256") == current_sources
            and dim.get("model_sha256") == current_sources.get("operator_bridge.jl")
            and actual_hash is not None and actual_hash == diag.get("checkpoint_sha256")
            == dim.get("checkpoint_sha256", {}).get(name)):
        return "dimension_validation", dim
    return "validation", data.get("validation", {})


def final_noise_check(run, record, solver_source):
    cfg = run["data"].get("config", {})
    completed = record.get("sweeps_completed")
    budget = record.get("stage_sweep_budget", cfg.get("sweeps_by_chi", {}).get(
        str(record.get("chi_cap")), cfg.get("sweeps_per_dimension", 8)))
    if not isinstance(budget, int) or isinstance(budget, bool) or budget < 1:
        return {"passed": False, "method": "invalid stage sweep budget", "stage_sweep_budget": budget}
    for key in ("final_noise", "last_noise", "final_sweep_noise"):
        if key in record:
            count_ok = (completed is None or (isinstance(completed, int) and not isinstance(completed, bool)
                                             and 1 <= completed <= budget))
            schedule_ok = True
            match = re.search(r"noises\s*=\s*\[([^\]]+)\]", solver_source)
            if completed is not None and count_ok and match:
                sequence = [float(x.strip()) for x in match.group(1).split(",") if x.strip()]
                schedule_ok = bool(sequence) and record[key] == sequence[min(completed, len(sequence)) - 1]
            return {"passed": finite(record[key]) and record[key] == 0.0 and count_ok and schedule_ok,
                    "method": "recorded final-sweep metadata", "key": key, "value": record[key],
                    "sweeps_completed": completed, "stage_sweep_budget": budget, "sweep_count_valid": count_ok,
                    "source_schedule_consistent_when_available": schedule_ok}
    match = re.search(r"noises\s*=\s*\[([^\]]+)\]", solver_source)
    if not match:
        return {"passed": False, "method": "no final-noise metadata or recognized bound solver schedule"}
    try:
        noises = [float(x.strip()) for x in match.group(1).split(",") if x.strip()]
        sweeps = budget
        minimum = int(cfg.get("minimum_sweeps", 6))
        stop_tol = float(cfg.get("sweep_energy_tolerance", 0.0))
    except (TypeError, ValueError):
        return {"passed": False, "method": "invalid configured sweep metadata"}
    compact = re.sub(r"\s+", "", solver_source)
    frozen = (noises == [1e-6, 1e-7, 1e-8, 0.0, 0.0, 0.0, 0.0, 0.0]
              and "noise=noises" in compact and "nsweeps=sweeps" in compact
              and 'get(cfg,"minimum_sweeps",6)' in compact
              and 'get(cfg,"sweeps_per_dimension",8)' in compact
              and 'get(cfg,"sweep_energy_tolerance",0.0)' in compact
              and "obs.flat>=2" in compact)
    # With tolerance zero the observer cannot trigger; otherwise its earliest
    # stop is sweep max(minimum,3). Repeated final schedule entries are zero.
    count_valid = (completed is None or (isinstance(completed, int) and not isinstance(completed, bool)
                                        and 1 <= completed <= sweeps))
    earliest = completed if completed is not None and count_valid else (sweeps if stop_tol <= 0 else min(sweeps, max(minimum, 3)))
    last_noise = noises[min(max(earliest, 1), len(noises)) - 1] if noises else None
    return {"passed": frozen and count_valid and sweeps >= 1 and minimum >= 1 and finite(stop_tol)
                       and last_noise == 0.0,
            "method": ("recorded sweep count and source-bound frozen schedule" if completed is not None
                       else "inferred from source-bound frozen schedule and configured earliest possible stop"),
            "sweeps_completed": completed,
            "configured_sweeps": sweeps, "minimum_sweeps": minimum,
            "sweep_energy_tolerance": stop_tol, "earliest_possible_final_sweep": earliest,
            "noise_at_earliest_possible_stop": last_noise, "frozen_schedule_recognized": frozen,
            "limitation": "No per-sweep completion telemetry; inference relies on the bound frozen pipeline"}


def context_diagnostics(candidate, name, cap, n, current_sources, solver_source, support=True,
                        adaptive=False, vacuum_cap=None):
    run, record = candidate["run"], candidate["record"]
    data = run["data"]
    state = data.get("states", {}).get(name, {})
    rows = state.get("iterations", [])
    checkpoint = run["directory"] / (name + ".mps.jls")
    checks = {}
    actual_hash = sha(checkpoint) if checkpoint.is_file() else None
    validation_name, validation = select_validation(data, name, actual_hash, current_sources)
    diag = validation.get("fresh_diagnostics", {}).get(name, {})
    bound_sources = validation.get("source_sha256", {})
    checks["optimization_completed"] = (data.get("status") in COMPLETED_STATUSES
                                         and not data.get("incomplete_target"))
    checks["source_binding"] = bound_sources == current_sources
    checks["model_binding"] = data.get("model_sha256") == current_sources.get("operator_bridge.jl")
    checks["fresh_diagnostics_present"] = bool(diag)
    checks["checkpoint_binding"] = (actual_hash is not None and actual_hash == state.get("checkpoint_sha256")
                                    == diag.get("checkpoint_sha256")
                                    == validation.get("checkpoint_sha256", {}).get(name))
    checks["checkpoint_is_last_cap"] = bool(rows) and rows[-1].get("chi_cap") == cap
    ell, casimir, charges, _, _ = TARGETS[name]
    expected_charges = [2 * n, *charges]
    checks["state_metadata"] = (state.get("target_L") == ell and state.get("target_C2") == casimir
                                and state.get("target_charges") == expected_charges)
    checks["actual_charges"] = diag.get("actual_charges") == expected_charges
    checks["norm"] = finite(diag.get("norm")) and abs(diag["norm"] - 1) <= 1e-8
    needed = ["energy", "norm", "C2", "C2_residual", "L2", "L2_residual"]
    if validation_name == "validation":
        needed.extend(["H_residual", "H_variance"])
    else:
        checks["H_variance_not_falsely_claimed"] = (
            diag.get("H_variance_status") == "not_measured"
            and diag.get("strict_wavefunction_status") == "not_assessed_missing_H_variance"
            and "H_residual" not in diag and "H_variance" not in diag)
        checks["fresh_cap_binding"] = diag.get("chi_cap") == cap
    checks["fresh_observables_finite"] = all(finite(diag.get(k)) for k in needed)
    checks["fresh_energy_binding"] = (finite(diag.get("energy")) and finite(record.get("energy"))
                                      and abs(diag["energy"] - record["energy"]) <= 1e-8)
    cfg = data.get("config", {})
    checks["config_physics"] = cfg.get("N") == n and cfg.get("g") == data.get("g")
    requested_caps = cfg.get("bond_dimensions", [32, 64, 128])
    requested_valid = bool(requested_caps) and all(isinstance(x, int) and x > 0 for x in requested_caps)
    # A partial S job lists vacuum as a prerequisite even when its already
    # completed higher-chi vacuum is only borrowed. In explicit adaptive mode
    # that teacher must be at the globally latest vacuum cap and may exceed,
    # but never undershoot, this partial job's requested cap.
    borrowed_vacuum = (adaptive and name == "vacuum" and requested_valid
                       and cap == vacuum_cap and cap >= requested_caps[-1])
    checks["requested_cap_complete"] = (bool(rows) and rows[-1].get("chi_cap") == cap) if borrowed_vacuum else (
        requested_valid and requested_caps[-1] == cap)
    noise = final_noise_check(run, record, solver_source)
    checks["final_noise_zero"] = noise["passed"]
    bound = None
    try:
        bound = identity_bound(diag, name)
        checks["identity_probability_bound"] = bound["passed"]
    except (ValueError, OverflowError):
        checks["identity_probability_bound"] = False
    support_report = None
    if support and ell == 0:
        # Fresh scalar physical parity is calibrated against the vacuum in this
        # same run. It must itself be an independently bound current checkpoint.
        vr = data.get("states", {}).get("vacuum", {}).get("iterations", [])
        support_cap = vacuum_cap if adaptive else cap
        vrecord = next((r for r in reversed(vr) if r.get("chi_cap") == support_cap), None)
        if vrecord is not None:
            support_report = context_diagnostics({"run": run, "record": vrecord}, "vacuum", support_cap,
                n, current_sources, solver_source, support=False, adaptive=adaptive, vacuum_cap=vacuum_cap)
        checks["parity_vacuum_context"] = support_report is not None and support_report["passed"]
        p = diag.get("parity", {})
        vdiag = validation.get("fresh_diagnostics", {}).get("vacuum", {})
        p0 = vdiag.get("parity", {}).get("raw")
        checks["parity_vacuum_table_binding"] = (support_report is not None
            and vdiag.get("checkpoint_sha256") == support_report["checkpoint_sha256"]
            == validation.get("checkpoint_sha256", {}).get("vacuum"))
        checks["physical_parity_calibration"] = (finite(p.get("raw")) and finite(p.get("physical"))
            and finite(p0) and abs(p0) > 1e-12
            and abs(p["physical"] - p["raw"] * (1 if p0 > 0 else -1)) <= 1e-8)
    if name == "S":
        overlap = diag.get("vacuum_overlap")
        checks["approximate_vacuum_orthogonality"] = finite(overlap) and 0 <= overlap <= 1e-6
    return {"passed": all(checks.values()), "run": str(run["directory"]),
            "validation_table": validation_name,
            "borrowed_vacuum_above_requested_cap": borrowed_vacuum and cap > requested_caps[-1],
            "checks": checks, "failed": sorted(k for k, ok in checks.items() if not ok),
            "checkpoint_sha256": actual_hash, "fresh": diag, "identity_bound": bound,
            "final_noise": noise,
            "supporting_vacuum": None if support_report is None else {
                "passed": support_report["passed"], "failed": support_report["failed"],
                "checkpoint_sha256": support_report["checkpoint_sha256"],
                "chi_cap": support_cap,
                "energy": support_report["fresh"].get("energy")}}


def energy_box_comparison(energies, betas, target, anchor):
    """Eight joint (E0,EX,EA) vertices; the SAME E0 enters both gaps."""
    factor = 2 if anchor == "current" else 3
    if (not all(finite(energies[k]) and finite(betas[k]) and betas[k] >= 0 for k in ("vacuum", target, anchor))
            or energies[anchor] <= energies["vacuum"]):
        raise ValueError("Invalid energy-box center or beta")
    center = factor * (energies[target] - energies["vacuum"]) / (energies[anchor] - energies["vacuum"])
    corners = []
    for s0, sx, sa in itertools.product((-1, 1), repeat=3):
        e0 = energies["vacuum"] + s0 * betas["vacuum"]
        ex = energies[target] + sx * betas[target]
        ea = energies[anchor] + sa * betas[anchor]
        denominator = ea - e0
        value = factor * (ex - e0) / denominator if denominator > 0 else None
        corners.append({"signs_E0_EX_EA": [s0, sx, sa], "E0": e0, "EX": ex, "EA": ea,
                        "denominator": denominator, "dimension": value})
    positive = all(c["denominator"] > 0 for c in corners)
    deviation = max(abs(c["dimension"] - center) for c in corners) if positive else None
    return {"center": center, "denominator_positive_over_box": positive,
            "minimum_corner_denominator": min(c["denominator"] for c in corners),
            "max_corner_absolute_deviation": deviation, "corners": corners,
            "passed": positive and deviation <= DIMENSION_TOL}


def audit(run_dirs, ed_dir, stability_mode="uniform"):
    if stability_mode not in ("uniform", "energy-box"):
        raise ValueError("Unknown stability mode")
    adaptive = stability_mode == "energy-box"
    failures, waiting = [], []
    source_paths = {p.name: p for p in sorted((ROOT / "src").glob("*.jl"))}
    sources = {name: sha(p) for name, p in source_paths.items()}
    solver_source = source_paths["solver.jl"].read_text(encoding="utf-8-sig")
    runs = [read_result(p) for p in run_dirs]
    ed = read_result(ed_dir)
    n, g = runs[0]["data"].get("N"), runs[0]["data"].get("g")
    report = {
        "gate_name": "dimension_converged_against_ED", "passed": False,
        "criteria_version": CRITERIA_VERSION,
        "stability_mode": stability_mode,
        "audited_at_utc": datetime.now(timezone.utc).isoformat(),
        "checker_sha256": sha(__file__),
        "scope": "Finite-N dimension accuracy and last-common-chi stability against original TCC ED; not ED-grade eigenstate certification or a rigorous interval proof",
        "N": n, "g": g, "dimension_tolerance": DIMENSION_TOL,
        "duplicate_energy_tolerance": DUPLICATE_TOL,
        "criteria": {
            "dimensions": "Delta_J=2*(E_target-E_vac)/(E_J-E_vac); Delta_stress=3*(E_target-E_vac)/(E_stress-E_vac), for V/S/T14",
            "accuracy_and_change": "Both calibrations: absolute error versus original TCC ED <=1e-4 AND change from previous common chi cap <=1e-4",
            "identity": "For each PSD shifted operator, p=min((max(0,mean-target)+m1)/gamma,(residual^2+(mean-target)^2+m2)/gamma^2). Sum C2/L2 bounds plus scalar parity term <=1e-4; gross negative mean shift below -m1 fails",
            "moment_margins": "m1=1e-10*max(1,abs(mean),abs(target)); m2=1e-10*max(1,mean^2,target^2,residual^2+(mean-target)^2)",
            "moment_self_consistency": "For D>=0 with nonzero spectrum>=gamma, <D^2>>=gamma<D>. Prefer stored raw variance; if second moment violates this beyond m2+gamma*m1 or raw variance<-m2, reject second bound and use first only. Preserve raw values; never turn a clipped variance into a false zero bound",
            "gamma_L": {"scalar": 2, "current": 4, "stress": 6},
            "scalar_parity_term": "(max(0,1-P_expected*P_physical)+1e-10)/2, P_expected=-1 for V and +1 for vacuum/S/T14; abs(P)>1+1e-8 fails",
            "assumptions": "C2-c and L2-l*(l+1) are PSD in each actual fixed-charge target sector; Casimir gap at least1, angular gaps follow fixed Lz. Scalar parity is relative to the bound approximate vacuum. Bounds with numerical margins are floating-point estimates, not interval certificates",
            "freshness": "All selected final states and scalar parity vacua have current checkpoint/hash, current complete src/*.jl hashes, norm and actual charge bindings; final common cap is each state's largest recorded cap",
            "S_orthogonality": "Fresh overlap with the bound approximate vacuum <=1e-6; this is not a proof of orthogonality to the exact vacuum",
        },
        "failures": failures, "waiting": waiting, "source_sha256": sources,
        "inputs": [{"directory": str(r["directory"]), "results_sha256": r["sha256"]} for r in runs],
        "ed": {"directory": str(ed["directory"]), "results_sha256": ed["sha256"],
               "method": ed["data"].get("method")},
        "strict_wavefunction_validation": {"policy": "Reported independently; this separate gate does not change or claim strict wavefunction validation",
            "by_run": {str(r["directory"]): {
                "recorded_passed": r["data"].get("validation", {}).get("passed", False),
                "recorded_failed_checks": r["data"].get("validation", {}).get("failed", []),
                "dimension_measurement_status": r["data"].get("dimension_validation", {}).get("status", "absent"),
                "dimension_measurement_strict_wavefunction_status": r["data"].get("dimension_validation", {}).get("strict_wavefunction_status", "absent"),
                "current_source_binding": r["data"].get("validation", {}).get("source_sha256", {}) == sources}
                       for r in runs}},
    }
    if adaptive:
        report["scope"] = "Finite-N actual dimension accuracy plus explicit adaptive energy-box stability; not eigenstate certification or a rigorous energy interval"
        report["adaptive_criteria_version"] = "energy-box-v1-2026-10-16"
        report["criteria"]["accuracy_and_change"] = "Each state uses its last two meaningful increasing chi caps: beta=abs(E_last_fresh-E_previous). Require both anchor calibrations' eight-corner deviation <=1e-4 AND actual ED error <=1e-4; every box denominator must be positive"
        report["criteria"]["energy_box"] = "Independent energy ranges E_i +/- beta_i; each eight-vertex (E0,EX,EA) evaluation reuses the same E0 in numerator and denominator. Beta is a recorded-change stability proxy, not a certified energy-error interval"
        report["criteria"]["freshness"] = "Each selected checkpoint is at that state's largest recorded cap; optimized targets complete their configured cap. The globally latest borrowed vacuum may exceed a partial job's requested cap but cannot undershoot it. Scalar parity and S overlap use that latest fresh source/hash-bound vacuum; gauge-distinct copies retain matching energies"
    for run in runs:
        data = run["data"]
        if data.get("N") != n or data.get("g") != g or data.get("model_sha256") != sources.get("operator_bridge.jl"):
            failures.append({"code": "run_physics_or_model_mismatch", "run": str(run["directory"])})
    ed_data = ed["data"]
    if (ed_data.get("N") != n or ed_data.get("g") != g or not ed_data.get("passed")
            or ed_data.get("method") != "original optimized Tcc.run_spectrum"):
        failures.append({"code": "original_TCC_ED_identity_or_acceptance_failed"})
    ed_energies = {name: ed_data.get("states", {}).get(name, {}).get("energy") for name in TARGETS}
    if not all(finite(e) for e in ed_energies.values()):
        failures.append({"code": "missing_ED_energies"})
    report["ed"]["energies"] = ed_energies
    # Existing source-level gates connect the original TCC two-segment model
    # to the actual DMRG FuzzifiED1.3 direct operator bridge.
    for filename in ("summary.toml", "cross_version.toml"):
        proof_path = ROOT / "results" / "tcc_bridge" / filename
        try:
            proof = tomllib.loads(proof_path.read_text(encoding="utf-8-sig"))
            ok = proof.get("passed") is True and proof.get("bridge_sha256") == sources.get("operator_bridge.jl")
            if filename == "summary.toml":
                ok &= proof.get("tcc_model_sha256") == ed_data.get("tcc_model_sha256")
            if not ok:
                failures.append({"code": "operator_identity_proof_binding_failed", "proof": filename})
        except (OSError, ValueError):
            failures.append({"code": "operator_identity_proof_missing", "proof": filename})
    records = {name: {} for name in TARGETS}
    for run in runs:
        for name in TARGETS:
            for row in run["data"].get("states", {}).get(name, {}).get("iterations", []):
                cap, energy = row.get("chi_cap"), row.get("energy")
                if not isinstance(cap, int) or cap <= 0 or not finite(energy):
                    failures.append({"code": "invalid_iteration", "run": str(run["directory"]), "state": name})
                    continue
                records[name].setdefault(cap, []).append({"run": run, "record": row})
    report["caps_by_state"] = {name: sorted(caps) for name, caps in records.items()}
    common = sorted(set.intersection(*(set(caps) for caps in records.values())))
    report["common_chi_caps"] = common
    for name, caps in records.items():
        for cap, candidates in caps.items():
            energies = [c["record"]["energy"] for c in candidates]
            if max(energies) - min(energies) > DUPLICATE_TOL:
                failures.append({"code": "conflicting_duplicate_energy", "state": name, "chi_cap": cap,
                                 "energies": energies, "runs": [str(c["run"]["directory"]) for c in candidates]})
    if not adaptive and len(common) < 2:
        waiting.append({"code": "two_common_chi_caps_required", "available": common})
    if adaptive:
        for name, caps in records.items():
            if len(caps) < 2:
                waiting.append({"code": "two_increasing_state_caps_required", "state": name})
    selectable = all(records.values()) if adaptive else bool(common)
    if selectable:
        cap = common[-1] if common else None
        selected_caps = {name: max(caps) if adaptive else cap for name, caps in records.items()}
        report["selected_chi_caps"] = selected_caps
        if common:
            report["last_common_chi_cap"] = cap
        if not adaptive and any(not caps or max(caps) != cap for caps in records.values()):
            waiting.append({"code": "last_common_cap_is_not_every_states_last_cap"})
        selected, alternatives = {}, {}
        for name in TARGETS:
            state_cap = selected_caps[name]
            contexts = [context_diagnostics(c, name, state_cap, n, sources, solver_source,
                adaptive=adaptive, vacuum_cap=selected_caps["vacuum"]) for c in records[name][state_cap]]
            valid = [c for c in contexts if c["passed"]]
            selected[name] = valid[0] if valid else contexts[0]
            alternatives[name] = [{"run": c["run"], "passed": c["passed"], "failed": c["failed"],
                                   "validation_table": c["validation_table"],
                                   "checkpoint_sha256": c["checkpoint_sha256"]} for c in contexts]
            if not valid:
                failures.append({"code": "fresh_checkpoint_dimension_identity_failed", "state": name,
                                 "checks": selected[name]["failed"]})
            fresh_energies = [c["fresh"].get("energy") for c in valid]
            if fresh_energies and max(fresh_energies) - min(fresh_energies) > DUPLICATE_TOL:
                failures.append({"code": "conflicting_duplicate_fresh_energy", "state": name, "chi_cap": state_cap})
        report["selected_final_diagnostics"] = selected
        report["candidate_contexts"] = alternatives
        history = []
        for chi in common:
            energies = {name: caps[chi][0]["record"]["energy"] for name, caps in records.items()}
            if not adaptive and chi == cap:
                for name in TARGETS:
                    energy = selected[name]["fresh"].get("energy")
                    if finite(energy):
                        energies[name] = energy
            try:
                history.append({"chi_cap": chi, "energies": energies, **scaled_dimensions(energies)})
            except ValueError as exc:
                issue = {"code": "invalid_calibration", "chi_cap": chi, "detail": str(exc)}
                (report.setdefault("unused_historical_calibration_issues", []) if adaptive else failures).append(issue)
        report["dimension_history"] = history
        energy_tails, betas = {}, {}
        if adaptive:
            for name in TARGETS:
                caps = sorted(records[name])
                if len(caps) < 2:
                    continue
                previous_cap, latest_cap = caps[-2:]
                previous_candidates = records[name][previous_cap]
                previous = next((c for c in previous_candidates if final_noise_check(c["run"], c["record"], solver_source)["passed"]), None)
                latest_energy = selected[name]["fresh"].get("energy")
                if previous is None or not finite(latest_energy):
                    waiting.append({"code": "meaningful_energy_tail_required", "state": name})
                    continue
                previous_energy = previous["record"]["energy"]
                betas[name] = abs(latest_energy - previous_energy)
                energy_tails[name] = {"previous_chi": previous_cap, "latest_chi": latest_cap,
                    "previous_energy": previous_energy, "latest_energy_fresh": latest_energy,
                    "beta": betas[name], "previous_record_run": str(previous["run"]["directory"]),
                    "previous_final_noise_check": final_noise_check(previous["run"], previous["record"], solver_source),
                    "interval_low": latest_energy - betas[name], "interval_high": latest_energy + betas[name]}
            report["adaptive_energy_tails"] = energy_tails
        last_energies = {name: selected[name]["fresh"].get("energy") for name in TARGETS} if adaptive else (history[-1]["energies"] if history else {})
        if last_energies and all(finite(v) for v in last_energies.values()) and all(finite(v) for v in ed_energies.values()):
            exact = scaled_dimensions(ed_energies)
            report["ed"]["dimensions"] = exact
            last = {"energies": last_energies, **scaled_dimensions(last_energies)} if adaptive else history[-1]
            if adaptive:
                report["adaptive_selected_dimensions"] = last
            report["raw_energy_errors_vs_ED"] = {name: last["energies"][name] - ed_energies[name] for name in TARGETS}
            report["vacuum_caveat"] = {"raw_energy_error_vs_ED": last["energies"]["vacuum"] - ed_energies["vacuum"],
                "statement": "Approximate-vacuum energy error is recorded, not promoted to an exact-vacuum wavefunction or rigorous interval proof"}
            comparisons = {}
            for name in ("V", "S", "T14"):
                comparisons[name] = {}
                for scale in ("delta_current", "delta_stress"):
                    actual_error = abs(last["targets"][name][scale] - exact["targets"][name][scale])
                    shared_last = history and all(c == history[-1]["chi_cap"] for c in selected_caps.values())
                    change = abs(last["targets"][name][scale] - history[-2]["targets"][name][scale]) if len(history) >= 2 and (not adaptive or shared_last) else None
                    box = None
                    if adaptive and len(betas) == len(TARGETS):
                        box = energy_box_comparison(last_energies, betas, name, "current" if scale == "delta_current" else "stress")
                    ok = actual_error <= DIMENSION_TOL and (box is not None and box["passed"] if adaptive else change is not None and change <= DIMENSION_TOL)
                    comparisons[name][scale] = {"value": last["targets"][name][scale],
                        "ED_value": exact["targets"][name][scale], "actual_absolute_error": actual_error,
                        "last_common_cap_absolute_change": change, "passed": ok}
                    if adaptive:
                        comparisons[name][scale]["energy_box"] = box
                    if (adaptive or change is not None) and not ok:
                        failures.append({"code": "dimension_accuracy_or_cap_change_failed", "state": name,
                                         "calibration": scale, "actual_error": actual_error, "change": change,
                                         "stability_mode": stability_mode})
            report["dimension_comparisons"] = comparisons
        # Ensure the bytes hashed at selection still exist, with no active
        # checkpoint/result/source writer changing the evidence during the audit.
        for name, context in selected.items():
            path = Path(context["run"]) / (name + ".mps.jls")
            if not path.is_file() or sha(path) != context["checkpoint_sha256"]:
                waiting.append({"code": "checkpoint_changed_during_audit", "state": name})
            support = context.get("supporting_vacuum")
            if support is not None:
                path = Path(context["run"]) / "vacuum.mps.jls"
                if not path.is_file() or sha(path) != support["checkpoint_sha256"]:
                    waiting.append({"code": "supporting_vacuum_changed_during_audit", "state": name})
    for run in [*runs, ed]:
        if sha(run["path"]) != run["sha256"]:
            waiting.append({"code": "results_changed_during_audit", "run": str(run["directory"])})
    if {p.name: sha(p) for p in sorted((ROOT / "src").glob("*.jl"))} != sources:
        waiting.append({"code": "sources_changed_during_audit"})
    report["criteria_sha256"] = hashlib.sha256(json.dumps(report["criteria"], sort_keys=True).encode("utf-8")).hexdigest()
    report["passed"] = not failures and not waiting
    report["status"] = ("dimension_converged_against_ED" if report["passed"] else
                        "dimension_gate_failed" if failures else "waiting_for_complete_data")
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", action="append", required=True, help="Run directory, repeat for partial jobs")
    parser.add_argument("--ed", required=True, help="Original TCC ED result directory")
    parser.add_argument("--out", required=True, help="Output JSON report")
    parser.add_argument("--stability-mode", choices=("uniform", "energy-box"), default="uniform",
                        help="Default shared-chi change gate, or explicit optional per-state energy-box stability")
    args = parser.parse_args()
    try:
        report = audit(args.run, args.ed, stability_mode=args.stability_mode)
    except (OSError, ValueError, KeyError, TypeError, OverflowError) as exc:
        report = {"gate_name": "dimension_converged_against_ED", "passed": False,
                  "status": "waiting_for_complete_data" if isinstance(exc, (OSError, KeyError)) else "dimension_gate_failed",
                  "failures": [{"code": "audit_input_error", "type": type(exc).__name__, "detail": str(exc)}]}
    out = Path(args.out).resolve()
    out.parent.mkdir(parents=True, exist_ok=True)
    def json_safe(value):
        if isinstance(value, float) and not math.isfinite(value):
            return None
        if isinstance(value, dict):
            return {str(k): json_safe(v) for k, v in value.items()}
        if isinstance(value, (tuple, list)):
            return [json_safe(v) for v in value]
        return value
    out.write_text(json.dumps(json_safe(report), indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({"status": report["status"], "passed": report["passed"], "out": str(out)}, ensure_ascii=False))
    return 0 if report["passed"] else 2


if __name__ == "__main__":
    sys.exit(main())
