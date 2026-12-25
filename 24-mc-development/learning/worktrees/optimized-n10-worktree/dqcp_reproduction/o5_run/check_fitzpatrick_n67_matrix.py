#!/usr/bin/env python3
"""Fail-closed aggregation gate for a pre-registered Fitzpatrick N=6/7 wave.

The submit wrapper owns ``CONTROL/plan.json``.  This checker deliberately does
not infer a plan from directory names: each case must be named by that file,
including its role, N, sector, native-core count, repeat, result root and DAG
dependencies.  The checker can therefore be re-run without querying Slurm.

Expected per-case artifacts (relative paths may be overridden in plan.json):

* ``exit.meta`` and its SHA-256 completion marker;
* exactly one of ``sector_gate.json`` / ``point_gate.json`` and a marker;
* ``resource_gate.json`` and a marker;
* ``completion.sha256``: a SHA256 manifest covering the preceding artifacts.

Cross-run subspace and point-comparison receipts live in the corresponding
matrix-gate root.  Numerical case roots remain immutable after publishing
their own ``completion.sha256``.

``plan.json`` may override artifact names on a case using e.g.
``resource_gate``.  Performance comparisons are
pre-registered under ``pre_registered_gates`` (or the legacy alias
``comparisons``), for example::

  {
    "affinity": [{"id": "n7-00m", "baseline": {"affinity_mode": "off"},
                  "optimized": {"affinity_mode": "on"}}],
    "cold_speedup": [{"id": "n7-00m-48-96",
                       "baseline": {"nm": 7, "sector": "00m", "cores": 48},
                       "optimized": {"nm": 7, "sector": "00m", "cores": 96}}]
  }

Selectors match exact scalar fields in a case.  They must each select at least
three completed repeats; this prevents an accidental performance conclusion
from a one-off scheduler sample.  The command exits non-zero only on malformed
or incomplete numerical evidence.  A valid completed wave which misses an
optimization target has ``optimization_approved: false`` but exits zero.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import statistics
import sys
import tempfile
from typing import Any, Iterable


HEX64 = re.compile(r"^[0-9a-f]{64}$")
PHASES = ("N6", "N7", "final")
MAX_MEMORY_FRACTION = 0.75
MAX_WALL_CV_PERCENT = 5.0
MIN_AFFINITY_IMPROVEMENT_PERCENT = 10.0
MIN_COLD_SPEEDUP = 1.4


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def fail(message: str) -> None:
    raise ValueError(message)


def regular(path: Path, description: str) -> None:
    if path.is_symlink() or not path.is_file():
        fail(f"missing or linked {description}: {path}")


def read_json(path: Path, description: str) -> dict[str, Any]:
    regular(path, description)
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise ValueError(f"malformed {description}: {path}") from exc
    if not isinstance(value, dict):
        fail(f"{description} is not a JSON object: {path}")
    return value


def verified_marker(path: Path, description: str) -> str:
    """Verify the project-standard one-line SHA marker for an artifact."""
    regular(path, description)
    marker = Path(str(path) + ".complete.sha256")
    regular(marker, f"{description} completion marker")
    try:
        expected = marker.read_text(encoding="ascii").strip()
    except UnicodeDecodeError as exc:
        raise ValueError(f"non-ASCII {description} completion marker") from exc
    actual = sha256(path)
    if not HEX64.fullmatch(expected) or expected != actual:
        fail(f"SHA256 mismatch for {description}: {path}")
    return actual


def relative_path(root: Path, raw: Any, default: str, description: str) -> Path:
    if raw is None:
        raw = default
    if not isinstance(raw, str) or not raw or Path(raw).is_absolute():
        fail(f"invalid {description} path")
    path = root / raw
    # Do not permit an artifact declaration to escape the immutable result root.
    try:
        path.relative_to(root)
    except ValueError as exc:
        raise ValueError(f"{description} escapes case root") from exc
    return path


def parse_meta(path: Path) -> dict[str, str]:
    verified_marker(path, "exit.meta")
    data: dict[str, str] = {}
    for raw in path.read_text(encoding="utf-8", errors="strict").splitlines():
        if not raw:
            continue
        if "=" not in raw:
            fail("malformed exit.meta line")
        key, value = raw.split("=", 1)
        if not key or key in data:
            fail("duplicate/empty exit.meta key")
        data[key] = value
    if data.get("exit_code") != "0" or data.get("last_phase") != "benchmark-case-completed":
        fail("case did not reach benchmark-case-completed")
    if data.get("physical_accepted") != "false":
        fail("case exit.meta illegally grants physical acceptance")
    return data


def parse_completion_manifest(root: Path, raw: Any, required_relative: Iterable[str]) -> dict[str, str]:
    manifest = relative_path(root, raw, "completion.sha256", "completion manifest")
    regular(manifest, "completion SHA manifest")
    entries: dict[str, str] = {}
    for number, raw_line in enumerate(manifest.read_text(encoding="ascii").splitlines(), 1):
        match = re.fullmatch(r"([0-9a-f]{64})  (.+)", raw_line)
        if not match:
            fail(f"malformed completion manifest line {number}")
        expected, name = match.groups()
        if name.startswith("/") or "\\" in name or any(part in ("", ".", "..") for part in name.split("/")):
            fail(f"unsafe completion manifest name on line {number}")
        if name in entries:
            fail(f"duplicate completion manifest name: {name}")
        target = root / name
        try:
            target.relative_to(root)
        except ValueError as exc:
            raise ValueError("completion manifest path escapes root") from exc
        regular(target, f"completion-manifest artifact {name}")
        if sha256(target) != expected:
            fail(f"completion SHA mismatch: {name}")
        entries[name] = expected
    if not entries:
        fail("empty completion SHA manifest")
    missing = set(required_relative) - set(entries)
    if missing:
        fail("completion manifest misses required artifacts: " + ", ".join(sorted(missing)))
    return entries


def finite_nonnegative(value: Any, field: str, *, positive: bool = False) -> float:
    if isinstance(value, bool):
        fail(f"invalid numeric {field}")
    try:
        result = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"invalid numeric {field}") from exc
    if not math.isfinite(result) or result < 0 or (positive and result <= 0):
        fail(f"invalid numeric {field}")
    return result


def require_true(value: Any, field: str) -> None:
    if value is not True:
        fail(f"required true flag absent: {field}")


def scalar(resource: dict[str, Any], keys: tuple[str, ...], label: str, *, positive: bool = False) -> float:
    found = [(key, resource[key]) for key in keys if key in resource]
    if len(found) != 1:
        fail(f"resource gate must contain exactly one {label}")
    return finite_nonnegative(found[0][1], label, positive=positive)


def parse_resource_gate(path: Path) -> dict[str, float]:
    verified_marker(path, "resource gate")
    value = read_json(path, "resource gate")
    require_true(value.get("resource_gate_passed"), "resource_gate_passed")
    if value.get("physical_accepted") is not False:
        fail("resource gate illegally grants physical acceptance")
    if value.get("oom_killed") is not False or value.get("swap_used") is not False:
        fail("resource gate reports OOM or swap")
    require_true(value.get("affinity_ok"), "affinity_ok")
    wall = scalar(value, ("wall_seconds",), "wall_seconds", positive=True)
    user = scalar(value, ("user_seconds",), "user_seconds")
    system = scalar(value, ("system_seconds",), "system_seconds")
    peak = scalar(value, ("memory_peak_kib", "max_rss_kib"), "memory peak", positive=True)
    allocation = scalar(value, ("memory_allocation_kib", "allocation_kib"), "memory allocation", positive=True)
    swap = scalar(value, ("swap_kib", "swap_peak_kib"), "swap", positive=False)
    if swap != 0:
        fail("resource gate reports non-zero swap")
    if peak > MAX_MEMORY_FRACTION * allocation:
        fail("memory peak exceeds 75% of allocation")
    return {"wall_seconds": wall, "user_seconds": user, "system_seconds": system,
            "memory_peak_kib": peak, "memory_allocation_kib": allocation,
            "memory_fraction": peak / allocation}


def parse_sector_gate(path: Path, case: dict[str, Any]) -> dict[str, Any]:
    verified_marker(path, "sector gate")
    gate = read_json(path, "sector gate")
    require_true(gate.get("sector_gate_passed"), "sector_gate_passed")
    if gate.get("physical_accepted") is not False:
        fail("sector gate illegally grants physical acceptance")
    if gate.get("nm") != case["nm"] or gate.get("sector") != case["sector"]:
        fail("sector gate identity does not match plan")
    finite_nonnegative(gate.get("eigensolve_seconds"), "eigensolve_seconds", positive=True)
    residual = finite_nonnegative(gate.get("max_h_residual"), "max_h_residual")
    if residual > 1e-6:
        fail("sector residual exceeds 1e-6")
    return gate


def parse_point_gate(path: Path, case: dict[str, Any]) -> dict[str, Any]:
    verified_marker(path, "point gate")
    gate = read_json(path, "point gate")
    if gate.get("local_gate_passed") is not True and gate.get("point_gate_passed") is not True:
        fail("point gate does not pass")
    if gate.get("physical_accepted") is not False:
        fail("point gate illegally grants physical acceptance")
    if gate.get("nm") != case["nm"]:
        fail("point gate N does not match plan")
    # The normal gate currently emits these exact numerical audit fields.  New
    # wrappers may copy them to the receipt; absence is intentionally rejected.
    hits = finite_nonnegative(gate.get("eigencache_hits"), "point eigencache_hits")
    eig = finite_nonnegative(gate.get("eigensolve_seconds_total"), "point eigensolve_seconds_total")
    if hits != 7 or eig != 0:
        fail("point is not seven-cache/all-hit and zero-eigensolve")
    return gate


def parse_subspace_receipt(path: Path, case: dict[str, Any]) -> dict[str, Any]:
    verified_marker(path, "subspace comparison receipt")
    receipt = read_json(path, "subspace comparison receipt")
    if receipt.get("physical_accepted") is not False:
        fail("subspace receipt illegally grants physical acceptance")
    if receipt.get("subspace_compare_passed") is not True:
        fail("cold 00m subspace comparison did not pass")
    if receipt.get("nm") != case["nm"] or receipt.get("sector") != "00m":
        fail("subspace receipt identity does not match cold 00m case")
    reference = receipt.get("reference_case")
    if not isinstance(reference, str) or not reference:
        fail("subspace receipt lacks reference_case")
    # Values are included in the immutable receipt so reviewers can impose a
    # tighter tolerance later; require finite values now without inventing one.
    for key in ("max_principal_angle", "max_eigenvalue_abs_delta"):
        finite_nonnegative(receipt.get(key), f"subspace receipt {key}")
    return receipt


def normalise_case(case: Any, index: int, control: Path) -> dict[str, Any]:
    if not isinstance(case, dict):
        fail(f"plan case {index} is not an object")
    required = ("role", "nm", "sector", "cores", "repeat", "root", "deps")
    if any(key not in case for key in required):
        fail(f"plan case {index} lacks required DAG fields")
    if not isinstance(case["role"], str) or not case["role"]:
        fail(f"plan case {index} has invalid role")
    if case["nm"] not in (6, 7) or not isinstance(case["sector"], str) or not case["sector"]:
        fail(f"plan case {index} has invalid N/sector")
    if not isinstance(case["cores"], int) or case["cores"] <= 0:
        fail(f"plan case {index} has invalid cores")
    if not isinstance(case["repeat"], int) or case["repeat"] < 1:
        fail(f"plan case {index} has invalid repeat")
    if not isinstance(case["deps"], list) or not all(isinstance(dep, str) and dep for dep in case["deps"]):
        fail(f"plan case {index} has invalid deps")
    root_value = case["root"]
    if not isinstance(root_value, str) or not root_value:
        fail(f"plan case {index} has invalid root")
    root = Path(root_value)
    if not root.is_absolute():
        root = control / root
    if root.is_symlink() or not root.is_dir():
        fail(f"plan case {index} root is missing or linked: {root}")
    copy = dict(case)
    copy["id"] = case.get("id", f"case-{index}")
    if not isinstance(copy["id"], str) or not copy["id"]:
        fail(f"plan case {index} has invalid id")
    copy["root_path"] = root
    return copy


def applicable(cases: list[dict[str, Any]], phase: str) -> list[dict[str, Any]]:
    selected = cases if phase == "final" else [case for case in cases if case["nm"] == int(phase[-1])]
    if not selected:
        fail(f"plan has no cases for phase {phase}")
    return selected


def case_result(case: dict[str, Any]) -> dict[str, Any]:
    root = case["root_path"]
    exit_path = relative_path(root, case.get("exit_meta"), "exit.meta", "exit.meta")
    meta = parse_meta(exit_path)
    resource_path = relative_path(root, case.get("resource_gate"), "resource_gate.json", "resource gate")
    resource = parse_resource_gate(resource_path)
    is_point = case["role"].startswith("point") or case["sector"] == "point"
    gate_name = "point_gate" if is_point else "sector_gate"
    default_gate = "point_gate.json" if is_point else "sector_gate.json"
    gate_path = relative_path(root, case.get(gate_name), default_gate, gate_name)
    gate = parse_point_gate(gate_path, case) if is_point else parse_sector_gate(gate_path, case)
    required = {str(exit_path.relative_to(root)), str(resource_path.relative_to(root)), str(gate_path.relative_to(root))}
    # Markers are independently verified and manifest coverage makes a root's
    # final completion explicit rather than trusting a partially written gate.
    required.update(str(Path(str(path.relative_to(root)) + ".complete.sha256"))
                    for path in (exit_path, resource_path, gate_path))
    parse_completion_manifest(root, case.get("completion_manifest"), required)
    return {"id": case["id"], "role": case["role"], "nm": case["nm"], "sector": case["sector"],
            "cores": case["cores"], "repeat": case["repeat"], "root": str(root), "deps": case["deps"],
            "resource": resource,
            "eigensolve_seconds": None if is_point else float(gate["eigensolve_seconds"]),
            "point_cache_valid": bool(is_point),
            # Retain the JSON-planned scalar labels (not the resolved Path) for
            # preregistered selectors such as {"affinity_mode": "bound"}.
            "plan_case": {key: value for key, value in case.items() if key != "root_path"}}


def config_key(result: dict[str, Any]) -> tuple[Any, ...]:
    return (result["role"], result["nm"], result["sector"], result["cores"])


def metric_summary(results: list[dict[str, Any]]) -> dict[str, Any]:
    values = {
        "wall_seconds": [row["resource"]["wall_seconds"] for row in results],
        "user_seconds": [row["resource"]["user_seconds"] for row in results],
        "system_seconds": [row["resource"]["system_seconds"] for row in results],
        "cpu_hours": [(row["resource"]["user_seconds"] + row["resource"]["system_seconds"]) / 3600.0 for row in results],
        "memory_peak_kib": [row["resource"]["memory_peak_kib"] for row in results],
    }
    summary: dict[str, Any] = {"repeat_count": len(results),
                               "case_ids": [row["id"] for row in results]}
    for name, samples in values.items():
        summary[f"median_{name}"] = statistics.median(samples)
    wall = values["wall_seconds"]
    summary["wall_cv_percent"] = (statistics.stdev(wall) / statistics.mean(wall) * 100.0
                                  if len(wall) >= 2 else None)
    summary["performance_conclusion_allowed"] = (len(wall) >= 3 and
                                                    summary["wall_cv_percent"] <= MAX_WALL_CV_PERCENT)
    return summary


def select(results: list[dict[str, Any]], selector: Any, label: str) -> list[dict[str, Any]]:
    if not isinstance(selector, dict) or not selector:
        fail(f"invalid preregistered selector: {label}")
    selected = []
    for result in results:
        # Match planned case attributes, not calculated values.
        if all(result["plan_case"].get(key) == value for key, value in selector.items()):
            selected.append(result)
    if len(selected) < 3:
        fail(f"preregistered selector {label} did not select >=3 repeats")
    return selected


def comparison_gates(results: list[dict[str, Any]], plan: dict[str, Any]) -> dict[str, Any]:
    prereg = plan.get("pre_registered_gates", plan.get("comparisons"))
    if not isinstance(prereg, dict):
        fail("plan lacks pre_registered_gates")
    affinity = prereg.get("affinity")
    if not (isinstance(affinity, dict) and affinity.get("status") == "not_applicable"):
        fail("affinity must be explicitly not_applicable without an unbound repeat matrix")
    output: dict[str, Any] = {"affinity": dict(affinity), "cold_speedup": []}
    for kind in ("cold_speedup",):
        specs = prereg.get(kind)
        if not isinstance(specs, list) or not specs:
            fail(f"plan lacks preregistered {kind} comparisons")
        for number, spec in enumerate(specs, 1):
            if not isinstance(spec, dict):
                fail(f"malformed {kind} comparison")
            baseline = metric_summary(select(results, spec.get("baseline"), f"{kind}[{number}].baseline"))
            optimized = metric_summary(select(results, spec.get("optimized"), f"{kind}[{number}].optimized"))
            if not baseline["performance_conclusion_allowed"] or not optimized["performance_conclusion_allowed"]:
                passed = False
                reason = "wall CV >5% or fewer than three repeats"
                value = None
            elif kind == "affinity":
                value = 100.0 * (baseline["median_wall_seconds"] - optimized["median_wall_seconds"]) / baseline["median_wall_seconds"]
                passed, reason = value >= MIN_AFFINITY_IMPROVEMENT_PERCENT, "affinity improvement <10%"
            else:
                value = baseline["median_wall_seconds"] / optimized["median_wall_seconds"]
                passed, reason = value >= MIN_COLD_SPEEDUP, "48->96 cold speedup <1.4"
            output[kind].append({"id": spec.get("id", f"{kind}-{number}"), "baseline": baseline,
                                 "optimized": optimized, "value": value, "passed": passed,
                                 "failure_reason": None if passed else reason})
    return output


def matrix_gate_root(plan: dict[str, Any], nm: int) -> Path:
    jobs = plan.get("jobs")
    if not isinstance(jobs, list):
        fail("plan lacks scheduler jobs")
    roots = [job.get("root") for job in jobs if isinstance(job, dict)
             and job.get("role") == "matrix-gate" and job.get("nm") == nm]
    if len(roots) != 1 or not isinstance(roots[0], str) or not Path(roots[0]).is_absolute():
        fail(f"plan must declare exactly one absolute N={nm} matrix-gate root")
    root = Path(roots[0])
    if root.is_symlink() or not root.is_dir():
        fail(f"missing/linked N={nm} matrix-gate root")
    return root


def comparison_receipts(plan: dict[str, Any], nm: int) -> dict[str, Any]:
    root = matrix_gate_root(plan, nm)
    subspace_path = root / "subspace_index.json"
    point_path = root / "point_replay_compare.json"
    verified_marker(subspace_path, f"N={nm} subspace index")
    verified_marker(point_path, f"N={nm} point replay comparison")
    subspace = read_json(subspace_path, f"N={nm} subspace index")
    point = read_json(point_path, f"N={nm} point replay comparison")
    if (subspace.get("subspace_compare_passed") is not True or
            subspace.get("physical_accepted") is not False or
            subspace.get("nm") != nm or subspace.get("pair_count") != 9):
        fail(f"N={nm} subspace index failed or has wrong identity/count")
    max_sine = finite_nonnegative(subspace.get("max_sin_principal_angle"),
                                  "max sin principal angle")
    max_spectrum = finite_nonnegative(subspace.get("max_spectrum_difference"),
                                      "max spectrum difference")
    if max_sine > 1e-6 or max_spectrum > 1e-7:
        fail(f"N={nm} subspace comparison exceeds preregistered tolerances")
    if (point.get("point_replay_compare_passed") is not True or
            point.get("physical_accepted") is not False or point.get("nm") != nm or
            point.get("point_count") != 9):
        fail(f"N={nm} point replay comparison failed or has wrong identity/count")
    if finite_nonnegative(point.get("atol"), "point atol") > 1e-9 or \
            finite_nonnegative(point.get("rtol"), "point rtol") > 1e-9:
        fail(f"N={nm} point comparison tolerance is too loose")
    return {"gate_root": str(root), "subspace": subspace, "point": point}


def build_report(control: Path, phase: str) -> tuple[dict[str, Any], bool]:
    plan = read_json(control / "plan.json", "control plan")
    raw_cases = plan.get("cases")
    if not isinstance(raw_cases, list) or not raw_cases:
        fail("plan lacks non-empty cases list")
    cases = [normalise_case(case, index, control) for index, case in enumerate(raw_cases, 1)]
    ids = [case["id"] for case in cases]
    if len(set(ids)) != len(ids):
        fail("duplicate plan case id")
    selected = applicable(cases, phase)
    results = [case_result(case) for case in selected]
    compared_n = (6, 7) if phase == "final" else (int(phase[-1]),)
    cross_run = {str(nm): comparison_receipts(plan, nm) for nm in compared_n}
    grouped: dict[tuple[Any, ...], list[dict[str, Any]]] = {}
    for result in results:
        grouped.setdefault(config_key(result), []).append(result)
    configs = []
    for key, rows in sorted(grouped.items(), key=lambda entry: str(entry[0])):
        item = {"role": key[0], "nm": key[1], "sector": key[2], "cores": key[3],
                **metric_summary(rows)}
        configs.append(item)
    # Every N phase evaluates its own preregistered performance comparison
    # before releasing the next N.  Missing a speedup target does not erase a
    # valid numerical benchmark; it records optimization_approved=false.
    numerical_completed = True
    gate_plan = plan
    if phase != "final":
        phase_nm = int(phase[-1])
        gate_plan = dict(plan)
        prereg = dict(plan.get("pre_registered_gates", {}))
        prereg["cold_speedup"] = [
            spec for spec in prereg.get("cold_speedup", [])
            if isinstance(spec, dict) and spec.get("baseline", {}).get("nm") == phase_nm
        ]
        gate_plan["pre_registered_gates"] = prereg
    gates = comparison_gates(results, gate_plan)
    optimization_approved = all(
        item["passed"] for values in gates.values() if isinstance(values, list) for item in values
    )
    report = {"schema": 1, "control": str(control.resolve()), "phase": phase,
              "numerical_completed": numerical_completed,
              "optimization_approved": optimization_approved,
              "physical_accepted": False, "memory_fraction_limit": MAX_MEMORY_FRACTION,
              "wall_cv_limit_percent": MAX_WALL_CV_PERCENT,
              "case_count": len(results), "cases": results,
              "configurations": configs, "preregistered_gates": gates,
              "cross_run_comparisons": cross_run}
    return report, numerical_completed


def atomic_publish(path: Path, payload: dict[str, Any]) -> None:
    if path.exists() or path.is_symlink() or Path(str(path) + ".complete.sha256").exists():
        fail(f"refusing to overwrite output: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    content = (json.dumps(payload, sort_keys=True, indent=2) + "\n").encode("utf-8")
    fd, temporary = tempfile.mkstemp(prefix=path.name + ".tmp.", dir=path.parent)
    try:
        with os.fdopen(fd, "wb") as stream:
            stream.write(content)
            stream.flush()
            os.fsync(stream.fileno())
        os.link(temporary, path)
        marker = Path(str(path) + ".complete.sha256")
        marker.write_text(hashlib.sha256(content).hexdigest() + "\n", encoding="ascii")
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("control", type=Path, help="control directory containing plan.json")
    parser.add_argument("--phase", choices=PHASES, required=True,
                        help="aggregate N6, N7, or the final full matrix")
    parser.add_argument("--output", type=Path,
                        help="new report path (default: CONTROL/matrix_<phase>.json)")
    args = parser.parse_args(argv)
    output = args.output or args.control / f"matrix_{args.phase.lower()}.json"
    try:
        report, completed = build_report(args.control, args.phase)
    except (OSError, ValueError, KeyError) as exc:
        report = {"schema": 1, "control": str(args.control), "phase": args.phase,
                  "numerical_completed": False, "optimization_approved": False,
                  "physical_accepted": False, "error": str(exc)}
        try:
            atomic_publish(output, report)
        except (OSError, ValueError) as publish_exc:
            print(json.dumps({**report, "publish_error": str(publish_exc)}, sort_keys=True))
            return 2
        print(json.dumps(report, sort_keys=True))
        return 1
    atomic_publish(output, report)
    print(json.dumps(report, sort_keys=True))
    return 0 if completed else 1


if __name__ == "__main__":
    sys.exit(main())
