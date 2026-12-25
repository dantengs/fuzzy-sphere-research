#!/usr/bin/env python3
"""Fail-closed point gate and deterministic point-replay comparison.

``single POINT_DIR N SNAPSHOT OUTPUT`` runs the existing strict scale-point
gate, then writes a new immutable JSON receipt and its SHA-256 marker.

``compare PLAN [OUTPUT]`` compares the nine cache-only point repeats described
by a JSON plan.  The plan must name one N=6 or N=7, exactly c24/c48/c96 x
r1/r2/r3 points, and designate c48/r1 as the reference::

  {"nm": 7, "snapshot": "/immutable/snapshot", "reference_id": "c48-r1", "points": [
    {"id": "c24-r1", "cores": 24, "repeat": 1, "root": "/..."}
  ]}

The optional OUTPUT overrides ``point_replay_compare.json`` beside PLAN.
The comparison is numerical reproducibility evidence only; it never grants
physical acceptance.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import sys
import tempfile
from typing import Any

import check_fitzpatrick_scale_point as strict_gate
from parse_n67_toml import loads as parse_toml


ATOL = RTOL = 1e-9
HEX64 = re.compile(r"^[0-9a-f]{64}$")

# These fields describe scheduling, cache I/O, or elapsed work rather than the
# fixed-coupling numerical result.  ``num_th`` necessarily differs by c24/48/96.
PURE_PERFORMANCE_FIELDS = {
    "num_th", "workspace_seconds", "eigensolve_seconds_total",
    "diagonalization_seconds_total", "compute_seconds", "seed_read_bytes_total",
    "seed_write_bytes_total", "seed_read_seconds_total", "seed_write_seconds_total",
}
PERFORMANCE_PREFIXES = ("eigensolve_seconds_", "warm_start_")
REPRESENTATION_ONLY_FIELDS = (
    "*.projected_coefficients.real_column_major",
    "*.projected_coefficients.imag_column_major",
)

# These are integer-valued invariant/result fields.  They must not silently
# pass merely because e.g. "3" and "3.0" are numerically close.
INTEGER_FIELDS = {
    "nm", "nstates", "target_nstates", "anchor_nstates", "constraint_rank",
    "constraint_count", "l1_singlet_count", "projection_dim_singlet",
    "projection_dim_vector", "projection_dim_t2", "threshold_dim_singlet",
    "threshold_dim_vector", "threshold_dim_t2", "singlet_scalar_count",
    "vector_scalar_count", "tensor2_scalar_count", "singlet_scalar_count_unfiltered",
    "vector_scalar_count_unfiltered", "tensor2_scalar_count_unfiltered",
    "lambda_rank_singlet", "lambda_rank_vector", "lambda_rank_t2", "ncv",
}


def digest(path: Path) -> str:
    value = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def regular(path: Path, label: str) -> None:
    if path.is_symlink() or not path.is_file():
        raise ValueError(f"missing or linked {label}: {path}")


def verified_artifact(path: Path, label: str) -> str:
    regular(path, label)
    marker = Path(str(path) + ".complete.sha256")
    regular(marker, f"{label} marker")
    expected = marker.read_text(encoding="ascii").strip()
    actual = digest(path)
    if not HEX64.fullmatch(expected) or expected != actual:
        raise ValueError(f"hash mismatch: {label}")
    return actual


def atomic_publish(path: Path, payload: dict[str, Any]) -> None:
    """Publish JSON and marker without replacing any existing evidence."""
    marker = Path(str(path) + ".complete.sha256")
    if path.exists() or path.is_symlink() or marker.exists() or marker.is_symlink():
        raise ValueError(f"refusing to overwrite output: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    content = (json.dumps(payload, indent=2, sort_keys=True) + "\n").encode("utf-8")
    fd, temporary = tempfile.mkstemp(prefix=path.name + ".tmp.", dir=path.parent)
    marker_tmp: str | None = None
    try:
        with os.fdopen(fd, "wb") as stream:
            stream.write(content)
            stream.flush()
            os.fsync(stream.fileno())
        # link is exclusive and atomic: a racing writer cannot replace evidence.
        os.link(temporary, path)
        marker_fd, marker_tmp = tempfile.mkstemp(prefix=marker.name + ".tmp.", dir=path.parent)
        with os.fdopen(marker_fd, "w", encoding="ascii", newline="\n") as stream:
            stream.write(hashlib.sha256(content).hexdigest() + "\n")
            stream.flush()
            os.fsync(stream.fileno())
        os.link(marker_tmp, marker)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)
        if marker_tmp is not None and os.path.exists(marker_tmp):
            os.unlink(marker_tmp)


def point_csv(point: Path, nm: int) -> tuple[dict[str, str], dict[str, str]]:
    """Return the one validated generator row plus its three small digests."""
    # The strict gate checks all three artifacts and their completion markers.
    csv_path = point / "generator_ope_comparison.csv"
    csv_digest = verified_artifact(csv_path, "generator CSV")
    rows = strict_gate.read_rows(point)
    if set(rows) != {nm}:
        raise ValueError("wrong or mixed system sizes")
    row = rows[nm]
    strict_gate.validate_row(row)
    artifacts = {"generator_ope_comparison.csv": csv_digest}
    for name in (f"n{nm}_projected_states.csv", f"n{nm}_projection.toml"):
        artifacts[name] = verified_artifact(point / name, name)
    return row, artifacts


def single(point: Path, nm: int, snapshot: Path) -> dict[str, Any]:
    if nm not in (6, 7):
        raise ValueError("only N=6 or N=7 point receipts are accepted")
    result = dict(strict_gate.check(point, nm, snapshot))
    row, artifacts = point_csv(point, nm)
    # strict_gate.check already requires these exact cache-only invariants; copy
    # them from the immutable CSV so downstream plan gates can verify them.
    hits = strict_gate.number(row, "eigencache_hits")
    eigensolve = strict_gate.number(row, "eigensolve_seconds_total")
    if hits != 7 or eigensolve != 0:
        raise ValueError("point is not a seven-cache, zero-eigensolve replay")
    result.update({
        "schema": 1, "nm": nm, "local_gate_passed": True,
        "eigencache_hits": 7, "eigensolve_seconds_total": 0,
        "small_artifact_sha256": artifacts,
        "physical_accepted": False,
        "scope": "fixed-coupling N=6/7 cache-only point receipt only",
    })
    return result


def is_performance_field(name: str) -> bool:
    return name in PURE_PERFORMANCE_FIELDS or name.startswith(PERFORMANCE_PREFIXES)


def parse_finite_float(value: str, field: str) -> float:
    try:
        result = float(value)
    except ValueError as exc:
        raise ValueError(f"{field}: not numeric") from exc
    if not math.isfinite(result):
        raise ValueError(f"{field}: nonfinite numeric value")
    return result


def numeric_vector(value: str, field: str) -> list[float] | None:
    if ";" not in value:
        return None
    parts = value.split(";")
    if not parts or any(part == "" for part in parts):
        raise ValueError(f"{field}: malformed semicolon vector")
    try:
        return [parse_finite_float(part, field) for part in parts]
    except ValueError:
        # Descriptive TOML/CSV strings may legitimately contain semicolons.
        # When only one side is a genuine numeric vector, compare_cell still
        # reports a shape mismatch; two textual values remain exact strings.
        return None


def compare_cell(field: str, reference: str, candidate: str) -> str | None:
    """Return an error string, or None when an invariant cell agrees."""
    if field in INTEGER_FIELDS:
        if not re.fullmatch(r"-?\d+", reference) or not re.fullmatch(r"-?\d+", candidate):
            return f"{field}: integer encoding required"
        return None if reference == candidate else f"{field}: integer mismatch"
    ref_vector = numeric_vector(reference, field)
    candidate_vector = numeric_vector(candidate, field)
    if ref_vector is not None or candidate_vector is not None:
        if ref_vector is None or candidate_vector is None or len(ref_vector) != len(candidate_vector):
            return f"{field}: vector shape mismatch"
        for index, (left, right) in enumerate(zip(ref_vector, candidate_vector)):
            if not math.isclose(left, right, rel_tol=RTOL, abs_tol=ATOL):
                return f"{field}[{index}]: float mismatch"
        return None
    try:
        left, right = parse_finite_float(reference, field), parse_finite_float(candidate, field)
    except ValueError:
        # Classification/provenance/Boolean fields are values, not numbers.
        return None if reference == candidate else f"{field}: string/classification mismatch"
    return None if math.isclose(left, right, rel_tol=RTOL, abs_tol=ATOL) else f"{field}: float mismatch"


def compare_nested(label: str, reference: Any, candidate: Any, errors: list[str]) -> None:
    """Tolerance-aware comparison for TOML arrays/tables and primitive cells."""
    if isinstance(reference, dict) or isinstance(candidate, dict):
        if not isinstance(reference, dict) or not isinstance(candidate, dict) or set(reference) != set(candidate):
            errors.append(f"{label}: table keys mismatch")
            return
        for key in sorted(reference):
            if label == "projection.summary" and is_performance_field(key):
                continue
            # These coordinates are defined only up to the sign/phase of each
            # small projected eigenvector.  Preserve and compare the table
            # shape, while the invariant projected-state CSV and projector
            # matrix are checked separately below/alongside this table.
            if label.endswith(".projected_coefficients") and key in {
                    "real_column_major", "imag_column_major"}:
                continue
            compare_nested(f"{label}.{key}", reference[key], candidate[key], errors)
        return
    if isinstance(reference, list) or isinstance(candidate, list):
        if not isinstance(reference, list) or not isinstance(candidate, list) or len(reference) != len(candidate):
            errors.append(f"{label}: array shape mismatch")
            return
        for index, (left, right) in enumerate(zip(reference, candidate)):
            compare_nested(f"{label}[{index}]", left, right, errors)
        return
    if isinstance(reference, bool) or isinstance(candidate, bool):
        if type(reference) is not type(candidate) or reference != candidate:
            errors.append(f"{label}: Boolean mismatch")
        return
    if isinstance(reference, int) or isinstance(candidate, int):
        if type(reference) is not type(candidate) or reference != candidate:
            errors.append(f"{label}: integer mismatch")
        return
    if isinstance(reference, float) or isinstance(candidate, float):
        try:
            left, right = float(reference), float(candidate)
        except (TypeError, ValueError):
            errors.append(f"{label}: numeric type mismatch")
            return
        if not math.isfinite(left) or not math.isfinite(right) or not math.isclose(left, right, rel_tol=RTOL, abs_tol=ATOL):
            errors.append(f"{label}: float mismatch")
        return
    issue = compare_cell(label, str(reference), str(candidate))
    if issue:
        errors.append(issue)


def compare_projected_csv(reference: Path, candidate: Path, errors: list[str]) -> None:
    with reference.open(encoding="utf-8", newline="") as stream:
        ref_reader = csv.DictReader(stream); ref_rows = list(ref_reader); ref_fields = ref_reader.fieldnames
    with candidate.open(encoding="utf-8", newline="") as stream:
        cand_reader = csv.DictReader(stream); cand_rows = list(cand_reader); cand_fields = cand_reader.fieldnames
    if ref_fields != cand_fields or len(ref_rows) != len(cand_rows):
        errors.append("projected_states.csv: header/row-count mismatch")
        return
    for index, (left, right) in enumerate(zip(ref_rows, cand_rows)):
        for field in ref_fields or ():
            issue = compare_cell(f"projected_states[{index}].{field}", left[field], right[field])
            if issue:
                errors.append(issue)


def compare_projection_toml(reference: Path, candidate: Path, errors: list[str]) -> None:
    compare_nested("projection", parse_toml(reference.read_text(encoding="utf-8")),
                   parse_toml(candidate.read_text(encoding="utf-8")), errors)


def root_from(plan_dir: Path, raw: Any) -> Path:
    if not isinstance(raw, str) or not raw:
        raise ValueError("point root must be a nonempty string")
    root = Path(raw)
    if not root.is_absolute():
        root = plan_dir / root
    if root.is_symlink() or not root.is_dir():
        raise ValueError(f"point root missing or linked: {root}")
    return root


def load_plan(path: Path) -> tuple[int, Path, list[dict[str, Any]], str]:
    regular(path, "replay plan")
    try:
        plan = json.loads(path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        raise ValueError("malformed replay plan") from exc
    if not isinstance(plan, dict) or plan.get("nm") not in (6, 7):
        raise ValueError("plan must specify nm=6 or nm=7")
    snapshot = root_from(path.parent, plan.get("snapshot"))
    points = plan.get("points")
    reference_id = plan.get("reference_id")
    if not isinstance(points, list) or len(points) != 9 or not isinstance(reference_id, str):
        raise ValueError("plan requires exactly nine points and a reference_id")
    expected = {(cores, repeat) for cores in (24, 48, 96) for repeat in (1, 2, 3)}
    seen: set[tuple[int, int]] = set()
    ids: set[str] = set()
    output: list[dict[str, Any]] = []
    for raw in points:
        if not isinstance(raw, dict):
            raise ValueError("point plan entry is not an object")
        item_id, cores, repeat = raw.get("id"), raw.get("cores"), raw.get("repeat")
        if not isinstance(item_id, str) or not item_id or item_id in ids:
            raise ValueError("point ids must be unique nonempty strings")
        if not isinstance(cores, int) or not isinstance(repeat, int) or (cores, repeat) not in expected:
            raise ValueError("plan points must be c24/c48/c96 x r1/r2/r3")
        ids.add(item_id)
        seen.add((cores, repeat))
        output.append({"id": item_id, "cores": cores, "repeat": repeat,
                       "root": root_from(path.parent, raw.get("root"))})
    if seen != expected:
        raise ValueError("plan must contain each core/repeat combination exactly once")
    reference = next((item for item in output if item["id"] == reference_id), None)
    if reference is None or reference["cores"] != 48 or reference["repeat"] != 1:
        raise ValueError("reference_id must designate the c48/r1 point")
    return int(plan["nm"]), snapshot, output, reference_id


def compare(plan_path: Path) -> dict[str, Any]:
    nm, snapshot, points, reference_id = load_plan(plan_path)
    checked: list[dict[str, Any]] = []
    for point in points:
        # Compare calls the same strict validation path as ``single`` rather
        # than accepting a caller-provided receipt that might be stale.
        strict_gate.check(point["root"], nm, snapshot)
        row, artifacts = point_csv(point["root"], nm)
        hits = strict_gate.number(row, "eigencache_hits")
        elapsed = strict_gate.number(row, "eigensolve_seconds_total")
        if hits != 7 or elapsed != 0:
            raise ValueError(f"{point['id']}: not an all-hit zero-eigensolve point")
        checked.append({**point, "row": row, "artifacts": artifacts})
    reference = next(item for item in checked if item["id"] == reference_id)
    comparisons = []
    all_passed = True
    for point in checked:
        errors: list[str] = []
        # Compare projected states/Gram evidence numerically.  Exact SHA values
        # remain in the receipt as integrity evidence but are not an invalid
        # column-by-column degeneracy test.
        compare_projected_csv(
            reference["root"] / f"n{nm}_projected_states.csv",
            point["root"] / f"n{nm}_projected_states.csv", errors)
        compare_projection_toml(
            reference["root"] / f"n{nm}_projection.toml",
            point["root"] / f"n{nm}_projection.toml", errors)
        ref_fields, fields = set(reference["row"]), set(point["row"])
        if fields != ref_fields:
            errors.append("generator CSV header mismatch")
        for field in sorted(ref_fields | fields):
            if field not in reference["row"] or field not in point["row"] or is_performance_field(field):
                continue
            issue = compare_cell(field, reference["row"][field], point["row"][field])
            if issue:
                errors.append(issue)
        passed = not errors
        all_passed = all_passed and passed
        comparisons.append({"id": point["id"], "cores": point["cores"], "repeat": point["repeat"],
                            "root": str(point["root"].resolve()), "passed": passed, "errors": errors,
                            "small_artifact_sha256": point["artifacts"]})
    return {
        "schema": 1, "nm": nm, "reference_id": reference_id,
        "point_count": len(checked), "atol": ATOL, "rtol": RTOL,
        "skipped_pure_performance_fields": sorted(PURE_PERFORMANCE_FIELDS) + ["eigensolve_seconds_*", "warm_start_*"],
        "skipped_representation_only_fields": list(REPRESENTATION_ONLY_FIELDS),
        "point_replay_compare_passed": all_passed, "physical_accepted": False,
        "scope": "N=6/7 deterministic cache-only point replay; not physical acceptance",
        "comparisons": comparisons,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    one = sub.add_parser("single")
    one.add_argument("point", type=Path)
    one.add_argument("nm", type=int, choices=(6, 7))
    one.add_argument("snapshot", type=Path)
    one.add_argument("output", type=Path)
    many = sub.add_parser("compare")
    many.add_argument("plan", type=Path)
    many.add_argument("output", type=Path, nargs="?")
    args = parser.parse_args(argv)
    output = args.output if args.command == "single" else (args.output or args.plan.parent / "point_replay_compare.json")
    try:
        payload = single(args.point, args.nm, args.snapshot) if args.command == "single" else compare(args.plan)
        atomic_publish(output, payload)
        print(json.dumps(payload, sort_keys=True))
        return 0 if (args.command == "single" or payload["point_replay_compare_passed"]) else 1
    except (OSError, ValueError, KeyError, csv.Error) as exc:
        key = "local_gate_passed" if args.command == "single" else "point_replay_compare_passed"
        payload = {"schema": 1, key: False, "physical_accepted": False, "error": str(exc)}
        try:
            atomic_publish(output, payload)
        except (OSError, ValueError) as publish_error:
            print(json.dumps({**payload, "publish_error": str(publish_error)}, sort_keys=True))
            return 2
        print(json.dumps(payload, sort_keys=True))
        return 1


if __name__ == "__main__":
    sys.exit(main())
