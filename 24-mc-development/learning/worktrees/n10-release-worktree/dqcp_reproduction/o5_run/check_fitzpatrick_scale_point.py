#!/usr/bin/env python3
"""Fail closed on incomplete/invalid cache-only fixed-coupling O5 diagnostics.

This operational gate never grants physical acceptance or cutoff convergence.
The existing scalar cutoff audit is separate and does not itself require that
reported local-acceptance flags are true; this gate explicitly does.
"""
import hashlib
import json
from pathlib import Path
import sys

from audit_fitzpatrick_continuation import (
    BUILD_PROVENANCE_FIELDS, MODERN_FLAGS, ORDINARY_O5_IDENTIFIERS,
    number, read_rows, validate_row,
)


def digest(path):
    value = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def check(root, nm, snapshot):
    for name in ("generator_ope_comparison.csv", f"n{nm}_projected_states.csv", f"n{nm}_projection.toml"):
        path = root / name
        marker = path.with_name(path.name + ".complete.sha256")
        if path.is_symlink() or marker.is_symlink() or not path.is_file() or not marker.is_file():
            raise ValueError(f"incomplete/linked artifact: {name}")
        if marker.read_text(encoding="ascii").strip() != digest(path):
            raise ValueError(f"hash mismatch: {name}")
    rows = read_rows(root)
    if set(rows) != {nm}:
        raise ValueError("wrong or mixed system sizes")
    row = rows[nm]
    validated = validate_row(row)
    if validated["legacy"] or validated["scale"] != "current":
        raise ValueError("requires modern current-normalized output")
    for field, expected in ORDINARY_O5_IDENTIFIERS.items():
        if row.get(field) != expected:
            raise ValueError(f"wrong model provenance: {field}")
    if any(field not in row for field in BUILD_PROVENANCE_FIELDS):
        raise ValueError("missing build provenance")
    project = snapshot / "dqcp_reproduction"
    expected_build = {
        "generator_source_sha256": digest(project / "o5_run/o5_fitzpatrick_generator.jl"),
        "manifest_sha256": digest(project / "Manifest.toml"),
        "julia_version": "1.10.12", "fuzzified_version": "1.3.0",
    }
    for field, expected in expected_build.items():
        if row[field] != expected:
            raise ValueError(f"build mismatch: {field}")
    for field, expected in (("u1", .197), ("h1", -.0985), ("scalar_delta_max", 4.2), ("eig_tol", 1e-8)):
        if number(row, field) != expected:
            raise ValueError(f"changed fixed-point setting: {field}")
    for field in (*MODERN_FLAGS, "generator_fit_accepted", "d3singlet_bracketed",
                  "window_covered_singlet", "window_covered_vector", "window_covered_t2"):
        if row.get(field, "").lower() != "true":
            raise ValueError(f"rejected gate: {field}; {row.get('rejection_reasons', '')}")
    for field in ("physical_accepted", "extrapolation_accepted"):
        if row.get(field, "").lower() != "false":
            raise ValueError(f"unexpected physical acceptance: {field}")
    if number(row, "eigencache_hits") != 7 or number(row, "eigensolve_seconds_total") != 0:
        raise ValueError("point was not reconstructed from all seven validated caches")
    return {"nm": nm, "local_gate_passed": True, "verified_small_artifacts": 3,
            "physical_accepted": False, "scope": "fixed-coupling numerical diagnostic only"}


def main(argv):
    if len(argv) != 3:
        raise SystemExit("usage: check_fitzpatrick_scale_point.py POINT_DIR NM SNAPSHOT")
    try:
        result = check(Path(argv[0]), int(argv[1]), Path(argv[2]))
    except (OSError, ValueError, KeyError) as exc:
        print(json.dumps({"local_gate_passed": False, "physical_accepted": False, "error": str(exc)}))
        return 1
    print(json.dumps(result))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
