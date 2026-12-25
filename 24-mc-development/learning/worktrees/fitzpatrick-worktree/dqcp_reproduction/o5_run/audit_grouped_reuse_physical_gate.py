#!/usr/bin/env python3
"""Fail-closed audit of grouped-reuse N=6/N=7 subspace TOML reports."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
import tomllib


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def finite_le(value: object, limit: float, name: str) -> float:
    result = float(value)
    require(math.isfinite(result) and 0.0 <= result <= limit,
            f"{name}={result} exceeds {limit} or is invalid")
    return result


def verify_marker(path: Path) -> str:
    marker = Path(str(path) + ".complete.sha256")
    require(marker.is_file(), f"missing report marker: {marker}")
    expected = marker.read_text(encoding="ascii").strip()
    require(len(expected) == 64 and all(c in "0123456789abcdef" for c in expected),
            f"malformed report marker: {marker}")
    actual = hashlib.sha256(path.read_bytes()).hexdigest()
    require(expected == actual, f"report SHA-256 mismatch: {path}")
    return actual


def audit_canonical(report: dict, side: str, residual_tolerance: float,
                    loaded_states: int) -> dict[str, float]:
    result: dict[str, float] = {}
    for observable, residual_key in (("h", "h_residual"),
                                     ("l2", "l2_residual"),
                                     ("c2", "c2_residual")):
        section = report[f"{side}_canonical_{observable}"]
        declared = finite_le(section[residual_key], residual_tolerance,
                             f"{side}.{observable}.{residual_key}")
        values = [finite_le(value, residual_tolerance,
                            f"{side}.{observable}.per_state[{index}]")
                  for index, value in enumerate(
                      section[f"per_state_{residual_key}"], start=1)]
        require(len(values) == loaded_states,
                f"{side}.{observable} residual vector has {len(values)} states")
        require(math.isclose(max(values), declared, rel_tol=1e-12, abs_tol=1e-18),
                f"{side}.{observable} declared maximum does not match per-state data")
        shift_key = {"h": "energy_shift", "l2": "l2_shift", "c2": "c2_shift"}[observable]
        shift = float(section[shift_key])
        require(math.isfinite(shift) and shift >= 0.0,
                f"{side}.{observable}.{shift_key} is invalid")
        result[residual_key] = declared
        result[shift_key] = shift
    return result


def audit_report(path: Path, expected_nm: int, require_marker: bool) -> dict:
    require(path.is_file(), f"missing report: {path}")
    report = tomllib.loads(path.read_text(encoding="utf-8"))
    require(report["nm"] == expected_nm, f"wrong N in {path}")
    require(report["passed"] is True and report["subspace_passed"] is True,
            f"report did not pass: {path}")
    require(report["physical_accepted"] is False,
            "comparator must not grant scientific physical acceptance")
    require(report["subspace_failures"] == [], "subspace failures are not empty")
    loaded_reference = int(report["reference_loaded_state_count"])
    loaded_candidate = int(report["candidate_loaded_state_count"])
    require(loaded_reference == loaded_candidate == 128,
            "both caches must contain the 128-state oversolve")
    requested = int(report["comparison_state_limit_requested"])
    selected = int(report["comparison_state_limit"])
    accepted = int(report["accepted_complete_state_count"])
    require(requested == 96 and requested <= selected < 128,
            "comparison prefix is outside the declared 96-to-127 range")
    require(int(report["comparison_state_limit_extension"]) == selected - requested,
            "comparison extension is inconsistent")
    require(report["prefix_completeness_proven"] is True,
            "prefix completeness was not proven")
    energy_tolerance = float(report["energy_cluster_tolerance"])
    for key in ("reference_prefix_boundary_gap", "candidate_prefix_boundary_gap",
                "joint_prefix_boundary_gap"):
        require(float(report[key]) > energy_tolerance,
                f"{key} does not certify a complete prefix")

    spectrum_tolerance = float(report["spectrum_tolerance"])
    label_tolerance = float(report["label_tolerance"])
    principal_tolerance = float(report["principal_sine_tolerance"])
    residual_tolerance = float(report["residual_tolerance"])
    max_spectrum = finite_le(report["max_spectrum_difference"], spectrum_tolerance,
                             "max_spectrum_difference")
    max_l2 = finite_le(report["max_label_l2_difference"], label_tolerance,
                       "max_label_l2_difference")
    max_c2 = finite_le(report["max_label_c2_difference"], label_tolerance,
                       "max_label_c2_difference")
    max_sine = finite_le(report["max_sin_principal_angle"], principal_tolerance,
                         "max_sin_principal_angle")

    clusters = report["clusters"]
    require(len(clusters) == int(report["cluster_count"]),
            "cluster_count does not match the cluster table")
    reference_indices: list[int] = []
    candidate_indices: list[int] = []
    for cluster in clusters:
        dimension = int(cluster["dimension"])
        require(dimension > 0, "empty cluster")
        require(int(cluster["reference_last"]) - int(cluster["reference_first"]) + 1 == dimension,
                "reference cluster range/dimension mismatch")
        require(int(cluster["candidate_last"]) - int(cluster["candidate_first"]) + 1 == dimension,
                "candidate cluster range/dimension mismatch")
        reference_indices.extend(range(int(cluster["reference_first"]),
                                       int(cluster["reference_last"]) + 1))
        candidate_indices.extend(range(int(cluster["candidate_first"]),
                                       int(cluster["candidate_last"]) + 1))
        finite_le(cluster["max_spectrum_difference"], spectrum_tolerance,
                  "cluster.max_spectrum_difference")
        finite_le(cluster["max_label_l2_difference"], label_tolerance,
                  "cluster.max_label_l2_difference")
        finite_le(cluster["max_label_c2_difference"], label_tolerance,
                  "cluster.max_label_c2_difference")
        finite_le(cluster["max_sin_principal_angle"], principal_tolerance,
                  "cluster.max_sin_principal_angle")
        require(sum(int(block["dimension"]) for block in cluster["label_blocks"]) == dimension,
                "label blocks do not cover their energy cluster")
        for block in cluster["label_blocks"]:
            block_dimension = int(block["dimension"])
            require(int(block["union_rank"]) == block_dimension,
                    "principal-angle union rank mismatch")
            finite_le(block["max_sin_principal_angle"], principal_tolerance,
                      "label_block.max_sin_principal_angle")
    expected_indices = list(range(1, selected + 1))
    require(reference_indices == expected_indices and candidate_indices == expected_indices,
            "cluster ranges do not exactly cover the selected prefix")
    require(sum(int(cluster["dimension"]) for cluster in clusters) == accepted == selected,
            "cluster dimensions do not sum to the accepted prefix")

    for side in ("reference", "candidate"):
        stored = report[f"{side}_stored_residual_maxima"]
        for key in ("h_residual", "l2_residual", "c2_residual"):
            finite_le(stored[key], residual_tolerance, f"{side}.stored.{key}")
    reference_canonical = audit_canonical(report, "reference", residual_tolerance, 128)
    candidate_canonical = audit_canonical(report, "candidate", residual_tolerance, 128)
    require(Path(report["reference_entry"]).name == Path(report["candidate_entry"]).name,
            "baseline and candidate cache identity keys differ")
    digest = verify_marker(path) if require_marker else hashlib.sha256(path.read_bytes()).hexdigest()
    return {
        "nm": expected_nm, "loaded_states": 128, "requested_states": requested,
        "accepted_complete_states": accepted, "cluster_count": len(clusters),
        "max_spectrum_difference": max_spectrum,
        "max_label_l2_difference": max_l2, "max_label_c2_difference": max_c2,
        "max_sin_principal_angle": max_sine,
        "reference_canonical": reference_canonical,
        "candidate_canonical": candidate_canonical,
        "report_sha256": digest,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("n6_report", type=Path)
    parser.add_argument("n7_report", type=Path)
    parser.add_argument("--require-markers", action="store_true")
    args = parser.parse_args()
    summaries = [audit_report(args.n6_report, 6, args.require_markers),
                 audit_report(args.n7_report, 7, args.require_markers)]
    print(json.dumps({"passed": True, "reports": summaries}, sort_keys=True))


if __name__ == "__main__":
    main()
