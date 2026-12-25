#!/usr/bin/env python3
"""Fail-closed independent validator for a published DQCP exact census."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path


SCHEMA = "dqcp-exact-sector-census/v1"
MODEL_ID = "so5_dqcp_sp4_half_filled"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        result = list(csv.DictReader(handle))
    if not result:
        raise ValueError(f"empty CSV: {path}")
    return result


def validate(root: Path, expected_nm: int) -> dict[str, object]:
    root = root.resolve()
    if not root.is_dir() or root.is_symlink():
        raise ValueError("result root must be a real directory")
    required = {
        "summary.json", "provenance.json", "group_traces.csv",
        "sector_dimensions.csv", "pair_dimensions.csv", "vector_bytes.csv",
        "structural_estimates.csv", "artifact_manifest.json", "SUCCESS",
    }
    actual = {path.name for path in root.iterdir()}
    if actual != required or any((root / name).is_symlink() for name in required):
        raise ValueError(f"result file set mismatch: {sorted(actual ^ required)}")
    manifest_path = root / "artifact_manifest.json"
    success = (root / "SUCCESS").read_text(encoding="ascii").strip()
    if success != f"PASS {sha256(manifest_path)}":
        raise ValueError("SUCCESS/manifest digest mismatch")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if manifest.get("schema_version") != SCHEMA or manifest.get("model_id") != MODEL_ID:
        raise ValueError("artifact manifest identity mismatch")
    expected_artifacts = required - {"artifact_manifest.json", "SUCCESS"}
    records = manifest.get("artifacts", [])
    if {record["name"] for record in records} != expected_artifacts:
        raise ValueError("artifact manifest file set mismatch")
    for record in records:
        path = root / record["name"]
        if path.stat().st_size != int(record["bytes"]) or sha256(path) != record["sha256"]:
            raise ValueError(f"artifact integrity mismatch: {path.name}")

    summary = json.loads((root / "summary.json").read_text(encoding="utf-8"))
    if summary.get("schema_version") != SCHEMA or summary.get("model_id") != MODEL_ID:
        raise ValueError("summary identity mismatch")
    if int(summary["nm"]) != expected_nm or int(summary["nf"]) != 4 or int(summary["ne"]) != 2 * expected_nm:
        raise ValueError("summary model-size mismatch")
    if not summary["all_group_traces_agree"] or not summary["all_sector_dimensions_agree"]:
        raise ValueError("summary counter agreement gate failed")
    if expected_nm == 11 and int(summary["diagonal_configuration_count"]) != 4_226_944_256:
        raise ValueError("N=11 diagonal configuration count mismatch")

    traces = rows(root / "group_traces.csv")
    sectors = rows(root / "sector_dimensions.csv")
    pairs = rows(root / "pair_dimensions.csv")
    vectors = rows(root / "vector_bytes.csv")
    estimates = rows(root / "structural_estimates.csv")
    if (len(traces), len(sectors), len(pairs), len(vectors), len(estimates)) != (32, 20, 10, 80, 10):
        raise ValueError("published row-count contract failed")
    for row in traces:
        if row["agreement"] != "True" or int(row["generating_function_trace"]) != int(row["character_burnside_trace"]):
            raise ValueError("group trace disagreement")
    dimensions: dict[int, int] = {}
    for row in sectors:
        if row["agreement"] != "True":
            raise ValueError("sector agreement flag failed")
        first = int(row["generating_function_dimension"])
        second = int(row["character_burnside_dimension"])
        if first != second or first < 0:
            raise ValueError("sector dimension gate failed")
        dimensions[int(row["sector_index"])] = first
    if set(dimensions) != set(range(1, 21)):
        raise ValueError("sector index coverage failed")
    pair_dimensions = []
    for row in pairs:
        plus = int(row["sector_index_plus"])
        minus = int(row["sector_index_minus"])
        value = int(row["pair_basis_dimension_sum"])
        if int(row["plus_basis_dimension"]) != dimensions[plus] or int(row["minus_basis_dimension"]) != dimensions[minus]:
            raise ValueError("pair/sector dimension mismatch")
        if value != dimensions[plus] + dimensions[minus]:
            raise ValueError("pair sum mismatch")
        pair_dimensions.append(value)
    if sum(pair_dimensions) != int(summary["ten_pair_dimension_sum"]):
        raise ValueError("ten-pair sum mismatch")
    if min(pair_dimensions) != int(summary["smallest_pair_dimension"]) or max(pair_dimensions) != int(summary["largest_pair_dimension"]):
        raise ValueError("pair extrema mismatch")
    if bool(summary["review_required"]) != (max(pair_dimensions) > 540_200_000):
        raise ValueError("review threshold mismatch")
    if bool(summary["architecture_stop"]) != (max(pair_dimensions) > 665_000_000):
        raise ValueError("architecture stop threshold mismatch")

    provenance = json.loads((root / "provenance.json").read_text(encoding="utf-8"))
    source_hashes = provenance.get("source_hashes", {})
    if len(source_hashes) < 3 or any(len(digest) != 64 for digest in source_hashes.values()):
        raise ValueError("source provenance is incomplete")
    return {
        "status": "PASS",
        "nm": expected_nm,
        "diagonal_configuration_count": int(summary["diagonal_configuration_count"]),
        "ten_pair_dimension_sum": sum(pair_dimensions),
        "largest_pair_dimension": max(pair_dimensions),
        "artifact_manifest_sha256": sha256(manifest_path),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--result", required=True, type=Path)
    parser.add_argument("--nm", required=True, type=int)
    args = parser.parse_args()
    print(json.dumps(validate(args.result, args.nm), sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
