#!/usr/bin/env python3
"""Validate full actions for a later C run against immutable A and B."""

import argparse
import json
from pathlib import Path

from compare_vectors import receipt, sha256_file, vector_difference


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("baseline_A", type=Path)
    parser.add_argument("phased_B", type=Path)
    parser.add_argument("tiled_C", type=Path)
    parser.add_argument("--relative-tolerance", type=float, default=1e-11)
    parser.add_argument("--absolute-tolerance", type=float, default=1e-8)
    args = parser.parse_args()
    paths = (args.baseline_A, args.phased_B, args.tiled_C)
    rows = tuple(receipt(path) for path in paths)
    shared = ("N", "g", "sA", "sB", "L", "dimension", "segment_payload_sha256",
              "frozen_runner_sha256", "c2_helper_sha256", "julia_version",
              "julia_threads", "blas_threads", "psi_sha256", "harness_sha256")
    for key in shared:
        if len({row[key] for row in rows}) != 1:
            raise ValueError(f"A/B/C identity mismatch: {key}")
    if tuple(row["mode"] for row in rows) != ("baseline", "phased", "phased"):
        raise ValueError("Expected A baseline, B phased, C tiled phased")
    if rows[0]["package_source_tree_sha256"] != rows[1]["package_source_tree_sha256"]:
        raise ValueError("A and B must use one frozen package source tree")
    for path, row in zip(paths, rows):
        for vector in ("psi", "hpsi", "c2psi"):
            if sha256_file(path / f"{vector}.f64") != row[f"{vector}_sha256"]:
                raise ValueError(f"Vector checksum mismatch: {path}/{vector}.f64")
            if (path / f"{vector}.f64").stat().st_size != 8 * int(row["dimension"]):
                raise ValueError(f"Vector dimension mismatch: {path}/{vector}.f64")
    differences = []
    for label, reference, candidate in (("B_vs_A", 0, 1), ("C_vs_A", 0, 2),
                                        ("C_vs_B", 1, 2)):
        for vector in ("hpsi", "c2psi"):
            result = vector_difference(paths[reference] / f"{vector}.f64",
                                       paths[candidate] / f"{vector}.f64")
            result.update(comparison=label, vector=vector)
            differences.append(result)
    accepted = all(x["relative_l2"] <= args.relative_tolerance and
                   x["max_abs"] <= args.absolute_tolerance for x in differences)
    print(json.dumps({"accepted": accepted, "relative_tolerance": args.relative_tolerance,
                      "absolute_tolerance": args.absolute_tolerance,
                      "identity": {key: rows[0][key] for key in shared},
                      "package_source_tree_sha256": [r["package_source_tree_sha256"] for r in rows],
                      "comparisons": differences}, indent=2, ensure_ascii=False))
    if not accepted:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
