#!/usr/bin/env python3
"""Compare optional fresh-process H/C2 B2 actions with immutable A."""

import argparse
import json
from pathlib import Path

from compare_vectors import receipt, sha256_file, vector_difference


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("baseline_A", type=Path)
    parser.add_argument("b2_H", type=Path)
    parser.add_argument("b2_C2", type=Path)
    parser.add_argument("--relative-tolerance", type=float, default=1e-11)
    parser.add_argument("--absolute-tolerance", type=float, default=1e-8)
    args = parser.parse_args()
    paths = (args.baseline_A, args.b2_H, args.b2_C2)
    rows = tuple(receipt(path) for path in paths)
    identity = ("N", "g", "sA", "sB", "L", "dimension", "segment_payload_sha256",
                "frozen_runner_sha256", "c2_helper_sha256", "package_source_tree_sha256",
                "julia_version", "julia_threads", "blas_threads", "psi_sha256")
    for key in identity:
        if len({row[key] for row in rows}) != 1:
            raise ValueError(f"A/B2 identity mismatch: {key}")
    if tuple(row["mode"] for row in rows) != ("baseline", "H", "C2"):
        raise ValueError("Expected baseline A, B2 H, B2 C2")
    for path, row in zip(paths, rows):
        for vector in ("psi",) + (("hpsi", "c2psi") if row["mode"] == "baseline"
                                 else (("hpsi",) if row["mode"] == "H" else ("c2psi",))):
            file = path / f"{vector}.f64"
            if sha256_file(file) != row[f"{vector}_sha256"]:
                raise ValueError(f"Vector checksum mismatch: {file}")
            if file.stat().st_size != 8 * int(row["dimension"]):
                raise ValueError(f"Vector dimension mismatch: {file}")
    results = []
    for vector, path in (("hpsi", args.b2_H), ("c2psi", args.b2_C2)):
        item = vector_difference(args.baseline_A / f"{vector}.f64", path / f"{vector}.f64")
        item["vector"] = vector
        results.append(item)
    accepted = all(item["relative_l2"] <= args.relative_tolerance and
                   item["max_abs"] <= args.absolute_tolerance for item in results)
    print(json.dumps({"accepted": accepted,
                      "relative_tolerance": args.relative_tolerance,
                      "absolute_tolerance": args.absolute_tolerance,
                      "identity": {key: rows[0][key] for key in identity},
                      "comparisons": results}, indent=2, ensure_ascii=False))
    if not accepted:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
