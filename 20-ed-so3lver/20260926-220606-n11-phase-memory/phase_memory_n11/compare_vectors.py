#!/usr/bin/env python3
"""Stream a full Float64 A/B/C Hψ and C2ψ comparison without NumPy."""

import argparse
import array
import csv
import hashlib
import json
import math
from pathlib import Path


def receipt(path):
    with (path / "receipt.tsv").open(newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    return {row["key"]: row["value"] for row in rows}


def sha256_file(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def vector_difference(left, right):
    if left.stat().st_size != right.stat().st_size or left.stat().st_size % 8:
        raise ValueError(f"Float64 byte length mismatch: {left}, {right}")
    count = left.stat().st_size // 8
    maximum = 0.0
    num = den = 0.0
    with left.open("rb") as first, right.open("rb") as second:
        while True:
            a_bytes = first.read(8 * 65536)
            b_bytes = second.read(8 * 65536)
            if not a_bytes:
                break
            a = array.array("d")
            b = array.array("d")
            a.frombytes(a_bytes)
            b.frombytes(b_bytes)
            diffs = [x - y for x, y in zip(a, b)]
            maximum = max(maximum, max(map(abs, diffs), default=0.0))
            num += math.fsum(d * d for d in diffs)
            den += math.fsum(x * x for x in a)
    return {"elements": count, "max_abs": maximum,
            "relative_l2": math.sqrt(num / den) if den else math.sqrt(num)}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("baseline", type=Path)
    parser.add_argument("phased", type=Path)
    parser.add_argument("tiled", type=Path, nargs="?")
    parser.add_argument("--relative-tolerance", type=float, default=1e-11)
    args = parser.parse_args()
    paths = [args.baseline, args.phased] + ([args.tiled] if args.tiled else [])
    receipts = [receipt(path) for path in paths]
    for path, item in zip(paths, receipts):
        for vector in ("psi", "hpsi", "c2psi"):
            if sha256_file(path / f"{vector}.f64") != item[f"{vector}_sha256"]:
                raise ValueError(f"Vector checksum mismatch: {path}/{vector}.f64")
    common = ("N", "g", "sA", "sB", "L", "dimension", "segment_payload_sha256",
              "frozen_runner_sha256", "c2_helper_sha256", "julia_version",
              "julia_threads", "blas_threads", "psi_sha256", "harness_sha256")
    for key in common:
        if len({item[key] for item in receipts}) != 1:
            raise ValueError(f"Nonmatching run identity: {key}")
    if [r["mode"] for r in receipts[:2]] != ["baseline", "phased"]:
        raise ValueError("Expected baseline then phased")
    if args.tiled and receipts[2]["mode"] != "phased":
        raise ValueError("Expected tiled package in phased mode")
    if int(receipts[0]["dimension"]) * 8 != (args.baseline / "hpsi.f64").stat().st_size:
        raise ValueError("Unexpected Hψ dimension")
    results = []
    for label, path in zip(("B_vs_A", "C_vs_A"), paths[1:]):
        for vector in ("hpsi", "c2psi"):
            data = vector_difference(args.baseline / f"{vector}.f64",
                                     path / f"{vector}.f64")
            data.update({"comparison": label, "vector": vector})
            results.append(data)
    accepted = all(item["relative_l2"] <= args.relative_tolerance for item in results)
    output = {"accepted": accepted, "relative_tolerance": args.relative_tolerance,
              "identity": {key: receipts[0][key] for key in common},
              "package_source_tree_sha256": [r["package_source_tree_sha256"] for r in receipts],
              "comparisons": results}
    print(json.dumps(output, indent=2, ensure_ascii=False))
    if not accepted:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
