#!/usr/bin/env python3
"""Stream A/C' Hpsi and C2psi vectors without loading either full vector."""
from __future__ import annotations

from array import array
import hashlib
import json
import math
from pathlib import Path
import sys

DIM = 158_405_709
CHUNK_VALUES = 1_048_576


def compare(a_path: Path, b_path: Path, dim: int) -> dict[str, object]:
    expected_bytes = 8 * dim
    if a_path.stat().st_size != expected_bytes or b_path.stat().st_size != expected_bytes:
        raise ValueError("vector byte size does not match the exact block dimension")
    a_hash = hashlib.sha256()
    b_hash = hashlib.sha256()
    delta2 = norm_a2 = norm_b2 = maxabs = 0.0
    count = 0
    with a_path.open("rb") as a_file, b_path.open("rb") as b_file:
        while True:
            a_bytes = a_file.read(CHUNK_VALUES * 8)
            b_bytes = b_file.read(CHUNK_VALUES * 8)
            if len(a_bytes) != len(b_bytes):
                raise ValueError("vector stream lengths diverged")
            if not a_bytes:
                break
            a_hash.update(a_bytes)
            b_hash.update(b_bytes)
            a_values = array("d")
            b_values = array("d")
            a_values.frombytes(a_bytes)
            b_values.frombytes(b_bytes)
            for av, bv in zip(a_values, b_values):
                if not math.isfinite(av) or not math.isfinite(bv):
                    raise ValueError("nonfinite vector component")
                diff = av - bv
                delta2 += diff * diff
                norm_a2 += av * av
                norm_b2 += bv * bv
                maxabs = max(maxabs, abs(diff))
            count += len(a_values)
    if count != dim:
        raise ValueError("vector element count mismatch")
    actual_a, actual_b = a_hash.hexdigest(), b_hash.hexdigest()
    if actual_a != a_path.with_name(a_path.name + ".sha256").read_text().strip():
        raise ValueError("baseline output SHA mismatch")
    if actual_b != b_path.with_name(b_path.name + ".sha256").read_text().strip():
        raise ValueError("corrected output SHA mismatch")
    if norm_a2 == 0:
        raise ValueError("zero baseline output norm")
    return {
        "dimension": dim,
        "baseline_sha256": actual_a,
        "corrected_sha256": actual_b,
        "baseline_norm": math.sqrt(norm_a2),
        "corrected_norm": math.sqrt(norm_b2),
        "relative_l2_vs_baseline": math.sqrt(delta2 / norm_a2),
        "max_abs_difference": maxabs,
    }


def main() -> None:
    if len(sys.argv) != 3:
        raise SystemExit("usage: compare_n12_pair_vectors.py BASE_PAIR_CKPT CORRECTED_PAIR_CKPT")
    if sys.byteorder != "little":
        raise SystemExit("raw Float64 inputs require a little-endian host")
    baseline, corrected = map(Path, sys.argv[1:])
    result = {
        name: compare(baseline / f"{name}.f64", corrected / f"{name}.f64", DIM)
        for name in ("hpsi", "c2psi")
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
