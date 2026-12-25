#!/usr/bin/env python3
"""Build a strict reusable cache index from one internally validated shard."""
from __future__ import annotations

import argparse
import csv
import hashlib
from pathlib import Path

MODEL = "so5_dqcp_sp4_half_filled"
LABELS = ("particle_hole", "cartan_x1", "cartan_x2", "exchange_x", "rotation_y")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cache-dir", type=Path, required=True)
    parser.add_argument("--nm", type=int, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        raise ValueError("refuse overwrite")
    output = []
    for metadata_path in sorted(args.cache_dir.glob("*_metadata.csv")):
        with metadata_path.open(newline="", encoding="utf-8") as handle:
            records = list(csv.DictReader(handle))
        if len(records) != 1:
            raise ValueError("metadata must contain one row")
        row = records[0]
        state_path = metadata_path.with_name(row["states_file"])
        if metadata_path.is_symlink() or not state_path.is_file() or state_path.is_symlink():
            raise ValueError("invalid seed cache path")
        if row["model_id"] != MODEL or int(row["nm"]) != args.nm or \
                int(row["state_count"]) != 72 or float(row["max_h_residual"]) > 5e-7 or \
                float(row["max_l2_residual"]) > 5e-7 or float(row["max_c2_residual"]) > 5e-7 or \
                float(row["max_state_norm_error"]) > 1e-8 or \
                float(row.get("postorthogonality_error", "inf")) > 1e-8:
            raise ValueError("seed cache numerical/identity gate failed")
        output.append({"schema_version": 1, "model_id": MODEL, "nm": args.nm,
            **{name: int(row[name]) for name in LABELS},
            "state_path": str(state_path.resolve()), "state_sha256": sha256(state_path),
            "metadata_path": str(metadata_path.resolve()), "metadata_sha256": sha256(metadata_path),
            "state_count": row["state_count"], "validated": "true"})
    if len(output) != 2 or len({tuple(row[name] for name in LABELS) for row in output}) != 2:
        raise ValueError("seed shard must provide exactly two sectors")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("x", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(output[0]))
        writer.writeheader()
        writer.writerows(output)
    print(f"status=PASS caches={len(output)}")


if __name__ == "__main__":
    main()
