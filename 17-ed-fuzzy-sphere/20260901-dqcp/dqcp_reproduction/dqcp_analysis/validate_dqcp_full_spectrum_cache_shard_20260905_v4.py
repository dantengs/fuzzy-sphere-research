#!/usr/bin/env python3
"""Fail-closed validator for one two-sector, 72-state cache shard."""
from __future__ import annotations

import argparse
import csv
import hashlib
from pathlib import Path

MODEL = "so5_dqcp_sp4_half_filled"


def rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        result = list(csv.DictReader(handle))
    if not result:
        raise ValueError(f"empty {path}")
    return result


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--nm", type=int, required=True)
    parser.add_argument("--shard-id", required=True)
    args = parser.parse_args()
    root = args.run_dir.resolve()
    provenance_path = root / "cache_provenance.csv"
    levels_path = root / "sector_levels.csv"
    run_path = root / "run_provenance.csv"
    provenance = rows(provenance_path)
    levels = rows(levels_path)
    run = rows(run_path)
    if len(provenance) != 2 or len(levels) != 144 or len(run) != 1:
        raise ValueError("cache shard must contain two 72-state sectors")
    run_row = run[0]
    if run_row["schema_version"] != "dqcp-full-spectrum-kk/v1" or \
            run_row["model_id"] != MODEL or int(run_row["nm"]) != args.nm or \
            run_row["shard_id"] != args.shard_id or run_row["stage"] != "cache-only" or \
            int(run_row["nstates"]) != 72 or int(run_row["ncv"]) != 160 or \
            int(run_row["num_th"]) != 48 or float(run_row["delta_max"]) != 5.5:
        raise ValueError("run provenance contract mismatch")
    label_names = ("particle_hole", "cartan_x1", "cartan_x2", "exchange_x", "rotation_y")
    identities = {tuple(int(row[name]) for name in label_names) for row in provenance}
    if len(identities) != 2 or {identity[-1] for identity in identities} != {-1, 1} or \
            len({identity[:-1] for identity in identities}) != 1:
        raise ValueError("cache shard is not one opposite-Ry sector pair")
    for row in provenance:
        if row["schema_version"] != "dqcp-full-spectrum-kk/v1" or row["model_id"] != MODEL or \
                int(row["nm"]) != args.nm or row["shard_id"] != args.shard_id or \
                int(row["state_count"]) != 72 or float(row["max_h_residual"]) > 5e-7 or \
                float(row["max_l2_residual"]) > 5e-7 or float(row["max_c2_residual"]) > 5e-7 or \
                float(row["state_orthogonality_error"]) > 1e-8:
            raise ValueError("cache provenance numerical/identity gate failed")
        for path_name, hash_name in (("state_path", "state_sha256"),
                                     ("metadata_path", "metadata_sha256")):
            path = Path(row[path_name])
            if not path.is_absolute() or not path.is_file() or path.is_symlink() or \
                    sha256(path) != row[hash_name]:
                raise ValueError("cache provenance hash/path gate failed")
    per_sector: dict[tuple[int, ...], list[dict[str, str]]] = {}
    for row in levels:
        identity = tuple(int(row[name]) for name in label_names)
        per_sector.setdefault(identity, []).append(row)
        if row["model_id"] != MODEL or int(row["nm"]) != args.nm or \
                row["shard_id"] != args.shard_id or int(row["ell"]) < 0 or \
                float(row["h_residual"]) > 5e-7 or float(row["l2_residual"]) > 5e-7 or \
                float(row["c2_residual"]) > 5e-7:
            raise ValueError("cache level numerical/identity gate failed")
    if set(per_sector) != identities or any(len(group) != 72 for group in per_sector.values()) or \
            any(sorted(int(row["state_index"]) for row in group) != list(range(1, 73))
                for group in per_sector.values()):
        raise ValueError("cache level state indexing/coverage mismatch")
    print(f"status=PASS_PRECHECK nm={args.nm} shard={args.shard_id} sectors=2 levels=144")


if __name__ == "__main__":
    main()
