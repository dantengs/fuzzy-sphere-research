#!/usr/bin/env python3
"""Index only independently validated v4 caches for immutable v5 recovery reuse."""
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


def marker(path: Path) -> dict[str, str]:
    result: dict[str, str] = {}
    for line in path.read_text(encoding="ascii").splitlines():
        key, separator, value = line.partition("=")
        if not separator or not key or key in result:
            raise ValueError("malformed marker")
        result[key] = value
    return result


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--v4-root", type=Path, required=True)
    parser.add_argument("--nm", type=int, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        raise ValueError("refuse overwrite")
    output: list[dict[str, object]] = []
    for shard in sorted((args.v4_root / f"nm{args.nm}" / "shards").glob(f"n{args.nm}_pair_*_*")):
        success, validated, manifest = shard / "SUCCESS", shard / "VALIDATED", shard / "sha256.txt"
        if not success.is_file():
            continue
        status = marker(success)
        if status != marker(validated) or status.get("validator") != "independent-julia-v4" or \
                status.get("manifest_sha256") != sha256(manifest):
            raise ValueError("unbound v4 validation")
        with (shard / "cache_provenance.csv").open(newline="", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle))
        if len(rows) != 2:
            raise ValueError("validated shard lacks two cache rows")
        for row in rows:
            if row["model_id"] != MODEL or int(row["nm"]) != args.nm or int(row["state_count"]) != 72:
                raise ValueError("v4 cache identity mismatch")
            for path_name, hash_name in (("state_path", "state_sha256"), ("metadata_path", "metadata_sha256")):
                path = Path(row[path_name])
                if not path.is_absolute() or not path.is_file() or path.is_symlink() or sha256(path) != row[hash_name]:
                    raise ValueError("v4 cache changed")
            output.append({"schema_version": 1, "model_id": MODEL, "nm": args.nm,
                **{name: int(row[name]) for name in LABELS}, "state_path": row["state_path"],
                "state_sha256": row["state_sha256"], "metadata_path": row["metadata_path"],
                "metadata_sha256": row["metadata_sha256"], "state_count": 72, "validated": "true"})
    identities = {tuple(row[name] for name in LABELS) for row in output}
    if not output or len(identities) != len(output) or len(output) % 2:
        raise ValueError("invalid recovery cache coverage")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("x", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(output[0]))
        writer.writeheader(); writer.writerows(output)
    print(f"status=PASS nm={args.nm} caches={len(output)} pairs={len(output)//2}")


if __name__ == "__main__":
    main()
