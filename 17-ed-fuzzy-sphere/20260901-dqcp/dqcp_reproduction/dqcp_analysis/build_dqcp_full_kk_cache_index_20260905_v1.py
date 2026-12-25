#!/usr/bin/env python3
"""Resolve the three validated N10 zero caches into a strict reusable index."""
from __future__ import annotations
import argparse
import csv
import hashlib
import re
from pathlib import Path

MODEL = "so5_dqcp_sp4_half_filled"
ROOTS = {1: "clusterseu_prod_20260905_kk_n10_zero_s01",
         2: "clusterseu_prod_20260905_kk_n10_zero_s02",
         13: "clusterseu_prod_20260905_kk_n10_zero_s13"}
LINE = re.compile(r"^([0-9a-f]{64})  ([A-Za-z0-9][A-Za-z0-9_.-]*)$")

def sha(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()

def meta(path: Path) -> dict[str, str]:
    result = {}
    for line in path.read_text(encoding="ascii").splitlines():
        key, sep, value = line.partition("=")
        if not sep or key in result:
            raise ValueError(f"bad marker {path}")
        result[key] = value
    return result

def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--results-root", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        raise ValueError("refuse overwrite")
    output = []
    for index, name in ROOTS.items():
        root = (args.results_root / name).resolve()
        if not root.is_dir() or root.is_symlink():
            raise ValueError("invalid zero cache root")
        manifest, validated, success = root / "sha256.txt", root / "VALIDATED", root / "SUCCESS"
        if validated.read_bytes() != success.read_bytes():
            raise ValueError("zero cache markers differ")
        marker = meta(success)
        if marker.get("status") != "PASS" or marker.get("manifest_sha256") != sha(manifest):
            raise ValueError("unbound zero cache manifest")
        entries = {}
        raw = manifest.read_bytes()
        if b"\r" in raw or b"\0" in raw or not raw.endswith(b"\n"):
            raise ValueError("noncanonical manifest bytes")
        for rawline in raw[:-1].split(b"\n"):
            match = LINE.fullmatch(rawline.decode("ascii"))
            if not match or match.group(2) in entries:
                raise ValueError("malformed/duplicate manifest entry")
            entries[match.group(2)] = match.group(1)
        state, metadata = f"zero_sector_{index:02d}_states.jls", f"zero_sector_{index:02d}.csv"
        if state not in entries or metadata not in entries:
            raise ValueError("zero cache payload absent")
        for filename, expected in entries.items():
            path = root / filename
            if path.parent != root or not path.is_file() or path.is_symlink() or sha(path) != expected:
                raise ValueError("zero cache payload hash mismatch")
        with (root / metadata).open(newline="", encoding="utf-8") as handle:
            metadata_rows = list(csv.DictReader(handle))
        labels = {1: (1, 1, 1, 1, 1), 2: (1, 1, 1, 1, -1),
                  13: (-1, 1, 1, -1, 1)}[index]
        metadata_row = metadata_rows[0] if len(metadata_rows) == 1 else {}
        metadata_labels = tuple(int(metadata_row.get(name, 0)) for name in
                                ("particle_hole","cartan_x1","cartan_x2","exchange_x","rotation_y"))
        if len(metadata_rows) != 1 or int(metadata_row.get("nm", 0)) != 10 or \
                int(metadata_row.get("nf", 0)) != 4 or int(metadata_row.get("ne", 0)) != 20 or \
                float(metadata_row.get("u0", "nan")) != 1.0 or float(metadata_row.get("v0", "nan")) != -0.9437 or \
                int(metadata_row.get("state_count", 0)) <= 0 or metadata_labels != labels or \
                metadata_row.get("states_file") != state:
            raise ValueError("zero cache metadata identity/state_count mismatch")
        output.append(dict(schema_version=1, model_id=MODEL, nm=10, particle_hole=labels[0],
            cartan_x1=labels[1], cartan_x2=labels[2], exchange_x=labels[3], rotation_y=labels[4],
            state_path=str(root / state), state_sha256=entries[state], metadata_path=str(root / metadata),
            metadata_sha256=entries[metadata],state_count=metadata_row["state_count"],validated="true"))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("x", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(output[0]))
        writer.writeheader(); writer.writerows(output)
    print("status=PASS caches=3")

if __name__ == "__main__":
    main()
