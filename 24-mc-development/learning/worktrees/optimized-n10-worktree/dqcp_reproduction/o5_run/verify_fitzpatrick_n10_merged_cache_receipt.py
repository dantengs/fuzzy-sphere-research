#!/usr/bin/env python3
"""Create or verify the immutable-byte receipt for the N10 merged cache.

The cache completion markers contain the full data SHA-256.  This tool still
recomputes each data digest at the three trust boundaries used by the release:
pre-submit, immediately before the held job's numerical work, and immediately
after it.  It deliberately does not copy or stage cache data.
"""
import argparse
import hashlib
import json
from pathlib import Path
import re
import sys

from check_fitzpatrick_sector_shard import (
    HEX64, SECTORS, cache_sector_tag, digest, read_identity,
)


def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"))


def small_digest(path):
    return digest(path)


def require_marker(path, expected_digest=None):
    marker = Path(str(path) + ".complete.sha256")
    if path.is_symlink() or marker.is_symlink() or not path.is_file() or not marker.is_file():
        raise ValueError(f"missing or linked artifact: {path.name}")
    value = marker.read_text(encoding="ascii").strip()
    if not HEX64.fullmatch(value) or value != small_digest(path):
        raise ValueError(f"completion marker mismatch: {path.name}")
    if expected_digest is not None and value != expected_digest:
        raise ValueError(f"reviewed completion marker drift: {path.name}")
    return marker, value


def scan(cache, snapshot, verify_data):
    cache, snapshot = Path(cache), Path(snapshot)
    if cache.is_symlink() or not cache.is_dir():
        raise ValueError("merged cache is missing or linked")
    manifest = cache / "merge_manifest.json"
    manifest_marker, manifest_digest = require_marker(manifest)
    payload = json.loads(manifest.read_text(encoding="utf-8"))
    if (payload.get("merge_passed") is not True or payload.get("nm") != 10
            or payload.get("cutoff") != {"source": 48, "target": 48, "anchor": 96}
            or payload.get("snapshot") != str(snapshot.resolve())):
        raise ValueError("merged manifest identity mismatch")
    sectors = payload.get("sectors")
    if not isinstance(sectors, dict) or set(sectors) != set(SECTORS):
        raise ValueError("merged manifest lacks exact seven sectors")
    data_files = sorted(cache.glob("*.fitzec"))
    markers = sorted(cache.glob("*.fitzec.complete.sha256"))
    if len(data_files) != 7 or len(markers) != 7:
        raise ValueError("merged cache lacks exact seven data/marker pairs")
    files = []
    seen = set()
    for data in data_files:
        marker = Path(str(data) + ".complete.sha256")
        if marker not in markers or data.is_symlink() or marker.is_symlink() or not marker.is_file():
            raise ValueError("invalid merged data/marker pairing")
        match = re.fullmatch(r"nm10_(.+)_([0-9a-f]{64})\.fitzec", data.name)
        if not match:
            raise ValueError("merged cache filename identity mismatch")
        parts = marker.read_text(encoding="ascii").strip().split()
        if len(parts) != 3 or not HEX64.fullmatch(parts[0]) or not parts[1].isdigit() or not HEX64.fullmatch(parts[2]):
            raise ValueError("malformed merged cache marker")
        if int(parts[1]) != data.stat().st_size or parts[2] != match.group(2):
            raise ValueError("merged cache marker byte/identity mismatch")
        tables = read_identity(data)
        identity, sector_identity = tables["identity"], tables.get("identity.sector", {})
        matching = [tag for tag, (sector, states) in SECTORS.items()
                    if sector_identity == sector and identity.get("state_count") == states
                    and identity.get("requested_nstates") == states]
        if len(matching) != 1 or match.group(1) != cache_sector_tag(SECTORS[matching[0]][0]):
            raise ValueError("merged cache embedded sector identity mismatch")
        tag = matching[0]
        if tag in seen or sectors[tag].get("cache_sha256") != parts[0] or sectors[tag].get("cache_bytes") != int(parts[1]):
            raise ValueError("merged manifest/cache receipt mismatch")
        seen.add(tag)
        actual = digest(data) if verify_data else None
        if verify_data and actual != parts[0]:
            raise ValueError("merged cache data SHA256 mismatch")
        files.append({
            "sector": tag, "name": data.name, "bytes": int(parts[1]),
            "data_sha256": parts[0], "marker_sha256": small_digest(marker),
            "identity_digest": parts[2], "identity": {
                "schema": identity.get("schema"), "nm": identity.get("nm"),
                "state_count": identity.get("state_count"),
                "requested_nstates": identity.get("requested_nstates"),
                "basis_dimension": identity.get("basis_dimension"),
                "julia_version": identity.get("julia_version"),
                "u1_bits": identity.get("u1_bits"), "h1_bits": identity.get("h1_bits"),
                "eig_tol_bits": identity.get("eig_tol_bits"),
            },
        })
    if seen != set(SECTORS):
        raise ValueError("merged cache sector coverage drift")
    return {
        "schema": 1, "snapshot": str(snapshot.resolve()), "source_cache": str(cache.resolve()),
        "merge_manifest_sha256": manifest_digest,
        "merge_manifest_marker_sha256": small_digest(manifest_marker),
        "files": sorted(files, key=lambda item: item["name"]),
    }


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("cache", type=Path)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("--expected", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--verify-data", action="store_true")
    args = parser.parse_args(argv)
    try:
        result = scan(args.cache, args.snapshot, args.verify_data)
        rendered = canonical(result)
        if args.expected:
            expected = canonical(json.loads(args.expected.read_text(encoding="utf-8")))
            if expected != rendered:
                raise ValueError("reviewed merged-cache receipt drift")
        if args.output:
            if args.output.exists() or args.output.is_symlink():
                raise ValueError("refusing to overwrite cache receipt report")
            args.output.write_text(rendered + "\n", encoding="utf-8")
        print(rendered)
        return 0
    except (OSError, ValueError, KeyError, json.JSONDecodeError) as exc:
        print(json.dumps({"cache_receipt_passed": False, "error": str(exc)}, sort_keys=True))
        return 1


if __name__ == "__main__":
    sys.exit(main())
