#!/usr/bin/env python3
"""Re-stream every N10 cohort cache SHA before a reviewed point can run."""
import argparse
import json
from pathlib import Path
import re

from check_fitzpatrick_sector_shard import (
    HEX64, SOURCE_NAMES, cache_sector_tag, float_bits, read_identity,
)
from fitzpatrick_n10_cohort_contract import (
    COHORT_CUTOFFS, COHORT_STATES, JULIA_VERSION, SECTOR_TAGS,
    canonical, create_complete_json, digest, require_cohort,
)


def require_small_complete(path):
    path = Path(path)
    marker = Path(str(path) + ".complete.sha256")
    if path.is_symlink() or marker.is_symlink() or not path.is_file() or not marker.is_file():
        raise ValueError("missing or linked immutable receipt artifact")
    if marker.read_text(encoding="ascii").strip() != digest(path):
        raise ValueError("immutable receipt marker mismatch")
    return marker


def read_data_marker(data):
    marker = Path(str(data) + ".complete.sha256")
    if data.is_symlink() or marker.is_symlink() or not data.is_file() or not marker.is_file():
        raise ValueError("missing or linked merged cache artifact")
    parts = marker.read_text(encoding="ascii").strip().split()
    if len(parts) != 3 or not HEX64.fullmatch(parts[0]) or not parts[1].isdigit() or not HEX64.fullmatch(parts[2]):
        raise ValueError("malformed merged cache marker")
    if int(parts[1]) != data.stat().st_size:
        raise ValueError("merged cache size marker mismatch")
    return marker, parts


def scan(cache, snapshot, cohort, verify_data):
    cache, snapshot = Path(cache), Path(snapshot)
    require_cohort(cohort)
    if cache.is_symlink() or not cache.is_dir():
        raise ValueError("merged cache is missing or linked")
    manifest = cache / "merge_manifest.json"
    manifest_marker = require_small_complete(manifest)
    manifest_payload = json.loads(manifest.read_text(encoding="utf-8"))
    expected_manifest = {
        "schema": 2, "merge_passed": True, "nm": 10, "cohort": cohort,
        "cutoff": COHORT_CUTOFFS[cohort], "state_map": COHORT_STATES[cohort],
        "julia_version": JULIA_VERSION, "snapshot": str(snapshot.resolve()),
        "physical_accepted": False,
    }
    for key, value in expected_manifest.items():
        if manifest_payload.get(key) != value:
            raise ValueError(f"merged manifest mismatch: {key}")
    sectors = manifest_payload.get("sectors")
    if not isinstance(sectors, dict) or set(sectors) != set(SECTOR_TAGS):
        raise ValueError("merged manifest lacks exact-seven sectors")
    data_files = sorted(cache.glob("*.fitzec"))
    marker_files = sorted(cache.glob("*.fitzec.complete.sha256"))
    if len(data_files) != 7 or len(marker_files) != 7:
        raise ValueError("merged cache lacks exact-seven data/marker pairs")
    project = snapshot / "dqcp_reproduction"
    expected_sources = {name: digest(project / "o5_run" / name) for name in SOURCE_NAMES}
    files, seen = [], set()
    for data in data_files:
        marker, parts = read_data_marker(data)
        name = re.fullmatch(r"nm10_(.+)_([0-9a-f]{64})\.fitzec", data.name)
        if name is None or name.group(2) != parts[2]:
            raise ValueError("merged cache filename identity mismatch")
        actual = digest(data) if verify_data else None
        if verify_data and actual != parts[0]:
            raise ValueError("merged cache full data SHA256 mismatch")
        tables = read_identity(data)
        identity, sector = tables["identity"], tables.get("identity.sector", {})
        # Match embedded quantum numbers, never filename position or source-root text.
        from check_fitzpatrick_sector_shard import SECTORS
        matched = [tag for tag in SECTOR_TAGS
                   if sector == SECTORS[tag][0]
                   and identity.get("state_count") == COHORT_STATES[cohort][tag]
                   and identity.get("requested_nstates") == COHORT_STATES[cohort][tag]]
        if len(matched) != 1:
            raise ValueError("merged embedded sector/state identity mismatch")
        tag = matched[0]
        if tag in seen or name.group(1) != cache_sector_tag(sector):
            raise ValueError("duplicate or malformed merged sector identity")
        required_identity = {
            "schema": 1, "nm": 10, "julia_version": JULIA_VERSION,
            "u1_bits": float_bits(.197), "h1_bits": float_bits(-.0985),
            "eig_tol_bits": float_bits(1e-8), "requested_ncv": 0,
            "effective_ncv": 2 * COHORT_STATES[cohort][tag],
            "project_sha256": digest(project / "Project.toml"),
            "manifest_sha256": digest(project / "Manifest.toml"),
        }
        for key, value in required_identity.items():
            if identity.get(key) != value:
                raise ValueError(f"merged embedded identity mismatch: {key}")
        if tables.get("identity.sources", {}) != expected_sources:
            raise ValueError("merged embedded numerical-source identity mismatch")
        manifest_sector = sectors[tag]
        if (manifest_sector.get("cache_sha256") != parts[0]
                or manifest_sector.get("cache_bytes") != int(parts[1])
                or manifest_sector.get("identity_digest") != parts[2]
                or manifest_sector.get("states") != COHORT_STATES[cohort][tag]):
            raise ValueError("merged manifest/cache identity mismatch")
        seen.add(tag)
        files.append({
            "sector": tag, "name": data.name, "bytes": int(parts[1]),
            "data_sha256": parts[0], "marker_sha256": digest(marker),
            "identity_digest": parts[2], "identity": {
                "nm": identity.get("nm"), "state_count": identity.get("state_count"),
                "requested_nstates": identity.get("requested_nstates"),
                "basis_dimension": identity.get("basis_dimension"),
                "julia_version": identity.get("julia_version"),
            },
        })
    if seen != set(SECTOR_TAGS):
        raise ValueError("merged cache exact-seven coverage drift")
    return {
        "schema": 2, "receipt_passed": True, "nm": 10, "cohort": cohort,
        "cutoff": COHORT_CUTOFFS[cohort], "state_map": COHORT_STATES[cohort],
        "julia_version": JULIA_VERSION, "snapshot": str(snapshot.resolve()),
        "source_cache": str(cache.resolve()), "verify_data": bool(verify_data),
        "merge_manifest_sha256": digest(manifest),
        "merge_manifest_marker_sha256": digest(manifest_marker),
        "physical_accepted": False, "files": sorted(files, key=lambda row: row["sector"]),
    }


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("cache", type=Path)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("cohort", choices=sorted(COHORT_STATES))
    parser.add_argument("--expected", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--verify-data", action="store_true")
    args = parser.parse_args(argv)
    try:
        result = scan(args.cache, args.snapshot, args.cohort, args.verify_data)
        if args.expected:
            expected = json.loads(args.expected.read_text(encoding="utf-8"))
            if canonical(expected) != canonical(result):
                raise ValueError("expected cohort receipt drift")
        if args.output:
            create_complete_json(args.output, result)
        print(canonical(result))
        return 0
    except (OSError, ValueError, KeyError, json.JSONDecodeError) as exc:
        print(json.dumps({"receipt_passed": False, "physical_accepted": False,
                          "error": str(exc)}, sort_keys=True))
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
