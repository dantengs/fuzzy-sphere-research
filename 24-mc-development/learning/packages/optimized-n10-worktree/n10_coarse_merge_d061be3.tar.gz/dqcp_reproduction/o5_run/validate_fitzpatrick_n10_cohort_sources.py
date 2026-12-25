#!/usr/bin/env python3
"""Read-only, full-data eligibility gate for one current N10 cohort merge."""
import argparse
import json
from pathlib import Path

from fitzpatrick_n10_cohort_contract import (
    COHORT_STATES, SECTOR_TAGS, canonical, require_cohort,
)
from merge_fitzpatrick_n10_cohort_cache import parse_source, validate_source
import fitzpatrick_n10_retry_contract as retry


def check(snapshot, cohort, filesystem_parent, source_items, replacement_authority=None):
    snapshot = Path(snapshot).resolve(strict=True)
    filesystem_parent = Path(filesystem_parent).resolve(strict=True)
    require_cohort(cohort)
    sources = dict(source_items)
    if len(source_items) != 7 or set(sources) != set(SECTOR_TAGS):
        raise ValueError("source gate requires each exact-seven sector once")
    resolved_roots = [Path(sources[tag]).resolve(strict=True) for tag in SECTOR_TAGS]
    if len(set(resolved_roots)) != 7:
        raise ValueError("source gate requires seven distinct sector roots")
    filesystem_device = filesystem_parent.stat().st_dev
    sectors = {}
    authority = None
    if replacement_authority is not None:
        if cohort != "fine":
            raise ValueError("replacement authority is permitted only for fine:00p")
        authority = Path(replacement_authority).resolve(strict=True)
    for tag in SECTOR_TAGS:
        root = resolved_roots[SECTOR_TAGS.index(tag)]
        expected_root = filesystem_parent / f"n10{cohort}_f7e1013_b5d7c7f49b076610_{tag}"
        use_authority = authority if tag == "00p" else None
        if root != expected_root and use_authority is None:
            raise ValueError("source root is not the authorized current-wave identity")
        result = validate_source(root, cohort, tag, snapshot, replacement_authority=use_authority)
        if Path(result["cache_data"]).stat().st_dev != filesystem_device:
            raise ValueError("source cache and merge destination filesystem differ")
        sectors[tag] = {
            "root": str(root),
            "states": COHORT_STATES[cohort][tag],
            "cache_sha256": result["cache_sha256"],
            "cache_bytes": result["cache_bytes"],
            "identity_digest": result["identity_digest"],
            "gate_sha256": result["gate_sha256"],
            "launch_meta_sha256": result["launch_meta_sha256"],
        }
        if use_authority is not None:
            sectors[tag]["replacement_authority_sha256"] = result["replacement_authority_sha256"]
            sectors[tag]["retry_resource_gate_sha256"] = result["retry_resource_gate_sha256"]
    return {
        "schema": 1, "source_gate_passed": True, "nm": 10,
        "cohort": cohort, "state_map": COHORT_STATES[cohort],
        "snapshot": str(snapshot), "sector_count": 7,
        "physical_accepted": False, "sectors": sectors,
    }


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("cohort", choices=sorted(COHORT_STATES))
    parser.add_argument("filesystem_parent", type=Path)
    parser.add_argument("--source", action="append", type=parse_source, required=True)
    parser.add_argument("--replacement-authority", type=Path)
    args = parser.parse_args(argv)
    try:
        print(canonical(check(args.snapshot, args.cohort, args.filesystem_parent, args.source,
                              args.replacement_authority)))
        return 0
    except (OSError, ValueError, KeyError, json.JSONDecodeError) as exc:
        print(canonical({"source_gate_passed": False, "physical_accepted": False,
                         "error": str(exc)}))
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
