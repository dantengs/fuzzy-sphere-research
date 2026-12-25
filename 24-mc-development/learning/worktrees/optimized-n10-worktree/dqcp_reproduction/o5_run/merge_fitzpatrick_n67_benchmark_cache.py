#!/usr/bin/env python3
"""Validate and hard-link the exact seven N=6 or N=7 benchmark shards."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import sys
import tempfile

import check_fitzpatrick_sector_shard as base
from check_fitzpatrick_n67_sector_shard import check


def parse_source(value):
    if "=" not in value:
        raise argparse.ArgumentTypeError("source must be TAG=ROOT")
    tag, root = value.split("=", 1)
    if tag not in base.SECTORS or not root:
        raise argparse.ArgumentTypeError("invalid source specification")
    return tag, Path(root)


def publish_manifest(directory, payload):
    path = directory / "merge_manifest.json"
    data = (json.dumps(payload, sort_keys=True, indent=2) + "\n").encode("utf-8")
    path.write_bytes(data)
    (directory / "merge_manifest.json.complete.sha256").write_text(
        hashlib.sha256(data).hexdigest() + "\n", encoding="ascii")


def merge(destination, snapshot, nm, source_items):
    destination, snapshot = Path(destination), Path(snapshot)
    if nm not in (6, 7):
        raise ValueError("only N=6 or N=7 merges are accepted")
    sources = dict(source_items)
    if set(sources) != set(base.SECTORS) or len(source_items) != len(base.SECTORS):
        raise ValueError("merge requires each of the exact seven sectors once")
    if destination.exists() or destination.is_symlink():
        raise ValueError("merged cache destination already exists")
    parent = destination.parent.resolve(strict=True)

    validated = {}
    for tag in sorted(base.SECTORS):
        validated[tag] = check(sources[tag], nm, tag, snapshot)
        if Path(validated[tag]["cache_data"]).stat().st_dev != parent.stat().st_dev:
            raise ValueError("hard-link merge requires every shard on the destination filesystem")

    temporary = Path(tempfile.mkdtemp(prefix=destination.name + ".tmp.", dir=parent))
    try:
        for tag in sorted(base.SECTORS):
            result = validated[tag]
            data = Path(result["cache_data"])
            marker = Path(result["cache_marker"])
            linked_data = temporary / data.name
            linked_marker = temporary / marker.name
            os.link(data, linked_data)
            os.link(marker, linked_marker)
            if (linked_data.stat().st_ino != data.stat().st_ino or
                    linked_marker.stat().st_ino != marker.stat().st_ino):
                raise ValueError("hard-link inode invariant failed")
        if (len(list(temporary.glob("*.fitzec"))) != 7 or
                len(list(temporary.glob("*.fitzec.complete.sha256"))) != 7):
            raise ValueError("merged cache does not contain exact expected seven")
        payload = {
            "merge_passed": True,
            "schema": 1,
            "nm": nm,
            "cutoff": {"source": 48, "target": 48, "anchor": 96},
            "snapshot": str(snapshot.resolve()),
            "physical_accepted": False,
            "scope": "fixed-coupling N=6/7 benchmark cache only",
            "merge": "validated same-filesystem hard links; exact expected seven",
            "sectors": validated,
        }
        publish_manifest(temporary, payload)
        os.rename(temporary, destination)
    except Exception:
        raise
    return payload


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("destination", type=Path)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("nm", type=int, choices=(6, 7))
    parser.add_argument("--source", action="append", type=parse_source, required=True)
    args = parser.parse_args(argv)
    try:
        result = merge(args.destination, args.snapshot, args.nm, args.source)
        print(json.dumps(result, sort_keys=True))
        return 0
    except (OSError, ValueError, KeyError) as exc:
        print(json.dumps({"merge_passed": False, "physical_accepted": False,
                          "error": str(exc)}, sort_keys=True))
        return 1


if __name__ == "__main__":
    sys.exit(main())
