#!/usr/bin/env python3
"""Validate and hard-link the exact seven N10 coarse eigencache shards."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys
import tempfile

from check_fitzpatrick_sector_shard import SECTORS, check


def parse_source(value):
    if "=" not in value:
        raise argparse.ArgumentTypeError("source must be TAG=ROOT::RECEIPT_REL::LOG_REL")
    tag, specification = value.split("=", 1)
    parts = specification.split("::")
    if tag not in SECTORS or len(parts) != 3 or not all(parts):
        raise argparse.ArgumentTypeError("invalid source specification")
    return tag, (Path(parts[0]), parts[1], parts[2])


def publish_manifest(directory, payload):
    path = directory / "merge_manifest.json"
    data = (json.dumps(payload, sort_keys=True, indent=2) + "\n").encode("utf-8")
    path.write_bytes(data)
    (directory / "merge_manifest.json.complete.sha256").write_text(
        hashlib.sha256(data).hexdigest() + "\n", encoding="ascii")


def merge(destination, snapshot, source_items):
    destination, snapshot = Path(destination), Path(snapshot)
    sources = dict(source_items)
    if set(sources) != set(SECTORS) or len(source_items) != len(SECTORS):
        raise ValueError("merge requires each of the exact seven sectors once")
    if destination.exists() or destination.is_symlink():
        raise ValueError("merged cache destination already exists")
    parent = destination.parent.resolve(strict=True)
    validated = {}
    for tag in sorted(SECTORS):
        root, receipt_relative, log_relative = sources[tag]
        validated[tag] = check(root, tag, snapshot, receipt_relative, log_relative)
        if Path(validated[tag]["cache_data"]).stat().st_dev != parent.stat().st_dev:
            raise ValueError("hard-link merge requires every shard on the destination filesystem")

    temporary = Path(tempfile.mkdtemp(prefix=destination.name + ".tmp.", dir=parent))
    try:
        for tag in sorted(SECTORS):
            result = validated[tag]
            data = Path(result["cache_data"])
            marker = Path(result["cache_marker"])
            linked_data, linked_marker = temporary / data.name, temporary / marker.name
            os.link(data, linked_data)
            os.link(marker, linked_marker)
            if linked_data.stat().st_ino != data.stat().st_ino or linked_marker.stat().st_ino != marker.stat().st_ino:
                raise ValueError("hard-link inode invariant failed")
        if len(list(temporary.glob("*.fitzec"))) != 7 or len(list(temporary.glob("*.fitzec.complete.sha256"))) != 7:
            raise ValueError("merged cache does not contain exact expected7")
        payload = {
            "merge_passed": True, "schema": 1, "nm": 10,
            "cutoff": {"source": 48, "target": 48, "anchor": 96},
            "snapshot": str(snapshot.resolve()), "physical_accepted": False,
            "merge": "validated same-filesystem hard links; exact expected7",
            "sectors": validated,
        }
        publish_manifest(temporary, payload)
        os.rename(temporary, destination)
    except Exception:
        # Preserve the uniquely named incomplete merge for investigation.
        raise
    return payload


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("destination", type=Path)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("--source", action="append", type=parse_source, required=True)
    args = parser.parse_args(argv)
    try:
        result = merge(args.destination, args.snapshot, args.source)
        print(json.dumps(result, sort_keys=True))
        return 0
    except (OSError, ValueError, KeyError) as exc:
        print(json.dumps({"merge_passed": False, "physical_accepted": False,
                          "error": str(exc)}, sort_keys=True))
        return 1


if __name__ == "__main__":
    sys.exit(main())
