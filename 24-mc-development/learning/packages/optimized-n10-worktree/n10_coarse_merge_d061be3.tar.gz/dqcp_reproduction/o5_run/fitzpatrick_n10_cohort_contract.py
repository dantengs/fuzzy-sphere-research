#!/usr/bin/env python3
"""Shared immutable contracts for the Julia-1.11.7 N10 cohort continuation.

This module intentionally contains only format and create-only helpers.  It
does not know about Slurm and cannot submit work.
"""
import hashlib
import json
import os
from pathlib import Path
import tempfile

from check_fitzpatrick_sector_shard import SECTORS


COHORT_STATES = {
    "coarse": {"00p": 48, "00m": 96, "10p": 48, "10m": 48,
               "20p": 48, "20m": 48, "11m": 24},
    "fine": {"00p": 64, "00m": 128, "10p": 64, "10m": 64,
             "20p": 64, "20m": 64, "11m": 24},
}
COHORT_CUTOFFS = {
    "coarse": {"source": 48, "target": 48, "anchor": 96},
    "fine": {"source": 64, "target": 64, "anchor": 128},
}
JULIA_VERSION = "1.11.7"
SECTOR_TAGS = tuple(SECTORS)
JOB_IDS = {
    "coarse": {"00p": "995", "00m": "996", "10p": "997", "10m": "998",
               "20p": "999", "20m": "1000", "11m": "1001"},
    "fine": {"00p": "1002", "00m": "1003", "10p": "1004", "10m": "1005",
             "20p": "1006", "20m": "1007", "11m": "1008"},
}


def canonical(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"))


def digest(path):
    value = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def require_cohort(cohort):
    if cohort not in COHORT_STATES:
        raise ValueError("unsupported N10 cohort")
    if set(COHORT_STATES[cohort]) != set(SECTOR_TAGS):
        raise ValueError("cohort state map is not exact-seven")
    return cohort


def create_complete_json(path, payload):
    """Publish a JSON artifact and a SHA marker without overwrite semantics."""
    path = Path(path)
    marker = Path(str(path) + ".complete.sha256")
    if path.exists() or path.is_symlink() or marker.exists() or marker.is_symlink():
        raise ValueError("refusing to overwrite immutable receipt")
    parent = path.parent.resolve(strict=True)
    rendered = (canonical(payload) + "\n").encode("utf-8")
    fd, temporary_name = tempfile.mkstemp(prefix=path.name + ".tmp.", dir=parent)
    temporary = Path(temporary_name)
    marker_temporary = None
    try:
        with os.fdopen(fd, "wb") as stream:
            stream.write(rendered)
            stream.flush()
            os.fsync(stream.fileno())
        # link(2) is create-only even if a concurrent process races us.
        os.link(temporary, path)
        temporary.unlink()
        temporary = None
        os.chmod(path, 0o444)
        marker_fd, marker_name = tempfile.mkstemp(prefix=marker.name + ".tmp.", dir=parent)
        marker_temporary = Path(marker_name)
        with os.fdopen(marker_fd, "w", encoding="ascii", newline="\n") as stream:
            stream.write(hashlib.sha256(rendered).hexdigest() + "\n")
            stream.flush()
            os.fsync(stream.fileno())
        os.link(marker_temporary, marker)
        marker_temporary.unlink()
        marker_temporary = None
        os.chmod(marker, 0o444)
    finally:
        if temporary is not None and temporary.exists():
            temporary.unlink()
        if marker_temporary is not None and marker_temporary.exists():
            marker_temporary.unlink()
