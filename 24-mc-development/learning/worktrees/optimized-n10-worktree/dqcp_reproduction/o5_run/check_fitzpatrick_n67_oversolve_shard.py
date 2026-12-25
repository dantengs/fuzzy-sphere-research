#!/usr/bin/env python3
"""Fail-closed receipt check for an isolated N=6/7 00m oversolve diagnostic.

This is intentionally separate from the production N=6/7 shard contract.  It
accepts no merge, no point replay, and never grants optimization or physical
acceptance.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path
import re
import sys

import check_fitzpatrick_sector_shard as base


ALLOWED_N = (6, 7)
ALLOWED_CORES = (24, 48)
ALLOWED_STATES = (112, 128)
SECTOR = "00m"
SECTOR_IDENTITY = {"q1": 0, "q2": 0, "parity": 0, "ry": -1,
                   "z1": 0, "z2": 0, "x": 0}


def _metadata(root: Path) -> dict[str, str]:
    path = root / "launch.meta"
    if path.is_symlink() or not path.is_file():
        raise ValueError("missing or linked launch.meta")
    values: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if "=" not in line:
            continue
        key, value = line.split("=", 1)
        if key in values:
            raise ValueError(f"duplicate launch metadata key: {key}")
        values[key] = value
    return values


def _verified_json(path: Path, description: str) -> dict:
    """Load a JSON object only after verifying its project-standard SHA marker."""
    if path.is_symlink() or not path.is_file():
        raise ValueError(f"missing or linked {description}")
    marker = Path(str(path) + ".complete.sha256")
    if marker.is_symlink() or not marker.is_file():
        raise ValueError(f"missing or linked {description} completion marker")
    try:
        expected = marker.read_text(encoding="ascii").strip()
    except UnicodeDecodeError as exc:
        raise ValueError(f"non-ASCII {description} completion marker") from exc
    if not base.HEX64.fullmatch(expected) or base.digest(path) != expected:
        raise ValueError(f"SHA256 mismatch for {description}")
    try:
        receipt = json.loads(path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        raise ValueError(f"malformed {description}") from exc
    if not isinstance(receipt, dict):
        raise ValueError(f"{description} is not a JSON object")
    return receipt


def _resource_evidence(root: Path, cores: int) -> dict:
    """Load the existing resource-gate receipt without weakening its gate."""
    path = root / "resource_gate.json"
    receipt = _verified_json(path, "resource gate receipt")
    if receipt.get("resource_gate_passed") is not True:
        raise ValueError("resource gate did not pass")
    for key, expected in (("allocated_memory_bytes", 34359738368),
                          ("allocated_cores", cores), ("native_threads", cores)):
        if receipt.get(key) != expected:
            raise ValueError(f"resource receipt mismatch: {key}")
    for key in ("wall_seconds", "user_seconds", "system_seconds", "process_max_rss_bytes",
                "cgroup_memory_peak_bytes", "cgroup_memory_max_bytes"):
        value = receipt.get(key)
        if not isinstance(value, (int, float)) or not math.isfinite(value) or value < 0:
            raise ValueError(f"invalid resource receipt metric: {key}")
    if receipt["wall_seconds"] <= 0 or receipt["process_max_rss_bytes"] <= 0 or receipt["cgroup_memory_peak_bytes"] <= 0:
        raise ValueError("nonpositive resource receipt evidence")
    if receipt.get("cgroup_swap_current_bytes") != 0 or receipt.get("cgroup_swap_peak_bytes") != 0:
        raise ValueError("resource receipt reports swap")
    if receipt.get("oom_killed") is not False or receipt.get("swap_used") is not False or receipt.get("affinity_ok") is not True:
        raise ValueError("resource receipt reports failed OOM/swap/affinity gate")
    events = receipt.get("cgroup_memory_events_delta")
    if not isinstance(events, dict) or any(events.get(key) != 0 for key in ("max", "oom", "oom_kill")):
        raise ValueError("resource receipt reports cgroup memory event")
    if receipt.get("memory_pressure_gate") not in ("passed", "unavailable-kernel-interface"):
        raise ValueError("resource receipt has invalid memory pressure status")
    return receipt


def check(root: Path, nm: int, cores: int, nstates: int, snapshot: Path) -> dict:
    if nm not in ALLOWED_N or cores not in ALLOWED_CORES or nstates not in ALLOWED_STATES:
        raise ValueError("unsupported N/core/oversolve state contract")
    root, snapshot = Path(root), Path(snapshot)
    if root.is_symlink() or not root.is_dir():
        raise ValueError("diagnostic root must be a non-symlink directory")
    metadata = _metadata(root)
    required_metadata = {
        "nm": str(nm), "cores": str(cores), "mode": "sector:00m",
        "sector": SECTOR, "anchor_nstates": str(nstates),
        "diagnostic_only": "true", "physical_accepted": "false",
        "optimization_approved": "false",
    }
    for key, expected in required_metadata.items():
        if metadata.get(key) != expected:
            raise ValueError(f"launch metadata mismatch: {key}")
    resources = _resource_evidence(root, cores)

    receipt = base.read_single_receipt(root / "sector/sector_receipts.csv")
    try:
        receipt_nm = int(receipt["nm"])
        states = int(receipt["states"])
        dimension = int(receipt["dimension"])
        residual = float(receipt["max_h_residual"])
        seconds = float(receipt["eigensolve_seconds"])
    except (KeyError, ValueError) as exc:
        raise ValueError("malformed oversolve sector receipt") from exc
    if receipt_nm != nm or receipt.get("sector") != SECTOR or states != nstates:
        raise ValueError("wrong oversolve receipt identity/count")
    if dimension <= nstates + 1 or not math.isfinite(residual) or residual < 0 or residual > 1e-6:
        raise ValueError("oversolve receipt dimension/residual rejected")
    if not math.isfinite(seconds) or seconds <= 0 or receipt.get("cache_hit", "").lower() != "false":
        raise ValueError("oversolve task is not a cold solve")

    log = root / "sector.log"
    if log.is_symlink() or not log.is_file():
        raise ValueError("missing or linked resource log")
    text = log.read_text(encoding="utf-8", errors="replace")
    rss = re.findall(r"Maximum resident set size \(kbytes\):\s*(\d+)", text)
    exit_codes = re.findall(r"Exit status:\s*(\d+)", text)
    if not rss or int(rss[-1]) <= 0 or not exit_codes or int(exit_codes[-1]) != 0:
        raise ValueError("resource monitor evidence is missing or unsuccessful")

    cache = root / "cache"
    entries = list(cache.glob("*.fitzec")) if cache.is_dir() and not cache.is_symlink() else []
    markers = list(cache.glob("*.fitzec.complete.sha256")) if cache.is_dir() else []
    if len(entries) != 1 or len(markers) != 1:
        raise ValueError("oversolve cache must contain exactly one data/marker pair")
    data = entries[0]
    marker = Path(str(data) + ".complete.sha256")
    if data.is_symlink() or marker.is_symlink() or not marker.is_file() or marker not in markers:
        raise ValueError("invalid oversolve cache data/marker type")
    descriptor = base.cache_sector_tag(SECTOR_IDENTITY)
    filename = re.fullmatch(rf"nm{nm}_{descriptor}_([0-9a-f]{{64}})\.fitzec", data.name)
    if not filename:
        raise ValueError("oversolve cache filename identity mismatch")
    parts = marker.read_text(encoding="ascii").strip().split()
    if (len(parts) != 3 or not base.HEX64.fullmatch(parts[0]) or not parts[1].isdigit() or
            not base.HEX64.fullmatch(parts[2]) or parts[2] != filename.group(1)):
        raise ValueError("malformed oversolve completion marker")
    if int(parts[1]) != data.stat().st_size or base.digest(data) != parts[0]:
        raise ValueError("oversolve cache byte identity mismatch")

    tables = base.read_identity(data)
    identity = tables["identity"]
    base.require_equal(identity, {
        "schema": 1, "kind": "complete-o5-fitzpatrick-eigensystem",
        "model": "o5-vector-highest-weight-v1", "nm": nm, "nf": 6,
        "no": 6 * nm, "ne": nm, "sector_mode": "highest", "lz2": 0,
        "requested_nstates": nstates, "state_count": nstates,
        "requested_ncv": 0, "effective_ncv": 2 * nstates,
        "u1_bits": base.float_bits(.197), "h1_bits": base.float_bits(-.0985),
        "eig_tol_bits": base.float_bits(1e-8), "julia_version": "1.11.7",
        "fuzzified_version": "1.3.0", "kernel": "Linux",
    }, "oversolve cache identity")
    if identity.get("basis_dimension") != dimension:
        raise ValueError("receipt/cache basis mismatch")
    base.require_equal(tables.get("identity.sector", {}), SECTOR_IDENTITY, "sector identity")
    project = snapshot / "dqcp_reproduction"
    expected_sources = {name: base.digest(project / "o5_run" / name) for name in base.SOURCE_NAMES}
    base.require_equal(tables.get("identity.sources", {}), expected_sources, "source identity")
    base.require_equal(identity, {
        "project_sha256": base.digest(project / "Project.toml"),
        "manifest_sha256": base.digest(project / "Manifest.toml"),
    }, "project identity")
    busy_cores = (resources["user_seconds"] + resources["system_seconds"]) / resources["wall_seconds"]
    if not math.isfinite(busy_cores) or busy_cores < 0:
        raise ValueError("invalid estimated average busy cores")
    return {
        "schema": 1, "oversolve_gate_passed": True, "diagnostic_only": True,
        "physical_accepted": False, "optimization_approved": False,
        "nm": nm, "sector": SECTOR, "cores": cores, "nstates": nstates,
        "dimension": dimension, "max_h_residual": residual,
        "eigensolve_seconds": seconds, "max_rss_kib": int(rss[-1]),
        "wall_seconds": resources["wall_seconds"], "user_seconds": resources["user_seconds"],
        "system_seconds": resources["system_seconds"], "max_rss_bytes": resources["process_max_rss_bytes"],
        "estimated_average_busy_cores": busy_cores,
        "cgroup_memory_peak_bytes": resources["cgroup_memory_peak_bytes"],
        "cgroup_memory_max_bytes": resources["cgroup_memory_max_bytes"],
        "memory_pressure_gate": resources["memory_pressure_gate"],
        "cache_bytes": int(parts[1]), "cache_sha256": parts[0],
        "identity_digest": parts[2], "scope": "00m oversolve diagnostic only",
    }


def main(argv=None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    parser.add_argument("nm", type=int, choices=ALLOWED_N)
    parser.add_argument("cores", type=int, choices=ALLOWED_CORES)
    parser.add_argument("nstates", type=int, choices=ALLOWED_STATES)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args(argv)
    try:
        result = check(args.root, args.nm, args.cores, args.nstates, args.snapshot)
        if args.output:
            base.publish_json(args.output, result)
        print(json.dumps(result, sort_keys=True))
        return 0
    except (OSError, ValueError, KeyError) as exc:
        print(json.dumps({"oversolve_gate_passed": False, "diagnostic_only": True,
                          "physical_accepted": False, "optimization_approved": False,
                          "error": str(exc)}, sort_keys=True))
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
