#!/usr/bin/env python3
"""Fail-closed EPYC 9755 topology and task-affinity gate.

This is intentionally independent of the older parwave/oversolve gates.  It
checks the *whole node* and the allocation-specific task affinity; success is
operational telemetry only and can never establish a physical result.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import re
import sys

ALLOWED_CORES = (128, 256)
REQUIRED_MODEL = "AMD EPYC 9755"


def _cpuset(value: str) -> set[int]:
    result: set[int] = set()
    for piece in value.strip().split(","):
        match = re.fullmatch(r"(\d+)(?:-(\d+))?", piece)
        if not match:
            raise ValueError(f"invalid CPU affinity component: {piece!r}")
        first, last = int(match.group(1)), int(match.group(2) or match.group(1))
        if last < first:
            raise ValueError("descending CPU affinity range")
        result.update(range(first, last + 1))
    if not result:
        raise ValueError("empty CPU affinity")
    return result


def _summary(text: str) -> dict[str, str]:
    rows: dict[str, str] = {}
    for line in text.splitlines():
        if ":" in line:
            key, value = line.split(":", 1)
            rows[key.strip()] = value.strip()
    return rows


def validate(summary_text: str, topology_text: str, affinity: str, expected_cores: int) -> dict:
    if expected_cores not in ALLOWED_CORES:
        raise ValueError("expected cores must be c128 or c256")
    info = _summary(summary_text)
    if REQUIRED_MODEL not in info.get("Model name", ""):
        raise ValueError("node is not AMD EPYC 9755")
    expected = {"Socket(s)": "2", "Core(s) per socket": "128", "Thread(s) per core": "2"}
    for key, value in expected.items():
        if info.get(key) != value:
            raise ValueError(f"unexpected {key}: {info.get(key)!r}")

    topology: dict[int, tuple[int, int]] = {}
    for line in topology_text.splitlines():
        match = re.fullmatch(r"\s*(\d+)\s+(\d+)\s+(\d+)\s+(yes|no)\s*", line, re.I)
        if match and match.group(4).lower() == "yes":
            cpu, core, socket = map(int, match.groups()[:3])
            topology[cpu] = (core, socket)
    physical = set(topology.values())
    if len(topology) != 512 or len(physical) != 256:
        raise ValueError("node topology is not 512 logical / 256 physical CPUs")
    if {socket for _, socket in physical} != {0, 1}:
        raise ValueError("node does not expose exactly two sockets")
    if {sum(socket == candidate for _, socket in physical) for candidate in (0, 1)} != {128}:
        raise ValueError("node does not expose 128 physical cores per socket")
    siblings = {pair: 0 for pair in physical}
    for pair in topology.values():
        siblings[pair] += 1
    if set(siblings.values()) != {2}:
        raise ValueError("logical-thread siblings do not match two threads per core")

    selected_cpus = _cpuset(affinity)
    if not selected_cpus.issubset(topology):
        raise ValueError("task affinity contains CPU absent from node topology")
    selected_physical = {topology[cpu] for cpu in selected_cpus}
    if len(selected_cpus) != expected_cores or len(selected_physical) != expected_cores:
        raise ValueError("task affinity is not one logical thread per requested physical core")
    if expected_cores == 256 and {socket for _, socket in selected_physical} != {0, 1}:
        raise ValueError("c256 allocation does not span both sockets")
    return {"schema": 1, "hardware_gate_passed": True, "diagnostic_only": True,
            "physical_accepted": False, "model": REQUIRED_MODEL, "sockets": 2,
            "cores_per_socket": 128, "threads_per_core": 2,
            "node_physical_cores": 256, "requested_physical_cores": expected_cores,
            "task_affinity_logical_cpus": len(selected_cpus),
            "task_affinity_physical_cores": len(selected_physical),
            "task_affinity_cpus": ",".join(map(str, sorted(selected_cpus)))}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("summary", type=Path)
    parser.add_argument("topology", type=Path)
    parser.add_argument("affinity")
    parser.add_argument("expected_cores", type=int, choices=ALLOWED_CORES)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args(argv)
    try:
        receipt = validate(args.summary.read_text(encoding="utf-8"),
                           args.topology.read_text(encoding="utf-8"), args.affinity,
                           args.expected_cores)
        payload = json.dumps(receipt, sort_keys=True, indent=2) + "\n"
        if args.output:
            temporary = Path(str(args.output) + ".tmp")
            temporary.write_text(payload, encoding="utf-8")
            temporary.replace(args.output)
        print(json.dumps(receipt, sort_keys=True))
        return 0
    except (OSError, ValueError) as exc:
        print(json.dumps({"hardware_gate_passed": False, "diagnostic_only": True,
                          "physical_accepted": False, "error": str(exc)}, sort_keys=True))
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
