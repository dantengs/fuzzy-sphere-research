#!/usr/bin/env python3
"""c128/c256 profile of the strict isolated 00m oversolve receipt gate.

The underlying validator is reused without relaxing any receipt, cache,
resource, cgroup, swap, OOM, affinity, or provenance condition.  This tiny
profile only expands its explicitly named core-count contract.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import check_fitzpatrick_n67_oversolve_shard as strict

ALLOWED_N = (6, 7)
ALLOWED_CORES = (128, 256)
ALLOWED_STATES = (112, 128)


def check(root: Path, nm: int, cores: int, nstates: int, snapshot: Path) -> dict:
    if nm not in ALLOWED_N or cores not in ALLOWED_CORES or nstates not in ALLOWED_STATES:
        raise ValueError("unsupported EPYC256 N/core/state profile")
    # The strict implementation resolves these names from its own module.
    # Changing them here does not alter the immutable legacy profile.
    strict.ALLOWED_CORES = ALLOWED_CORES
    strict.ALLOWED_STATES = ALLOWED_STATES
    receipt = strict.check(root, nm, cores, nstates, snapshot)
    receipt.update({"profile": "epyc9755-physical-core/v1", "diagnostic_only": True,
                    "physical_accepted": False, "optimization_approved": False})
    return receipt


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    parser.add_argument("nm", type=int, choices=ALLOWED_N)
    parser.add_argument("cores", type=int, choices=ALLOWED_CORES)
    parser.add_argument("nstates", type=int, choices=ALLOWED_STATES)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        strict.base.publish_json(args.output, check(args.root, args.nm, args.cores,
                                                    args.nstates, args.snapshot))
        return 0
    except (OSError, ValueError, KeyError) as exc:
        print(json.dumps({"oversolve_gate_passed": False, "diagnostic_only": True,
                          "physical_accepted": False, "optimization_approved": False,
                          "error": str(exc)}, sort_keys=True))
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
