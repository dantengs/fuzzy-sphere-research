"""Bind one logical CPU from each of 256 allocated physical cores, then exec."""

from collections import Counter
import os
from pathlib import Path
import sys


def physical_core(cpu: int) -> tuple[int, int]:
    topology = Path(f"/sys/devices/system/cpu/cpu{cpu}/topology")
    return (
        int((topology / "physical_package_id").read_text()),
        int((topology / "core_id").read_text()),
    )


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit("usage: launch_256_physical.py COMMAND [ARGS...]")
    allowed = sorted(os.sched_getaffinity(0))
    representatives: dict[tuple[int, int], int] = {}
    for cpu in allowed:
        representatives.setdefault(physical_core(cpu), cpu)
    if len(representatives) != 256:
        raise SystemExit(
            f"expected 256 physical cores; affinity has {len(allowed)} logical "
            f"CPUs on {len(representatives)} distinct physical cores"
        )
    selected = sorted(representatives.values())
    os.sched_setaffinity(0, selected)
    print(
        "PHYSICAL_AFFINITY "
        f"logical_before={len(allowed)} physical_after={len(selected)} "
        f"packages={dict(Counter(package for package, _ in representatives))}",
        flush=True,
    )
    os.execvpe(sys.argv[1], sys.argv[1:], os.environ)
