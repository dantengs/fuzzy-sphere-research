"""Run a command on one logical CPU from each permitted physical core."""

import os
from pathlib import Path
import sys
from collections import Counter


def topology(cpu: int) -> tuple[int, int]:
    root = Path(f"/sys/devices/system/cpu/cpu{cpu}/topology")
    package = int((root / "physical_package_id").read_text())
    core = int((root / "core_id").read_text())
    return package, core


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit("usage: launch_physical_cores.py COMMAND [ARGS...]")
    allowed = sorted(os.sched_getaffinity(0))
    owners: dict[tuple[int, int], int] = {}
    for cpu in allowed:
        owners.setdefault(topology(cpu), cpu)
    if len(owners) != 256:
        raise SystemExit(
            f"expected 256 physical cores; affinity has {len(allowed)} logical "
            f"CPUs and {len(owners)} distinct cores"
        )
    selected = sorted(owners.values())
    os.sched_setaffinity(0, selected)
    assert len(os.sched_getaffinity(0)) == 256
    print(
        f"PHYSICAL_AFFINITY logical_before={len(allowed)} "
        f"physical_after={len(selected)} sockets={dict(Counter(p for p, _ in owners))}",
        flush=True,
    )
    os.execvpe(sys.argv[1], sys.argv[1:], os.environ)
