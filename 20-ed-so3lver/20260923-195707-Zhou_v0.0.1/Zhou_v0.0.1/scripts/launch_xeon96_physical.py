"""Exec a command on one logical CPU from each of the 96 Xeon cores."""

from collections import Counter
import os
from pathlib import Path
import sys


def core_identity(cpu: int) -> tuple[int, int]:
    path = Path(f"/sys/devices/system/cpu/cpu{cpu}/topology")
    return (
        int((path / "physical_package_id").read_text()),
        int((path / "core_id").read_text()),
    )


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit("usage: launch_xeon96_physical.py COMMAND [ARGS...]")
    permitted = sorted(os.sched_getaffinity(0))
    cores: dict[tuple[int, int], int] = {}
    for cpu in permitted:
        cores.setdefault(core_identity(cpu), cpu)
    if len(cores) != 96:
        raise SystemExit(
            f"expected 96 physical cores; affinity permits {len(permitted)} "
            f"logical CPUs on {len(cores)} physical cores"
        )
    os.sched_setaffinity(0, sorted(cores.values()))
    print(
        f"PHYSICAL_AFFINITY logical_before={len(permitted)} "
        f"physical_after=96 sockets={dict(Counter(p for p, _ in cores))}",
        flush=True,
    )
    os.execvpe(sys.argv[1], sys.argv[1:], os.environ)
