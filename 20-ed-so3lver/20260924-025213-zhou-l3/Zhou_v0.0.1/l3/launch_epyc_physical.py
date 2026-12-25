"""Pin one logical CPU per EPYC physical core, then exec a command."""

import os
from pathlib import Path
import sys


def identity(cpu: int) -> tuple[int, int]:
    topology = Path(f"/sys/devices/system/cpu/cpu{cpu}/topology")
    return (int((topology / "physical_package_id").read_text()),
            int((topology / "core_id").read_text()))


if __name__ == "__main__":
    if len(sys.argv) < 3:
        raise SystemExit("usage: launch_epyc_physical.py N COMMAND [ARGS...]")
    n = int(sys.argv[1])
    available = sorted(os.sched_getaffinity(0))
    by_core: dict[tuple[int, int], int] = {}
    for cpu in available:
        by_core.setdefault(identity(cpu), cpu)
    selected = [cpu for _, cpu in sorted(by_core.items())[:n]]
    if len(selected) != n:
        raise SystemExit(f"requested {n} physical cores, only {len(selected)} available")
    os.sched_setaffinity(0, selected)
    print(f"PHYSICAL_AFFINITY logical_before={len(available)} "
          f"physical_after={len(selected)} cpus={','.join(map(str, selected))}", flush=True)
    os.execvpe(sys.argv[2], sys.argv[2:], os.environ)
