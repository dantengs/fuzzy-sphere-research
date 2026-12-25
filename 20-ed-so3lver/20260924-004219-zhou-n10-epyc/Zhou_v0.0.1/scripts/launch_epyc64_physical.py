"""Bind Julia to 64 distinct EPYC physical cores, balanced across sockets."""

from collections import Counter
import os
from pathlib import Path
import sys


def identity(cpu: int) -> tuple[int, int]:
    topology = Path(f"/sys/devices/system/cpu/cpu{cpu}/topology")
    return (
        int((topology / "physical_package_id").read_text()),
        int((topology / "core_id").read_text()),
    )


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit("usage: launch_epyc64_physical.py COMMAND [ARGS...]")
    allowed = sorted(os.sched_getaffinity(0))
    representatives: dict[tuple[int, int], int] = {}
    for cpu in allowed:
        representatives.setdefault(identity(cpu), cpu)
    sockets: dict[int, list[int]] = {}
    for (socket, _core), cpu in representatives.items():
        sockets.setdefault(socket, []).append(cpu)
    if len(sockets) != 2 or any(len(cpus) < 32 for cpus in sockets.values()):
        raise SystemExit(f"expected at least 32 physical cores on each of 2 sockets: { {k: len(v) for k, v in sockets.items()} }")
    selected = sorted(cpu for socket in sorted(sockets) for cpu in sorted(sockets[socket])[:32])
    os.sched_setaffinity(0, selected)
    print(
        "PHYSICAL_AFFINITY "
        f"logical_before={len(allowed)} physical_available={len(representatives)} "
        f"physical_after={len(selected)} sockets={dict(Counter(identity(cpu)[0] for cpu in selected))}",
        flush=True,
    )
    os.execvpe(sys.argv[1], sys.argv[1:], os.environ)
