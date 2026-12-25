"""Restrict the worker to exactly one hardware thread per physical core in its Slurm allocation."""
import json
import os
from pathlib import Path
import sys


def choose(allowed,topology,requested):
    by_core = {}
    for cpu in sorted(allowed):
        by_core.setdefault(topology(cpu),cpu)
    if len(by_core)!=requested:
        raise RuntimeError(f"Slurm supplied {len(by_core)} physical cores for {requested} workers")
    return list(by_core.values())


def siblings(cpu):
    p = Path(f"/sys/devices/system/cpu/cpu{cpu}/topology/thread_siblings_list")
    return p.read_text().strip()


def main():
    nt = int(os.environ["SLURM_CPUS_PER_TASK"])
    before = os.sched_getaffinity(0)
    cpus = choose(before,siblings,nt)
    os.sched_setaffinity(0,cpus)
    if os.sched_getaffinity(0)!=set(cpus):
        raise RuntimeError("affinity changed")
    os.environ["DQCP_PINNED"] = ",".join(map(str,cpus))
    info = dict(host=os.uname().nodename,task=nt,allowed=sorted(before),cpus=cpus,
                siblings=[siblings(c) for c in cpus])
    print("PHYSICAL_CORES",json.dumps(info),flush=True)
    os.execv(sys.executable,[sys.executable,"-Bu",*sys.argv[1:]])


if __name__=="__main__":
    main()
