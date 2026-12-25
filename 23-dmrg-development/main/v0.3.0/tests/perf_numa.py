"""Sample the actual solver, separate from the unmodified full-scan RSS timer."""
import json
import os
import subprocess
import sys
from pathlib import Path
from time import monotonic_ns

import psutil


def bind_workspaces(mem):
    """Match the local-policy OpenBLAS arenas to this scan's Slurm policy."""
    import ctypes as c

    if mem not in (0, 1):
        raise ValueError("unexpected memory node")
    lib = c.CDLL("libnuma.so.1", use_errno=True)
    lib.mbind.argtypes = (c.c_void_p, c.c_ulong, c.c_int, c.POINTER(c.c_ulong), c.c_ulong, c.c_uint)
    mask = c.c_ulong(1 << mem)
    bind, strict, move = 2, 1, 2  # Linux numaif.h, move this process's private pages only
    local = {int(s.split()[0], 16) for s in Path("/proc/self/numa_maps").read_text().splitlines()
             if " local " in s and " anon=" in s and " file=" not in s}
    for line in Path("/proc/self/maps").read_text().splitlines():
        fields = line.split()
        start, end = (int(v, 16) for v in fields[0].split("-"))
        if start not in local or fields[1:] != ["rw-p", "00000000", "00:00", "0"]:
            continue
        # This build allocates 32 MiB per library. Adjacent mappings can coalesce.
        if end-start not in (32 << 20, 64 << 20):
            continue
        if lib.mbind(start, end-start, bind, c.byref(mask), c.sizeof(mask)*8, move | strict):
            raise OSError(c.get_errno(), "OpenBLAS workspace mbind")
        print("NUMA workspace bytes", end-start, "target", mem, flush=True)


def cpu_node():
    nodes = {p.name for c in os.sched_getaffinity(0)
             for p in Path(f"/sys/devices/system/cpu/cpu{c}").glob("node[0-9]*")}
    name, = nodes
    if name not in ("node0", "node1"):
        raise ValueError("expected a two-node EPYC host")
    return int(name[4:])


def node_counts(line):
    parts = dict(s.split("=", 1) for s in line.split() if "=" in s)
    return [int(parts.get(k, 0)) for k in ("N0", "N1")]


def sample(proc, cg, mem):
    start = monotonic_ns()
    # Skip file mappings. Their resident pages can predate this job.
    pages, other = [0, 0], {}
    for line in Path(f"/proc/{proc.pid}/numa_maps").read_text().splitlines():
        if " anon=" not in line or " file=" in line:
            continue
        policy = line.split()[1]
        size = int(line.split("kernelpagesize_kB=")[1].split()[0]) * 1024
        counts = node_counts(line)
        for i, count in enumerate(counts):
            pages[i] += count * size
        # The requested policy and the physical residence of a page are distinct.
        # Include every anonymous mapping, even if it has a different policy.
        if policy != f"bind:{mem}" or size != 4096:
            key = f"{policy}/{size}"
            other[key] = other.get(key, 0) + sum(counts) * size
    stats = {s.split()[0]: node_counts(s) for s in (cg/"memory.numa_stat").read_text().splitlines()
             if s.startswith(("anon ", "file "))}
    if sum(pages):
        return [start, monotonic_ns(), *pages, *stats["anon"], *stats["file"], other]


def observe(n, cpu, mem):
    if n not in (7, 8) or cpu != cpu_node() or mem not in (0, 1):
        raise ValueError("unexpected allocation")
    job = int(os.environ["SLURM_JOB_ID"])
    os.environ["PERF_NUMA_MEM"] = str(mem)
    cg = Path("/sys/fs/cgroup") / Path("/proc/self/cgroup").read_text().strip().split("::/")[1]
    step = .5 if n == 7 else 2.
    with open(f"numa-{job}.jsonl", "x") as trace, open(f"central-{job}.out", "x") as log:
        print(json.dumps(dict(job=job, N=n, host=os.environ["SLURMD_NODENAME"], cpu=cpu,
                              mem=mem, interval_s=step, cgroup=str(cg),
                              columns="start_ns end_ns anon0 anon1 cg_anon0 cg_anon1 cg_file0 cg_file1 other_policy_bytes")),
              file=trace, flush=True)
        command = ["bash", "tests/perf_central.sbatch", str(n), "core32", "native", "4"]
        with subprocess.Popen(command, stdout=log, stderr=log) as child:
            monitor = psutil.Process(child.pid)
            proc = None
            while child.poll() is None:
                try:
                    if proc is None:
                        for p in monitor.children(recursive=True):
                            if p.cmdline()[1:4] == ["-Bu", "tests/perf_run.py", "run"]:
                                proc = p
                                print("solver", p.pid, p.cpu_affinity())
                                break
                    if proc is not None and proc.is_running():
                        row = sample(proc, cg, mem)
                        if row:
                            print(json.dumps(row), file=trace, flush=True)
                except (psutil.NoSuchProcess, FileNotFoundError, ProcessLookupError):
                    pass  # process launch or termination
                try:
                    child.wait(timeout=step)
                except subprocess.TimeoutExpired:
                    pass
            return child.returncode


if __name__ == "__main__":
    if sys.argv[1:] == ["node"]:
        print(cpu_node())
    elif sys.argv[1] == "observe":
        sys.exit(observe(*map(int, sys.argv[2:])))
    else:
        raise ValueError("use perf_numa.sbatch")
