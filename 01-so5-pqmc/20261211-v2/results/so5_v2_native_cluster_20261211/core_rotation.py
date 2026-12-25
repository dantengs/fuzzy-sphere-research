"""Counterbalance fixed-core performance differences on the N=12 chain-1 replay.

Each process owns one physical core at a time. A single Slurm allocation
rotates the four running versions in the same cyclic order every 15 seconds.
"""
import json
import os
from pathlib import Path
import subprocess
import sys
import time


def main(root):
    output = root/"rotation"
    output.mkdir(exist_ok=True)
    physical = {}
    for cpu in sorted(os.sched_getaffinity(0)):
        siblings = Path(f"/sys/devices/system/cpu/cpu{cpu}/topology/thread_siblings_list").read_text().strip()
        physical.setdefault(siblings, cpu)
    cpus = list(physical.values())
    if len(cpus) != 4:
        raise RuntimeError(f"four physical CPUs required, Slurm allocated {physical}")
    src = {"baseline": root/"reference", "layer": root/"layer-only",
           "bridge": root/"release/candidate", "greens": root/"release/candidate"}
    processes = {}
    logs = {}
    history = []
    driver = root/"release"/"benchmark_native_chain.py"
    try:
        for i, (stage, package) in enumerate(src.items()):
            cache = Path(os.environ["NUMBA_CACHE_DIR"])/stage
            cache.mkdir(exist_ok=True)
            env = dict(os.environ, PYTHONPATH=str(package), NUMBA_CACHE_DIR=str(cache))
            logs[stage] = (output/(stage+".log")).open("w")
            cmd = ["taskset", "-c", str(cpus[i]), sys.executable, "-B", str(driver),
                   "--stage", stage, "--replica", "1", "--n", "12", "--out", str(output/"full")]
            processes[stage] = subprocess.Popen(cmd, env=env, cwd=package,
                stdout=logs[stage], stderr=subprocess.STDOUT)
        start = time.monotonic()
        slot = 0
        while any(proc.poll() is None for proc in processes.values()):
            row = {"elapsed": time.monotonic()-start}
            for i, (stage, proc) in enumerate(processes.items()):
                if proc.poll() is not None:
                    if proc.returncode:
                        raise RuntimeError(f"{stage} failed with exit {proc.returncode}")
                    continue
                cpu = cpus[(slot+i) % len(cpus)]
                try:
                    os.sched_setaffinity(proc.pid, {cpu})
                    row[stage] = sorted(os.sched_getaffinity(proc.pid))
                except ProcessLookupError:
                    if proc.wait():
                        raise
            history.append(row)
            slot += 1
            time.sleep(max(0., start + 15*slot - time.monotonic()))
        if any(proc.returncode for proc in processes.values()):
            raise RuntimeError("one or more versions failed")
    finally:
        for proc in processes.values():
            if proc.poll() is None:
                proc.terminate()
                proc.wait()
        for log in logs.values():
            log.close()
        (output/"affinity.json").write_text(json.dumps({"cpu_groups":physical,"samples":history}, indent=2)+"\n")
    subprocess.run([sys.executable, "-B", str(driver), "--stage", "compare", "--n", "12",
                    "--replica", "1", "--out", str(output/"full")], check=True,
                   env=dict(os.environ, PYTHONPATH=str(src["greens"])), cwd=src["greens"])


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
