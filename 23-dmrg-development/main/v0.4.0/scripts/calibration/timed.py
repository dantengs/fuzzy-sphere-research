"""One worker per invocation. Sample Linux RSS on a wall clock and retain wait4-equivalent peak."""
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
from time import monotonic, time

job = os.environ["SLURM_JOB_ID"]
stage = sys.argv[1]
start, epoch = monotonic(), time()
command = sys.argv[3:] if sys.argv[2] == "--" else [sys.executable, "-Bu", *sys.argv[2:]]
proc = subprocess.Popen(command)
log = Path("logs")/f"{job}-{stage}"
with log.with_suffix(".rss").open("x", buffering=4096) as out:
    while proc.poll() is None:
        try:
            with open(f"/proc/{proc.pid}/status") as f:
                values = {k:v.split()[0] for k,_,v in (s.partition(":") for s in f)
                          if k in ("VmRSS", "VmHWM")}
            if "VmRSS" in values:
                out.write(f'{time():.3f} {values["VmRSS"]} {values.get("VmHWM",0)}\n')
        except (FileNotFoundError, ProcessLookupError):
            pass
        try:
            proc.wait(timeout=1.)
        except subprocess.TimeoutExpired:
            pass
usage = resource.getrusage(resource.RUSAGE_CHILDREN)
row = dict(job=job, node=os.environ["SLURMD_NODENAME"], stage=stage, command=sys.argv[2:],
           cores=int(os.environ["SLURM_CPUS_PER_TASK"]), start=epoch, finish=time(),
           elapsed=monotonic()-start, peak_kib=usage.ru_maxrss, cpu_s=usage.ru_stime+usage.ru_utime,
           input_blocks=usage.ru_inblock, output_blocks=usage.ru_oublock, returncode=proc.returncode)
with log.with_suffix(".json").open("x") as out:
    json.dump(row, out, indent=1)
print("TIMING", row, flush=True)
sys.exit(proc.returncode if proc.returncode >= 0 else 128-proc.returncode)
