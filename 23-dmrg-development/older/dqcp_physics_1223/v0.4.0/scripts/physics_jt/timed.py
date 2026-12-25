"""Time one fresh compute process even when /usr/bin/time is unavailable."""
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
from time import perf_counter

if __name__ == "__main__":
    dst = Path(sys.argv[1])
    if dst.exists():
        raise FileExistsError(dst)
    t = perf_counter()
    done = subprocess.run([sys.executable, "-Bu", *sys.argv[2:]])
    elapsed = perf_counter() - t
    stat = resource.getrusage(resource.RUSAGE_CHILDREN)
    row = dict(argv=sys.argv[2:], code=done.returncode, elapsed_s=elapsed,
               user_s=stat.ru_utime, sys_s=stat.ru_stime, peak_kib=stat.ru_maxrss,
               job=os.environ["SLURM_JOB_ID"])
    with dst.open("x") as f:
        json.dump(row, f, indent=2, allow_nan=False)
    print("MEASURED", row, flush=True)
    done.check_returncode()
