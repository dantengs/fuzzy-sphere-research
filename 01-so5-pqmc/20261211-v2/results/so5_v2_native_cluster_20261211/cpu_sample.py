"""Sample only per-logical-CPU counters and the specified benchmark processes."""
import json
from pathlib import Path
import time

cpus = (116, 118, 120, 244, 246, 248)
pids = (21337, 21339, 21340)


def read():
    cpu_rows = {}
    for line in Path("/proc/stat").read_text().splitlines():
        name, *values = line.split()
        if name in {f"cpu{cpu}" for cpu in cpus}:
            cpu_rows[name] = list(map(int, values[:8]))
    return dict(cpu=cpu_rows, sched={pid:Path(f"/proc/{pid}/schedstat").read_text().split()
                                     for pid in pids if Path(f"/proc/{pid}/schedstat").exists()})


samples = []
for _ in range(3):
    start, a = time.time(), read()
    time.sleep(2)
    b = read()
    active = {}
    for k, v in a["cpu"].items():
        d = [y-x for x,y in zip(v, b["cpu"][k])]
        active[k] = (sum(d)-d[3]-d[4])/max(1, sum(d))
    samples.append(dict(start=start, end=time.time(), active_fraction=active, schedstat=b["sched"]))
print(json.dumps(samples, indent=2))
