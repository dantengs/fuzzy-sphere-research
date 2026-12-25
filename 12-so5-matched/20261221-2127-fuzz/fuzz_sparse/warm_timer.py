"""Record warm RSS by phase sampling and combined process peak from rusage."""
import json
import os
import resource
import subprocess
import sys
import time

t = time.monotonic()
proc = subprocess.Popen(sys.argv[1:])
samples = []
while proc.poll() is None:
    if os.path.isfile('begin.warm') and not os.path.isfile('end.warm'):
        try:
            with open('/proc/%d/status' % proc.pid) as status:
                for line in status:
                    if line.startswith('VmRSS:'):
                        samples.append(int(line.split()[1]))
                        break
        except FileNotFoundError:
            pass
    time.sleep(0.01)
usage = resource.getrusage(resource.RUSAGE_CHILDREN)
with open("warm.time.json", "x") as f:
    json.dump(dict(process_s=time.monotonic() - t, user_s=usage.ru_utime,
                   sys_s=usage.ru_stime, process_max_rss_kib=usage.ru_maxrss,
                   hot_sample_max_rss_kib=max(samples or [0]), samples=len(samples),
                   sample_period_s=0.01, status=proc.returncode), f)
sys.exit(proc.returncode or (0 if samples else 1))
