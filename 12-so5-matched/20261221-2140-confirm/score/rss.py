"""Run one approved task. Approximate RSS includes duplicate shared pages and may miss short peaks."""
import csv
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import time

PERIOD = 200_000_000
PAGE_KIB = os.sysconf("SC_PAGE_SIZE")//1024


def utc(ns):
    return datetime.fromtimestamp(ns/1e9,timezone.utc).isoformat(timespec="microseconds")


def snapshot(root):
    stack,seen = [root],set()
    rss = count = missed = 0
    while stack:
        pid = stack.pop()
        if pid in seen:
            continue
        seen.add(pid)
        p = Path("/proc")/str(pid)
        try:
            rss += int((p/"statm").read_text().split()[1])*PAGE_KIB
            count += 1
            for thread in (p/"task").iterdir():
                try:
                    stack.extend(map(int,(thread/"children").read_text().split()))
                except OSError:
                    missed += 1
        except (OSError, ValueError, IndexError):
            missed += 1
    return rss,count,missed


def run(prefix,argv):
    root = os.getppid()  # Slurm batch shell, including this monitor and its process subtree.
    start = time.monotonic()
    launch = time.time_ns()
    with open(prefix+".rss.csv","x",newline="") as f:
        w = csv.writer(f)
        w.writerow(["slot_ns","scheduled_utc","started_utc","finished_utc","rss_kib","processes","unreadable","sample"])
        p = subprocess.Popen(argv)
        def log(slot,phase):
            now = time.time_ns()
            sample = snapshot(root)
            end = time.time_ns()
            w.writerow([slot,utc(slot),utc(now),utc(end),*sample,phase])
            f.flush()
        log(launch,"launch")
        slot = (time.time_ns()//PERIOD+1)*PERIOD
        while p.poll() is None:
            try:
                p.wait(timeout=max(0,(slot-time.time_ns())/1e9))
            except subprocess.TimeoutExpired:
                log(slot,"periodic")
                slot = max(slot+PERIOD,(time.time_ns()//PERIOD+1)*PERIOD)
        log(time.time_ns(),"exit")
    u = resource.getrusage(resource.RUSAGE_CHILDREN)
    info = dict(host=os.uname().nodename,job=os.environ["SLURM_JOB_ID"],status=p.returncode,
                start_utc=utc(launch),stop_utc=utc(time.time_ns()),wall_s=time.monotonic()-start,
                cpu_user_s=u.ru_utime,cpu_sys_s=u.ru_stime,rss_kib=u.ru_maxrss,
                rss_scope="batch shell plus descendants, sampled at 200 ms UTC slots; shared pages repeat; brief peaks may be missed")
    with open(prefix+".time.json","x") as f:
        json.dump(info,f,allow_nan=False)
    return p.returncode


if __name__=="__main__":
    sys.exit(run(sys.argv[1],sys.argv[2:]))
