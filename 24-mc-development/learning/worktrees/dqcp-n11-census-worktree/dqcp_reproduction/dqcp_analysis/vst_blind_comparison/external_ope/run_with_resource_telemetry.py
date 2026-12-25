#!/usr/bin/env python3
"""Run a command and emit create-only GNU-time-compatible resource fields."""
from __future__ import annotations
import argparse, subprocess, time
from pathlib import Path
try:
    import resource
except ModuleNotFoundError:  # source tests on Windows; production is Linux
    resource=None

def elapsed(value:float)->str:
    hours,remainder=divmod(value,3600);minutes,seconds=divmod(remainder,60)
    return f"{int(hours)}:{int(minutes):02d}:{seconds:05.2f}"

def run(argv=None)->int:
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("command",nargs=argparse.REMAINDER);args=parser.parse_args(argv)
    command=args.command[1:] if args.command[:1]==["--"] else args.command
    if not command:parser.error("missing command after --")
    if args.output.exists():raise SystemExit("create-only telemetry output exists")
    before=resource.getrusage(resource.RUSAGE_CHILDREN) if resource else None;started=time.monotonic();cpu_started=time.process_time()
    completed=subprocess.run(command,check=False);wall=max(time.monotonic()-started,1e-12)
    after=resource.getrusage(resource.RUSAGE_CHILDREN) if resource else None
    user=after.ru_utime-before.ru_utime if resource else time.process_time()-cpu_started
    system=after.ru_stime-before.ru_stime if resource else 0.0
    max_rss_kb=int(after.ru_maxrss) if resource else 1
    lines=(f"User time (seconds): {user:.9f}",f"System time (seconds): {system:.9f}",
        f"Percent of CPU this job got: {100.0*(user+system)/wall:.3f}%",
        f"Elapsed (wall clock) time (h:mm:ss or m:ss): {elapsed(wall)}",
        f"Maximum resident set size (kbytes): {max_rss_kb}",f"Exit status: {completed.returncode}")
    with args.output.open("x",encoding="utf-8",newline="") as stream:
        stream.write("\n".join(lines)+"\n")
    return completed.returncode

if __name__=="__main__":raise SystemExit(run())
