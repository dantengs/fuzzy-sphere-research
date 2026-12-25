#!/usr/bin/env python3
"""Run build once, then record child CPU/RSS and cgroup resource peaks."""
import argparse,json,os,resource,subprocess,time
from pathlib import Path
def cgroup_root():
 try:
  for line in Path('/proc/self/cgroup').read_text().splitlines():
   if line.startswith('0::'): return Path('/sys/fs/cgroup')/line.split('::',1)[1].lstrip('/')
 except OSError: pass
 return Path('/sys/fs/cgroup')
def read(name):
 try:return (cgroup_root()/name).read_text().strip()
 except OSError:return None
p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);p.add_argument('command',nargs='+');a=p.parse_args()
t=time.monotonic();before=resource.getrusage(resource.RUSAGE_CHILDREN);rc=subprocess.run(['python3',*a.command]).returncode;after=resource.getrusage(resource.RUSAGE_CHILDREN);wall=time.monotonic()-t
if rc:raise SystemExit(rc)
events=read('memory.events') or ''
cpu=(after.ru_utime+after.ru_stime)-(before.ru_utime+before.ru_stime);allocated=int(os.environ.get('SLURM_CPUS_PER_TASK','1'))
def integer(x):
 try:return int(x)
 except (TypeError,ValueError):return None
r={"wall_seconds":wall,"process_cpu_seconds":cpu,"allocated_cpus":allocated,"allocation_cpu_utilization_percent":100*cpu/(wall*allocated) if wall and allocated else None,"rss_bytes":after.ru_maxrss*1024,"cgroup_memory_peak_bytes":integer(read('memory.peak')),"cgroup_swap_peak_bytes":integer(read('memory.swap.peak')),"cgroup_cpu_stat":read('cpu.stat'),"cgroup_oom_kill":integer(next((x.split()[1] for x in events.splitlines() if x.startswith('oom_kill ')),None))}
(a.output/'receipt.json').write_text(json.dumps(r,sort_keys=True,indent=2)+'\n')
