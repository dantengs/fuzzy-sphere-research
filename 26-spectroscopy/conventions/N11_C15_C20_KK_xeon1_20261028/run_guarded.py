"""Run this job's single Julia process with RSS telemetry and a soft stop.

The guard is supplementary: it cannot prove an unknown operator assembly's
peak, and it is not a replacement for the 300G Slurm cgroup limit.
"""
import csv
import datetime
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import time

GIB=1024**3

def status(pid):
    result={}
    try:
        for line in Path(f'/proc/{pid}/status').read_text().splitlines():
            if line.startswith(('VmRSS:','VmHWM:')):
                k,n,*_=line.split();result[k.rstrip(':')]=int(n)*1024
    except FileNotFoundError:pass
    return result

def main():
    split=sys.argv.index('--')
    output=Path(sys.argv[1]);command=sys.argv[split+1:]
    allocated=int(os.environ['SLURM_MEM_PER_NODE'])*1024**2
    spec=json.loads((Path(__file__).parent/'input_spec.json').read_text())
    if allocated!=spec['slurm_memory_mib']*1024**2:raise SystemExit('Require exactly the reviewed memory allocation')
    ncore=spec['workers']
    if int(os.environ.get('SLURM_CPUS_PER_TASK','0'))!=ncore:raise SystemExit('Wrong CPU allocation')
    affinity=os.sched_getaffinity(0)
    cores={}
    for cpu in affinity:
        t=Path(f'/sys/devices/system/cpu/cpu{cpu}/topology')
        key=((t/'physical_package_id').read_text().strip(),(t/'core_id').read_text().strip())
        cores[key]=min(cpu,cores.get(key,cpu))
    if len(cores)<ncore:raise SystemExit(f'Only {len(cores)} physical cores in affinity')
    selected=sorted(cores.values())[:ncore]
    os.sched_setaffinity(0,selected) # child inherits exactly one logical CPU per physical core
    limit=int(.95*allocated)
    output.mkdir(parents=True,exist_ok=True)
    proc=subprocess.Popen(command,start_new_session=True)
    stopped=False;maximum=0
    with (output/'rss_samples.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['utc','pid','rss_bytes','hwm_bytes','stop_limit_bytes'])
        while proc.poll() is None:
            d=status(proc.pid);rss=d.get('VmRSS',0);maximum=max(maximum,rss,d.get('VmHWM',0))
            w.writerow([datetime.datetime.now(datetime.timezone.utc).isoformat(),proc.pid,rss,d.get('VmHWM',0),limit]);f.flush()
            if rss>limit:
                stopped=True
                print(f'MEMORY_SOFT_STOP: this Julia process exceeded {limit/GIB:.1f} GiB; stopping its process group',flush=True)
                try:os.killpg(proc.pid,signal.SIGTERM)
                except ProcessLookupError:pass
                try:proc.wait(timeout=20)
                except subprocess.TimeoutExpired:
                    os.killpg(proc.pid,signal.SIGKILL);proc.wait()
                break
            time.sleep(2)
    code=proc.wait()
    (output/'process_receipt.json').write_text(json.dumps(dict(command=command,exit_code=code,
          rss_hwm_observed_bytes=maximum,soft_stop=stopped,allocated_bytes=allocated,
          stop_limit_bytes=limit,physical_cores_available=len(cores),
          physical_cores_selected=ncore,logical_cpu_ids=selected),indent=2))
    raise SystemExit(99 if stopped else code)

if __name__=='__main__':main()
