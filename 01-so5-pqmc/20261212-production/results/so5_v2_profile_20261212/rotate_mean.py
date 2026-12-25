"""Guarded and ordinary versions share exactly the same physical CPU set in one allocation."""
import json
import os
from pathlib import Path
import subprocess
import sys
import time

old,index=Path(sys.argv[1]),int(sys.argv[2])
group=Path.cwd()/'mean_comparison'/f'case{index}'
group.mkdir(parents=True,exist_ok=False)
physical={}
for cpu in sorted(os.sched_getaffinity(0)):
    mask=Path(f'/sys/devices/system/cpu/cpu{cpu}/topology/thread_siblings_list').read_text().strip()
    physical.setdefault(mask,cpu)
cores=list(physical.values())
if len(cores)!=2:
    raise ValueError(physical)
procs={}
history=[]
try:
    for i,variant in enumerate(('both','guard')):
        env=dict(os.environ,NUMBA_CACHE_DIR=str(Path(os.environ['NUMBA_CACHE_DIR'])/variant))
        with (group/(variant+'.log')).open('w') as fp:
            cmd=['taskset','-c',str(cores[i]),sys.executable,'-uB','trial.py',str(old),str(index),variant,str(group)]
            if variant=='guard':
                cmd=cmd[:5]+['guard_mean.py',str(old),str(index+8)]
            procs[variant]=subprocess.Popen(cmd,env=env,stdout=fp,stderr=subprocess.STDOUT)
    start=time.monotonic()
    while any(p.poll() is None for p in procs.values()):
        row={'s':time.monotonic()-start}
        for i,(k,p) in enumerate(procs.items()):
            if p.poll() is not None:
                continue
            try:
                os.sched_setaffinity(p.pid,{cores[(i+len(history))%2]})
                row[k]=list(os.sched_getaffinity(p.pid))
            except ProcessLookupError:
                p.wait()
        history.append(row)
        if len(history)%10==1:
            print('rotation',row,flush=True)
        time.sleep(max(0,start+10*len(history)-time.monotonic()))
finally:
    for p in procs.values():
        if p.poll() is None:
            p.terminate()
            p.wait()
    result=dict(physical=physical,history=history,status={k:p.returncode for k,p in procs.items()})
    (group/'affinity.json').write_text(json.dumps(result,indent=2)+'\n')
if any(result['status'].values()):
    raise SystemExit('one or more paired runs failed')
