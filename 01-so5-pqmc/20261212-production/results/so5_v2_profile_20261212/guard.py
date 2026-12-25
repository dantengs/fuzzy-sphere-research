"""Additional replica of the joint prototype with extended-precision tensor guard."""
import ctypes as ct
import json
import os
from pathlib import Path
import runpy
import sys
import spin_probe as spin
import native_hooks as H

old,index=Path(sys.argv[1]),int(sys.argv[2])
root=H.root
guard=root/'guarded'
library=guard/'libguard.so'
counter=ct.CDLL(str(library)).count_rows
counter.argtypes=[ct.c_int]
counter.restype=ct.c_ulonglong


class Guard(spin.SpinBatch):
    def __init__(self,n,path):
        super().__init__(n,library)


spin.SpinBatch=Guard
H.SpinBatch=Guard
os.chdir(guard)
if index<7:
    script='audit_mp.py'
    name=f'mp{index}'
elif index==7:
    script='probe_checks.py'
    name='fock'
    sys.argv[2]='4'
else:
    script='trial.py'
    j=index-8
    name=f'case{j}'
    dest=guard/name
    dest.mkdir(exist_ok=False)
    sys.argv=[script,str(old),str(j),'both',str(dest)]
runpy.run_path(str(root/script),run_name='__main__')
proof=dict(rows=counter(0),refined=counter(1),library_sha256=spin.digest(library),
           job=os.environ['SLURM_JOB_ID'],cpus=sorted(os.sched_getaffinity(0)))
(guard/(name+'_guard.json')).write_text(json.dumps(proof,indent=2)+'\n')
print(proof)
