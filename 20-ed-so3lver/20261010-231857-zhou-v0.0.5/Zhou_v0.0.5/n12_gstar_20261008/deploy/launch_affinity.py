"""Exec a stage on all physical cores or one socket; validate the actual Xeon topology."""
import json,os,sys
from pathlib import Path
role=sys.argv[1];command=sys.argv[2:];cores={}
for cpu in sorted(os.sched_getaffinity(0)):
    p=Path(f'/sys/devices/system/cpu/cpu{cpu}/topology')
    key=(int((p/'physical_package_id').read_text()),int((p/'core_id').read_text()))
    cores.setdefault(key,cpu)
sockets=sorted({s for s,_ in cores})
if len(cores)!=96 or len(sockets)!=2 or any(sum(s==k for s,_ in cores)!=48 for k in sockets):raise RuntimeError('Need two 48-core Xeon sockets')
if role=='all':chosen=sorted(cores.values())
elif role in ('00','01'):chosen=sorted(cpu for (s,_),cpu in cores.items() if s==sockets[int(role)])
else:raise ValueError('role all/00/01 required')
if not command:raise ValueError('Missing command')
os.sched_setaffinity(0,chosen)
print('PHYSICAL_AFFINITY '+json.dumps({'role':role,'cores':len(chosen),'cpus':chosen}),flush=True)
os.execvpe(command[0],command,os.environ)
