"""Bind a fresh test process to equal numbers of physical cores on both sockets."""
import json,os,sys
from pathlib import Path
count=int(sys.argv[1]);cmd=sys.argv[2:];by_socket={};by_numa={};seen=set()
for cpu in sorted(os.sched_getaffinity(0)):
    p=Path(f'/sys/devices/system/cpu/cpu{cpu}/topology')
    sock=int((p/'physical_package_id').read_text());core=int((p/'core_id').read_text())
    if (sock,core) in seen:continue
    nodes=list(p.parent.glob('node[0-9]*'))
    node=int(nodes[0].name[4:]) if len(nodes)==1 else sock
    seen.add((sock,core));by_socket.setdefault(sock,[]).append(cpu)
    by_numa.setdefault((sock,node),[]).append(cpu)
if len(by_socket)!=2 or count%2 or min(map(len,by_socket.values()))<count//2:
    raise RuntimeError(f'Insufficient two-socket allocation: {by_socket}')
if count%len(by_numa) or min(map(len,by_numa.values()))<count//len(by_numa):
    raise RuntimeError(f'Cannot evenly distribute {count} cores across NUMA groups')
selected=sorted(cpu for group in sorted(by_numa) for cpu in by_numa[group][:count//len(by_numa)])
socket_counts={sock:sum(cpu in selected for cpu in cpus) for sock,cpus in by_socket.items()}
if len(selected)!=count or any(n!=count//2 for n in socket_counts.values()):
    raise RuntimeError(f'Unbalanced physical socket selection: {socket_counts}')
os.sched_setaffinity(0,selected)
print('BENCH_AFFINITY '+json.dumps({'pool_physical_cores':count,'available_physical_cores':len(seen),'sockets':{s:len(v) for s,v in by_socket.items()},'numa_groups':{str(k):len(v) for k,v in by_numa.items()},'cpus':selected,'memory_policy':'OS default first-touch; no interleave override'}),flush=True)
os.execvpe(cmd[0],cmd,os.environ)
