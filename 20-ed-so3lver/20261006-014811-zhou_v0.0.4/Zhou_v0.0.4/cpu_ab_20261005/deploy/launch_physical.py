import os,pathlib,sys,collections
n=int(sys.argv[1]);groups=collections.defaultdict(dict)
for c in sorted(os.sched_getaffinity(0)):
    p=pathlib.Path(f'/sys/devices/system/cpu/cpu{c}/topology')
    s=int((p/'physical_package_id').read_text());core=int((p/'core_id').read_text())
    groups[s].setdefault(core,c)
queues=[list(d.values()) for _,d in sorted(groups.items())];chosen=[]
while len(chosen)<n:
    progress=False
    for q in queues:
        if q and len(chosen)<n:chosen.append(q.pop(0));progress=True
    if not progress:raise RuntimeError('Not enough physical cores')
os.sched_setaffinity(0,chosen)
print(f'PHYSICAL_CORES={len(chosen)} CPU_IDS={chosen}',flush=True)
os.execvpe(sys.argv[2],sys.argv[2:],os.environ)
