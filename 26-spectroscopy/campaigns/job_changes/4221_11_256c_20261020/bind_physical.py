import os,sys,json
chosen={}
for cpu in sorted(os.sched_getaffinity(0)):
 p=f"/sys/devices/system/cpu/cpu{cpu}/topology/"
 key=(open(p+"physical_package_id").read().strip(),open(p+"core_id").read().strip())
 chosen.setdefault(key,cpu)
if len(chosen)!=256:raise RuntimeError(f"Expected256 physical cores, got{len(chosen)}")
os.sched_setaffinity(0,set(chosen.values()))
record=dict(physical_cores=256,logical_cpus_selected=sorted(os.sched_getaffinity(0)),one_thread_per_core=True)
print(json.dumps(record),flush=True)
with open(sys.argv[1],"w") as f:json.dump(record,f,indent=2)
os.execv(sys.argv[2],sys.argv[2:])
