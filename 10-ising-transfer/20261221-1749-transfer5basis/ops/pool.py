"""Launch a disjoint Slurm step per node using its allocated physical cores."""
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time

def require(x):
    if not x:
        raise RuntimeError("parallel stage verification failed")

def placement(host, count):
    cpus = sorted(os.sched_getaffinity(0))
    physical = set()
    for cpu in cpus:
        topology = Path("/sys/devices/system/cpu/cpu%d/topology" % cpu)
        physical.add(tuple(int((topology/name).read_text()) for name in ("physical_package_id","core_id")))
    with open("topology."+host+".json", "x") as out:
        json.dump(dict(host=os.uname().nodename,logical=len(cpus),physical=len(physical),
                       omp=os.environ.get("OMP_NUM_THREADS"),mask=cpus),out)
    require(os.uname().nodename.split(".")[0] == host)
    require(len(physical) == len(cpus) == count)
    require(int(os.environ["OMP_NUM_THREADS"]) == count)

def start_step(name, host, count, cmd):
    # srun receives an explicit per-step shape. A heterogeneous node layout is allowed.
    args = ["srun","--exact","--nodes=1","--ntasks=1","--nodelist="+host,
            "--cpus-per-task="+str(count),"--threads-per-core=1","--cpu-bind=threads",
            "--distribution=block:block","--kill-on-bad-exit=1",
            "/usr/bin/env","OMP_NUM_THREADS="+str(count),"OMP_DYNAMIC=FALSE",
            "OMP_STACKSIZE=2M","OMP_PROC_BIND=spread","OMP_PLACES=cores",
            p,"-I","-B","-S",src+"/ops/meter.py",name] + cmd
    env = {k:v for k,v in os.environ.items() if k not in ("SLURM_HINT","SLURM_CPUS_PER_TASK")
           and not k.startswith("SLURM_CPU_BIND")}
    with open(name+".stdout","xb") as out,open(name+".stderr","xb") as err:
        proc = subprocess.Popen(args,stdout=out,stderr=err,stdin=subprocess.DEVNULL,env=env)
    return (name,proc,host,count)

def finish(steps):
    while True:
        rc = [proc.poll() for _,proc,_,_ in steps]
        if any(code not in (0,None) for code in rc):
            for _,proc,_,_ in steps:
                if proc.poll() is None:
                    proc.terminate()
            for _,proc,_,_ in steps:
                proc.wait()
            raise RuntimeError("worker failed")
        if all(code == 0 for code in rc):
            break
        time.sleep(.05)
    items=[]
    for name,_,host,count in steps:
        require(all(Path(name+suffix).stat().st_size == 0 for suffix in (".stdout",".stderr")))
        item = json.loads(Path("usage",name+".json").read_text())
        require(item["status"] == 0)
        require(item["host"].split(".")[0] == host and item["threads"] == count)
        require(len(set(item["affinity"])) == count)
        if name not in {"prepare","merge"}:
            topo = json.loads(Path("topology."+host+".json").read_text())
            require(topo["mask"] == item["affinity"])
        items.append(item)
    return items

def run():
    started=time.perf_counter()
    nodes = [(z.split(":")[0],int(z.split(":")[1])) for z in (job/"layout").read_text().strip().split(",")]
    hosts = subprocess.check_output(["scontrol","show","hostnames",os.environ["SLURM_JOB_NODELIST"]],text=True).split()
    require(hosts == [h for h,c in nodes])
    counts = []
    for s in os.environ["SLURM_TASKS_PER_NODE"].split(","):
        z = re.fullmatch(r"(\d+)(?:\(x(\d+)\))?",s)
        require(z)
        counts.extend([int(z[1])*int(os.environ.get("SLURM_CPUS_PER_TASK","1"))] * int(z[2] or "1"))
    require(counts == [c for _,c in nodes])
    with open("allocation.json","x") as out:
        json.dump(dict(hosts=hosts,counts=counts,tasks=os.environ["SLURM_TASKS_PER_NODE"],
                       cpus=os.environ["SLURM_JOB_CPUS_PER_NODE"]),out)
    require(all(0 < c <= 256 for c in counts))
    total = sum(counts)
    offsets = [sum(counts[:i]) for i in range(len(nodes))]
    Path("usage").mkdir(mode=0o700,exist_ok=True)
    finish([start_step("pin"+str(o),h,c,[p,"-I","-B","-S",__file__,"placement",h,str(c)])
            for o,(h,c) in zip(offsets,nodes)])
    build=(job/"deps").read_text().splitlines()[0]
    binary=str(Path(os.environ["AF_BASE"],"jobs",build,"run","paths"))
    begin=time.perf_counter()
    steps=[]
    for i,(host,c) in enumerate(nodes):
        lo=offsets[i]*8192//total
        hi=(offsets[i]+c)*8192//total
        steps.append(start_step("worker"+str(i),host,c,
                                [binary,str(lo),str(hi),str(c),"part.%03d.tsv"%i]))
    workers=finish(steps)
    elapsed=time.perf_counter()-begin
    kernels=[float(Path("part.%03d.tsv.time"%i).read_text()) for i in range(len(nodes))]
    summary=dict(wall_s=elapsed,kernel_s=kernels,nodes=nodes,threads=total,
                 wall_with_placement_s=time.perf_counter()-started,
                 worker_walls=[x["wall_s"] for x in workers],
                 node_cgroup_peaks_bytes=[x["cgroup_peak_bytes"] for x in workers],
                 user_s=sum(x["user_s"] for x in workers),sys_s=sum(x["sys_s"] for x in workers),
                 maxrss_kib=max(x["maxrss_kib"] for x in workers),
                 maxrss_sum_bound_kib=sum(x["maxrss_kib"] for x in workers))
    # On the batch host also take a reading after all step launchers exited.
    # Include auxiliary processes and charged cache. Do not sum RSS into this.
    from runpy import run_path
    meter = run_path(src + "/ops/meter.py", run_name="accounting")
    batch_peak = meter["node_accounting"]()
    if batch_peak is not None:
        k = hosts.index(os.uname().nodename.split(".")[0])
        peaks = summary["node_cgroup_peaks_bytes"]
        peaks[k] = max(peaks[k] or 0, batch_peak)
    with open("usage/mc.json","x") as out:
        json.dump(summary,out)

if __name__=="__main__":
    if len(sys.argv)>1 and sys.argv[1]=="placement":
        placement(sys.argv[2],int(sys.argv[3]))
    else:
        job=Path(os.environ["AF_A"])
        src=os.environ["AF_SRC"]
        p=os.environ["AF_P"]
        run()
