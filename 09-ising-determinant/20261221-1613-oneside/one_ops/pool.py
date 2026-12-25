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
            "OMP_STACKSIZE=32M","OMP_PROC_BIND=spread","OMP_PLACES=cores",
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

def run(mode):
    require(mode in {"test","solve","bench"})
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
    build = (job/"deps").read_text().splitlines()[0]
    binary = str(Path(os.environ["AF_BASE"],"jobs",build,"run","afdet"))
    if mode == "test":
        finish([start_step("check"+str(o),h,c,[binary,"--check",n])
                for o,(h,c) in zip(offsets,nodes)])
        return
    if mode == "bench":
        work=[]
        for i,(host,c) in enumerate(nodes):
            folder = Path("synthetic."+host).absolute()
            folder.mkdir(mode=0o700)
            work.append(start_step("bench"+str(offsets[i]),host,c,
                ["/bin/bash","--noprofile","--norc","-c",'cd "$1" && exec "$2" --bench "$3"',
                 "bench",str(folder),binary,n]))
        finish(work)
        require(all(Path("synthetic."+h,"bench.json").stat().st_size > 0 for h,c in nodes))
        return
    start = time.perf_counter()
    first,leader = nodes[0]
    prepare = finish([start_step("prepare",first,1,[binary,"--reuse",n])])[0]
    prepared = time.perf_counter()
    workers = finish([start_step("worker"+str(o),h,c,[binary,"--worker",n,str(o),str(c),str(total)])
                      for o,(h,c) in zip(offsets,nodes)])
    projected = time.perf_counter()
    merged = finish([start_step("merge",first,1,[binary,"--merge",n,str(total)]+list(map(str,offsets)))])[0]
    end = time.perf_counter()
    jobs = [prepare]+workers+[merged]
    summary = dict(status=0,wall_s=end-start,nodes=nodes,offsets=offsets,threads=total,
                   prepare_wall_s=prepared-start,project_wall_s=projected-prepared,merge_wall_s=end-projected,
                   user_s=sum(x["user_s"] for x in jobs),sys_s=sum(x["sys_s"] for x in jobs),
                   maxrss_kib=max(x["maxrss_kib"] for x in jobs),
                   maxrss_sum_bound_kib=max(prepare["maxrss_kib"],sum(x["maxrss_kib"] for x in workers),
                                            merged["maxrss_kib"]))
    with open("usage/mc.json","x") as out:
        json.dump(summary,out)

if __name__=="__main__":
    if sys.argv[1]=="placement":
        placement(sys.argv[2],int(sys.argv[3]))
    else:
        job=Path(os.environ["AF_A"])
        src=os.environ["AF_SRC"]
        p=os.environ["AF_P"]
        n=os.environ["AF_N"]
        run(sys.argv[1])
