"""Run fresh independent bridge PQMC chains with prehashed binary inputs."""
import hashlib,os,json,sys,time
from pathlib import Path
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from frontend import config,run,archive


def create(plan,folder):
    cfg=plan["mc"]
    tables=config.static_tables(cfg)
    np.savez(folder/"tables.npz",**tables)
    hashes={}
    for i in range(plan["chains"]):
        c=dict(cfg,chain_id=i,trace=2 if i in plan["trace2_chains"] else cfg["trace"])
        payload,problem,rid,hs=config.encode(c,config.tensors(c,tables))
        hashes[str(i)]=dict(cfg=c,input_sha256=hashlib.sha256(payload).hexdigest(),run_id=rid,seed_hash=hs["rng_state"])
    for k in ("run_id","input_sha256","seed_hash"):
        if len({x[k] for x in hashes.values()})!=len(hashes):raise RuntimeError("repeated inputs")
    with (folder/"inputs.json").open('x') as f:json.dump(hashes,f,indent=2)


def single(i):
    cfg=inputs[str(i)]["cfg"]
    directory=folder/"chains"/str(i)
    bind=cpus[i//parts%len(cpus)]
    if len(cpus)>=nworkers:os.sched_setaffinity(0,{bind})
    run.launch(cfg,directory,binary,blas,frozen=(tables,inputs[str(i)]["input_sha256"]))
    receipt=json.loads(next((directory/"logs").glob("*.json")).read_text())
    if receipt["status"]!="COMPLETE" or receipt["run_id"]!=inputs[str(i)]["run_id"]:
        raise RuntimeError("incomplete execution")
    return i

def cgroup_peak():
    for line in Path("/proc/self/cgroup").read_text().splitlines():
        group,sub,path=line.split(":",2)
        if path in ("","/"):continue
        if not ("job" in path and os.environ.get("SLURM_JOB_ID","-") in path):continue
        f=(Path("/sys/fs/cgroup")/path.lstrip("/")/"memory.peak" if group=="0"
           else Path("/sys/fs/cgroup/memory")/path.lstrip("/")/"memory.max_usage_in_bytes")
        if f.exists():return int(f.read_text())/1024
    return None

if __name__=="__main__":
    mode=sys.argv[1]
    folder=Path(sys.argv[2])
    if mode=="prepare":
        create(json.loads(Path(sys.argv[3]).read_text()),folder)
    elif mode=="run":
        start=time.monotonic()
        binary,blas=sys.argv[3:5]
        piece,parts=map(int,sys.argv[5:7])
        inputs=json.loads((folder/"inputs.json").read_text())
        with np.load(folder/"tables.npz") as f: tables=dict(f)
        ids=list(range(piece,len(inputs),parts))
        cpus=sorted(os.sched_getaffinity(0))
        nworkers=min(len(ids),len(cpus),int(os.environ["SLURM_CPUS_PER_TASK"]))
        with ProcessPoolExecutor(max_workers=nworkers) as pool: completed=list(pool.map(single,ids))
        if completed!=ids:raise RuntimeError("missing worker")
        info=dict(ids=ids,wall_s=time.monotonic()-start,workers=nworkers,node=os.uname().nodename,
                  cgroup_peak_kib=cgroup_peak(),job=os.environ["SLURM_JOB_ID"])
        with (folder/f"part{piece}.json").open('x') as f:json.dump(info,f)
    else:raise ValueError("unknown action")
