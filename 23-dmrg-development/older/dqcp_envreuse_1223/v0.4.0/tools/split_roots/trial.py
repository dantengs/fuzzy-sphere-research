"""Serial, independent DMRG processes. Measure the actual vacuum -> S chain."""
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
from time import perf_counter,process_time


G = 1.050370622536859
CASES = {4:(64,64,64),6:(128,256,256),8:(480,1600,1800),10:(1280,1600,1800)}


def require(ok,why):
    if not ok:
        raise ArithmeticError(why)


def save(path,value):
    with path.open("x") as fp:
        json.dump(value,fp,indent=1,allow_nan=False)


def record(name,**data):
    print(name,json.dumps(data,allow_nan=False),flush=True)


def worker(work,n,nt,count,mode,cap):
    # Do not initialize BLAS or OpenMP before selecting the physical cores.
    cpus = list(map(int,os.environ["DQCP_PINNED"].split(",")))[:nt]
    require(len(cpus)==nt and set(cpus)<=os.sched_getaffinity(0),"allocation mismatch")
    os.sched_setaffinity(0,cpus)
    os.environ.update(OMP_NUM_THREADS=str(nt),OMP_PLACES=",".join("{%s}"%c for c in cpus))
    require(os.sched_getaffinity(0)==set(cpus),"pin failed")
    import numpy as np
    from spin_dmrg import action,checkpoint,expand,sweep
    from env_reuse.views import Views
    from readout import measure

    require("fsdmrg.ed" not in sys.modules,"unexpected test module")
    out = work/mode
    out.mkdir()
    init,extra,_ = CASES[n]
    single = mode in ("vacuum","S")
    meta = dict(mode=mode,N=n,g=G,seed=1200702+10000*n,init=init,extra=extra,cap=cap,
                native_roots=1 if single else 2,threads=nt,cpus=cpus,local=1e-9,
                space=32,source=Path("commit").read_text().strip(),coupling_mib=96)
    batch = Views()
    batch.threads = nt
    sweep.grow = expand.grow = batch.grow
    start = perf_counter()
    vacuum = None
    if mode=="S":
        parent = work/"vacuum"
        prior = json.loads((parent/"config.json").read_bytes())
        require(prior==dict(meta,mode="vacuum"),"wrong source for vacuum")
        hist,vacuum = checkpoint.restore(parent/"checkpoints",prior,count)
        require(len(hist)==count and not vacuum[0],"wrong final vacuum")
        meta["vacuum"] = str(parent)
    save(out/"config.json",meta)
    engine = sweep.Sweeps(n,G,nt,meta["seed"],init,extra,krylov=True,space=32,tol=1e-9,
                          share_environment=True,share_tables=True,keep_boundary=True,
                          coupling_bytes=96<<20,local_only=True,reuse_support=True,
                          single=single,vacuum=vacuum,iterative_only=True,per_cut=mode=="percut")
    for h in engine.models:
        h.action_tables = action.Tables(h)
    init_s = perf_counter()-start
    record("INIT",**meta,seconds=init_s)
    history,readouts = [],[]
    for step in range(count):
        cpu = process_time()
        row = engine.sweep(cap)
        row["cpu_s"] = process_time()-cpu
        history.append(row)
        require(row["direction"]==("right" if step%2==0 else "left") and len(row["records"])==n-1,
                "missing sweep")
        require(all("block2" in r["method"] and max(r["residual"])<=1e-9 for r in row["records"]),
                "local iterative validation")
        checkpoint.save(out/"checkpoints",meta,history,engine.state())
        if step%2==1:
            t = perf_counter()
            measurement = measure(engine,batch.grow,vacuum,check=n<=6)
            measurement["measure_s"] = perf_counter()-t
            measurement["step"] = step+1
            measurement["reconstruct"] = float(np.max(abs(np.array(measurement["aux"])-row["aux"])))
            require(measurement["reconstruct"]<1e-8,"failed auxiliary readout")
            if readouts:
                for name in ("energy","slope","L2"):
                    measurement["drift_"+name] = float(np.max(abs(np.array(measurement[name])-readouts[-1][name])))
            readouts.append(measurement)
            record("READOUT",mode=mode,**measurement)
    tids = [int(p.name) for p in Path("/proc/self/task").iterdir()]
    masks = [sorted(os.sched_getaffinity(tid)) for tid in tids if Path(f"/proc/self/task/{tid}").exists()]
    pool = set().union(*masks)
    require(pool<=set(cpus) and len({mask[0] for mask in masks if len(mask)==1})>=nt,
            f"worker affinity {masks} vs {cpus}")
    require("fsdmrg.ed" not in sys.modules and batch.tiles>0,"unexpected solver or missing queue")
    cuts = [r for h in history for r in h["records"]]
    sweep_s = sum(h["elapsed"] for h in history)
    cpu = sum(h["cpu_s"] for h in history)
    result = dict(mode=mode,init_s=init_s,sweep_s=sweep_s,sweep_cpu=cpu,cores=cpu/sweep_s,
                  worker_s=perf_counter()-start,readouts=readouts,peak_kib=sweep.peak(),affinity=masks,
                  env_s=sum(r["env"] for r in cuts),setup_s=sum(r["setup"] for r in cuts),
                  solve_s=sum(r["solve"] for r in cuts),actions=sum(r["napply"] for r in cuts),
                  max_local=max(max(r["residual"]) for r in cuts),tiles=batch.tiles,
                  max_removed=max(r.get("removed",0.) for r in cuts),
                  max_multiplier=max(abs(r.get("lagrange",0.)) for r in cuts))
    save(out/"result.json",result)
    record("WORKER",**{k:v for k,v in result.items() if k not in ("readouts","affinity")})


def compare(n,count,cap,threads):
    require(n in CASES and count>=2 and not count%2 and min(threads)>0 and len(set(threads))==len(threads),
            "bad control schedule")
    for nt in threads:
        work = Path(f"split-{os.environ['SLURM_JOB_ID']}-{nt}")
        work.mkdir()
        rows = {}
        modes = {"separate":("vacuum","S"),"local":("percut",),
                 "both":("vacuum","S","percut")}[os.environ.get("DQCP_COMPONENT","both")]
        for mode in ("pair",*modes):
            def cpu():
                r = resource.getrusage(resource.RUSAGE_CHILDREN)
                return r.ru_utime+r.ru_stime
            start,used = perf_counter(),cpu()
            subprocess.run([sys.executable,"-Bu",__file__,"run",str(work),str(n),str(nt),
                            str(count),mode,str(cap)],check=True)
            wall,used = perf_counter()-start,cpu()-used
            entry = json.loads((work/mode/"result.json").read_bytes())
            rows[mode] = dict(wall_s=wall,cpu_s=used,**entry)
            save(work/mode/"cost.json",dict(wall_s=wall,cpu_s=used))
        def summarize(modes):
            group = [rows[m] for m in modes]
            total = {key:sum(item[key] for item in group)
                     for key in ("wall_s","cpu_s","init_s","sweep_s","sweep_cpu","env_s","solve_s","actions")}
            total["cores"] = total["cpu_s"]/total["wall_s"]
            total["rss_mib"] = max(r["peak_kib"] for r in group)/1024.
            total["overlap"] = max(r["readouts"][-1]["overlap"] for r in group)
            for name in ("energy","slope","L2"):
                total[name] = sum([r["readouts"][-1][name] for r in group],[])
            require(total["energy"][0]<total["energy"][1] and total["overlap"]<1e-9,"root order/overlap")
            return total
        twin = summarize(["pair"])
        result = dict(n=n,nt=nt,cap=cap,sweeps=count,pair=twin)
        for key,members in (("split",["vacuum","S"]),("percut",["percut"])):
            if members[0] in modes:
                variant = summarize(members)
                delta = {name:[x-y for x,y in zip(variant[name],twin[name])] for name in ("energy","slope","L2")}
                result[key] = variant
                result["delta" if key=="split" else "delta_local"] = delta
        save(work/"comparison.json",result)
        record("COMPARE",**result)


if __name__=="__main__":
    if sys.argv[1]=="run":
        worker(Path(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]),sys.argv[6],int(sys.argv[7]))
    else:
        n,count,cap,*threads = map(int,sys.argv[1:])
        compare(n,count,cap or CASES[n][2],threads)
