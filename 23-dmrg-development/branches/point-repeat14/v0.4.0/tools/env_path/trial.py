"""Fixed-parent paired DMRG trial. One fresh process per candidate and direction pair."""
from collections import Counter
from hashlib import sha256
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
from time import perf_counter, process_time

import bridge

G = 1.050370622536859
SCHEDULE = {6:(128,256,256,4),8:(480,1600,1800,8),10:(1280,1600,1800,16)}
OBS = ("energy","slope","L2")


def need(ok, reason):
    if not ok:
        raise RuntimeError(reason)


def save(path,data):
    with path.open("x") as fp:
        json.dump(data,fp,indent=1,allow_nan=False)


def read(path):
    return json.loads(Path(path).read_bytes())


def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def folder(mode):
    return Path("logs")/mode


def cp(mode):
    return Path("states")/mode/"checkpoints"


def source(mode):
    return Path("candidate") if mode.startswith("b") else bridge.STOCK


def launch(mode, script=__file__):
    tag=read("revision.json")
    nt=32 if tag.get("repeat") and tag["N"]==14 else SCHEDULE[tag["N"]][-1]
    pins=list(map(int,os.environ["DQCP_PINNED"].split(",")))
    need(len(set(pins))==len(pins)==nt==int(os.environ["SLURM_CPUS_PER_TASK"])
         and set(pins)==os.sched_getaffinity(0),"incorrect physical cores")
    os.environ["OMP_PLACES"]=",".join("{%s}"%p for p in pins)
    from gate import install_guards
    guards=install_guards()
    ext=source(mode).resolve()
    os.environ["DQCP_ENV_MANIFEST_SHA256"]=digest(ext/"bundle.sha256")
    os.environ["DQCP_ENV_MIB"]="96"
    sys.path.insert(0,str(ext))
    import worker
    need(Path(worker.__file__).resolve()==ext/"worker.py","wrong extension worker")
    sys.argv=[worker.__file__,script,mode,"pair"]
    worker.main()
    need(guards["forbidden"]==0,"forbidden verification or solver fallback")
    base=Path.cwd().resolve()
    modules={}
    for module in list(sys.modules.values()):
        path=getattr(module,"__file__",None)
        if path and Path(path).resolve().is_relative_to(base):
            f=Path(path).resolve().relative_to(base).as_posix()
            modules[f]=digest(f)
    save(folder(mode)/"guard.json",dict(mode=mode,cpus=pins,counters=guards,modules=modules))


def run(mode):
    import numpy as np
    from spin_dmrg import checkpoint,expand,fastenv,sweep
    from env_batch.benchmark import Batch
    from env_reuse.views import Views
    from observe import spin_mean
    import boundary
    need(Batch is Views and Path(fastenv.__file__).resolve().parent==source(mode).resolve()/"overlay",
         "inactive pair overlay")
    path=folder(mode)
    path.mkdir()
    revision=read("revision.json")
    n=revision["N"]
    init,extra,cap,nt=SCHEDULE[n]
    meta=dict(N=n,cap=cap,threads=nt,seed=1200702+10000*n,init=init,extra=extra,g=G,space=32,
              tol=1.e-9,mode=mode,inputs=digest("inputs.sha256"),job=os.environ["SLURM_JOB_ID"],
              bundle=digest(source(mode)/"bundle.sha256"),source=revision["sha"],budget=96)
    stats=Counter()

    def timed(label,fn,*args,**kwargs):
        wall,cpu=perf_counter(),process_time()
        value=fn(*args,**kwargs)
        stats[label+"_s"]+=perf_counter()-wall
        stats[label+"_cpu"]+=process_time()-cpu
        stats[label+"_calls"]+=1
        return value

    def instrument(owner,name,key):
        fn=getattr(owner,name)
        def measured(*a,**kw):
            return timed(key,fn,*a,**kw)
        setattr(owner,name,measured)

    batch=Batch()
    instrument(batch,"flush","flush")
    instrument(batch,"original","large")
    instrument(expand,"image","image")
    instrument(expand,"select","preselect")
    instrument(sweep,"directions","pre")
    instrument(sweep,"select","truncate")
    instrument(sweep,"solve","solver")

    def grow(*a,**kw):
        name="rect" if kw.get("inputs") is not None else "aux" if a[1].penalty else "physical"
        flushed,cpu=stats["flush_s"],stats["flush_cpu"]
        tiles=batch.tiles
        out=timed(name,batch.grow,*a,**kw)
        stats[name+"_flush_s"]+=stats["flush_s"]-flushed
        stats[name+"_flush_cpu"]+=stats["flush_cpu"]-cpu
        stats[name+"_tiles"]+=batch.tiles-tiles
        return out

    sweep.grow=expand.grow=grow
    state=None
    if mode!="parent":
        base=read(folder("parent")/"config.json")
        for k in ("N","g","seed","init","extra","cap","threads","space","tol","source","inputs","job"):
            need(meta[k]==base[k],"wrong parent "+k)
        parent=cp("parent")/"generation_00000002/manifest.json"
        meta["parent"]=digest(parent)
        history,state=timed("restore",checkpoint.restore,cp("parent"),base,2)
        need(len(history)==2 and not state[0],"wrong parent generation")
    save(path/"config.json",meta)
    engine=timed("init",sweep.Sweeps,n,G,nt,meta["seed"],init,extra,krylov=True,state=state,space=32,tol=1.e-9)
    del state
    initial=dict(stats)
    hist,rows,edges=[],[],[]
    for direction in ("right","left"):
        stats.clear()
        counts=bridge.counts.copy()
        tiles,batches,large=batch.tiles,batch.batches,batch.large
        shot=timed("sweep",engine.sweep,cap)
        stats.update(tiles=batch.tiles-tiles,batches=batch.batches-batches,large=batch.large-large)
        stats.update({"native_"+key:value for key,value in (bridge.counts-counts).items()})
        need(shot["direction"]==direction and len(shot["records"])==n-1,"sweep missing")
        for key in ("env","setup","solve"):
            stats[key]=sum(c[key] for c in shot["records"])
        need(all(c["method"]=="block2-olsen" and len(c["residual"])==2
                 and max(c["residual"])<=1e-9 and c["gram"]<=1e-9 for c in shot["records"]),
             "pair solve or normalization")
        need(stats["pre_calls"]==n-3 and stats["rect_calls"]==2*(n-3)
             and stats["aux_calls"]==2*(n-1) and stats["physical_calls"]==n-2,"growth coverage")
        need(stats["native_rect"]==(2*(n-3) if mode.startswith("b") else 0),"unexpected transfer path")
        hist.append(shot)
        profile=dict(stats)
        stats.clear()
        cpdir=timed("save",checkpoint.save,cp(mode),meta,hist,engine.state())
        (path/(cpdir.name+".json")).write_bytes((cpdir/"manifest.json").read_bytes())
        e,l=timed("edge",boundary.boundary_energies,engine)
        error=float(np.max(abs(e+8*l-shot["aux"])))
        need(error<1.e-8 and e[0]<e[1],"bad boundary")
        edges.append(dict(energy=e.tolist(),L2=l.tolist(),reconstruction=error))
        rows.append(dict(profile,save_s=stats["save_s"],edge_s=stats["edge_s"]))
        print("PROFILE",mode,direction,json.dumps(rows[-1],sort_keys=True),flush=True)
    solving_peak=sweep.peak()
    stats.clear()
    e,s,l=timed("readout",boundary.measure,engine,grow=batch.grow)
    measured=dict(energy=e.tolist(),slope=s.tolist(),L2=l.tolist())
    need(max(np.max(abs(x-edges[-1][k])) for k,x in (("energy",e),("L2",l)))<1.e-9,"readout mismatch")
    saved,(rev,frames,x)=timed("reload",checkpoint.restore,cp(mode),meta,2)
    need(saved==hist and not rev,"failed checkpoint reload")
    if mode!="parent":
        need(digest(parent)==meta["parent"],"parent mutated")
    reference={}
    if n<=8:
        sites=sweep.end_sites(n,frames,x,not rev)
        direct=timed("check",spin_mean,sites,G)
        density=timed("check",spin_mean,sites,0.)
        angular=(timed("check",spin_mean,sites,0.,8.)-density)/8.
        reference=dict(energy=direct.tolist(),slope=((direct-density)/G).tolist(),L2=angular.tolist())
        need(max(np.max(abs(np.array(reference[k])-measured[k])) for k in OBS)<1.e-8,"whole-chain disagreement")
    compare=read(folder("parent")/"result.json")["measured"] if mode!="parent" else None
    drift={k:float(np.max(abs(np.array(compare[k])-measured[k]))) for k in OBS} if compare else {}
    result=dict(mode=mode,initial=initial,steps=rows,edges=edges,measured=measured,drift=drift,
                direct=reference,finish=dict(stats),peak_kib=solving_peak,final_kib=sweep.peak())
    save(path/"result.json",result)
    print("RESULT",mode,measured,drift,flush=True)


def controller():
    from audit import compare
    revision=read("revision.json")
    if revision.get("edge"):
        from edge import check
        for name in ("a","b"):
            subprocess.run([sys.executable,"-Bu",__file__,"launch",name],check=True)
        check(*(read(folder(m)/"edge.json") for m in ("a","b")))
        print("PASS",revision["N"],"boundaries",flush=True)
        return
    modes=["parent"]+[c+str(i+1) for i,c in enumerate(revision["order"])]
    results=[]
    for mode in modes:
        def cpu():
            used=resource.getrusage(resource.RUSAGE_CHILDREN)
            return used.ru_utime+used.ru_stime
        wall,start=perf_counter(),cpu()
        subprocess.run([sys.executable,"-Bu",__file__,"launch",mode],check=True)
        cost=dict(wall_s=perf_counter()-wall,cpu_s=cpu()-start)
        save(folder(mode)/"cost.json",cost)
        result=read(folder(mode)/"result.json")
        hist=read(folder(mode)/"generation_00000002.json")["history"]
        results.append((result,hist))
        if len(results)>2:
            delta=compare(results[1],results[-1])
            print("CHECK",mode,delta,flush=True)
    print("PASS",revision["N"],modes,flush=True)


if __name__=="__main__":
    if len(sys.argv)==1:
        controller()
    elif sys.argv[1]=="launch":
        launch(sys.argv[2])
    elif sys.argv[2]=="pair":
        if read("revision.json").get("edge"):
            from edge import run
        run(sys.argv[1])
    else:
        raise ValueError("unexpected launch")
