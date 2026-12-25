"""Move a verified public DMRG doublet to another g. No cold-start fallback."""
from collections import Counter
import os
from pathlib import Path
import resource
import subprocess
import sys
from time import perf_counter

from anchor import need,restricted,directions_budget,NODES
import bridge
from compare import TOL, compare, first_tolerance, local, physical, status, transfer, verify
from trial import cp, digest, folder, launch, read, save, source


def run(mode):
    # Only import the solver once the selected verified pair worker has attached.
    import boundary
    from env_batch.benchmark import Batch
    from env_reuse.views import Views
    from move import check_transfer
    from observe import spin_mean
    from solve14 import choose
    from spin_dmrg import checkpoint, expand, fastenv, sweep
    need(Batch is Views and Path(fastenv.__file__).resolve().parent==source(mode).resolve()/"overlay",
         "wrong pair provider")
    out=folder(mode)
    out.mkdir()
    info=read("revision.json")
    spec=read("logs/anchor.json")
    parent=read("logs/parent.json")
    prior=parent["identity"]
    n,g=spec["N"],spec["g"]
    cap=prior["cap"]
    nt=int(os.environ["SLURM_CPUS_PER_TASK"])
    need(info["transfer"] and info["N"]==n and nt==prior["threads"]
         and prior["g"]==spec["old"]["g"]!=g and digest("logs/parent.json")==spec["manifest"],
         "wrong input parent")
    cfg=dict(N=n,g=g,role="pair",threads=nt,cap=cap,seed=prior["seed"],init=prior["init"],
             extra=prior["extra"],penalty=8.,tol=TOL,space=32,mode=mode,budget=96,
             parent=spec["manifest"],source=info["sha"],inputs=digest("inputs.sha256"),
             bundle=digest(source(mode)/"bundle.sha256"),job=os.environ["SLURM_JOB_ID"])
    if first_tolerance(mode)!=TOL:
        cfg["first_tol"]=first_tolerance(mode)
    save(out/"config.json",cfg)
    times=Counter()

    def timed(k,fn,*args,**kwargs):
        t=perf_counter()
        result=fn(*args,**kwargs)
        times[k]+=perf_counter()-t
        return result

    old=spec["old"]
    history,state=timed("restore",checkpoint.restore,Path("parent/checkpoints"),prior,spec["generation"])
    need(history==parent["history"] and not state[0],"wrong source generation")
    batch=Batch()
    expand.grow=sweep.grow=batch.grow
    engine=timed("rebuild",sweep.Sweeps,n,g,nt,cfg["seed"],cfg["init"],cfg["extra"],state=state,
                 space=32,strategy="expand",krylov=True,tol=TOL)
    del state
    need([x.penalty for x in engine.models]==[8.,0.],"incorrect auxiliary model")
    e,s,l,method=timed("transfer",boundary.on_transfer,engine,old,grow=batch.grow)
    check_transfer(old,g,e,s)
    initial=dict(energy=e.tolist(),slope=s.tolist(),L2=l.tolist(),method=method)
    errors=transfer(old,g,initial)
    print("IMPORT",mode,errors,flush=True)
    steps,rows=[],[]
    settings=dict(N=n,parent=cfg["parent"],caps={"pair":[cap]})
    for i in range(3):
        engine.tol=first_tolerance(mode) if i==0 else TOL
        if mode.startswith("e"):
            engine.extra=directions_budget(mode,len(steps),cfg["extra"])
        before=bridge.counts.copy()
        tile,batches,large=batch.tiles,batch.batches,batch.large
        for direction in ("right","left"):
            if restricted(mode,len(steps)):
                from pair_support import sweep_once
                one=timed("sweeps",sweep_once,engine,cap)
            else:
                one=timed("sweeps",engine.sweep,cap)
            if "e" in info["order"]:
                one["directions_budget"]=engine.extra
            local(one,n,cap,direction,engine.tol)
            steps.append(one)
            dest=timed("save",checkpoint.save,cp(mode),cfg,steps,engine.state())
            with (out/(dest.name+".json")).open("xb") as f:
                f.write((dest/"manifest.json").read_bytes())
            print("SWEEP",mode,len(steps),one["elapsed"],sweep.peak(),flush=True)
        row=dict(M=cap,sweeps=len(steps),tiles=batch.tiles-tile,batches=batch.batches-batches,
                 large=batch.large-large,native_rect=bridge.counts["rect"]-before["rect"])
        e,s,l=timed("readout",boundary.measure,engine,grow=batch.grow)
        row.update(energy=e.tolist(),slope=s.tolist(),L2=l.tolist())
        row.update(status(row,steps[-1]["aux"],rows[-1] if rows else None))
        row["action"]=choose(settings,"pair",row)
        rows.append(row)
        save(out/f"round-{i+1}.json",row)
        print("ROUND",mode,i+1,row,flush=True)
        if row["action"]!="repeat":
            break

    hist,(rev,frames,x)=timed("reload",checkpoint.restore,cp(mode),cfg,len(steps))
    need(hist==steps and not rev,"changed checkpoint")
    direct={}
    if n<=8:
        sites=sweep.end_sites(n,frames,x,not rev)
        physical=timed("direct",spin_mean,sites,g)
        density=timed("direct",spin_mean,sites,0.)
        angular=(timed("direct",spin_mean,sites,0.,8.)-density)/8.
        direct=dict(energy=physical.tolist(),slope=((physical-density)/g).tolist(),L2=angular.tolist())
    result=dict(identity=cfg,transfer=initial,errors=errors,rows=rows,direct=direct,times=dict(times),
                peak_kib=sweep.peak())
    save(out/"result.json",result)
    verify(result,steps,spec,mode.startswith(("b","z")))


def controller():
    info=read("revision.json")
    modes=[c+str(i) for i,c in enumerate(info["order"],1)]
    results=[]
    physical_only=bool(set(info["order"]) & (set(NODES)|{"x","z"}))
    for mode in modes:
        def cpu():
            used=resource.getrusage(resource.RUSAGE_CHILDREN)
            return used.ru_utime+used.ru_stime
        start,begin=perf_counter(),cpu()
        subprocess.run([sys.executable,"-Bu",__file__,"launch",mode],check=True)
        cost=dict(wall_s=perf_counter()-start,cpu_s=cpu()-begin)
        save(folder(mode)/"cost.json",cost)
        result=read(folder(mode)/"result.json")
        gen=result["rows"][-1]["sweeps"]
        hist=read(folder(mode)/f"generation_{gen:08d}.json")["history"]
        results.append((result,hist))
        print("COST",mode,cost,result["peak_kib"],flush=True)
        if len(results)>1:
            check=physical if physical_only else compare
            print("CHECK",mode,check(results[0],results[-1]),flush=True)
        if len(results)%2==0 and not physical_only:
            compare(*results[-2:])
    detail="process checks only, offline physical comparison pending" if physical_only else ""
    print("PASS",info["N"],modes,detail,flush=True)


if __name__=="__main__":
    if len(sys.argv)==1:
        controller()
    elif sys.argv[1]=="launch":
        launch(sys.argv[2],__file__)
    elif sys.argv[2]=="pair":
        run(sys.argv[1])
    else:
        raise ValueError("unexpected launch")
