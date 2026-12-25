"""Read one approved trace=2 archive, never initialize a chain."""
import json
import os
from pathlib import Path
import resource
import sys
from time import perf_counter

import numpy as np
from frontend import archive
from orbit import evaluate,require,SHAPES
from diagnostic import analyze,expand

HERE=Path(__file__).resolve().parent
PLAN=json.loads((HERE/"plan.json").read_text())
N=288
ETA=np.diag(np.tile([1.,-1.],5))
I=np.eye(10)


def source():
    folder=Path(PLAN["source"])
    require(str(folder)=="score/fresh01/chains/0","source restriction")
    inp=folder/"input.bin"
    meta=json.loads((folder/"input.json").read_text())
    cfg=meta["config"]
    receipt,data=archive.generation(folder)
    log=json.loads((folder/"logs"/(receipt["attempt"]+".json")).read_text())
    require(archive.digest(inp)==meta["input_sha256"]==receipt["input_sha256"]==PLAN["input"]
            and receipt["run_id"]==meta["run_id"]==log["run_id"]
            and receipt["binary_sha256"]==archive.digest("solver")
            and receipt["blas_sha256"]==archive.digest(sys.argv[2])
            and receipt["sha256"]==PLAN["state"]
            and archive.digest(folder/"checkpoints/2/manifest.json")==PLAN["manifest"],"bound source")
    require(os.environ["SLURMD_NODENAME"]==PLAN["host"]==log["node"].split(".")[0]
            and log["status"]=="COMPLETE" and log["solver"]["resumed"]==log["exit_code"]==0,
            "source host or provenance")
    require((cfg["n"],cfg["g"],cfg["dt"],cfg["slices"],cfg["trace"],cfg["chain_id"])==(5,1,.04,200,2,0)
            and cfg["pairs"]==[[100-i,100+i] for i in range(12)] and cfg["relatives"]==[0,2,4]
            and (cfg["warmup"],cfg["measure_every"],cfg["block_length"])==(1024,2,96)
            and receipt["measurements"]==N and receipt["sweep"]==1600
            and data["layers"].shape==(N,200,10,10) and data["field_sha256"].shape==(N,32)
            and data["greens"].shape==(N,12,4,10,10) and data["weight"].shape==(N,),"full chain")
    return data,inp


def independent(layers,density,bridges,compare):
    # Rebuild from the start, normalizing each of the 200 steps. Put eta
    # immediately to the right of each U_h, since eta leaves the trial fixed.
    u=np.concatenate([I[None],bridges])
    op=np.stack((u,u@ETA))
    q=np.broadcast_to(I[:,::2],(2,3,N,10,5))
    log=np.zeros((2,3,N))
    for j in range(200):
        q=layers[:,j]@q
        if j==99:
            q=op[:,:,None]@q
        q,r=np.linalg.qr(q)
        log+=2*np.linalg.slogdet(r)[1]
    log+=2*np.linalg.slogdet(q[... ,::2,:])[1]
    require(np.isfinite(log).all(),"vanishing branch")
    via_det=2*np.linalg.slogdet(I+(op[:,:,None]-I)@density)[1]
    compare("determinant_log",log-log[0,0],via_det,absolute=True)
    mix=log+np.log([1.,.125,.125])[None,:,None]
    total=np.logaddexp.reduce(mix,axis=1)
    prob=np.exp(mix-total[:,None,:])
    require(np.all(prob>0) and np.all(prob<=1),"nonpositive branch mass")
    compare("three_branch_normalization",prob.sum(1),np.ones_like(total))
    return log,total,prob


def replay(data,inp,job,compare):
    engine=HERE/"measure"
    blas=sys.argv[2]
    begin=perf_counter()
    path,f,num=evaluate(engine,inp,blas,data["layers"])
    batch=perf_counter()-begin
    old=path[0]
    sweep=1024+2*(np.arange(N)+1)
    raw=dict(one=data["singlet_one"][:,11::-1],late=data["singlet_one"][:,11:],
             two=data["singlet_two"],jm=data["components"][:,:,9:12],j=data["spin"][:,:,3],
             energy=data["energy"])
    expected=dict(raw,ratio=data["weight"],condition=data["condition"],spread=data["spread"],
                  qr=data["qr_residual"],projector=data["projector_residual"],
                  promoted=data["dd"],refined=data["refined"])
    for k,v in expected.items():
        compare("original_"+k,old[k],v)
    compare("original_logW",old["logW"],data["target"][sweep-1],absolute=True)
    compare("recorded_ratio",data["weight"],data["reweight"][sweep-1])
    require(all((v["ratio"]>0).all() and (v["ratio"]<=1).all() and (v["condition"]<=1e10).all()
            and all((v[k]<=1e-11).all() for k in ("qr","projector","spread")) for v in path),
            "production guards")
    log,total,prob=independent(data["layers"],data["greens"][:,0,0],archive.read(inp)["bridges"],compare)
    for i,v in enumerate(path):
        compare(f"path{i}_logw",v["logw"],log[i,0],absolute=True)
        compare(f"path{i}_logW",v["logW"],total[i],absolute=True)
        compare(f"path{i}_r",v["ratio"],prob[i,0])
    W=np.stack([v["logW"] for v in path],1)
    shifted=np.exp(W-W.max(1,keepdims=True))
    p=shifted/shifted.sum(1,keepdims=True)
    require(np.all(p>0) and np.all(f>0) and np.all(f<=1),"orbit positivity")
    compare("probability_sum",p.sum(1),np.ones(N))
    compare("weights",f[:,:2],p*prob[:,0].T)
    compare("denominator",f[:,2],f[:,:2].sum(1))
    for k in SHAPES:
        compare("num_"+k,num[k],sum(expand(f[:,i],v[k])*v[k] for i,v in enumerate(path)))
    np.savez(job/"sealed/orbits.npz",sweep=sweep,field_sha256=data["field_sha256"],p=p,weights=f,
             archived=data["weight"],log_three=log,branch=prob,**num,
             **{f"path{i}_{k}":x for i,v in enumerate(path) for k,x in v.items()})
    # Reverse each orbit independently, using these 288 inputs only. Full
    # startup and pipe costs are part of the per-row timing, not the batch.
    elapsed=[]
    for i,b in enumerate(data["layers"]):
        y=b.copy()
        for a in (0,1):
            z=y[:100,a::2,1-a::2]
            np.negative(z,out=z)
        tick=perf_counter()
        other,z,t=evaluate(engine,inp,blas,y[None])
        elapsed.append(perf_counter()-tick)
        for u,v in zip(other,path[::-1]):
            for k in v:
                compare("exchanged_"+k,u[k][0],v[k][i],absolute=k.startswith("log"))
        compare("exchanged_factors",z[0],f[i,[1,0,2]])
        for k in SHAPES:
            compare("exchanged_num_"+k,t[k][0],num[k][i])
    rss=np.loadtxt(job/"engine_rss_kib",dtype=int)
    require(rss.shape==(N+1,) and len(elapsed)==N and min(elapsed)>0 and min(rss)>0,"timing")
    np.savetxt(job/"timing.csv",np.column_stack((np.arange(N),sweep,elapsed,rss[1:])),
               fmt="%d,%d,%.9f,%d",header="row,sweep,swap_seconds,peak_rss_kib",comments="")
    bench=dict(batch_s=batch,batch_per_orbit_s=batch/N,batch_peak_kib=int(rss[0]),
               swapped_mean_s=float(np.mean(elapsed)),swapped_median_s=float(np.median(elapsed)),
               swapped_peak_kib=int(rss[1:].max()),swapped_total_s=sum(elapsed))
    return raw,path,f,num,p,bench


def main():
    begin=perf_counter()
    job=Path(sys.argv[1])
    require(archive.digest("orbit_rb/job-43310/orbit")==PLAN["engine"]
            and archive.digest("orbit_rb/job-43311/seal")==PLAN["fixed"],"prior admission")
    data,inp=source()
    errors={}
    def compare(key,x,y,absolute=False):
        x,y=np.asarray(x),np.asarray(y)
        require(x.shape==y.shape and np.isfinite(x).all() and np.isfinite(y).all(),"invalid "+key)
        err=float(np.max(np.abs(x-y)/(1 if absolute else np.maximum(1.,np.abs(y)))))
        errors[key]=max(errors.get(key,0),err)
        if err>=PLAN["strict"]:
            archive.write_json(job/"failed.json",errors)
            raise ArithmeticError(f"{key}: {err}")
    old,path,f,num,p,bench=replay(data,inp,job,compare)
    diag=analyze(old,data["weight"],path,f,num,p,compare,job/"sealed")
    archive.write_json(job/"moments.json",diag)
    bench.update(offline_s=perf_counter()-begin,parent_peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    summary=dict(passed=True,rows=N,dropped=0,ordered_per_path=108,errors=errors,performance=bench,
                 original_sum=float(data["weight"].sum()),paired_sum=float(f[:,2].sum()),
                 probability_min=float(p.min()),probability_max=float(p.max()),
                 headline={k:diag[k] for k in ("denominator","C22_i5","C24_i5","C42_i5","C44_i5","J_i5")},
                 scope=PLAN["diagnostic"])
    archive.write_json(job/"checks.json",summary)
    print("PASS 288/288",flush=True)


if __name__=="__main__":
    main()
