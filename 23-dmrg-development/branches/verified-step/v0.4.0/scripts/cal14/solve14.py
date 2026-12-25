"""One job, one explicit plan, one channel. Reuse the N10 operators, MPS and atomic checkpoints."""
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np

from move import check_transfer, single
from plans import identity
from policy import digest, need, read, save


def choose(p, role, row, history=()):
    cap = row["M"]
    last = cap==p["caps"][role][-1]
    if p.get("ladder_test"):
        need(role=="pair" and p["spectral_gate"] and not p["parent"] and
             len(p["caps"][role]) in (1,2), "only cold doublet diagnostics")
        if not last:
            return "raise"
        if len(history)<2:
            return "repeat"
    if last and p.get("spectral_gate"):
        from spectral_control.decision import classify
        need(not p.get("round_limit"), "incompatible stop policies")
        status = classify(role,[*history,row],cap)
        if p.get("ladder_test"):
            need(len(history)==2,"wrong number of diagnostic returns")
            return "finish" if status["eligible"] else "unresolved"
        if status["eligible"] and (p.get("warm_start") or p["N"]!=6 or row["sweeps"]>=6):
            return "finish"
        return "repeat" if row["sweeps"]<6 else "unresolved"
    if last and p.get("round_limit") and row["sweeps"]>=2*p["round_limit"]:
        return "finish" if row["stable"] else "unresolved"
    if p["N"]==6:
        if role=="pair" and not p["parent"] and row["sweeps"]<6:
            return "repeat"
        if row["stable"] or row["sweeps"]>=6:
            return "finish"
        return "repeat"
    if not last:
        if role=="pair" or cap>1000 or row["sweeps"]>=4:
            return "raise"
        return "repeat"
    if row["stable"]:
        return "finish"
    if row["sweeps"]<6:
        return "repeat"
    return "unresolved"


def pair(out, p, meta, parent, old):
    from env_batch.benchmark import Batch
    from observe import spin_mean
    from spin_dmrg import checkpoint, expand, sweep

    n,g = p["N"],p["g"]
    spec = p["settings"]
    meta.update(seed=spec["seed"],M=p["caps"]["pair"],extra=p["extra"],penalty=8.,init=p["init"])
    state = transfer = None
    edge = p.get("readout")=="boundary"
    if edge:
        from boundary import measure as measure_edge, on_transfer
        need(p["readout_sha"]==digest("readout.sha256"),"unrecognized measurement code")
        meta.update(readout=p["readout"],readout_sha=p["readout_sha"])

    def measure(state):
        rev,frames,x = state
        sites = sweep.end_sites(n,frames,x,not rev)
        e = spin_mean(sites,g)
        d = spin_mean(sites,0.)
        angular = (spin_mean(sites,0.,8.)-d)/8.
        return e,(e-d)/g,angular

    if parent:
        prev = read(parent/"result.json")
        prior = prev["identity"]
        hist,state = checkpoint.restore(parent/"checkpoints",prior)
        need(hist==prev["records"] and old==prev["rows"][-1] and prior["penalty"]==8.,
             "wrong pair history")
        if not edge:
            e,s,l = measure(state)
            transfer = check_transfer(old,g,e,s)
            need(max(abs(l-old["L2"]))<1e-8, "changed angular labels")

    batch = Batch()
    expand.grow = sweep.grow = batch.grow
    engine = sweep.Sweeps(n,g,meta["threads"],meta["seed"],p["init"],p["extra"],state=state,
                          space=32,strategy="expand",krylov=True,tol=p["local_tolerance"])
    del state
    if edge and parent:
        e,s,l,method = on_transfer(engine,old,grow=batch.grow)
        transfer = dict(check_transfer(old,g,e,s),method=method)
    rows,hist = [],[]
    for m in meta["M"]:
        last = None
        for ix in range(3):
            tolerance=p["local_tolerance"]
            if p.get("warm_start"):
                need(parent and old["M"]==m and len(meta["M"])==1,"warm cap mismatch")
                if not hist:
                    tolerance=p["warm_start"]["first_pair"]
                engine.tol=tolerance
            for direction in ("right","left"):
                one = engine.sweep(m)
                need(one["direction"]==direction and len(one["records"])==n-1 and
                     all(len(t["aux"])==2 and np.isfinite(t["aux"]).all() and
                         max(t["residual"])<=tolerance for t in one["records"]), "pair solve")
                hist.append(one)
                checkpoint.save(out/"checkpoints",meta,hist,engine.state())
                print("SWEEP",len(hist),m,one["aux"],one["elapsed"],sweep.peak(),flush=True)
            tick = perf_counter()
            e,s,l = measure_edge(engine,grow=batch.grow) if edge else measure(engine.state())
            if edge and (n==6 or p.get("dual_check",False)):
                direct = measure(engine.state())
                deviation = [float(max(abs(x-y))) for x,y in zip((e,s,l),direct)]
                print("EDGE_CHECK",m,ix,deviation,flush=True)
                need(max(deviation)<1e-8,"boundary vs full-chain measurement")
            delta = float(max(abs(e-last))) if last is not None else None
            limit = 5e-5*(meta["M"][-1]/m)**2
            err = float(max(abs(e+8.*l-hist[-1]["aux"])))
            need(err<1e-8 and e[0]<e[1] and batch.tiles>0,"pair auxiliary reconstruction or batch failure")
            row = dict(g=g,M=m,sweeps=2*(ix+1),energy=e.tolist(),slope=s.tolist(),L2=l.tolist(),
                       C2=[0.,0.],aux=float(sum(e+8*l)),reconstruction=err,budget=limit,drift=delta,
                       stable=delta is not None and delta<=limit,dmrg_s=sum(z["elapsed"] for z in hist[-2:]),
                       measure_s=perf_counter()-tick,peak_kib=sweep.peak())
            if p.get("warm_start"):
                row["tolerance"]=tolerance
            row["action"] = choose(p,"pair",row,rows)
            rows.append(row)
            save(out/f"round-{len(rows)}.json",row)
            print("BATCH","pair",m,row["sweeps"],row["energy"],l,delta,row["action"],flush=True)
            last = e
            if row["action"]!="repeat":
                break
    return dict(rows=rows,records=hist,transfer=transfer)


def solve(point,role):
    folder = Path(point)
    p,meta,parent,old,fp = identity(folder,role,os.environ["SLURM_JOB_ID"],
                                   int(os.environ["SLURM_CPUS_PER_TASK"]))
    start = perf_counter()
    out = folder/role
    if p.get("round_limit"):
        need(p.get("parent") and p.get("proof") and digest(p["proof"])==p["proof_sha"],
             "short trial needs measured upstream evidence")
        meta["round_limit"] = p["round_limit"]
    out.mkdir()
    save(out/"input.json",p)
    if role=="pair":
        data = pair(out,p,meta,parent,old)
    else:
        def decide(row,previous,rows):
            row["action"] = choose(p,role,row,rows)
            save(out/f"round-{len(rows)+1}.json",row)
            return row["action"]
        with TemporaryDirectory(prefix="dqcp14-") as tmp:
            data = single(out,meta,p["settings"],parent,old,tmp,caps=p["caps"][role],decide=decide,
                          first_threshold=p.get("warm_start",{}).get("first_ab"))
    if fp:
        need(digest(fp)==meta["parent_digest"],"parent mutated")
    mani = sorted((out/"checkpoints").glob("generation_*/manifest.json"))[-1]
    need(data["rows"][-1]["action"] in ("finish","unresolved"),"incomplete ladder")
    save(out/"result.json",dict(data,identity=meta,manifest=digest(mani),elapsed=perf_counter()-start))
    print("FINISHED",point,role,data["rows"][-1],flush=True)


if __name__=="__main__":
    solve(*sys.argv[1:])
