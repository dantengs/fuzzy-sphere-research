"""Compare both live ends of ONE cold round trip and the corresponding restored states."""
import json
import os
from pathlib import Path
import sys
from time import perf_counter

import numpy as np

from boundary import boundary_energies, measure, on_transfer
from env_batch.benchmark import Batch
from observe import digest, require
from replay import baseline
from spin_dmrg import checkpoint, expand, sweep


def clocked(function, *args, **kwargs):
    t = perf_counter()
    value = function(*args,**kwargs)
    return value, perf_counter()-t


def diff(x,y):
    return float(np.max(abs(np.array(x)-np.array(y))))


def test(n):
    require(n in (6,8),"small cold test only")
    g,initial,extra,cap = (.86,128,256,256) if n==6 else (.89,480,768,1024)
    nt = int(os.environ["SLURM_CPUS_PER_TASK"])
    seed = 1200702+n*10000
    ident = dict(N=n,g=g,seed=seed,init=initial,cap=cap,extra=extra,threads=nt,
                 job=os.environ["SLURM_JOB_ID"],source=digest(Path("live.sha256")),krylov=True,
                 tol=1e-9,space=32,penalty=8.,strategy="expand")
    cp = Path(f"live-{ident['job']}")/"checkpoints"
    batch = Batch()
    expand.grow = sweep.grow = batch.grow
    def build(state=None, coupling=g):
        return sweep.Sweeps(n,coupling,nt,seed,initial,extra,state=state,space=32,tol=1e-9,
                            krylov=True,strategy="expand")
    run, init = clocked(build)
    rows, history = [], []
    for gen in (1,2):
        step = run.sweep(cap)
        require(run.rev==(gen==1) and len(step["records"])==n-1 and
                max(max(x["residual"]) for x in step["records"])<=1e-9,"incomplete sweep")
        history.append(step)
        path = checkpoint.save(cp,ident,history,run.state())
        original_hash = digest(path/"manifest.json")
        direct, dt = clocked(boundary_energies,run)
        fast, ft = clocked(measure,run,grow=batch.grow)
        reference, bt = clocked(baseline,run)
        errors = dict(live=diff(fast,reference), direct=diff(direct,(fast[0],fast[2])),
                      aux=diff(fast[0]+8*fast[2],step["aux"]))
        print("LIVE",n,gen,errors,dt,ft,bt,flush=True)
        seen, state = checkpoint.restore(cp,ident,gen)
        require(seen==history,"wrong state history")
        again, restore = clocked(build,state)
        remeasured, rt = clocked(measure,again,grow=batch.grow)
        errors["restored"] = diff(remeasured,fast)
        parent = dict(g=g,energy=fast[0].tolist(),slope=fast[1].tolist(),L2=fast[2].tolist())
        same, st = clocked(on_transfer,again,parent,grow=batch.grow)
        errors["same"] = diff(same[:3],fast)
        require(same[3]=="density_pass","same-point quotient invalid")
        del again
        other = build(state,g+.002)
        changed, ct = clocked(on_transfer,other,parent,grow=batch.grow)
        new_reference = baseline(other)
        errors["changed"] = diff(changed[:3],new_reference)
        require(digest(path/"manifest.json")==original_hash,"changed input")
        del other, state
        rows.append(dict(gen=gen,rev=run.rev,energy=parent["energy"],slope=parent["slope"],
                         L2=parent["L2"],errors=errors,step=step["elapsed"],direct=dt,fast=ft,
                         baseline=bt,restore=restore,remeasured=rt,same=st,transfer=ct,
                         transfer_method=changed[3],source=original_hash))
        print("CHECK",n,gen,errors,changed[3],flush=True)
        require(max(errors.values())<1e-8,"bad boundary measurement")
    out = Path(f"test-{ident['job']}.json")
    with out.open("x") as file:
        json.dump(dict(identity=ident,initialization=init,rows=rows,peak_kib=sweep.peak()),file,
                  indent=2,allow_nan=False)
        file.write("\n")
    print("DONE",n,sweep.peak(),flush=True)


if __name__=="__main__":
    test(int(sys.argv[1]))
