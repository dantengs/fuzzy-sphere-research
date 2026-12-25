"""Frozen-state postprocessing only. Never executes an eigensolve or publishes a new state."""
import json
import os
from pathlib import Path
import sys
from time import perf_counter

import numpy as np

from env_batch.benchmark import Batch
from spin_dmrg import checkpoint, sweep
from observe import digest, require, spin_mean
from boundary import measure, boundary_energies


def read(path):
    return json.loads(path.read_text())


def baseline(run):
    _,model = run.models
    sites = sweep.end_sites(run.N,run.frames,run.x,not run.rev)
    e = spin_mean(sites,model.g)
    d = spin_mean(sites,0.)
    l2 = (spin_mean(sites,0.,8.)-d)/8.
    return e,(e-d)/model.g,l2


def replay(n, gen, move):
    source = Path("../fastg-02")
    prefix = source/f"n{n}"/"b"
    pair = prefix/"pair"
    data = read(pair/"result.json")
    ident = data["identity"]
    report = read(prefix/"report.json")
    manifest = pair/f"checkpoints/generation_{gen:08d}/manifest.json"
    source_sha = digest(manifest)
    require(ident["N"]==n and ident["role"]=="pair" and ident["source"]==digest(source/"inputs.sha256")
            and data["rows"][-1]==report["rows"][0] and
            digest(pair/"result.json")==report["inputs"][f"n{n}/b/pair/result.json"],"wrong input")
    hist,state = checkpoint.restore(pair/"checkpoints",ident,gen)
    require(len(hist)==gen and hist==data["records"][:gen],"history mismatch")
    g0 = ident["g"]
    g = report["forecast"] if move else g0
    start = perf_counter()
    batch = Batch()
    sweep.grow = batch.grow
    nt = int(os.environ["SLURM_CPUS_PER_TASK"])
    # init_cap and the positive expansion count are inert on restored measurements.
    run = sweep.Sweeps(n,g,nt,ident["seed"],1,1,state=state)
    init = perf_counter()-start
    print("INIT",n,gen,g0,g,init,flush=True)
    methods = {"baseline":baseline, "edge":lambda r:measure(r,grow=batch.grow),
               "no_slope":boundary_energies}
    order = list(methods) if not move else list(reversed(methods))
    rows = {}
    for key in order:
        elapsed, samples = [], []
        for _ in range(2):
            start = perf_counter()
            row = methods[key](run)
            elapsed.append(perf_counter()-start)
            samples.append(np.array(row))
            print("READ",key,elapsed[-1],row,flush=True)
        require(np.max(abs(samples[0]-samples[1]))<1e-10, "unstable repeated measurement")
        rows[key] = {"seconds":elapsed,"values":samples[0].tolist()}
    old = np.array(rows["baseline"]["values"])
    alt = np.array(rows["edge"]["values"])
    noslope = np.array(rows["no_slope"]["values"])
    errors = dict(E=float(np.max(abs(old[0]-alt[0]))),
                  slope=float(np.max(abs(old[1]-alt[1]))),
                  L2=float(np.max(abs(old[2]-alt[2]))),
                  direct=float(np.max(abs(noslope-alt[[0,2]]))))
    if not move:
        errors["aux"] = float(np.max(abs(alt[0]+8*alt[2]-hist[-1]["aux"])))
    if gen==2:
        observed = data["rows"][-1]
        expected = np.array([observed[k] for k in ("energy","slope","L2")])
        expected[0] += (g-g0)*expected[1]
        errors["transfer"] = float(np.max(abs(alt-expected)))
        if n==6:
            ed = read(source/"n6/ed.json")[1]
            require(ed["sha"]==digest(prefix/"report.json"),"unrelated ED")
            exact = np.array([[ed["ref"][s][k] for s in ("vacuum","S")] for k in ("E","dE")])
            exact[0] += (g-g0)*exact[1]
            errors["ed_fixed_state"] = float(np.max(abs(alt[:2]-exact)))
    require(digest(manifest)==source_sha, "changed source")
    path = Path("read-"+os.environ["SLURM_JOB_ID"]+".json")
    with path.open("x") as out:
        json.dump(dict(n=n,threads=nt,g=g,g0=g0,gen=gen,reverse=run.rev,job=os.environ["SLURM_JOB_ID"],
                       parent_sha=source_sha,identity=ident,elapsed_init=init,batch_tiles=batch.tiles,
                       rows=rows,errors=errors),out,indent=2,allow_nan=False)
        out.write("\n")
    print("DELTA",errors,flush=True)
    require(max(errors.values())<1e-8 and batch.tiles>0, "boundary measurement mismatch")


if __name__=="__main__":
    n,gen,move = map(int,sys.argv[1:])
    require(n in (6,10) and gen in (1,2) and move in (0,1),"wrong scope")
    replay(n,gen,move)
