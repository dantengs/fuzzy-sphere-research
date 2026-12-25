"""Two cold sweeps with the calibration boundary readout, one process per mode.

Use research-cluster's trial.sbatch profile N mode ... in a fresh experiment.
No pre-existing states, fitted slopes or ED energies are read.
"""
import argparse
from collections import Counter
import json
import os
from pathlib import Path
import subprocess
import sys
from time import perf_counter, process_time

import numpy as np

CASES = {4:(64,64,64), 6:(128,256,256), 8:(480,1600,1800), 10:(1280,1600,1800)}
G = 1.050370622536859
MODES = ("batch","linked","local","combined","probe","reuse","image","native","frozen","attached","wide")


def save(path, obj):
    with path.open("x") as f:
        json.dump(obj, f, allow_nan=False, indent=2)


def report(label, **kwargs):
    print(label, json.dumps(kwargs, allow_nan=False), flush=True)


def difference(a,b):
    return float(np.max(abs(np.array(a)-np.array(b))))


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def run(n, mode, out):
    hashes = {}
    attached = mode in ("attached","wide")
    budget = (96 if mode=="wide" else 32)<<20
    if mode=="frozen" or attached:
        frozen = Path("frozen/v0.4.0").resolve(strict=True)
        sys.path.insert(0,str(frozen))
        if attached:
            from attach import activate
            hashes = activate("overlay",coupling_bytes=budget)
    from spin_dmrg import checkpoint, environment, expand, fastenv, sweep
    from env_batch.benchmark import Batch
    from env_reuse.views import Views
    from images import Images
    import boundary
    from observe import spin_mean
    if mode=="frozen" or attached:
        from spin_dmrg import channels,davidson
        for module in (checkpoint,channels,davidson):
            require(Path(module.__file__).resolve().parent==frozen/"spin_dmrg","wrong frozen provider")
        expected = frozen/"spin_dmrg" if mode=="frozen" else Path("overlay").resolve()
        require(Path(sweep.__file__).resolve().parent==expected,"wrong sweep source")

    out.mkdir()
    nt = int(os.environ["SLURM_CPUS_PER_TASK"])
    init,extra,cap = CASES[n]
    seed = 1200702+10000*n
    linked = mode not in ("batch","frozen")
    cache = mode in ("reuse","native") or attached
    image = mode in ("image","native")
    options = dict(share_environment=linked, share_tables=linked, keep_boundary=linked,
                   coupling_bytes=budget if cache else 0,
                   local_only=mode not in ("batch","linked"),
                   reuse_support=mode not in ("batch","linked","local"))
    if mode=="frozen":
        options = {}
    if attached:
        from attach import OPTIONS
        require(options==dict(OPTIONS,coupling_bytes=budget) and Batch is Views,"worker extension not installed")
    meta = dict(mode=mode, N=n, seed=seed, init=init, extra=extra, cap=cap, g=G, threads=nt,
                space=32, tol=1e-9, options=options, hashes=hashes, source=Path("commit").read_text().strip())
    if mode=="frozen" or attached:
        meta["frozen_source"] = Path("edge.commit").read_text().strip()
        options = {}
    save(out/"config.json",meta)
    report("START",**meta)
    stats = Counter()

    def timed(label, fn, *a, **kw):
        cpu = process_time()
        wall = perf_counter()
        y = fn(*a,**kw)
        stats[label+"_s"] += perf_counter()-wall
        stats[label+"_cpu"] += process_time()-cpu
        stats[label+"_calls"] += 1
        return y

    def instrument(owner, key, label):
        fn = getattr(owner,key)
        def wrapper(*a,**kw):
            return timed(label,fn,*a,**kw)
        setattr(owner,key,wrapper)

    batch = Images() if image else Views() if linked and not attached else Batch()
    if image:
        expand.image = batch.image
    instrument(batch,"flush","flush")
    instrument(expand,"image","image")
    instrument(expand,"select","preselect")
    instrument(sweep,"directions","pre")
    instrument(sweep,"solve","solver")
    instrument(sweep,"select","truncate")
    if mode=="probe":
        original = fastenv._Edge.matrix
        def matrix(*args):
            t = perf_counter()
            c = original(*args)
            stats["coeff_s"] += perf_counter()-t
            stats["zero" if c is None else "nonzero"] += 1
            if c is not None:
                stats["coeff_bytes"] += c.nbytes
            return c
        fastenv._Edge.matrix = matrix

    def grow(*a,**kw):
        kind = "rect" if "inputs" in kw else "aux" if a[1].penalty else "physical"
        return timed(kind,batch.grow,*a,**kw)
    sweep.grow = expand.grow = grow
    engine = timed("init",sweep.Sweeps,n,G,nt,seed,init,extra,krylov=True,space=32,tol=1e-9,**options)
    def memory():
        if not cache:
            return Counter()
        memo = fastenv._CACHE[engine.models[0]].couplings
        require(memo is fastenv._CACHE[engine.models[1]].couplings and memo.used<=memo.budget==budget,
                "missing or oversized shared cache")
        counter = Counter(memo_hits=memo.hits,memo_misses=memo.misses,memo_evictions=memo.evictions)
        if attached:
            for model in engine.models:
                item = model.action_tables
                counter.update(map_hits=item.hits,map_misses=item.misses,map_evictions=item.evictions,
                               charge_hits=item.charged.cache_info().hits,
                               charge_misses=item.charged.cache_info().misses)
        return counter
    old_memory = memory()
    stats.update(old_memory)
    initial = dict(stats)
    report("INIT",**initial)
    hist, profile, edges = [], [], []
    for direction in ("right","left"):
        stats.clear()
        tiles,batches = batch.tiles,batch.batches
        before = [fun.cache_info() for fun in (fastenv._coupling,environment.recoupling)]
        one = timed("sweep",engine.sweep,cap)
        current = memory()
        stats.update(current-old_memory)
        if cache:
            stats["memo_bytes"] = fastenv._CACHE[engine.models[0]].couplings.used
        if attached:
            stats["map_bytes"] = sum(model.action_tables.used for model in engine.models)
        old_memory = current
        require(one["direction"]==direction and len(one["records"])==n-1,"incomplete sweep")
        hist.append(one)
        for name,fun,start in zip(("coupling","recoupling"),(fastenv._coupling,environment.recoupling),before):
            info = fun.cache_info()
            stats[name+"_hits"] = info.hits-start.hits
            stats[name+"_misses"] = info.misses-start.misses
        for k in ("env","setup","solve"):
            stats[k] = sum(row[k] for row in one["records"])
        stats.update(tiles=batch.tiles-tiles,batches=batch.batches-batches)
        require(stats["pre_calls"]==n-3 and stats["aux_calls"]==2*(n-1)
                and stats["physical_calls"]==n-2 and stats["rect_calls"]==2*(n-3),"wrong growth count")
        require(batch.tiles>0 and max(max(r["residual"]) for r in one["records"])<=1e-9,
                "missing projections or unconverged local solve")
        profile.append(dict(stats))
        report("PROFILE",**stats)
        checkpoint.save(out/"checkpoints",meta,hist,engine.state())
        # Read both ends. Keep readout overhead outside sweep timings.
        start = perf_counter()
        e,l = boundary.boundary_energies(engine)
        err = difference(e+8*l,one["aux"])
        require(err<1e-8 and e[0]<e[1],"boundary auxiliary mismatch")
        edges.append(dict(energy=e.tolist(),L2=l.tolist(),reconstruction=err,seconds=perf_counter()-start))
    peak = sweep.peak()
    t = perf_counter()
    e,s,l = boundary.measure(engine,grow=batch.grow)
    readout_s = perf_counter()-t
    require(difference(e,edges[-1]["energy"])<1e-10 and difference(l,edges[-1]["L2"])<1e-10,
            "inconsistent readout")
    checks = {}
    if n<=8:
        sites = sweep.end_sites(n,engine.frames,engine.x,not engine.rev)
        direct = spin_mean(sites,G)
        d = spin_mean(sites,0.)
        angular = (spin_mean(sites,0.,8.)-d)/8.
        checks["direct"] = [difference(x,y) for x,y in zip((e,s,l),(direct,(direct-d)/G,angular))]
        require(max(checks["direct"])<1e-8,"boundary vs direct energy, slope or angular label")
        hist2,state = checkpoint.restore(out/"checkpoints",meta)
        require(hist==hist2,"restore history mismatch")
        g = G+0.04
        old = dict(g=G,energy=e.tolist(),slope=s.tolist(),L2=l.tolist())
        moved = sweep.Sweeps(n,g,nt,seed,init,extra,krylov=True,state=state,**options)
        em,sm,lm,how = boundary.on_transfer(moved,old,grow=batch.grow)
        checks.update(method=how,transfer=[difference(x,y) for x,y in zip((em,sm,lm),(e+(g-G)*s,s,l))])
        require(max(checks["transfer"])<1e-8,"fixed-state transfer")
    rows = [r for h in hist for r in h["records"]]
    total = sum((Counter(p) for p in profile),Counter())
    for field in ("map_bytes","memo_bytes"):
        if field in total:
            total[field] = max(p[field] for p in profile)
    summary = dict(mode=mode,init=initial,profile=profile,totals=dict(total),edges=edges,
                   readout_s=readout_s,slope=s.tolist(),checks=checks,peak_kib=peak,
                   final_peak_kib=sweep.peak(),aux=[r["aux"] for r in rows],
                   actions=sum(r["napply"] for r in rows),max_local=max(max(r["residual"]) for r in rows))
    save(out/"result.json",summary)
    report("RESULT",**{k:v for k,v in summary.items() if k not in ("profile","aux","init")})


def compare(n, modes):
    first = None
    for mode in modes:
        out = Path(f"N{n}-{os.environ['SLURM_JOB_ID']}-{mode}")
        subprocess.run([sys.executable,"-Bu",__file__,str(n),mode,"--out",str(out)],check=True)
        entry = json.loads((out/"result.json").read_text())
        if first is None:
            first = entry
            continue
        delta = {k:difference(first[k],entry[k]) for k in ("aux","slope")}
        for name in ("energy","L2"):
            delta[name] = max(difference(a[name],b[name]) for a,b in zip(first["edges"],entry["edges"]))
        report("DELTA",reference=first["mode"],mode=mode,**delta)
        require(max(delta.values())<1e-8,"two-sweep comparison")
        if {mode,first["mode"]} in ({"combined","reuse"},{"image","native"},{"attached","reuse"},
                                    {"attached","wide"}):
            require(max(delta.values())==0 and first["actions"]==entry["actions"],"cache changed result")
    report("PASS",N=n,modes=modes)


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("N",type=int,choices=CASES)
    parser.add_argument("modes",nargs="+",choices=MODES)
    parser.add_argument("--out",type=Path)
    args = parser.parse_args()
    if args.out:
        run(args.N,args.modes[0],args.out)
    else:
        compare(args.N,args.modes)
