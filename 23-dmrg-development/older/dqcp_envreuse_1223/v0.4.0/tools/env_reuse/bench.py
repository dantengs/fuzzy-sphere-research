"""Opt-in N=4/6/7/8 cold runs. Preserve the existing P0 schedule and verifier."""
from collections import Counter
from pathlib import Path
import argparse
import json
import os
import subprocess
import sys
from time import perf_counter

# init, extra, cap, one-way sweeps, physical cores, see docs/P0验证.md
CASES = {4:(64,64,64,4,2), 6:(128,256,256,8,4),
         7:(384,700,1024,8,4), 8:(480,1600,2400,6,8)}


def emit(title, **data):
    print(title,json.dumps(data,allow_nan=False),flush=True)


def settings(n, mode):
    init,extra,cap,count,threads = CASES[n]
    if int(os.environ["SLURM_CPUS_PER_TASK"])!=threads:
        raise ValueError("use the original number of cores")
    job = os.environ["SLURM_JOB_ID"]
    folder = Path(f"N{n}-{job}-{mode}")
    return argparse.Namespace(N=n,mode="start",init=init,extra=extra,space=32,cap=cap,
                              count=count,strategy="expand",filled=False,krylov=True,
                              folder=folder,generation=None)


def worker(n, mode, stage):
    from spin_dmrg import run, sweep, expand, fastenv, truncate
    args = settings(n,mode)
    if stage=="verify":
        run.validate(args)
        return
    from env_batch.benchmark import Batch
    from views import Views
    support = mode in ("support","combined")
    local = mode in ("local","combined")
    linked = mode=="linked" or support or local
    batch = None if mode=="base" else (Views() if linked or mode in ("views","both") else Batch())
    counters = Counter()
    grow = batch.grow if batch else sweep.grow

    decompose = truncate._directions
    def timed_svd(blocks,right,tol,fixed):
        # Sweep truncation and the first incoming support SVD also pass here.
        start = perf_counter()
        result = decompose(blocks,right,tol,fixed)
        counters["svd_calls"] += 1
        counters["svd_s"] += perf_counter()-start
        return result

    def timed(*params,**kwargs):
        key = ("rect" if kwargs.get("inputs") is not None
               else "aux" if params[1].penalty else "physical")
        t0 = perf_counter()
        out = grow(*params,**kwargs)
        counters[key+"_s"] += perf_counter()-t0
        counters[key+"_calls"] += 1
        if kwargs.get("local_only"):
            counters["local_calls"] += 1
        return out

    class Trial(sweep.Sweeps):
        def __init__(self,*a,**kw):
            super().__init__(*a,**kw,share_environment=linked or mode in ("shared","both"),
                             share_tables=linked,reuse_support=support,local_only=local)
            # Original a11 performance code switches to Batch only *after*
            # initializing the Krylov basis. Do not vary the initial gauge.
            sweep.grow = expand.grow = timed
            truncate._directions = timed_svd

        def sweep(self,cap):
            result = super().sweep(cap)
            stats = {}
            if self.shared is not None:
                for key in ("calls","skipped","seconds","max_defect","fallbacks",
                            "shared_bytes","total_bytes","local_labels","inherited_labels"):
                    stats[key] = getattr(self.shared,key)
            if batch:
                stats.update(tiles=batch.tiles,large=batch.large,batches=batch.batches)
            stats["tables"] = sum(getattr(fastenv._CACHE[h],"hits",0) for h in self.models)
            stats["coeff_bytes"] = sum(row[-1][0] for h in self.models
                                       for row in fastenv._CACHE[h].values())
            result.update(growth=dict(counters),reuse=stats)
            return result

    identity = run.identity
    run.identity = lambda arg: dict(identity(arg),experiment=mode)
    run.Sweeps = Trial
    run.scan(args)
    emit("SOLVED",mode=mode,exit_peak_kib=sweep.peak())


def summarize(n,mode,elapsed):
    import baseline
    from spin_dmrg import checkpoint
    args = settings(n,mode)
    folder = args.folder
    result = json.loads((folder/("verified-"+os.environ["SLURM_JOB_ID"]+".json")).read_bytes())
    spec = json.loads((folder/"config.json").read_bytes())
    assert result["experiment"]==mode==spec["experiment"]
    hist,_ = checkpoint.restore(folder/"checkpoints",spec)
    comparison = baseline.compare(result)
    recs = [r for h in hist for r in h["records"]]
    growth = hist[-1]["growth"]
    reuse = hist[-1]["reuse"]
    pair = sum(result["scan_s"][-2:])
    report = dict(N=n, mode=mode, threads=spec["threads"], timings=elapsed,
                  growth=growth, reuse=reuse, verification=result["verification"],
                  peak_kib=result["peak_kib"], dmrg_s=result["dmrg_s"],
                  last_pair_s=pair, init_s=sum(result["init_s"]),
                  sweep_s=sum(result["scan_s"]), aux=[r["aux"] for r in recs],
                  max_local=max(max(r["residual"]) for r in recs),
                  actions=sum(r["napply"] for r in recs), checks=result["checks"],
                  ed_error=comparison["energy_abs_error"], strict=comparison["strict_pair_observables"])
    emit("TOTAL",**{k:v for k,v in report.items() if k not in ("aux","checks")})
    with (folder/"summary.json").open("x") as out:
        json.dump(report,out,indent=2,allow_nan=False)
    if len(hist)!=args.count or len(recs)!=args.count*(n-1):
        raise ArithmeticError("wrong schedule")
    if report["max_local"]>1e-9 or not report["strict"]:
        raise ArithmeticError((comparison["strict_failures"],report["max_local"]))
    if mode!="base" and not reuse["tiles"]:
        raise ArithmeticError("no projected tiles")
    linked = mode in ("linked","support","local","combined")
    shared = linked or mode in ("shared","both")
    if linked and not reuse["tables"]:
        raise ArithmeticError("no shared transfer coefficients")
    if mode in ("local","combined") and growth["local_calls"]!=args.count*n:
        raise ArithmeticError("unexpected count of local blocks")
    if shared:
        if reuse["skipped"]!=args.count or not reuse["shared_bytes"]:
            raise ArithmeticError("did not exercise both optimizations")
    if (growth["physical_calls"]!=args.count*(n-2-int(shared))
        or growth["aux_calls"]!=args.count*2*(n-1)
        or growth["rect_calls"]!=args.count*2*(n-3)):
        raise ArithmeticError("unexpected growth counts")
    return report


def compare(n,modes):
    if len(set(modes))!=len(modes) or "batch" not in modes or len(modes)<2:
        raise ValueError("use unique modes and a batch case")
    results = {}
    for mode in modes:
        elapsed = {}
        for stage in ("solve","verify"):
            t0 = perf_counter()
            subprocess.run([sys.executable,"-Bu",__file__,str(n),mode,"--stage",stage],check=True)
            elapsed[stage] = perf_counter()-t0
        results[mode] = summarize(n,mode,elapsed)
    first = results["batch"]
    for mode,row in results.items():
        if mode=="batch":
            continue
        errors = {name:max(abs(x[name]-y[name]) for x,y in zip(first["checks"],row["checks"]))
                  for name in first["checks"][0]}
        aux = max(abs(x-y) for a,b in zip(first["aux"],row["aux"]) for x,y in zip(a,b))
        emit("DELTA",mode=mode,aux=aux,**errors)
        if aux>1e-8 or errors["energy"]>1e-8:
            raise ArithmeticError("energy agreement failed")
        prior = {"views":"batch","both":"shared","linked":"both","support":"linked",
                 "local":"linked","combined":"local"}.get(mode)
        if prior in results:
            original = results[prior]
            if row["aux"]!=original["aux"] or row["checks"]!=original["checks"]:
                raise ArithmeticError("unexpected change in numerical results")
            if mode=="local":
                if row["reuse"]["tiles"]>=original["reuse"]["tiles"]:
                    raise ArithmeticError("no unused projections removed")
            elif any(row["reuse"][k]!=original["reuse"][k] for k in ("batches","tiles","large")):
                raise ArithmeticError("unexpected change in traversal")
            if mode in ("support","combined"):
                removed = original["growth"]["svd_calls"]-row["growth"]["svd_calls"]
                if removed!=2*CASES[n][3]*(n-3):
                    raise ArithmeticError("wrong number of incoming state decompositions")
                emit("SUPPORT",removed=removed,old_s=original["growth"]["svd_s"],
                     new_s=row["growth"]["svd_s"])
    emit("PASS",N=n,modes=modes)


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("N",type=int,choices=CASES)
    p.add_argument("modes",nargs="+",choices=("batch","shared","base","views","both","linked",
                                             "support","local","combined"))
    p.add_argument("--stage",choices=("solve","verify"))
    cli = p.parse_args()
    if cli.stage:
        worker(cli.N,cli.modes[0],cli.stage)
    else:
        compare(cli.N,cli.modes)
