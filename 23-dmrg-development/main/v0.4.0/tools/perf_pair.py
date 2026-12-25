"""Replay a complete round trip in an isolated directory; never publish to P0."""
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys
from time import perf_counter

import numpy as np
from cost_replay import report
from spin_dmrg import checkpoint, sweep, expand, verify


def spec_for(N, mode):
    if N not in (6,10) or mode not in ("base","batch","cold"):
        raise ValueError("released performance cases only")
    ref = Path(f"k{N}")
    cfg = json.loads((ref/"config.json").read_bytes())
    old = json.loads((ref/f"verified-{44042 if N==6 else 44048}.json").read_bytes())
    if (cfg["source"]!=sha256(Path("inputs.sha256").read_bytes()).hexdigest()
            or cfg["threads"]!=int(os.environ["SLURM_CPUS_PER_TASK"])
            or cfg["N"]!=N or any(old[k]!=v for k,v in cfg.items())
            or len(old["checks"])!=2 or len(old["caps"])!=old["sweeps"] or old["sweeps"]<2):
        raise ValueError("snapshot, threads or size mismatch")
    folder = Path(__file__).resolve().parent
    names = ("perf_pair.py","env_batch/benchmark.py","env_batch/project.so",
             "verify_join.py","verify_native/join.so","cost_replay.py")
    digest = {name:sha256((folder/name).read_bytes()).hexdigest() for name in names}
    identity = dict(config=cfg, mode=mode, tools=digest, job=os.environ["SLURM_JOB_ID"],
                    initial_generation=0 if mode=="cold" else old["sweeps"]-2)
    path = folder/("run-"+identity["job"])
    return ref/"checkpoints",path,identity,old


def run(N,mode,stage):
    archive,path,spec,old = spec_for(N,mode)
    cfg = spec["config"]
    start = spec["initial_generation"]
    if stage=="solve":
        report("trial", **spec)
        path.mkdir(mode=0o700)
        t = perf_counter()
        state = None
        if start:
            _,state = checkpoint.restore(archive,cfg,start)
        a = sweep.Sweeps(N,cfg["g"],cfg["threads"],cfg["seed"],cfg["init"],cfg["extra"],
                         state=state,space=cfg["space"],strategy=cfg["strategy"],
                         tol=cfg["threshold"],krylov=cfg["krylov"],filled=cfg["filled"])
        del state
        if mode!="base":
            from env_batch.benchmark import Batch
            batch = Batch()
            expand.grow = sweep.grow = batch.grow
        init = perf_counter()-t
        hist = []
        for cap in old["caps"][start:]:
            row = a.sweep(cap)
            hist.append(row)
            checkpoint.save(path,spec,hist,a.state())
        original = checkpoint._manifest(archive/f"generation_{old['sweeps']:08d}",cfg)["history"][start:]
        if len(hist) != len(original) or len(hist) != old["sweeps"]-start:
            raise ArithmeticError("sweep count mismatch")
        aux_change = 0.
        for before,after in zip(original,hist):
            if (before["cap"]!=after["cap"] or before["direction"]!=after["direction"] or
                    [r["k"] for r in before["records"]]!=[r["k"] for r in after["records"]]):
                raise ArithmeticError("cut order mismatch")
            for r,s in zip(before["records"],after["records"]):
                for values in (r["aux"],s["aux"],s["residual"]):
                    if len(values)!=2 or not np.isfinite(values).all():
                        raise ArithmeticError("invalid pair at cut")
                aux_change=max(aux_change,max(abs(x-y) for x,y in zip(r["aux"],s["aux"])))
        calls = sum(r["napply"] for h in hist for r in h["records"])
        residual = max(max(r["residual"]) for h in hist for r in h["records"])
        report("pair", mode=mode, init=init, calls=calls, sweep_s=[h["elapsed"] for h in hist],
               pair_s=sum(h["elapsed"] for h in hist[-2:]), peak_kib=sweep.peak(),
               sweep_body_s=sum(h["elapsed"] for h in hist),
               max_aux_change=aux_change, worst_local=residual)
        (path/"timing.json").write_text(json.dumps(dict(dmrg_s=init+sum(h["elapsed"] for h in hist),
                                                        peak_kib=sweep.peak())))
        if aux_change>1e-8 or residual>1e-9:
            raise ArithmeticError("local comparison failed")
    elif stage=="verify":
        t = perf_counter()
        hist,(rev,frames,x) = checkpoint.restore(path,spec,old["sweeps"]-start)
        sites = sweep.end_sites(N,frames,x,not rev)
        if mode!="base":
            from collections import Counter
            from verify_join import install
            stats = Counter()
            install("native",stats)
        rows = verify.verify(sites,cfg["g"],cfg["threads"],streamed=(mode!="base" or N>=8))
        elapsed = perf_counter()-t
        report("physics", checks=rows, elapsed=elapsed, peak_kib=sweep.peak())
        err = {}
        if mode!="base":
            report("assembly",**stats)
            if not stats["L_products"] or not stats["R_products"]:
                raise ArithmeticError("native code did not run")
        if len(hist[-1]["aux"])!=2 or len(rows)!=2 or rows[0]["energy"]>=rows[1]["energy"]:
            raise ArithmeticError("root order")
        for before,after,e in zip(old["checks"],rows,hist[-1]["aux"]):
            if before.keys()!=after.keys():
                raise ValueError("lost checks")
            if abs(after["energy"]+8*after["L2"]-e)>1e-8:
                raise ArithmeticError("auxiliary identity")
            for k,v in after.items():
                if not np.isfinite(v) or not np.isfinite(before[k]):
                    raise ArithmeticError(k)
                err[k]=max(err.get(k,0.),abs(before[k]-v))
        report("change",**err)
        if mode=="cold":
            import runpy
            bench = runpy.run_path("tests/baseline.py")
            candidate = dict(N=N, g=cfg["g"], threads=cfg["threads"], sweeps=len(hist),
                             checks=rows, energies=[r["energy"] for r in rows],
                             **json.loads((path/"timing.json").read_bytes()))
            result = bench["compare"](candidate, "/work/example/dqcp_dmrg/v0.4.0/verify-dev-01")
            report("baseline", **result)
        if max(err.values())>1e-8:
            raise ArithmeticError("observable change exceeds 1e-8")
        report("replay_passed", N=N, mode=mode)
    else:
        raise ValueError(stage)


if __name__=="__main__":
    if len(sys.argv)==3:
        for stage in ("solve","verify"):
            subprocess.run([sys.executable,"-Bu",__file__,*sys.argv[1:],stage],check=True)
    else:
        run(int(sys.argv[1]),sys.argv[2],sys.argv[3])
