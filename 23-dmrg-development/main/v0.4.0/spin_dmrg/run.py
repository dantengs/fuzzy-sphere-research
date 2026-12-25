"""Cold scan / sweep-boundary resume / fresh-process verification.

No solver inputs from ED, archived energies or trial checkpoints. Running
and verifying are separate processes so their peak RSS is not conflated.
"""
import argparse
import fcntl
import json
import os
from pathlib import Path
from time import monotonic

import numpy as np

from fsdmrg.checkpoint import _digest
from fsdmrg.run import atomic_json
from .sweep import Sweeps,peak,end_sites
from .checkpoint import save,restore


def identity(args):
    N = args.N
    g = {8:.8903705662882018,10:.9437}.get(N,.957361)
    threads = int(os.environ["SLURM_CPUS_PER_TASK"])
    if not 0<args.init<=6000 or not 0<=args.extra<=6000 or not 0<args.cap<=6000:
        raise ValueError("invalid multiplet budget")
    return dict(version="0.4.0",source=_digest(Path("inputs.sha256")),
                N=N,g=g,threads=threads,seed=1200702+10000*N,
                init=args.init,extra=args.extra,space=args.space,strategy=args.strategy,filled=args.filled,krylov=args.krylov,
                penalty=8.,threshold=1e-9)


def scan(args):
    folder = args.folder
    folder.mkdir(exist_ok=args.mode=="resume",parents=True)
    guard = (folder/"writer.lock").open("a")
    fcntl.flock(guard,fcntl.LOCK_EX|fcntl.LOCK_NB)
    t0 = monotonic()
    spec = identity(args)
    archive = folder/"checkpoints"
    if args.mode=="resume":
        history,state = restore(archive,spec)
        if not history:
            raise ValueError("expected completed sweep")
    else:
        history,state = [],None
        atomic_json(folder/"config.json",spec)
    print("start",spec,"cap",args.cap,"history",len(history),flush=True)
    a = Sweeps(args.N,spec["g"],spec["threads"],spec["seed"],args.init,
               args.extra,space=args.space,state=state,strategy=args.strategy,filled=args.filled,krylov=args.krylov)
    del state
    init = monotonic()-t0
    print("init",init,peak(),flush=True)
    for i in range(args.count):
        report = a.sweep(args.cap)
        report.update(init=init if not i else 0.,job=os.environ["SLURM_JOB_ID"])
        history.append(report)
        elapsed = monotonic()
        path = save(archive,spec,history,a.state())
        print("checkpoint",path,"sweep_seconds",report["elapsed"],"peak_kib",peak(),
              "write",monotonic()-elapsed,"wall_s",monotonic()-t0,flush=True)
    guard.close()


def validate(args):
    from .verify import verify
    t0 = monotonic()
    folder = args.folder
    spec = json.loads((folder/"config.json").read_text())
    if spec["N"]!=args.N or spec["source"]!=_digest(Path("inputs.sha256")):
        raise ValueError("wrong source or system size")
    history,(rev,frames,x) = restore(folder/"checkpoints",spec,args.generation)
    sites = end_sites(args.N,frames,x,not rev)
    print("verifying",len(history),history[-1]["aux"],peak(),flush=True)
    checks = verify(sites,spec["g"],int(os.environ["SLURM_CPUS_PER_TASK"]),
                    streamed=args.N>=8)
    energies = [c["energy"] for c in checks]
    # Check both reconstructions against the independently optimized auxiliary energies.
    diff = [abs(c["energy"]+spec["penalty"]*c["L2"]-e) for c,e in zip(checks,history[-1]["aux"])]
    if max(diff)>1e-8 or energies[0]>=energies[1]:
        raise ArithmeticError(f"failed auxiliary identity or root order {checks}, {diff}")
    result = dict(**spec,dmrg_s=sum(r["init"]+r["elapsed"] for r in history),
                  peak_kib=max(r["peak_kib"] for r in history),sweeps=len(history),
                  scan_s=[r["elapsed"] for r in history],init_s=[r["init"] for r in history],
                  caps=[r["cap"] for r in history],jobs=[r["job"] for r in history],
                  checks=checks,energies=energies,reconstruction=diff,
                  verification=dict(streamed=args.N>=8,wall_s=monotonic()-t0,peak_kib=peak(),job=os.environ["SLURM_JOB_ID"]))
    atomic_json(folder/("verified-"+os.environ["SLURM_JOB_ID"]+".json"),result)
    print(json.dumps(result,allow_nan=False),flush=True)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=("start","resume","verify"))
    parser.add_argument("N",type=int,choices=(4,5,6,7,8,10))
    parser.add_argument("folder",type=Path)
    parser.add_argument("--cap",type=int,default=256)
    parser.add_argument("--init",type=int,default=128)
    parser.add_argument("--extra",type=int,default=0)
    parser.add_argument("--strategy",choices=("expand","replace"),default="expand")
    exclusive = parser.add_mutually_exclusive_group()
    exclusive.add_argument("--krylov",action="store_true",help="start from a filled pair and its first physical residual")
    exclusive.add_argument("--filled",action="store_true",help="include a symmetry-projected filled pair in the cold basis")
    parser.add_argument("--space",type=int,default=32)
    parser.add_argument("--count",type=int,default=2)
    parser.add_argument("--generation",type=int)
    args = parser.parse_args()
    if args.count<1:
        parser.error("positive sweep count required")
    if args.mode=="verify":
        validate(args)
    else:
        if args.N==10 and not (args.extra and args.strategy=="expand"):
            parser.error("use bounded pre-solve expansion for N=10")
        scan(args)
