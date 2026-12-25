"""Matched small-N scans, with fresh processes for every solver and verifier."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
from time import monotonic


def write(path,obj):
    with path.open("x") as f:
        json.dump(obj, f, allow_nan=False, indent=1)


def job():
    return os.environ["SLURM_JOB_ID"]


def solve(args,folder):
    from fsdmrg.checkpoint import _digest
    from spin_dmrg.checkpoint import save
    from spin_dmrg.sweep import Sweeps,peak

    cfg = dict(N=args.N,g=.8903705662882018 if args.N==8 else .957361,
               threads=int(os.environ["SLURM_CPUS_PER_TASK"]),seed=1200702+10000*args.N,
               init_cap=args.init,extra=0,tol=1.e-9,space=32,
               krylov=args.basis=="krylov",joint_full=args.basis=="full",
               joint=args.worker=="joint",cover=args.cover)
    spec = dict(config=cfg,source=_digest(Path("inputs.sha256")),cap=args.cap,
                count=args.count,node=os.environ["SLURM_JOB_NODELIST"],job=job())
    folder.mkdir(parents=True)
    write(folder/"setup.json",spec)
    print("cold",spec,flush=True)
    t = monotonic()
    run = Sweeps(**cfg)
    init = monotonic()-t
    history = []
    for i in range(args.count):
        row = run.sweep(args.cap)
        cuts = list(range(1,args.N))
        if i%2:
            cuts.reverse()
        if [r["k"] for r in row["records"]]!=cuts:
            raise ArithmeticError("incomplete sweep")
        if cfg["joint"] and any(not r.get("joint") for r in row["records"]):
            raise ArithmeticError("missing joint diagnostics")
        history.append(row)
        print("sweep",i+1,row["aux"],row["elapsed"],peak(),flush=True)
    elapsed = monotonic()-t
    before = peak()
    save(folder/"checkpoints",spec,history,run.state())
    write(folder/"solve.json",dict(init_s=init,elapsed=elapsed,peak_kib=before,write_peak_kib=peak(),
                                    dmrg_s=init+sum(r["elapsed"] for r in history)))


def verify(args,folder):
    from fsdmrg.checkpoint import _digest
    from spin_dmrg.checkpoint import restore
    from spin_dmrg.sweep import end_sites,peak
    from spin_dmrg.verify import verify as measure
    t = monotonic()
    spec = json.loads((folder/"setup.json").read_bytes())
    cfg = spec["config"]
    if spec["source"]!=_digest(Path("inputs.sha256")) or spec["job"]!=job():
        raise ValueError("verification needs the original job and snapshot")
    history,(rev,frames,x) = restore(folder/"checkpoints",spec,1)
    if len(history)!=spec["count"]:
        raise ValueError("wrong checkpoint")
    rows = measure(end_sites(args.N,frames,x,not rev),cfg["g"],cfg["threads"],streamed=True)
    err = [abs(r["energy"]+(0. if cfg["joint"] else 8.*r["L2"])-e)
           for r,e in zip(rows,history[-1]["aux"])]
    summary = dict(N=args.N,g=cfg["g"],threads=cfg["threads"],spec=spec,
                   sweeps=len(history),scan_s=[r["elapsed"] for r in history],
                   energies=[r["energy"] for r in rows],checks=rows,reconstruction=err,
                   verification=dict(peak_kib=peak(),wall_s=monotonic()-t),
                   **json.loads((folder/"solve.json").read_bytes()))
    write(folder/"verified.json",summary)
    print("physical",folder,summary["energies"],"H",[r["H_residual"] for r in rows],
          "L2",[r["L2_residual"] for r in rows],"reconstruction",err,flush=True)
    if max(err)>1.e-8:
        raise ArithmeticError("operator reconstruction failed")


def run(args):
    path = Path("pairs")/job()
    if args.worker:
        if args.worker=="verify":
            verify(args,path/args.target)
        else:
            solve(args,path/args.worker)
        return
    order = ["p0","joint"] if not args.reverse else ["joint","p0"]
    if args.only:
        order = [args.only]
    path.mkdir(parents=True)
    failures = {}
    for target in order:
        for stage in (target,"verify"):
            command = [sys.executable,"-Bu",*sys.argv,"--worker",stage,"--target",target]
            proc = subprocess.run(command)
            if proc.returncode:
                failures[target] = dict(stage=stage,code=proc.returncode)
                break
    write(path/"status.json",dict(failures=failures,order=order))
    if failures:
        raise RuntimeError(f"incomplete benchmark {failures}")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("N",type=int,choices=(4,5,6,7,8))
    p.add_argument("basis",choices=("krylov","full","random"))
    p.add_argument("init",type=int)
    p.add_argument("cap",type=int)
    p.add_argument("count",type=int)
    p.add_argument("--cover",action="store_true")
    p.add_argument("--reverse",action="store_true")
    p.add_argument("--only",choices=("joint","p0"))
    p.add_argument("--worker",choices=("joint","p0","verify"))
    p.add_argument("--target",choices=("joint","p0"))
    args = p.parse_args()
    if min(args.init,args.cap,args.count)<1 or args.count%2:
        p.error("positive caps and a positive even number of scans required")
    run(args)
