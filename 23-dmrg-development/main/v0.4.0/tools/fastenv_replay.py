"""Measure exact replay of projected environment growth on small released instances.

The weighted variant redistributes unused edge-bond cache bytes to busy sites.
No tensors, Hamiltonian weights or truncation choices change. Single-process,
single-thread diagnostic only. No production module is patched on disk.
"""
import argparse
from collections import Counter
import subprocess
import sys
from hashlib import sha256
import json
import resource
from time import perf_counter

from spin_dmrg import fastenv as env
from spin_dmrg.channels import Model
from spin_dmrg.environment import Block, layout
from spin_dmrg.sweep import initial


def measure(name, original, counts):
    def wrapper(*args):
        t = perf_counter()
        value = original(*args)
        counts[name] += 1
        counts[name+"_s"] += perf_counter()-t
        return value
    return wrapper


def digest(block):
    h = sha256()
    for key,value in sorted(block.mat.items()):
        h.update(repr((key,value.shape)).encode())
        h.update(value)
    return h.hexdigest()


def weighted_limit(N,site,rev,base):
    # A site and its reflection get the same capacity. Give both centre
    # steps room, including the first just past the maximum bond size.
    depth = N-site if rev else site+1
    weights = [min(i,N+1-i)**3 for i in range(1,N)]
    return base*(N-1)*weights[depth-1]//sum(weights)


def grow(mode, B, model, site, rev, paths, dims, **opts):
    if mode == "base":
        return env.grow(B,model,site,rev,paths,dims,**opts)
    # Same total retained bytes per direction. For production, change the
    # retained threshold locally and keep overflow storage at its old size.
    base = env._BUDGET
    env._BUDGET = weighted_limit(model.N,site,rev,base)
    try:
        return env.grow(B,model,site,rev,paths,dims,**opts)
    finally:
        env._BUDGET = base


_project = env._project


def small_project(dst,coeff,M,L,R):
    """A single bounded tile needs no channel loop or extra sliced views."""
    n,u,v = M.shape
    left,right = dst.shape[1:]
    if max(n,len(coeff))*max(u*v,left*right,min(u*right,left*v)) > 1<<20:
        return _project(dst,coeff,M,L,R)
    if left*right*n < len(coeff)*u*v:
        z = M@R if L is None else ((L.T@M)@R if left*v<=u*right else L.T@(M@R))
        dst += (coeff@z.reshape(n,-1)).reshape(dst.shape)
    else:
        z = (coeff@M.reshape(n,-1)).reshape(-1,u,v)
        dst += z@R if L is None else ((L.T@z)@R if left*v<=u*right else L.T@(z@R))


def compare():
    checks = None
    for mode in ("base","weighted","tile"):
        cmd = [sys.executable,"-Bu",__file__,sys.argv[1],mode,*sys.argv[3:]]
        results = subprocess.check_output(cmd,text=True)
        print(results,end="",flush=True)
        seen = [row["check"] for row in map(json.loads,results.splitlines()) if "check" in row]
        if checks is None:
            checks = seen
        elif checks!=seen:
            raise ArithmeticError(("cross-mode replay",mode))
    print("equal",len(checks),"checks per mode")


def main():
    cli = argparse.ArgumentParser()
    cli.add_argument("N",type=int,choices=(4,6,8))
    cli.add_argument("mode",choices=("base","weighted","tile","compare"))
    cli.add_argument("--cap",type=int,default=640)
    cli.add_argument("--budget-kib",type=int,default=8192)
    cli.add_argument("--rect",action="store_true")
    cli.add_argument("--profile",action="store_true")
    args = cli.parse_args()
    if args.mode=="compare":
        return compare()
    if args.mode=="tile":
        env._project = small_project
    env._BUDGET = args.budget_kib*1024
    counts = Counter()
    if args.profile:
        for target,name in ((env._Edge,"matrix"),(env._Edge,"compile"),(env,"_project")):
            setattr(target,name,measure(name,getattr(target,name),counts))
    model = Model(args.N,.957361,0.)
    frames = initial(args.N,args.cap,7823)
    checks = {}
    for repetition in range(3):
        B = Block()
        total = 0.
        summary = Counter()
        for site in range(args.N-1,1,-1):
            F = frames[site]
            paths,dims = layout(B.dims,site,args.N,F)
            counts.clear()
            before = env._coupling.cache_info()
            start = perf_counter()
            if args.rect:
                rect = grow(args.mode,B,model,site,True,paths,dims,inputs=F)
            B = grow(args.mode,B,model,site,True,paths,dims,frames=F)
            elapsed = perf_counter()-start
            counts["cg_miss"] = env._coupling.cache_info().misses-before.misses
            total += elapsed
            summary.update(counts)
            check = digest(B)+(digest(rect) if args.rect else "")
            if args.rect:
                del rect
            if checks.setdefault(site,check)!=check:
                raise ArithmeticError(("replay",site))
            info = dict(repetition=repetition,site=site,elapsed=elapsed,check=check,
                        nblocks=len(B.mat),used=env._CACHE[model][site,True][-1][0],**counts)
            print(json.dumps(info),flush=True)
        used = sum(entry[-1][0] for entry in env._CACHE[model].values())
        print(json.dumps(dict(repetition=repetition,N=args.N,mode=args.mode,elapsed=total,
                              used=used,peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                              **summary)),flush=True)


if __name__=="__main__":
    main()
