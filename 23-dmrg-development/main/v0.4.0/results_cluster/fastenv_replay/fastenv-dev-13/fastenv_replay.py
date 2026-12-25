"""Measure exact replay of projected environment growth on small released instances.

The pooled variant redistributes unused edge-bond cache bytes to busy sites.
No tensors, Hamiltonian weights or truncation choices change. Single-process,
single-thread diagnostic only. No production module is patched on disk.
"""
import argparse
from collections import Counter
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


def grow(mode, B, model, site, rev, paths, dims, **opts):
    if mode == "base":
        return env.grow(B,model,site,rev,paths,dims,**opts)
    # Share the same total retained bytes across both directions of one model.
    base = env._BUDGET
    others = sum(entry[-1][0] for key,entry in env._CACHE.get(model,{}).items()
                 if key!=(site,rev))
    env._BUDGET = min(4*base,max(0,2*(model.N-1)*base-others))
    try:
        return env.grow(B,model,site,rev,paths,dims,**opts)
    finally:
        env._BUDGET = base


def main():
    cli = argparse.ArgumentParser()
    cli.add_argument("N",type=int,choices=(4,6,8))
    cli.add_argument("mode",choices=("base","pool"))
    cli.add_argument("--cap",type=int,default=640)
    cli.add_argument("--budget-kib",type=int,default=8192)
    cli.add_argument("--profile",action="store_true")
    args = cli.parse_args()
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
            B = grow(args.mode,B,model,site,True,paths,dims,frames=F)
            elapsed = perf_counter()-start
            counts["cg_miss"] = env._coupling.cache_info().misses-before.misses
            total += elapsed
            summary.update(counts)
            check = digest(B)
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
