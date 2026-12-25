"""Equal-support physical-H action checks, only open singlet problems."""
from collections import defaultdict
from functools import partial
import json
import os
from pathlib import Path
import resource
import sys
import tempfile
from time import perf_counter as now, process_time

import numpy as np

from fsdmrg import checkpoint
from fsdmrg.spin5 import reduced_paths
from fsdmrg.run import atomic_json
from multiplet_bounds import dimension, AB, C2
from native_basis import full, build
from native_gemm import Plan
from native_oracle import check
from spaces_n10 import inputs


def restrict(half):
    """Use exactly the same physical columns after G -> K branching."""
    by_sector = defaultdict(list)
    for n,a,b,z in sorted(half):
        q = n,a,b,z
        for mu,(bits,u) in half[q].items():
            by_sector[(n,*mu,z)].append((q,bits,u))
    out, spans = {}, {}
    for k, pieces in by_sector.items():
        bits = np.unique(np.concatenate([p for _,p,_ in pieces]))
        y = np.zeros((len(bits),sum(v.shape[1] for _,_,v in pieces)))
        i = 0
        for q,p,v in pieces:
            sl = slice(i,i+v.shape[1])
            y[np.searchsorted(bits,p),sl] = v
            spans[k,q] = sl
            i += v.shape[1]
        out[k] = bits,y
    return out,spans


def lift(x,kl,kr,l,r):
    y = {k:np.zeros((len(next(iter(x.values()))),kl[k][1].shape[1],kr[k][1].shape[1]))
         for k in kl}
    for (k,q),sl in l.items():
        y[k][:,sl,r[k,q]] = x[q]*np.sqrt(dimension(*k[1:3],AB)/dimension(*q[1:3],C2))
    return y


def flat(x):
    return np.hstack([x[k].reshape(len(x[k]),-1) for k in sorted(x)])


def solve(N,g,group,backend,left,right,x,t,threads,nrep=0,start=None):
    groupdim = partial(dimension,roots=C2 if group=="G" else AB)
    sizes = {q:v.shape[1:] for q,v in x.items()}
    executor = Plan
    if backend=="tasked":
        from native_tasked import Tasked
        executor = Tasked
    plan = executor(sizes,reduced_paths(N,g,group,left,right,groupdim),threads)
    setup = now()-t
    v = [plan.pack({k:m[i] for k,m in x.items()}) for i in range(len(next(iter(x.values()))))]
    print("ready",setup,plan.stats,flush=True)
    t = now()
    y = [plan.apply(v[0])]
    first_end = now()
    y.extend(plan.apply(a) for a in v[1:])
    first = now()-t
    prod = np.array(v) @ np.array(y).T
    err = np.max(abs(prod-prod.T))
    if not err<1e-10:
        raise ArithmeticError(f"non-Hermitian action {prod}")
    timed = []
    if nrep:
        for i in range(2):
            plan.bench(v[i],3)
        Wall, cpu = now(),process_time()
        for i in range(nrep):
            timed.append(plan.bench(v[i%2],1)[0])
        cpu_used = process_time()-cpu
        elapsed = now()-Wall
    result = [plan.unpack(z) for z in y]
    status = Path("/proc/self/status").read_text().splitlines()
    rss = {k:int(next(t for t in status if t.startswith(k+":")).split()[1]) for k in ("VmRSS","VmHWM")}
    info = dict(setup=setup,first_all=first,seconds=timed,prod=prod.tolist(),hermiticity=err,rss_kib=rss,
                stats=plan.stats,peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    if timed:
        info.update(time_to_first=first_end-start,cold_apply=first_end-t,
                    cpu_equiv=cpu_used/elapsed,cpu_seconds=cpu_used,loop_seconds=elapsed)
        info["q25_median_q75"] = np.percentile(timed,[25,50,75]).tolist()
        print("timing",info["q25_median_q75"],info["peak_kib"],flush=True)
    return {k:np.stack([m[k] for m in result]) for k in sizes},info


def hw(side):
    return {q:parts[q[1:3]] for q,parts in side.items()}


def test(N,tasked,threads):
    if N not in (4,6):
        raise ValueError("open N4,6 tests only")
    g = .957361
    left,right = full(N)
    rng = np.random.default_rng(1240702+10000*(N-4))
    x = {q:rng.normal(size=(2,left[q][q[1:3]][1].shape[1],right[q][q[1:3]][1].shape[1]))
         for q in sorted(left)}
    norm = np.linalg.norm(flat(x),axis=1)
    for a in x.values():
        a /= norm[:,None,None]
    y,s = solve(N,g,"G","shared",hw(left),hw(right),x,now(),threads)
    fock = check(N,g,left,right,x,y)
    print("Fock",fock,flush=True)
    kl,l = restrict(left)
    kr,r = restrict(right)
    target = flat(lift(y,kl,kr,l,r))
    data = dict(N=N,g=g,G=s,Fock=fock)
    if tasked:
        z,details = solve(N,g,"G","tasked",hw(left),hw(right),x,now(),threads)
        rel = np.linalg.norm(flat(z)-flat(y),axis=1)/np.linalg.norm(flat(y),axis=1)
        if not np.max(rel)<1e-10:
            raise ArithmeticError("G Tasked mismatch")
        data["Gtasked"] = dict(relative=rel.tolist(),**details)
    for backend in (("shared","tasked") if tasked else ("shared",)):
        ya,info = solve(N,g,"K",backend,kl,kr,lift(x,kl,kr,l,r),now(),threads)
        rel = np.linalg.norm(flat(ya)-target,axis=1)/np.linalg.norm(target,axis=1)
        print("K",backend,rel,flush=True)
        if not np.max(rel)<1e-10:
            raise ArithmeticError("branch mismatch")
        data[backend] = dict(relative=rel.tolist(),**info)
    return data


def large(role,mode,threads,work,job):
    if role not in ("pair","pair_resume") or mode not in ("G","K","Gtasked","tasked"):
        raise ValueError("only N10-01 released pair")
    start = now()
    driver,target,states,src,_,hashes = inputs(role,work/"scratch")
    left,right,x,summary = build(states,target,np.array(src["records"][-1]["coeff"]),
                                  cap=6000,ab_cap=6000)
    basis_time = now()-start
    print("basis",basis_time,summary,flush=True)
    rng = np.random.default_rng(1300702)
    z = {q:rng.normal(size=v.shape[1:]) for q,v in sorted(x.items())}
    norm = np.sqrt(sum(np.sum(m*m) for m in z.values()))
    x = {q:np.concatenate((m,(z[q]/norm)[None])) for q,m in sorted(x.items())}
    t = now()
    if mode.startswith("G"):
        y,data = solve(10,.9437,"G","tasked" if mode=="Gtasked" else "shared",
                       hw(left),hw(right),x,t,threads,30,start)
    else:
        kl,l = restrict(left)
        kr,r = restrict(right)
        x = lift(x,kl,kr,l,r)
        y,data = solve(10,.9437,"K",mode,kl,kr,x,t,threads,30,start)
    elapsed = now()-start
    if mode.startswith("G"):
        kl,l = restrict(left)
        kr,r = restrict(right)
        x = lift(x,kl,kr,l,r)
        y = lift(y,kl,kr,l,r)
    np.savez(f"vector-{job}.npz",x=flat(x),y=flat(y))
    return dict(role=role,mode=mode,inputs=hashes,basis=summary,basis_seconds=basis_time,
                measured_elapsed=elapsed,**data)


if __name__=="__main__":
    role,mode = sys.argv[1:]
    job = os.environ["SLURM_JOB_ID"]+("-"+mode if role.startswith("pair") else "")
    threads = int(os.environ["SLURM_CPUS_PER_TASK"])
    with tempfile.TemporaryDirectory(dir="/tmp",prefix=f"native-{job}-") as scratch:
        if role in ("4","6"):
            d = test(int(role),mode=="tasked",threads)
        else:
            d = large(role,mode,threads,Path(scratch),job)
    d.update(job=job,code=checkpoint._digest(Path("inputs.sha256")),
             host=os.environ["SLURMD_NODENAME"])
    atomic_json(f"action-{job}.json",d)
    print("complete",job,flush=True)
