"""Central two-site diagnostic on the joint-scan-01/s4 snapshot, no sweep or writes.

Use identical reflected outer frames for H+8L² and constrained H. Count protected
directions and report local residuals; these are NOT all-state accuracy tests.
"""
from collections import Counter
from hashlib import sha256
from pathlib import Path
import argparse
import json
import os
from time import perf_counter

import numpy as np
from spin_dmrg import joint
from spin_dmrg.action import prepare
from spin_dmrg.channels import Model
from spin_dmrg.davidson import solve
from spin_dmrg.environment import Block, VAC, layout, partner
from spin_dmrg.fastenv import grow
from spin_dmrg.seed import response
from spin_dmrg.sweep import peak, reachable


def emit(key, **data):
    print(key, json.dumps(data, allow_nan=False, sort_keys=True), flush=True)


def flip(q):
    return (*q[:3], -q[3])


def reflect(N, frames, depth):
    # end_sites' orbital reversal, including the Fock reordering sign.
    out, old = {}, {VAC:1}
    for site in range(depth):
        i = N-1-site
        w = frames[i]
        src, _ = layout(old, i, N, w)
        dst, dims = layout({flip(p):v for p,v in old.items()}, site, N, {flip(q) for q in w})
        new = {}
        for q, rows in src.items():
            assert dims[flip(q)] == len(w[q])
            new[flip(q)] = a = np.empty_like(w[q])
            for (p,n,j), sl in rows.items():
                a[dst[flip(q)][flip(p),n,j]] = (-1)**(n*p[0])*w[q][sl]
        out[site+1] = new
        old = {q:m.shape[1] for q,m in w.items()}
    return out


def build(h, k, sides, parts, threads, fixed):
    N = h.N
    pair = []
    for rev,frames in zip((False,True),sides):
        b = Block()
        for i in (range(N-1,k,-1) if rev else range(k-1)):
            w = frames[i if rev else i+1]
            b = grow(b,h,i,rev,*layout(b.dims,i,N,w),frames=w)
        site = k if rev else k-1
        keep = parts[int(rev)]
        projection = {q:frames[k][q] for q in keep} if fixed else None
        pair.append(grow(b,h,site,rev,*layout(b.dims,site,N,keep),frames=projection))
    plan, diag = prepare(h,k,*pair,threads)
    return plan,diag,pair


def timed_basis(angular,k,pair,plan):
    timer = Counter()
    hooks = [(joint,"cho_solve"),(joint,"cho_factor"),(np.linalg,"eigh"),(np.linalg,"qr")]
    def wrap(name, f):
        def measured(*a, **kw):
            t = perf_counter()
            result = f(*a, **kw)
            timer[name] += perf_counter()-t
            return result
        return measured
    old = [(obj,name,getattr(obj,name)) for obj,name in hooks]
    try:
        for obj,name,f in old:
            setattr(obj,name,wrap(name,f))
        z, stats = joint.basis(angular,k,pair,plan)
    finally:
        for obj,name,f in old:
            setattr(obj,name,f)
    emit("kernel", **stats, timed_parts=timer, peak_kib=peak())
    return z


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("N", type=int, choices=(6,7,8,10))
    parser.add_argument("cap", type=int, choices=(96,128,144,160,192,256,320,384,480,640))
    parser.add_argument("--fixed", action="store_true", help="also project both central legs before solving")
    parser.add_argument("--common-g", action="store_true")
    args = parser.parse_args()
    N, cap = args.N, args.cap
    k = N//2
    g = .957361 if args.common_g else {8:.8903705662882018,10:.9437}.get(N,.957361)
    threads = int(os.environ["SLURM_CPUS_PER_TASK"])
    seed = 1200702+10000*N
    emit("start", N=N, cap=cap, k=k, threads=threads, g=g, seed=seed, fixed=args.fixed,
         tool=sha256(Path(__file__).read_bytes()).hexdigest(),
         source=sha256(Path("inputs.sha256").read_bytes()).hexdigest())
    left,right = reachable(N)
    h = Model(N,g,0.)
    try:
        frames,blocks,_ = response(h,cap,left,seed)
    except ValueError as exc:
        if "initial directions" not in str(exc):
            raise
        emit("limited", reason=str(exc))
        return
    del blocks
    sides = reflect(N,frames,k if args.fixed else k-1),frames
    cuts = (k,k) if args.fixed else (k-1,k+1)
    dims = [{q:m.shape[1] for q,m in side[i].items()} for side,i in zip(sides,cuts)]
    dl,dr = dims if args.fixed else [layout(d,i,N)[1] for d,i in zip(dims,(k-1,k))]
    valid = {q for q in dl if partner(q,N) in dr}
    parts = valid,{partner(q,N) for q in valid}
    widths = Counter()
    for q in valid:
        widths[q[0]] += dl[q]*dr[partner(q,N)]
    D = sum(widths.values())
    panels = sum(w*(w+widths[n+1]) for n,w in widths.items())
    bound = 8*(panels+6*max(widths.values())**2+3*D*widths[2*k])
    emit("shape", copies=[sum(d.values()) for d in dims], D=D, layers=widths,
         dense_bound=bound, panels=8*panels, peak_kib=peak())
    if bound > 2<<30:
        emit("limited", reason="existing 2 GiB workspace guard")
        return
    aux, ang = Model(N,g,8.), Model(N,None,1.)
    base,d0,_ = build(aux,k,sides,parts,threads,args.fixed)
    del _
    plan,d1,_ = build(h,k,sides,parts,threads,args.fixed)
    del _
    ladder,_,pair = build(ang,k,sides,parts,threads,args.fixed)
    assert plan.sizes == base.sizes == ladder.sizes and plan.size == D
    assert plan._offset == base._offset == ladder._offset
    def H(x):
        return plan.apply(x)+h.shift*x
    def A(x):
        return base.apply(x)+aux.shift*x
    def K(x):
        return ladder.apply(x)+ang.shift*x
    probe = np.random.default_rng(seed).standard_normal(D)/np.sqrt(D)
    err = float(np.linalg.norm(A(probe)-H(probe)-8*K(probe)))
    if err>1e-9:
        raise ArithmeticError(err)
    # Import and initialize the iterative backend before measuring either solve.
    solve(lambda x: np.arange(40)*x, np.arange(40.), None, tol=1e-9, space=32)
    z = timed_basis(ang,k,pair,plan)
    t = perf_counter()
    e0,x0,s0 = solve(A,d0+aux.shift,None,tol=1e-9,space=32)
    p0_time = perf_counter()-t
    t = perf_counter()
    e1,x1,s1 = joint.constrained(plan,d1,None,z,h.shift,1e-9,32)
    joint_time = perf_counter()-t
    def inspect(X):
        energy = [float(x@H(x)) for x in X]
        return dict(energy=energy, H_local=[float(np.linalg.norm(H(x)-e*x)) for x,e in zip(X,energy)],
                    L2_mean=[float(x@K(x)) for x in X], K_local=[float(np.linalg.norm(K(x))) for x in X])
    p0, strict = inspect(x0), inspect(x1)
    if max(strict["K_local"])>1e-8 or max(s0["residual"]+s1["residual"])>1e-9:
        raise ArithmeticError("local residual")
    if N==6 and D==868:
        np.testing.assert_allclose(e0,e1,atol=1e-8,rtol=0)
        assert z.shape[1]==28 and max(strict["H_local"])<1e-8
    emit("compare", p0_s=p0_time, strict_s=joint_time, p0_calls=s0["napply"],
         strict_calls=s1["napply"], p0=p0, strict=strict, auxiliary_identity=err, peak_kib=peak())


if __name__ == "__main__":
    main()
