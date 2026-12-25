"""Bounded N=8 diagnostic of the Krylov-frame joint prototype.

Monitor the actual enlarged input at each cut before any unprojected growth.
Do not use timings with diagnostic wrappers as a speed comparison.
"""
from collections import Counter
import argparse
import json
import os
from time import monotonic

import numpy as np
from spin_dmrg import sweep,joint
from spin_dmrg.environment import delta,layout,partner,slots,transfers


def emit(label,**data):
    print(label,json.dumps(data,allow_nan=False),flush=True)


class ProbeLimit(Exception):
    pass


def envelope(scan,k,dl,work_mib):
    N = scan.N
    _,dr = layout(scan.blocks[k+1][0].dims,k,N,{partner(q,N) for q in dl})
    widths = Counter()
    for q,m in dl.items():
        widths[q[0]] += m*dr[partner(q,N)]
    panels = sum(w*(w+widths[n+1]) for n,w in widths.items())
    work = 8*(panels+6*max(widths.values())**2+3*sum(widths.values())*widths[2*k])
    # Count all compatible pairs, even if the local orbital operator on a
    # given path vanishes. This bounds FP64 data, not Python object overhead.
    data = 0
    for h in scan.models:
        for rev,dims in enumerate((dl,dr)):
            _,names = transfers(h,k-1+rev,bool(rev))
            for q,m in dims.items():
                for p,n in dims.items():
                    fields = names.get(delta(q,p))
                    if fields:
                        data += 8*m*n*len(slots(fields,q[1:3],p[1:3]))
    emit("estimate",k=k,reverse=scan.rev,dimensions=dict(widths),size=sum(widths.values()),
         gram_bytes=work,new_env_bytes=data,peak_kib=sweep.peak())
    if work>work_mib<<20 or data>512<<20:
        raise ProbeLimit("stop before large Gram or environment allocation")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--work-mib",type=int,choices=(512,1024,1536),default=512)
    args = parser.parse_args()
    N,g,threads = 8,.8903705662882018,int(os.environ["SLURM_CPUS_PER_TASK"])
    t = monotonic()
    scan = sweep.Sweeps(N,g,threads,1200702+N*10000,480,0,krylov=True,joint=True)
    emit("init",seconds=monotonic()-t,threads=threads,seed=1200702+N*10000,g=g,
         copies={k:sum(v.shape[1] for v in w.values()) for k,w in scan.frames.items()},
         peak_kib=sweep.peak())
    grow,constrained = sweep.grow,joint.constrained
    first = []

    def inspect(B,h,s,rev,paths,dims,**kwargs):
        if h is scan.models[0] and not rev:
            envelope(scan,s+1,dims,args.work_mib)
        return grow(B,h,s,rev,paths,dims,**kwargs)

    def check(plan,diag,guess,z,shift,tol,space):
        values,x,info = constrained(plan,diag,guess,z,shift,tol,space)
        if not first:
            first.append((dict(scan.frames),sweep.unpack(plan,x),values))
        error = [float(np.linalg.norm(plan.apply(v)+(shift-e)*v)) for e,v in zip(values,x)]
        emit("roots",energies=values.tolist(),rank=z.shape[1],
             constrained=info["residual"],outer_space_H_residual=error)
        return values,x,info

    sweep.grow,joint.constrained = inspect,check
    try:
        for i in (1,2):
            row = scan.sweep(2400)
            emit("done",scan=i,direction=row["direction"],peak_kib=sweep.peak(),
                 ranks=[r["joint"]["rank"] for r in row["records"]])
        state = scan.frames,scan.x,not scan.rev,row["aux"],"two sweeps"
    except ProbeLimit as exc:
        emit("limited",reason=str(exc),work_mib=args.work_mib)
        if not first:
            raise
        frames,x,values = first[0]
        state = frames,x,True,values,"first cut only"
    finally:
        sweep.grow,joint.constrained = grow,constrained
    from spin_dmrg.verify import verify
    frames,x,rev,values,scope = state
    sites = sweep.end_sites(N,frames,x,rev)
    del scan
    rows = verify(sites,g,threads,streamed=True)
    emit("physical",scope=scope,rows=rows,peak_kib=sweep.peak())
    np.testing.assert_allclose([r["energy"] for r in rows],values,atol=1e-8,rtol=0)
    if max(r["L2_residual"] for r in rows)>1e-7:
        raise ArithmeticError("failed full physical angular check")


if __name__=="__main__":
    main()
