"""Experiment restricted to the span of both incoming roots on one warm return."""
from anchor import need


def incoming(x,extra,h,k,left,right,al,ar,dl,dr,*,reuse_support=False):
    """Match expand.directions. Keep the current two-sided Schmidt support only."""
    import numpy as np
    from spin_dmrg.truncate import select
    need(extra>0 and 1<k<h.N-1 and x and h.penalty==0.,"invalid support-only cut")
    active={q:a for q,a in x.items() if q in dl}
    u,ls=select(active,sum(dl.values()),tol=1e-12)
    v,rs=select(active,sum(dr.values()),tol=1e-12,right=True)
    need(all(0.<=a<=1e-18 for a in ls["loss"]+rs["loss"]),"incoming directions lost")
    common=sorted(u.keys() & v.keys())
    need(common,"empty doublet")
    u,v=({q:w[q] for q in common} for w in (u,v))
    # Also count removed and currently unreachable sectors. Do not allocate
    # another full two-site vector just to certify the change of coordinates.
    error=np.zeros(2)
    for q,m in x.items():
        diff=m
        if q in u:
            z=u[q].T @ m @ v[q]
            diff=m-u[q] @ z @ v[q].T
        error+=np.einsum("ijk,ijk->i",diff,diff)
    need(np.all(error<=1e-17),"two-root support reconstruction")
    return u,v,dict(kind="incoming",left=ls,right=rs,loss_rebuilt=error.tolist(),
                    sectors=len(common),sizes=[sum(t.shape[1] for t in w.values()) for w in (u,v)])


def sweep_once(engine,cap):
    """The archived worker runs one mode per process and the sweep driver is serial."""
    from spin_dmrg import sweep
    old=sweep.directions
    need(engine.strategy=="expand" and not engine.joint and engine.x is not None and
         old is not incoming,"warm return required")
    try:
        sweep.directions=incoming
        return engine.sweep(cap)
    finally:
        sweep.directions=old


def verify_support(one,restrict):
    """Reconstruct the first/strict policy from every recorded cut, including edges."""
    for position,c in enumerate(one["records"]):
        d=c["expansion"]
        if position in (0,len(one["records"])-1):
            need(not d,"unexpected edge expansion")
        elif restrict:
            need(d["kind"]=="incoming" and d["sectors"]>0 and len(d["sizes"])==2 and
                 min(d["sizes"])>=d["sectors"] and len(d["loss_rebuilt"])==2 and
                 all(0.<=x<=1e-17 for x in d["loss_rebuilt"]) and
                 all(d[side]["added"]==0 and len(d[side]["loss"])==2 and
                     all(0.<=x<=1e-18 for x in d[side]["loss"]) for side in ("left","right")),
                 "incorrect first-return support")
        else:
            need(d.get("kind")!="incoming" and len(d["norm"])==len(d["joint_weight"])==2 and
                 all(0.<=x<float("inf") for x in d["norm"]+d["joint_weight"]),
                 "missing full expansion")
