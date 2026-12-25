"""Pre-solve expansion driven by the physical two-orbital residual."""
import numpy as np

from .action import image
from .environment import partner
from .fastenv import grow
from .truncate import select


def restrict(x,u,v):
    return {q:u[q].T @ a @ v[q] for q,a in x.items() if q in u and q in v}


def lift(x,u,v):
    return {q:u[q] @ a @ v[q].T for q,a in x.items()}


def directions(x,extra,h,k,left,right,al,ar,dl,dr,*,reuse_support=False):
    """Keep BOTH incoming roots and spend extra copies only on new directions.

    Project just the ket leg during the two environment updates. H x has
    untruncated bra legs, so it can add sectors absent in both ket spaces.
    """
    x = {q:v for q,v in x.items() if q in dl}
    nr = next(iter(x.values())).shape[0]
    u,lu = select(x,sum(dl.values()),tol=1e-12,_roots=nr)
    v,rv = select(x,sum(dr.values()),tol=1e-12,right=True,_roots=nr)
    if max(lu["loss"]+rv["loss"])>1e-18:
        raise ArithmeticError("rank loss in incoming support")
    z = restrict(x,u,v)
    gl = grow(left,h,k-1,False,al,dl,inputs=u)
    gr = grow(right,h,k,True,ar,dr,inputs={partner(q,h.N):w for q,w in v.items()})
    y = image(h,k,gl,gr,z)
    del gl,gr
    gram = sum(a.reshape(nr,-1)@a.reshape(nr,-1).T for a in x.values())
    cross = sum(y[q].reshape(nr,-1)@a.reshape(nr,-1).T for q,a in x.items())
    if np.linalg.eigvalsh(gram).min()<1e-9 or np.max(abs(cross-cross.T))>1e-8:
        raise ValueError(f"invalid joint projection {gram} {cross}")
    projection = np.linalg.solve(gram,cross.T).T
    for q,a in x.items():
        y[q] -= (projection@a.reshape(nr,-1)).reshape(a.shape)
    lengths = np.sqrt(sum(np.einsum("ijk,ijk->i",a,a) for a in y.values()))
    # No reservation at the expense of an incoming Schmidt direction.
    if reuse_support:
        # Finish the right side first, so the left diagnostic U.T @ y
        # also yields the joint projection without keeping a second image.
        v,sr = select(x,rv["used"]+extra,residual=y,extra=extra,tol=1e-12,right=True,_incoming=v,_roots=nr)
        u,sl = select(x,lu["used"]+extra,residual=y,extra=extra,tol=1e-12,
                      _incoming=u,_joint_right=v,_roots=nr)
        gain = sl.pop("joint_weight")
    else:
        u,sl = select(x,lu["used"]+extra,residual=y,extra=extra,tol=1e-12,_roots=nr)
        v,sr = select(x,rv["used"]+extra,residual=y,extra=extra,tol=1e-12,right=True,_roots=nr)
    common = u.keys() & v.keys()
    u,v = ({q:w[q] for q in sorted(common)} for w in (u,v))
    if not reuse_support:
        gain = sum(np.einsum("ijk,ijk->i",a,a) for a in restrict(y,u,v).values()).tolist()
    return u,v,dict(left=sl,right=sr,norm=lengths.tolist(),joint_weight=gain)
