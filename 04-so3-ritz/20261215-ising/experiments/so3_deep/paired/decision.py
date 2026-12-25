"""Strict decision replay, in addition to two independent generalized solves.

Use the declared binary operations precisely on the archived block means. This
is a reproducibility check, not a third independent diagonalization method.
"""
import numpy as np


def need(ok):
    if not ok:
        raise ArithmeticError("decision replay mismatch")


def energies(metric,insertion,n,cut,requested):
    def symmetric(a):
        return (a+a.T)/2
    g=symmetric(metric)
    h=symmetric(insertion)
    d,basis=np.linalg.eigh(g.astype(float))
    if d[-1]<=0:
        return 0,[]
    mask=d>cut*d[-1]
    retained=int(mask.sum())
    v=(basis[:,mask]/np.sqrt(d[mask])).astype(np.longdouble)
    factor=np.linalg.cholesky(symmetric(v.T@g@v).astype(float))
    chart=v@np.linalg.solve(factor.T,np.identity(retained)).astype(np.longdouble)
    _,z=np.linalg.eigh(symmetric(chart.T@h@chart).astype(float))
    frame=chart@z[:,:min(requested,retained)].astype(np.longdouble)
    values=[]
    for u in frame.T:
        u/=np.sqrt(u@g@u)
        values.append(float((u@h@u)+2*n-1))
    return retained,values


def check(n,mode,cut,tab,metric,stats):
    """Accept archived decisions only after exact replay of the energy triples."""
    deleted=stats["deletions"]["patterns"]
    m=len(deleted)
    need(m>1 and len(tab["S"])==len(tab["J"])==m)
    sums={k:np.ascontiguousarray(v,dtype=np.longdouble).sum(axis=0,dtype=np.longdouble)
          for k,v in tab.items()}
    for i,row in enumerate([stats["full"]]+deleted):
        out=[]
        for k,roots in (("S",3),("J",2)):
            gram,b=(sums[k]-tab[k][i-1])/(m-1) if i else sums[k]/m
            out.append(energies(gram if mode=="joint" else metric[k],b,n,cut,roots))
        (a,se),(b,je)=out
        need([a,b]==row["ranks"])
        y=row["values"]
        if a<2 or b<1:
            need(y is None)
        else:
            need(y[:3]==se[:2]+je[:1])
    return m+1
