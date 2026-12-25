"""Correlated delete-group jackknife for 2(ES-E0)/(EJ-E0).

Inputs are *additive* primitive block means of equal statistical weight
within each stream. For a signed ratio, supply numerator and denominator
separately. Shared stream labels imply exactly matching block IDs.
"""
import math
import re

import numpy as np


FIELDS=("E0","ES","EJ","s","j","DeltaS_J")
Z95=1.959963984540054
R=np.longdouble


def need(ok):
    if not ok:
        raise ValueError("invalid block schema")


def token(x):
    return type(x) is str and re.fullmatch("[A-Za-z0-9_.-]{1,120}",x) is not None


def organize(raw):
    """Join by stream and explicit ID. Never pair independent streams by row."""
    need(isinstance(raw,dict) and raw)
    data,by={},{}
    for key,rec in sorted(raw.items()):
        need(token(key) and type(rec) is dict and set(rec)=={"stream","ids","values"})
        name,ids=rec["stream"],rec["ids"]
        need(token(name) and isinstance(ids,(list,tuple)) and len(ids)>=3)
        need(all(token(i) for i in ids) and len(set(ids))==len(ids))
        a=np.asarray(rec["values"])
        need(a.dtype.kind in "fiu" and a.ndim>0 and len(a)==len(ids))
        need(a.size and np.isfinite(a).all())
        order=sorted(range(len(ids)),key=ids.__getitem__)
        index=[ids[i] for i in order]
        group=by.setdefault(name,dict(ids=index,keys=[]))
        need(group["ids"]==index)
        group["keys"].append(key)
        data[key]=np.ascontiguousarray(a[order],dtype=R)
    return data,by


def point(solve,means):
    # A callback must report every coverage/rank problem. It receives the
    # means after blocking and deletion, never individual configurations.
    result=solve({name:np.array(x,copy=True) for name,x in means.items()})
    need(type(result) is dict and {"energy","ranks","flags"}<=set(result))
    need(isinstance(result["flags"],list) and all(token(k) for k in result["flags"]))
    need(isinstance(result["ranks"],list) and all(type(k) is int and k>=0 for k in result["ranks"]))
    flags=result["flags"].copy()
    need(len(result["ranks"])==2)
    e=result["energy"]
    if e is None:
        return dict(values=None,ranks=result["ranks"].copy(),flags=flags+["MISSING"])
    if result['ranks'][0]<2 or result['ranks'][1]<1:
        flags.append('RANK_INSUFFICIENT')
    x=np.asarray(e,R)
    need(x.shape==(3,) and np.isfinite(x).all())
    a,b,c=x
    s,j=b-a,c-a
    if s<=0:
        flags.append("S_NONPOSITIVE")
    if j<=0:
        flags.append("J_NONPOSITIVE")
    value=float(2*s/j) if s>0 and j>0 else None
    vals=[float(a),float(b),float(c),float(s),float(j),value]
    need(all(v is None or math.isfinite(v) for v in vals))
    return dict(values=vals,ranks=result["ranks"].copy(),flags=flags)


def uncertainty(full,deleted):
    # One independent contribution to the covariance and bias per stream.
    center=np.asarray(full,R)
    cov=np.zeros((len(center),len(center)),R)
    bias=np.zeros_like(center)
    parts={}
    for name,tab in sorted(deleted.items()):
        x=np.asarray(tab,R)
        m=len(x)
        avg=x.mean(axis=0)
        a=x-avg
        a[:,np.all(x==x[0],axis=0)]=0
        b=avg-center
        b[np.all(x==center,axis=0)]=0
        v=(a.T@a)*R(m-1)/m
        cov+=v
        bias+=R(m-1)*b
        parts[name]=dict(n=m,cov=v.astype(np.float64).tolist(),bias=((m-1)*b).astype(np.float64).tolist())
    se=np.sqrt(np.diag(cov))
    need(np.isfinite(se).all() and np.isfinite(bias).all())
    # s and j use the SAME vacuum. Do not create a second independent E0.
    jac=np.array([[-1,1,0],[-1,0,1]],R)
    c=jac@cov[:3,:3]@jac.T
    scale=max(float(np.max(abs(cov[:5,:5]))),1.e-24)
    # Values were archived in binary64. Nearly constant energies can lose
    # significant digits on subtracting two separately rounded numbers.
    tol=2.e-11*scale+5.e-13*math.sqrt(scale)*max(1.,float(np.max(abs(center[:3]))))
    need(np.max(abs(cov[3:5,3:5]-c))<=tol)
    return cov,bias,se,parts


def fieller(s,j,v):
    """Gaussian 95% Fieller set for 2s/j. No finite interval forced."""
    a=j*j-Z95**2*v[1,1]
    b=-4*(s*j-Z95**2*v[0,1])
    c=4*(s*s-Z95**2*v[0,0])
    args=dict(z=Z95,quadratic=[float(x) for x in (a,b,c)])
    if a==0:
        if b==0:
            return dict(**args,kind="EMPTY" if c>0 else "ALL",limits=None)
        return dict(**args,kind="LEFT" if b>0 else "RIGHT",limits=[float(-c/b)])
    disc=(Z95**2)*4*(j*j*v[0,0]-2*s*j*v[0,1]+s*s*v[1,1]
                        -Z95**2*(v[0,0]*v[1,1]-v[0,1]**2))
    # disc is the discriminant divided by four. Roundoff at a double
    # root is permitted only relative to the individual terms above.
    size=4*Z95**2*(abs(j*j*v[0,0])+2*abs(s*j*v[0,1])+abs(s*s*v[1,1])
                     +Z95**2*(abs(v[0,0]*v[1,1])+v[0,1]**2))
    if a<0 and disc<=0:
        return dict(**args,kind="ALL",limits=None)
    need(disc>=-1.e-12*size)
    radius=np.sqrt(max(R(0),disc))/abs(a)
    center=-b/(2*a)
    return dict(**args,kind="BOUNDED" if a>0 else "DISJOINT",limits=[float(center-radius),float(center+radius)])


def analyze(raw,solve):
    """Recompute the complete nonlinear solve for each leave-one-block-out.

    No successful-subset fallback. Raw records, IDs and deletion problems
    are retained as diagnostics even when a finite ratio is not supportable.
    """
    data,by=organize(raw)
    sums={k:a.sum(axis=0,dtype=R) for k,a in data.items()}
    full={k:sums[k]/len(a) for k,a in data.items()}
    nominal=point(solve,full)
    dropped={}
    failures=[]
    codes=set(nominal["flags"])
    for name,stream in sorted(by.items()):
        group=[]
        m=len(stream["ids"])
        for i,tag in enumerate(stream["ids"]):
            args=full.copy()
            for k in stream["keys"]:
                args[k]=(sums[k]-data[k][i])/(m-1)
            r=point(solve,args)
            if r["ranks"]!=nominal["ranks"]:
                r["flags"].append("RANK_CHANGED")
            if r["flags"]:
                failures.append([name,tag,r["flags"]])
                codes.update(r["flags"])
            group.append(dict(id=tag,**r))
        dropped[name]=group
    report=dict(fields=list(FIELDS),full=nominal,deletions=dropped,failures=failures,
                estimate=None,uncertainty=None,accepted=False)
    allrows=[nominal]+[a for group in dropped.values() for a in group]
    if any(a["values"] is None for a in allrows):
        report["flags"]=sorted(codes)
        return report
    dim=5 if any(a["values"][-1] is None for a in allrows) else 6
    y=nominal["values"][:dim]
    replicates={k:[r["values"][:dim] for r in group] for k,group in dropped.items()}
    cov,bias,se,parts=uncertainty(y,replicates)
    s,j=map(R,y[3:5])
    v=cov[3:5,3:5]
    conf=fieller(s,j,v)
    if conf["kind"]!="BOUNDED":
        codes.add("FIELLER_EMPTY" if conf["kind"]=="EMPTY" else "FIELLER_UNBOUNDED")
    if j<=5*se[4]:
        codes.add("J_LOW_SIGNAL")
    if s<=5*se[3]:
        codes.add("S_LOW_SIGNAL")
    rho=float(v[0,1]/(se[3]*se[4])) if se[3]>0 and se[4]>0 else None
    stats=dict(fields=list(FIELDS[:dim]),se=se.astype(np.float64).tolist(),
               covariance=cov.astype(np.float64).tolist(),bias=bias.astype(np.float64).tolist(),
               streams=parts,gap_correlation=rho,fieller=conf)
    if dim==6:
        gradient=2*np.array([1,-s/j],R)/j
        independent=(gradient**2)@np.diag(v)
        delta=gradient@v@gradient
        need(delta>=-1.e-12*independent)
        sector=np.array([-(gradient[0]+gradient[1]),*gradient],R)
        # An independent J estimate would still share the scalar vacuum.
        separate=sector[:2]@cov[:2,:2]@sector[:2]+sector[2]**2*cov[2,2]
        need(separate>=-1.e-12*max(1.e-30,independent))
        stats.update(separate_sector_se=math.sqrt(float(max(0,separate))),delta_se=math.sqrt(float(max(0,delta))),
                     no_covariance_se=math.sqrt(float(independent)))
        if se[5]==0:
            codes.add("NO_RATIO_SCATTER")
        if abs(bias[5])>.5*se[5]+1.e-12*max(1.,abs(y[5])):
            codes.add("RATIO_BIAS")
    report["uncertainty"]=stats
    report["flags"]=sorted(codes)
    if not codes and dim==6:
        report["accepted"]=True
        report["estimate"]=dict(value=y[5],se=float(se[5]))
    return report
