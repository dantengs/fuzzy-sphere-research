"""Frozen Gram subspaces and nested additions for the boundary study."""
import numpy as np

from spectrum import SECTORS, PRIMARY, CUTS, DEPTH, check, width
from check_rows import verify


LD=np.longdouble
MODES=("parent","inside","outside","total","split")
FIELDS=("lengths","G","B","K")


def largest(a):
    return float(np.max(np.abs(a)))


def compare(x,y,tol):
    x,y=np.asarray(x,LD),np.asarray(y,LD)
    check(x.shape==y.shape and np.isfinite(x).all() and np.isfinite(y).all())
    peak=largest((x-y)/np.maximum(1.,np.maximum(np.abs(x),np.abs(y))))
    check(peak<tol)
    return peak


def field(a,b,shape):
    hi,lo=np.asarray(a,LD),np.asarray(b,LD)
    check(hi.shape==lo.shape==shape and np.isfinite(hi).all() and np.isfinite(lo).all())
    check(np.all(np.abs(lo)<=np.maximum(1.,np.abs(hi))*1.e-15))
    v=hi+lo
    check(np.array_equal(v.astype(float),hi) and np.array_equal(v-hi,lo))
    return v


def decode(a,shape):
    check(set(a)=={"hi","lo"})
    return field(a["hi"],a["lo"],shape)


def pack(v):
    hi=np.asarray(v,float)
    lo=np.asarray(v-hi,float)
    check(np.array_equal(hi.astype(LD)+lo,v))
    return dict(hi=hi.tolist(),lo=lo.tolist())


def symmetric(a):
    return (a+a.T)*.5


def psd(a):
    scale=max(1.,largest(a))
    check(largest(a-a.T)<1.e-9*scale)
    val=np.linalg.eigvalsh(np.asarray(symmetric(a),float))
    check(val[0]>=-1.e-8*scale)


def fix(g,w):
    eye=np.identity(w.shape[1])
    # Two passes using the original Gram matrix. No rank decision here.
    for _ in range(2):
        metric=w.T@g@w
        lower=np.linalg.cholesky(np.asarray(symmetric(metric),float))
        w=w@np.linalg.solve(lower.T,eye).astype(LD)
    check(largest(w.T@g@w-eye)<2.e-6)
    return w


def solve(n,key,g0,b0,k,mode,cut):
    """No re-diagonalization of the enlarged Gram to discard old directions."""
    check(key in SECTORS and cut in CUTS and (mode=="direct" or mode in MODES))
    direct=mode=="direct"
    check(direct==(k is not None))
    take=2 if key=="S" else 1
    g,h=symmetric(g0),symmetric(b0)
    dim=len(g)
    old=dim if direct else dim-2*take
    check(old>0 and g.shape==h.shape==(dim,dim))
    flags=[]
    details=[]

    def retain(metric,rcond,prior=None):
        ev,u=np.linalg.eigh(np.array(symmetric(metric),float))
        check(ev[0]>=-2.e-7*max(1.,abs(ev[-1])))
        bound=float(rcond*(ev[-1] if prior is None else prior))
        check(bound>0)
        keep=ev>bound
        if min(abs(ev-bound))<=.01*bound:
            flags.append("METRIC_EDGE_"+str(len(details)))
        details.append(dict(bound=bound,values=ev.tolist()))
        return np.asarray(u[:,keep]/np.sqrt(ev[keep]),LD)

    w0=retain(g[:old,:old],cut if direct else PRIMARY)
    check(w0.shape[1]>0)
    w=np.zeros((dim,w0.shape[1]),dtype=LD)
    w[:old]=w0
    w=fix(g,w)
    added=[]
    if not direct:
        z=np.eye(dim,dtype=LD)[:,old:]
        i,o=z[:,:take],z[:,take:]
        blocks=dict(parent=[],inside=[i],outside=[o],total=[i+o],split=[i,o])
        for step,v in enumerate(blocks[mode]):
            scale=max(1.,float(np.linalg.eigvalsh(np.asarray(symmetric(v.T@g@v),float))[-1]))
            y=v.copy()
            for _ in range(2):
                y-=w@(w.T@(g@y))
            change=retain(y.T@g@y,cut,scale)
            new=change.shape[1]
            added.append(new)
            if new<take:
                flags.append("DEFLATED_"+str(step))
            if new:
                w=fix(g,np.column_stack((w,y@change)))
    small=symmetric(w.T@h@w)
    roots,rot=np.linalg.eigh(np.asarray(small,float))
    rank=len(roots)
    count=min(take,rank)
    if count<take:
        flags.append("MISSING")
    c=w@np.asarray(rot[:,:count],LD)
    en=[]
    signed=[] if direct else None
    for j in range(count):
        x=c[:,j]
        x/=np.sqrt(x@g@x)
        e=x@h@x
        check(abs(roots[j]-e)<=2.e-6*max(1.,abs(e)))
        en.append(float(e+(2*n-1)))
        defect=largest(w.T@(h@x-e*(g@x)))
        check(defect<2.e-6*max(1.,abs(e)))
        if defect>1.e-7:
            flags.append("GALERKIN_"+str(j))
        if direct:
            r2=float(x@(symmetric(k)@x)-2*e*(x@(h@x))+e*e*(x@(g@x)))
            if r2<0:
                flags.append(("NEGATIVE_K_" if r2 < -1.e-7 else "ROUNDING_K_")+str(j))
            signed.append(r2)
    item=dict(rank=rank,added=added,energy=en,variance=signed,coeff=pack(c),
              flags=flags,metrics=details)
    check(verify(g0,b0,k,n,key,item,mode,cut)==count)
    return item


def estimates(n,group):
    check(set(group)==set(SECTORS))
    flags=[a+"_"+f for a in SECTORS for f in group[a]["flags"]]
    a,j,t=(group[k]["energy"] for k in SECTORS)
    e0=a[0]
    s=a[1]-e0 if len(a)==2 else None
    j,t=j[0]-e0,t[0]-e0
    for name,x in zip(SECTORS,(s,j,t)):
        if x is None or x<=0:
            flags.append(name+"_GAP")
    valid=s is not None and s>0
    dj=2*s/j if valid and j>0 else None
    dt=3*s/t if valid and t>0 else None
    rho=2*t/(3*j) if j>0 and t>0 else None
    if None not in (dj,dt,rho):
        compare(dt*rho,dj,1.e-12)
    return dict(n=n,vacuum=e0,s=s,j=j,t=t,DeltaS_J=dj,DeltaS_T=dt,ratio=rho,flags=flags)


def make_line(n,group,**extras):
    return dict(**extras,channels=group,estimates=estimates(n,group))


def nested(n,all_rows,leg):
    output=[]
    for cut in CUTS:
        last={}
        for mode in MODES:
            group={k:solve(n,k,*all_rows[k],None,mode,cut) for k in SECTORS}
            parent=("inside" if mode=="split" else "parent")
            if mode!="parent":
                for key,r in group.items():
                    prev=last[parent][key]
                    check(r["rank"]>=prev["rank"])
                    for idx,(x,y) in enumerate(zip(r["energy"],prev["energy"])):
                        check(x<=y+1.e-6)
                        if x>y+1.e-8:
                            r["flags"].append("UP_ROUNDOFF_"+str(idx))
            last[mode]=group
            output.append(make_line(n,group,leg=leg,mode=mode,cut=cut))
    return output


def direct(n,all_rows,kind,leg=None):
    output=[]
    for cut in CUTS:
        previous={}
        for d in range(1,DEPTH+1):
            group={}
            for key in SECTORS:
                step=width(n,key)
                branches=min(3,step) if kind=="common" else step
                ix=[j*step+i for j in range(d) for i in range(branches)]
                parts=[x[np.ix_(ix,ix)] for x in all_rows[key]]
                r=solve(n,key,*parts,"direct",cut)
                if d>1:
                    for j,(a,b) in enumerate(zip(r["energy"],previous[key]["energy"])):
                        if a>b+1.e-7:
                            r["flags"].append("NONNESTED_"+str(j))
                group[key]=r
            previous=group
            output.append(make_line(n,group,kind=kind,leg=leg,depth=d,cut=cut))
    return output


def difference(a,b):
    flags=[]
    def changed(x,y):
        return ((x is None)!=(y is None) or
                (x is not None and abs(x-y)>=1.e-6*max(1.,abs(x),abs(y))))
    for key in SECTORS:
        x,y=a["channels"][key],b["channels"][key]
        if x["rank"]!=y["rank"] or x["added"]!=y["added"]:
            flags.append(key+"_RANK")
        for j,(u,v) in enumerate(zip(x["energy"],y["energy"])):
            if changed(u,v):
                flags.append(key+"_E_"+str(j))
        for j,(u,v) in enumerate(zip(x["variance"] or [],y["variance"] or [])):
            if changed(u,v):
                flags.append(key+"_K_"+str(j))
    for key in ("s","j","t","DeltaS_J","DeltaS_T","ratio"):
        if changed(a["estimates"][key],b["estimates"][key]):
            flags.append(key)
    return flags
