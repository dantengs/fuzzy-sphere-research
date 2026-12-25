"""Post-seal contact matrix elements and a separate variational sensitivity check."""
import math
import numpy as np
from scipy import linalg as la
from spectrum import unpack


REAL=np.longdouble
KEYS=("S","J","T")


def need(x):
    if not x:
        raise ArithmeticError("derived quantity check")


def sym(x):
    return (x+x.T)/2


def dense(x):
    return np.asarray(sym(x),float)


def coeff(root):
    return np.array(root["coefficients"],REAL)+np.array(root["low"],REAL)


def transformed(n,step,g,b,k):
    """Make the transformed pencil inside the original retained subspace."""
    u=2*n-1
    cutoff=step["cut"]
    size=len(step["metric"])
    lam,r=np.linalg.eigh(dense(g))
    sel=lam>lam[-1]*cutoff
    need(sum(sel)==step["rank"] and len(g)==size)
    frame=(r[:,sel]/np.sqrt(lam[sel])).astype(REAL)
    gram=dense(frame.T@g@frame)
    frame=frame@np.linalg.solve(np.linalg.cholesky(gram).T,np.eye(sum(sel))).astype(REAL)
    little=dense(frame.T@b@frame)
    second=dense(frame.T@k@frame)
    d,modes=np.linalg.eigh(little)
    energy=d+u
    for root,e in zip(step["roots"],energy):
        need(abs(e-root["energy"])<=1.e-7*max(1.,abs(e)))
    high=6*u
    denom=high*np.eye(len(d))-little
    numer=high*little-second
    z=la.eigvalsh(numer,denom,driver="gv",lower=False)+u
    need(np.all(z<=energy+1.e-6*np.maximum(1.,abs(energy))))
    return z,energy,frame@modes.astype(REAL)


def scalar(n,g,x,q,step,en,modes):
    """Connected response, including the full connected norm and cluster weights."""
    roots=step["roots"]
    ground=coeff(roots[0])
    ground/=np.sqrt(ground@g@ground)
    mean=ground@x@ground
    square=ground@q@ground-mean*mean
    length=float(np.sqrt(square)) if square>=0 else None
    flags=[]
    if square<0:
        flags.append("NEGATIVE_CONNECTED")
    if length is None or length<=1.e-12:
        flags.append("NO_NORM")
    if roots[0]["width"] is None:
        flags.append("NO_VACUUM_WIDTH")
    relative=roots[0]["width"]/length if "NO_NORM" not in flags and roots[0]["width"] is not None else None
    raw=dict(mean=float(mean),connected_sq=float(square),connected=length,
             r0_over_connected=relative,m=None,weight=None,multiplicity=0,
             cluster_weight=None,point=None,flags=flags)
    if len(roots)<2:
        flags.append("NO_S")
        return raw
    v=coeff(roots[1])
    v/=np.sqrt(v@g@v)
    overlap=(x-mean*g)@ground
    amp=float(abs(v@overlap))
    raw["m"]=amp
    if amp<=1.e-12:
        flags.append("NO_TRANSITION")
    gap=roots[1]["energy"]-roots[0]["energy"]
    if gap<=0:
        flags.append("NONPOSITIVE")
    if en[1]-en[0]<=1.e-8:
        flags.append("VACUUM_CLUSTER")
        return raw
    stop=2
    while stop<len(en) and en[stop]-en[stop-1]<=1.e-8:
        stop+=1
    raw["multiplicity"]=stop-1
    if stop>2:
        flags.append("S_CLUSTER")
    if "NO_NORM" not in flags:
        raw["weight"]=float(REAL(amp)**2/square)
        weights=modes[:,1:stop].T@overlap
        raw["cluster_weight"]=float((weights@weights)/square)
        if max(raw["weight"],raw["cluster_weight"])>1+1.e-6:
            flags.append("EXCESS_WEIGHT")
        if (raw["weight"]>raw["cluster_weight"]+1.e-6 or
            (stop==2 and abs(raw["weight"]-raw["cluster_weight"])>1.e-6)):
            flags.append("UNRESOLVED_WEIGHT")
    area=2*math.pi*(n-1)
    raw["point"]=n*n*amp/(area*area*(2*n-1))
    return raw


def calibrated(s0,s1,j0,t0):
    s=s1-s0 if s1 is not None else None
    j,t=j0-s0,t0-s0
    return dict(vacuum=s0,s=s,j=j,t=t,
                DeltaS_J=2*s/j if s is not None and min(s,j)>0 else None,
                DeltaS_T=3*s/t if s is not None and min(s,t)>0 else None,
                ratio=2*t/(3*j) if min(j,t)>0 else None)


def observe(raw,studies,x,q):
    """Study all cuts and depths. The transformed energies never replace the input."""
    n=raw[0]["n"]
    matrices={doc["sector"]:[sym(a) for a in unpack(doc)[1:]] for doc in raw}
    rows=[]
    anchors=studies[0]["channels"]
    for trial in studies:
        for d in range(8):
            row=dict(n=n,depth=d+1,cut=trial["cut"],original=trial["estimates"][d])
            overlaps={}
            shifted={}
            complete={}
            for key in KEYS:
                step=trial["channels"][key][d]
                size=len(step["metric"])
                gram=matrices[key][0]
                g,b,k=[matrix[:size,:size] for matrix in matrices[key]]
                z,energy,modes=transformed(n,step,g,b,k)
                complete[key]=z.tolist()
                shifted[key]=complete[key][:len(step["roots"])]
                overlaps[key]=[]
                for current,ref in zip(step["roots"],anchors[key][7]["roots"]):
                    a,c=coeff(current),coeff(ref)
                    val=(a@gram[:size]@c)**2/((a@g@a)*(c@gram@c))
                    need(0<=val<=1+1.e-6)
                    overlaps[key].append(float(val))
                if key=="S":
                    row["contact"]=scalar(n,g,sym(x[:size,:size]),sym(q[:size,:size]),step,energy,modes)
            row["fidelity"]=overlaps
            row["energies"]=shifted
            row["all_energies"]=complete
            a=shifted["S"]
            row["filtered"]=calibrated(a[0],a[1] if len(a)>1 else None,shifted["J"][0],shifted["T"][0])
            rows.append(row)
    return rows
