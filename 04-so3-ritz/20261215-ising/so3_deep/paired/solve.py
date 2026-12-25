"""Separate irreducible Ritz solves with a common ensemble and vacuum."""
import math
import numpy as np

from joint import analyze
from measure import R, SECTORS, GROUPS, SEEDS, demand, row_width, unpacked, packed


CUTS=(1.e-8,1.e-7,1.e-9)
PRIMARY=(8,CUTS[0],"joint")


def sym(x):
    return .5*(x+x.T)


def maxabs(x):
    return float(np.max(abs(x)))


def eigen(g0,b0,n,key,cut):
    demand(g0.dtype==b0.dtype==R and g0.shape==b0.shape==(len(g0),len(g0)))
    demand(np.isfinite(g0).all() and np.isfinite(b0).all() and maxabs(g0-g0.T)<1.e-10)
    g,h=sym(g0),sym(b0)
    eig,v=np.linalg.eigh(g.astype(np.float64))
    demand(eig[0]>=-1.e-10*max(1.,eig[-1]))
    flags=[]
    bound=cut*eig[-1]
    if eig[-1]<=0:
        return dict(energy=[],rank=0,flags=["ZERO_METRIC"],eig=eig,v=v)
    if np.min(abs(eig-bound))<=.01*bound:
        flags.append("METRIC_EDGE")
    keep=eig>bound
    w=(v[:,keep]/np.sqrt(eig[keep])).astype(R)
    rank=int(keep.sum())
    gram=sym(w.T@g@w)
    l=np.linalg.cholesky(gram.astype(np.float64))
    w=w@np.linalg.solve(l.T,np.eye(rank)).astype(R)
    demand(maxabs(w.T@g@w-np.eye(rank))<=2.e-6)
    en,z=np.linalg.eigh(sym(w.T@h@w).astype(np.float64))
    take=min(rank,3 if key=="S" else 2)
    c=w@z[:,:take].astype(R)
    energies=[]
    for i in range(take):
        u=c[:,i]
        u/=np.sqrt(u@g@u)
        e=u@h@u
        demand(abs(e-en[i])<1.e-6*max(1.,abs(e)))
        demand(maxabs(w.T@(h@u-e*(g@u)))<2.e-6*max(1.,abs(e)))
        energies.append(float(e+2*n-1))
    if energies[0]<-1.e-7:
        flags.append("NEGATIVE_ENERGY")
    return dict(energy=energies,rank=rank,c=c,eig=eig,v=v,flags=flags)


def source(n,raw,depth,which):
    demand(which in ("pooled","first","second"))
    select={"pooled":slice(None),"first":slice(0,GROUPS),"second":slice(GROUPS,None)}[which]
    ids=["seed%d.g%03d"%(seed,j) for seed in SEEDS for j in range(GROUPS)][select]
    obs={}
    fixed={}
    for k in SECTORS:
        b=row_width(n,k)
        keep=(depth*b)//8
        data=unpacked(raw[k+"_blocks"])
        gram=unpacked(raw[k+"_exact"])
        demand(data.shape==(GROUPS*len(SEEDS),2,b,b) and gram.shape==(b,b))
        obs[k]=dict(stream="patterns",ids=ids.copy(),values=np.ascontiguousarray(
            data[select,:,:keep,:keep]))
        fixed[k]=np.ascontiguousarray(gram[:keep,:keep])
    return obs,fixed


def reader(n,fixed,mode,cut,verify=None):
    demand(mode in ("joint","fixed") and cut in CUTS)
    def solve(means,detail=False):
        channels={}
        flags=[]
        for k in SECTORS:
            g=means[k][0] if mode=="joint" else fixed[k]
            # The random shifted insertion includes -U times the sampled
            # Gram in BOTH modes. Only the generalized metric changes.
            h=means[k][1]
            item=eigen(g,h,n,k,cut)
            if verify is not None:
                verify(g,h,n,k,cut,item)
            channels[k]=item
            flags.extend(k+"_"+tag for tag in item["flags"])
        a,j=(channels[k] for k in SECTORS)
        value=None
        if a["rank"]>=2 and j["rank"]>=1:
            value=a["energy"][:2]+j["energy"][:1]
        result=dict(energy=value,ranks=[a["rank"],j["rank"]],flags=flags)
        return (result,channels) if detail else result
    return solve


def fluctuation(x):
    x=np.asarray(x,R)
    m=len(x)
    v=x-x.mean()
    return float(np.sqrt(v@v/(m*(m-1))))


def summary(x):
    x=np.asarray(x,R)
    z=np.abs(x)
    mass=z.sum()
    return dict(mean=float(x.mean()),se=fluctuation(x),
                sign=float(x.sum()/mass) if mass else None,
                eff=float(mass**2/(x@x)) if mass else None,
                maximum=float(np.max(z)/mass) if mass else None)


def project(x,u):
    return (x@u)@u


def diagnostics(n,raw,obs,solve,mode,cut,which):
    full={k:x["values"].mean(axis=0,dtype=R) for k,x in obs.items()}
    point,channels=solve(full,True)
    flags=[]
    detail={}
    for k,sol in channels.items():
        g,b=obs[k]["values"].transpose(1,0,2,3)
        a=sol["eig"]
        v=sol["v"].astype(R)
        rc=sol["rank"]
        antisym=b-b.swapaxes(1,2)
        gavg=g.mean(axis=0)
        mean=antisym.mean(axis=0)
        err=antisym.std(axis=0,ddof=1)/np.sqrt(len(b))
        # Keep the actual raw asymmetry. The population identity only
        # applies to the complete sum over occupation patterns.
        ratio=np.abs(mean)/(err+1.e-12*max(1.,maxabs(b)))
        item=dict(rank=rc,metric=a.tolist(),energy=sol["energy"],
                  antisymmetry=maxabs(mean),asymmetry_z=maxabs(ratio))
        # Bind the actual axes for independent cross-node replay, including
        # nearly degenerate and discarded metric eigenspaces.
        item["frame"]=sol["v"].astype(np.float64).tolist()
        item["coeff"]=packed(sol["c"]).tolist() if rc else None
        detail[k]=item
        if maxabs(ratio)>8.:
            flags.append(k+"_ASYMMETRY")
        if not rc:
            continue
        ref=(project(g,v[:,-1])-a[-1]) if mode=="joint" else 0.
        near=[]
        for i in [len(a)-rc-1,len(a)-rc]:
            if i<0:
                continue
            delta=float(a[i]-cut*a[-1])
            noise=fluctuation(project(g,v[:,i])-a[i]-cut*ref) if mode=="joint" else 0.
            near.append(dict(index=i,delta=delta,se=noise))
            if abs(delta)<=3*noise:
                flags.append(k+"_RANK_MARGIN")
        item["threshold"]=near
        influence=[]
        for j,en in enumerate(sol["energy"]):
            u=sol["c"][:,j]
            vec=project(b,u)
            if mode=="joint":
                vec=vec-(en-2*n+1)*project(g,u)
            influence.append(vec)
            if j:
                sep=sol["energy"][j]-sol["energy"][j-1]
                if sep<=3*fluctuation(vec-influence[j-1])+1.e-9:
                    flags.append(k+"_SEPARATION")
        item["influence"]=[summary(x) for x in influence]
        if which=="pooled" and mode=="joint":
            strat=unpacked(raw[k+"_layers"])
            m=gavg.shape[0]
            layer=[]
            for x in strat:
                data=x[:,:,:m,:m]
                row=[]
                for j,en in enumerate(sol["energy"]):
                    u=sol["c"][:,j]
                    r=project(data[:,1],u)-(en-2*n+1)*project(data[:,0],u)
                    row.append(summary(r))
                layer.append(row)
            item["by_stratum"]=layer
    return dict(channels=detail,flags=sorted(set(flags)),available=point["energy"] is not None)


def one(n,raw,depth,cut,mode,which,inspect=None,independent=None):
    obs,fixed=source(n,raw,depth,which)
    fn=reader(n,fixed,mode,cut)
    outcome=analyze(obs,fn)
    if inspect is not None:
        # Same deterministic solver callback for bitwise replay of each
        # archive value, plus an independent generalized Ritz reconstruction.
        audit=reader(n,fixed,mode,cut,verify=independent)
        demand(inspect(obs,audit,outcome)==len(obs["S"]["ids"]))
    status=diagnostics(n,raw,obs,fn,mode,cut,which)
    flags=sorted(set(status["flags"]+outcome["flags"]))
    est=outcome["estimate"]
    if est is not None and est["se"]<=1.e-10*max(1.,abs(est["value"])):
        flags.append("NUMERICAL_FLOOR")
    return dict(n=n,depth=depth,cut=cut,mode=mode,batch=which,
                statistics=outcome,diagnostics=status,flags=flags,
                resolved=not flags and outcome["accepted"])


def combined(n,raw,inspect=None,independent=None):
    rows=[]
    for mode in ("joint","fixed"):
        for cut in CUTS:
            for depth in range(1,9):
                rows.append(one(n,raw,depth,cut,mode,"pooled",inspect,independent))
    main,=[r for r in rows if (r["depth"],r["cut"],r["mode"])==PRIMARY]
    copies=[one(n,raw,*PRIMARY,i,inspect,independent) for i in ("first","second")]
    reasons=main["flags"].copy()
    confirm=None
    if not all(r["resolved"] for r in copies):
        reasons.append("REPLICA_UNRESOLVED")
    else:
        a,b=[r["statistics"]["estimate"] for r in copies]
        confirm=abs(a["value"]-b["value"])/math.hypot(a["se"],b["se"])
        if confirm>4:
            reasons.append("REPLICA_DISAGREEMENT")
    accepted=not reasons and main["resolved"]
    return dict(n=n,rows=rows,replicates=copies,replicate_z=confirm,
                reasons=reasons,accepted=accepted,
                report=main["statistics"]["estimate"] if accepted else None)
