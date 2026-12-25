"""Compare independently sealed producers. No result from here is an input to a trial."""
from hashlib import sha256
import json
import math
from pathlib import Path
import zipfile

import os
# Keep the canonical rank/energy replay independent of the node selected by Slurm.
os.environ["OPENBLAS_CORETYPE"]="Haswell"

import numpy as np
from scipy.linalg import eigh, eigvalsh

import check_draw
import check_joint as cj
import check_diagnostics
import decision

R=np.longdouble
F=np.float64
CUTS=(1.e-8,1.e-7,1.e-9)
PRIMARY=(8,CUTS[0],"joint")
CHECKS=["source-binding","occupation-histogram","integer-sampling","stratum-matrices",
        "reverse-orientation","deterministic-total","independent-spectrum","all-deletions",
        "full-covariance","uncertainty-flags","replicates"]


def require(ok):
    if not ok:
        raise ArithmeticError("paired audit mismatch")


def digest(b):
    return sha256(b).hexdigest()


def compact(data):
    return json.dumps(data,allow_nan=False,sort_keys=True,separators=(",",":")).encode("ascii")


def distinct(pairs):
    obj=dict(pairs)
    require(len(pairs)==len(obj))
    return obj


def raw_input(path):
    h=sha256()
    with path.open("rb") as f:
        for z in iter(lambda:f.read(1024*1024),b""):
            h.update(z)
    return h.hexdigest()


def arrays(folder,sizes,n):
    path=folder/"raw.npz"
    with zipfile.ZipFile(path) as f:
        names=f.namelist()
        require(len(set(names))==len(names)>0)
        require(all(k.endswith(".npy") and k.partition("_")[0] in {str(j) for j in sizes}
                    for k in names))
    with np.load(path,allow_pickle=False) as data:
        prefix=str(n)+"_"
        workspace={k[len(prefix):]:data[k] for k in data.files if k.startswith(prefix)}
        require(len(data.files)==len(names))
    return workspace


def unpack(x):
    require(x.dtype==F and x.shape[0]==2)
    return x[0].astype(R)+x[1]


def roots(g,b,n,k,cut):
    """Independent compressed generalized eigenproblem using raw observation means."""
    g,b=((a+a.T)/2 for a in (g,b))
    v,Q=eigh(np.asarray(g,dtype=F),lower=False,driver="ev")
    require(v[0]>=-1.e-10*max(1.,v[-1]))
    if v[-1]<=0:
        return dict(rank=0,flags=[k+"_ZERO_METRIC"],energy=[])
    ix=v>cut*v[-1]
    flags=[k+"_METRIC_EDGE"] if np.any(abs(v-cut*v[-1])<=.01*cut*v[-1]) else []
    x=Q[:,ix].astype(R)
    def part(M):
        y=x.T@(M@x)
        return np.asarray((y+y.T)/2,dtype=F)
    rank=int(ix.sum())
    last=min(rank,3 if k=="S" else 2)-1
    w=eigvalsh(part(b),part(g),driver="gvx",lower=False,subset_by_index=(0,last))
    energies=(w.astype(R)+(2*n-1)).astype(F).tolist()
    if energies[0]<-1.e-7:
        flags.append(k+"_NEGATIVE_ENERGY")
    return dict(rank=rank,flags=flags,energy=energies)


def close(x,y):
    a,b=np.asarray(x,R),np.asarray(y,R)
    require(a.shape==b.shape and np.isfinite(a).all() and np.isfinite(b).all())
    require(np.all(abs(a-b)<=R("2e-6")*np.maximum(1,abs(b))))


def check_point(n,cut,mode,means,fixed,row,base=None):
    sa,ja=[roots(means[k][0] if mode=="joint" else fixed[k],means[k][1],n,k,cut)
           for k in ("S","J")]
    ranks=[sa["rank"],ja["rank"]]
    flags=sa["flags"]+ja["flags"]
    require(row["ranks"]==ranks)
    if ranks[0]<2 or ranks[1]<1:
        require(row["values"] is None)
        flags.append("MISSING")
    else:
        y=row["values"]
        require(len(y)==6)
        close(y[:3],sa["energy"][:2]+ja["energy"][:1])
        e0,es,ej=map(R,y[:3])
        s,j=es-e0,ej-e0
        require(y[3:]==[float(s),float(j),float(2*s/j) if min(s,j)>0 else None])
        if s<=0:
            flags.append("S_NONPOSITIVE")
        if j<=0:
            flags.append("J_NONPOSITIVE")
    if base is not None and base!=ranks:
        flags.append("RANK_CHANGED")
    require(row["flags"]==flags)
    return sa,ja


def reverse_values(n,mode,cut,sample,metric,target):
    """Solve with independently aggregated reverse contractions before comparison."""
    s,j=[roots(sample[k][0] if mode=="joint" else metric[k],sample[k][1],n,k,cut)
         for k in ("S","J")]
    require([s["rank"],j["rank"]]==target["ranks"])
    require([f for f in target["flags"] if f.endswith(("_METRIC","_ENERGY","_EDGE"))]
            ==s["flags"]+j["flags"])
    if s["rank"]<2 or j["rank"]<1:
        require(target["values"] is None)
        return None
    e0,es,ej=map(R,s["energy"][:2]+j["energy"][:1])
    ds,dj=es-e0,ej-e0
    row=[e0,es,ej,ds,dj]
    require((ds>0)==(target["values"][3]>0) and (dj>0)==(target["values"][4]>0))
    close(row,target["values"][:5])
    if ds>0 and dj>0:
        row.append(2*ds/dj)
        close(row[-1],target["values"][-1])
    return row


def reverse_uncertainty(values,stats):
    """Recompute all entries, including the actual nonlinear ratio scatter."""
    if any(y is None for y in values):
        require(stats["uncertainty"] is None)
        return
    d=min(map(len,values))
    y=np.array([r[:d] for r in values],R)
    m=len(y)-1
    mean=y[1:].mean(axis=0)
    dx=(y[1:]-mean)*np.sqrt(R(m-1)/m)
    dx[:,np.ptp(y[1:],axis=0)==0]=0
    v=dx.T@dx
    sd=np.sqrt(v.diagonal())
    recorded=stats["uncertainty"]
    close(sd,recorded["se"])
    close(v,recorded["covariance"])
    close((m-1)*(mean-y[0]),recorded["bias"])
    # The numerical tolerance for eigenvalues cannot decide whether noise
    # is resolved. Independently rebuild all decision-sensitive flags.
    labels=set()
    reverse={"patterns":[dict(values=np.asarray(r,dtype=F).tolist()) for r in y[1:]]}
    zy=y[0].astype(F).astype(R)
    summary,errors=cj.statistics(zy,reverse,labels)
    checked={"NO_RATIO_SCATTER","RATIO_BIAS","S_LOW_SIGNAL","J_LOW_SIGNAL",
             "FIELLER_UNBOUNDED","FIELLER_EMPTY"}
    require(summary["fieller"]["kind"]==recorded["fieller"]["kind"])
    require(checked.intersection(stats["flags"])==labels)
    if d<6:
        return None
    ratio=float(zy[5])
    err=float(errors[5])
    floor=err<=1.e-10*max(1.,abs(ratio))
    zero=err==0.
    require(zero==("NO_RATIO_SCATTER" in stats["flags"]))
    trial=stats["full"]["values"][-1]
    require(floor==(recorded["se"][5]<=1.e-10*max(1.,abs(trial))))
    return dict(value=ratio,se=err,floor=floor,zero=zero)



def reverse_diagnostics(n,mode,cut,rev,metric,diag):
    """Recheck all three flags on independent raw blocks, including unsymmetrized B.

    Keep the verified archived directions fixed to make degenerate eigenspaces
    unambiguous. Reconstruct central spectra and fluctuations on the reverse
    blocks. This checks decisions, not derivatives of the varying Ritz space.
    """
    flags=set()
    for k,x in rev.items():
        gram,h=x[:,0],x[:,1]
        g=gram.mean(axis=0) if mode=="joint" else metric[k]
        ch=diag["channels"][k]
        skew=h-h.transpose(0,2,1)
        mu=abs(skew.mean(axis=0))
        err=skew.std(axis=0,ddof=1)/np.sqrt(len(x))
        guard=1.e-12*max(1.,float(np.max(abs(h))))
        if float(np.max(mu/(err+guard)))>8.:
            flags.add(k+"_ASYMMETRY")
        if not ch["rank"]:
            continue
        def err1(a):
            return float(np.std(a,ddof=1)/np.sqrt(len(a)))
        def quadratic(blocks,v):
            return (blocks@v)@v
        a=eigvalsh(np.asarray((g+g.T)/2,F),driver="ev",lower=False)
        frame=np.asarray(ch["frame"],R)
        keep=len(a)-ch["rank"]
        for j in range(max(0,keep-1),keep+1):
            noise=0.
            if mode=="joint":
                noise=err1(quadratic(gram,frame[:,j])-cut*quadratic(gram,frame[:,-1]))
            if abs(a[j]-cut*a[-1])<=3*noise:
                flags.add(k+"_RANK_MARGIN")
        poles=roots(g,h.mean(axis=0),n,k,cut)
        require(poles["rank"]==ch["rank"])
        levels=poles["energy"]
        coeff=unpack(np.asarray(ch["coeff"],F))
        for j,e in enumerate(levels):
            u=coeff[:,j]
            y=quadratic(h,u)
            if mode=="joint":
                y=y-(e-2*n+1)*quadratic(gram,u)
            if j and e-levels[j-1]<=3*err1(y-last)+1.e-9:
                flags.add(k+"_SEPARATION")
            last=y
    require(sorted(flags)==diag["flags"])


def replay_row(n,raw,row,rebuilt,ref,decisions=None):
    """Rebuild every retained mean from the independently checked paired group table."""
    depth,cut,mode,batch=[row[x] for x in ("depth","cut","mode","batch")]
    select={"pooled":slice(None),"first":slice(0,64),"second":slice(64,None)}[batch]
    ids=["seed%d.g%03d"%(seed,j) for seed in (492017263,859133679) for j in range(64)][select]
    require(row["n"]==n and ids==sorted(set(ids)))
    m=len(ids)
    obs,tab,fixed={},{},{}
    rev,metric={},{}
    for k in ("S","J"):
        b=depth*((n-1)//2 if k=="S" else 1)
        tab[k]=np.ascontiguousarray(unpack(raw[k+"_blocks"])[select,:,:b,:b])
        fixed[k]=np.ascontiguousarray(unpack(raw[k+"_exact"])[:b,:b])
        rev[k]=np.ascontiguousarray(rebuilt[k][select,:,:b,:b])
        metric[k]=np.ascontiguousarray(unpack(ref[k+"_exact"])[:b,:b])
        obs[k]=dict(ids=ids,stream="patterns",values=tab[k])
    stats=row["statistics"]
    full=stats["full"]
    require(set(stats["deletions"])=={"patterns"})
    deleted=stats["deletions"]["patterns"]
    require([r["id"] for r in deleted]==ids)
    require(set(full)=={"ranks","values","flags"})
    require(all(set(r)==set(full)|{"id"} for r in deleted))
    require(decision.check(n,mode,cut,tab,fixed,stats)==m+1)
    means={k:x.mean(axis=0) for k,x in tab.items()}
    first=check_point(n,cut,mode,means,fixed,full)
    totals={k:x.sum(axis=0,dtype=R) for k,x in rev.items()}
    rmeans={k:v/m for k,v in totals.items()}
    comparison=[reverse_values(n,mode,cut,rmeans,metric,full)]
    codes=set(full["flags"])
    failed=[]
    for i,r in enumerate(deleted):
        # Re-sum retained data. No cancellation from a subtracted large group.
        sample={k:np.delete(x,i,axis=0).mean(axis=0) for k,x in tab.items()}
        check_point(n,cut,mode,sample,fixed,r,full["ranks"])
        rmean={k:(totals[k]-rev[k][i])/(m-1) for k in totals}
        comparison.append(reverse_values(n,mode,cut,rmean,metric,r))
        codes.update(r["flags"])
        if r["flags"]:
            failed.append(["patterns",r["id"],r["flags"]])
    estimated=details=None
    if all(r["values"] is not None for r in [full]+deleted):
        width=5 if any(r["values"][-1] is None for r in [full]+deleted) else 6
        y=np.array(full["values"][:width],R)
        details,sd=cj.statistics(y,{"patterns":deleted},codes)
        if width==6 and not codes:
            estimated=dict(value=y[-1],se=sd[-1])
    cj.match(stats,dict(fields=cj.FIELDS,full=full,deletions={"patterns":deleted},
                       failures=failed,estimate=estimated,uncertainty=details,
                       accepted=estimated is not None,flags=sorted(codes)))
    reverse=reverse_uncertainty(comparison,stats)
    check_diagnostics.check(n,raw,obs,fixed,mode,cut,batch,row["diagnostics"])
    diag=row["diagnostics"]
    reverse_diagnostics(n,mode,cut,rev,metric,diag)
    require(diag["available"]==(full["values"] is not None))
    for k,pos in zip(("S","J"),first):
        require(pos["rank"]==diag["channels"][k]["rank"])
        close(pos["energy"],diag["channels"][k]["energy"])
    reasons=sorted(set(diag["flags"]+stats["flags"]))
    e=stats["estimate"]
    if e is not None:
        require(reverse is not None)
        if reverse["floor"]:
            reasons.append("NUMERICAL_FLOOR")
    if decisions is not None:
        decisions.append(reverse if not reasons and e is not None else None)
    require(row["flags"]==reasons and row["resolved"] is (not reasons and stats["accepted"]))
    return m


def population(n,key,cut,declared,rebuilt):
    true=roots(*rebuilt,n,key,cut)
    item=roots(*declared,n,key,cut)
    require(true["rank"]==item["rank"] and true["flags"]==item["flags"])
    close(true["energy"],item["energy"])
    return item


def replicate_check(records,independent):
    require(len(records)==len(independent)==2)
    require([r["resolved"] for r in records]==[v is not None for v in independent])
    if None in independent:
        return None,"REPLICA_UNRESOLVED"
    def gap(pair):
        x,y=pair
        return abs(x["value"]-y["value"])/math.hypot(x["se"],y["se"])
    z=gap([r["statistics"]["estimate"] for r in records])
    cross=gap(independent)
    require((z>4)==(cross>4))
    return z,("REPLICA_DISAGREEMENT" if cross>4 else None)


def assess(n,sample,ref,extra,report):
    require(report["n"]==n and (n<=6)==(extra is not None))
    if extra is not None:
        require(all(t[:2] in ("S_","J_") for t in extra))
        extra={k:{a[2:]:v for a,v in extra.items() if a.startswith(k+"_")} for k in ("S","J")}
    rebuilt,reconstructed,counts=check_draw.check(n,sample,ref,extra)
    expected=[(d,c,m,"pooled") for m in ("joint","fixed") for c in CUTS for d in range(1,9)]
    expected.extend([(*PRIMARY,b) for b in ("first","second")])
    rows=report["rows"]+report["replicates"]
    require(len(report["rows"])==48 and len(report["replicates"])==2)
    require([(r["depth"],r["cut"],r["mode"],r["batch"]) for r in rows]==expected)
    decisions=[]
    deletions=sum(replay_row(n,sample,r,rebuilt,ref,decisions) for r in rows)
    require(len(decisions)==50 and [d is not None for d in decisions]==[r["resolved"] for r in rows])
    require(deletions==48*128+2*64)
    solves=2*(len(rows)+deletions)
    require(report["checked_solves"]=={"S":solves,"J":solves})
    main=rows[expected.index((*PRIMARY,"pooled"))]
    reps=report["replicates"]
    reasons=main["flags"].copy()
    z,repflag=replicate_check(reps,decisions[-2:])
    if repflag:
        reasons.append(repflag)
    accepted=not reasons and decisions[expected.index((*PRIMARY,"pooled"))] is not None
    require(accepted is report["accepted"] and report["reasons"]==reasons)
    cj.match(report["replicate_z"],z)
    require(report["report"]==(main["statistics"]["estimate"] if accepted else None))
    # Only the post-trial verifier can access the population sum.
    total={k:unpack(ref[k+"_total"]) for k in ("S","J")}
    control=[]
    for cut in CUTS:
        for depth in range(1,9):
            sectors={}
            for k in ("S","J"):
                b=depth*((n-1)//2 if k=="S" else 1)
                sectors[k]=population(n,k,cut,total[k][:,:b,:b],reconstructed[k][:,:b,:b])
            control.append(dict(depth=depth,cut=cut,channels=sectors))
    counts.update(rows=len(rows),deletions=deletions,sector_solves=solves,reverse_solves=solves,
                  canonical_ensembles=solves//2,control_sectors=48)
    return dict(n=n,counts=counts,population=control,report_sha256=digest(compact(report)))


def verify_meta(doc,spec,raw_hash):
    require(doc["measurements"]==raw_hash and doc["meta"]==spec)
    require(len(spec)>0 and all(type(h) is str and len(h)==64 and
                                all(c in "0123456789abcdef" for c in h) for h in spec.values()))


def run(label,inputs,out):
    case=json.loads(Path(__file__).with_name("cases.json").read_bytes(),object_pairs_hook=distinct)
    sizes=case["sizes"]
    checks=CHECKS+(["explicit"] if max(sizes)<=6 else [])
    require(sizes==sorted(set(sizes)) and 3<=min(sizes)<=max(sizes)<=12)
    require(case["checks"]==checks and set(inputs)==set(case["inputs"])==set(case["hashes"]))
    jobs,hashes,measurements,computed={},{},{},{}
    for name,folder in inputs.items():
        require(sorted(x.name for x in folder.iterdir())==["raw.npz","result.json"])
        content=(folder/"result.json").read_bytes()
        hashes[name]=digest(content)
        measurements[name]=raw_input(folder/"raw.npz")
        doc=json.loads(content,object_pairs_hook=distinct)
        spec=case["inputs"][name]
        require(set(doc)=={"schema","case","label","meta","measurements","rows"})
        require(doc["schema"]=="so3-paired/1" and name==doc["label"] and spec==doc["case"])
        verify_meta(doc,case["hashes"][name],measurements[name])
        mode=spec["kind"]
        if mode=="sample":
            require([r["n"] for r in doc["rows"]]==spec["sizes"])
            for r in doc["rows"]:
                require(r["n"] not in computed)
                computed[r["n"]]=r
        else:
            require(doc["rows"]==[])
        for n in spec["sizes"]:
            require(mode not in jobs.setdefault(n,{}))
            jobs[n][mode]=(folder,spec["sizes"])
    require(sorted(jobs)==sorted(computed)==sizes)
    rows=[]
    for n in sizes:
        group=jobs[n]
        require(set(group)==({"sample","reverse","explicit"} if n<=6 else {"sample","reverse"}))
        def fetch(kind):
            return arrays(*group[kind],n) if kind in group else None
        rows.append(assess(n,fetch("sample"),fetch("reverse"),fetch("explicit"),computed[n]))
    audit=dict(schema="so3-paired-audit/1",verified=True,inputs=hashes,measurements=measurements,
               sizes=sizes,checks=checks,calibration=digest(compact(rows)),assessments=rows)
    with (out/"audit.json").open("xb") as f:
        f.write(compact(audit)+b"\n")
