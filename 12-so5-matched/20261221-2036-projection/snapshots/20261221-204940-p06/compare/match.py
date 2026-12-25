"""One ordered entry per real and imaginary component. No sample selection."""
from pathlib import Path
import numpy as np
import json,sys,csv
from scipy.stats import t
from frontend.analysis import _autocorrelation,_split_rhat


def jack(x):
    d=x[1:]-x[1]
    f=(d-d.mean(axis=0))*np.sqrt((len(d)-1)/len(d))
    return np.linalg.norm(f,axis=0)

def read(path):return json.loads(path.read_text())
def save(path,value):
    with path.open("x") as f:json.dump(value,f,indent=2,allow_nan=False,default=lambda x:x.tolist())
def load(path):
    with np.load(path) as a: return dict(a)
def expand(path):
    y=load(path)
    y["disc"]=y["late"][:,:,None]*y["one"][:,None,:]
    return y
def csvwrite(path,rows):
    with path.open("x",newline="") as f:
        wr=csv.DictWriter(f,fieldnames=list(rows[0]))
        wr.writeheader();wr.writerows(rows)
def colname(k,idx):
    if k=="energy":return "H"
    if k=="j":return "J"
    modes="".join(str(i*2) for i in idx[1:])
    return k+"_"+modes

def influence(tr,ref):
    w=tr["weight"]
    a=tr["late"];b=tr["one"]
    A=ref["late"][0];B=ref["one"][0]
    d={k:tr[k]-ref[k][0] for k in ("one","late","two","j","energy")}
    d["disc"]=(a-A)[..., :,None]*B[:,None,:]+A[:,:,None]*(b-B)[...,None,:]
    d["conn"]=d["two"]-d["disc"]
    return {k:x*w.reshape(w.shape+(1,)*(x.ndim-2)) for k,x in d.items()}

def matrix(p,ed,mc,out):
    arr=load(mc/"combined.npz")
    thirds=load(mc/"thirds.npz")
    exact=expand(ed/"step/curve200.npz")
    baseline=expand(ed/"continuum/curve200.npz")
    deep=expand(ed/"continuum/curve300.npz")
    inf=influence(load(mc/"trace.npz"),arr)
    cfg=p["mc_gate"]
    count=2*sum(arr[k][0].size for k in arr if k!="disc")
    cutoff=t.isf(cfg["family_alpha"]/(2*count),p["chains"]-1)
    eps=cfg["absolute_floor"]
    rows=[]
    for key,x in arr.items():
        if x.shape[0]!=p["chains"]+1 or x.shape[1:]!=exact[key].shape or not np.isfinite(x).all():
            raise ValueError("incompatible shapes")
        for part,select in (("Re",np.real),("Im",np.imag)):
            u=select(x)
            s=jack(u)
            diff=u[0]-select(exact[key])
            d=select(thirds["B3_"+key]-thirds["B1_"+key])
            bse=jack(d)
            for index in np.ndindex(x.shape[1:]):
                x0=u[(0,)+index];e=s[index]
                a=diff[index]
                z=a/e if e>eps*1.e-5 else None
                eligible=key!="disc"
                h=select(inf[key])[(slice(None),slice(None))+index]
                h2=np.sum(h*h)
                if h2>1e-26:
                    peak=np.max(h*h)/h2
                    times=[_autocorrelation(q) for q in h]
                    tt=[a["tau_int"] for a in times if a["tau_int"] is not None]
                    med_tau=np.median(tt) if tt else None
                    rhat=_split_rhat(h)["value"]
                    short=sum(a["status"]!="EMPIRICAL" for a in times)
                else:
                    peak=med_tau=rhat=short=None
                loo=u[(slice(1,None),)+index]
                rows.append(dict(key=key,part=part,channel=colname(key,index),
                    tau=round(.08*index[0],5) if index else 0,early=100-index[0] if index else 100,
                    late=100+index[0] if index else 100,MC=x0,SE=e,ED_step=select(exact[key])[index],
                    ED_cont=select(baseline[key])[index],ED_deep=select(deep[key])[index],
                    diff=a,z=z,flag=bool(eligible and abs(a)>cutoff*e+eps),family=eligible,
                    third_minus_first=d[(0,)+index],third_se=bse[index],
                    max_loo_shift=np.max(abs(loo-x0)),jk_bias=(loo.mean()-x0)*(len(loo)-1),
                    largest_h2_share=peak,median_tau_int=med_tau,short_chains=short,split_rhat=rhat))
    csvwrite(out/"elements.csv",rows)
    summary={}
    for key in arr:
        a=[r for r in rows if r["key"]==key and r["part"]=="Re"]
        summary[key]=dict(total=len(a),flags=sum(r["flag"] for r in a),
                   max_z=max(abs(r["z"] or 0) for r in a),max_abs=max(abs(r["diff"]) for r in a),
                   largest_h2_share=max((r["largest_h2_share"] or 0) for r in a))
    return dict(real=summary,tests=count,cutoff=cutoff,n_flags=sum(r["flag"] for r in rows),
                n_imag_flags=sum(r["flag"] for r in rows if r["part"]=="Im"),
                passed=not any(r["flag"] for r in rows))

def spectra(p,ed,mc,out):
    cfg=p["mc_gate"]
    truth=read(ed/"continuum/truth.json")
    fits=[read(ed/f"pred/{k}.json") for k in "abc"]
    model=read(mc/"blind/mc.json")
    result={}
    for name in ("S","J","ratio"):
        target=truth[name if name!="ratio" else "Delta"]
        key="ratio" if name=="ratio" else "gap"
        ref=[f[name][key] for f in fits]
        est=model[name]
        mcval=est["candidate_"+key];se=est["mc"][key+"_se"]
        reasons=list(est["reasons"])
        z=rel=None
        if mcval is None or mcval<=0 or se is None or se<=0:reasons.append("invalid_estimate")
        else:
            z=(mcval-ref[2])/se; rel=mcval/target-1
            if abs(z)>cfg["max_z_vs_matched_extraction"]:reasons.append("matched_discrepancy")
            if abs(rel)>cfg["gap_and_ratio_max_relative_error_vs_spectrum"]:reasons.append("accuracy")
            if se>mcval*cfg["max_relative_jackknife_error"]:reasons.append("precision")
        result[name]=dict(truth=target,exact_8=ref[0],exact_12=ref[1],step_8=ref[2],candidate=mcval,
                          se=se,z=z,relative=rel,accepted=not reasons,reasons=reasons)
    save(out/"energies.json",result)
    return {k:dict(accepted=v["accepted"],reasons=v["reasons"]) for k,v in result.items()}

if __name__=="__main__":
    plan,ed,mc,out=map(Path,sys.argv[1:])
    p=read(plan)
    m=matrix(p,ed,mc,out)
    s=spectra(p,ed,mc,out)
    save(out/"quality.json",dict(passed=m["passed"] and all(x["accepted"] for x in s.values()),
                                 raw=m,levels=s))
