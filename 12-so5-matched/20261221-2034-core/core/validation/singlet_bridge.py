"""Signed contributions, bridge coverage and influence of every field. No fits."""
import argparse
from pathlib import Path
import numpy as np

from frontend import protocol
from . import singlet_trace as trace, singlet_compare as cal

EDGES = (0.,.001,.01,.1,.5,.9,1.)


def centered(w, b, late, early):
    """Per-field identity. Use ensemble means, never the product of field values."""
    total = w.sum()
    l = np.sum(w*late)/total
    e = np.sum(w*early)/total
    y = (b - l*early - late*e + l*e).real
    mass = w*y/total
    c = mass.sum()
    influence = w*(y-c)/total
    if abs(influence.sum())>1e-10*max(1.,abs(mass).sum()):
        raise ArithmeticError("centering error")
    return mass,influence


def ratio(w,h,alpha,new):
    """Empirical iid variance proxy under a changed measure. Off -> on unknown."""
    if alpha <= 0:
        return None
    m = w + (new/alpha)*(1-w)
    h2 = np.sum(h*h)
    if not h2:
        return None
    return m.mean()*np.sum(h*h/m)/h2


def share(x):
    a = x*x
    return a.max()/a.sum() if a.sum() else None


def band(w):
    return np.searchsorted(EDGES[1:-1],w,side="right")


def summarize(z,n,length,mode,alpha,out):
    tag = dict(n=n,slices=length,mode=mode)
    w = z["weight"]
    m,count = w.shape
    bins = band(w)
    a = trace.fold(z)
    r = a["connected"].shape[-1]
    all_rows = [x for x,_ in trace.pointwise(z,dict(**tag,count=m))]
    out["matrix"].extend(all_rows)
    rows = {(x["j"],x["k"]):x for x in all_rows if x["quantity"]=="connected" and x["k"]==x["l"]}
    for j in range(17):
        for i in range(r):
            key = dict(**tag,j=j,k=2*i)
            old = rows[j,2*i]
            b = z["two"][:,:,j,i,i]
            l,e = (z["one"][:,:,16+s*j,i] for s in (1,-1))
            u,h = centered(w,b,l,e)
            c = old["value"]
            if abs(c-u.sum())>1e-9*max(1.,abs(c)):
                raise ArithmeticError("signed contribution mismatch")
            q = np.unravel_index(abs(h).argmax(),w.shape)
            sq = h*h
            tot = sq.sum()
            v = sq/tot if tot else np.zeros_like(sq)
            differences = a["connected"][1:,j,i,i].real
            loo = differences-c
            # Exact difference after removing a single (diagnostic only) observation.
            bsum,lsum,esum = (np.sum(w*x) for x in (b,l,e))
            den = w.sum()-w[q]
            deleted = ((bsum-w[q]*b[q])/den-
                       (lsum-w[q]*l[q])*(esum-w[q]*e[q])/den**2).real
            scale = np.abs(u).sum()
            out["points"].append(dict(**key,tau=.08*j,c=c,se=old["se"],imag=old["imag"],
                weighted_two=a["two"][0,j,i,i].real,disc=a["disc"][0,j,i,i].real,
                b3_b1=old["b3_b1"],b3_b1_se=old["b3_b1_se"],
                top_chain=old["top_chain"],top_chain_share=old["top_chain_share"],
                loo_min=differences.min(),loo_max=differences.max(),loo_max_shift=abs(loo).max(),
                neg_mass=u[u<0].sum(),pos_mass=u[u>0].sum(),abs_mass=scale,
                cancellation=abs(c)/scale if scale else None,top_field_share=share(h),
                field_chain=q[0],record=q[1],field_sha256=z["sha"][q].tobytes().hex(),
                weight=w[q],condition=z["condition"][q],dd=z["dd"][q],midpoint=z["midpoint"][q],
                raw_two=b[q].real,field_impact=h[q],shift_without_field=deleted-c,
                top10_field_share=np.partition(v.ravel(),-10)[-10:].sum(),
                iid_alpha0=ratio(w,h,alpha,0.),iid_alpha025=ratio(w,h,alpha,.25),
                iid_alpha4=ratio(w,h,alpha,4.)))
            for ix,(lo,hi) in enumerate(zip(EDGES,EDGES[1:])):
                mask = bins==ix
                out["bands"].append(dict(**key,lo=lo,hi=hi,fields=int(mask.sum()),
                    weight_share=np.sum(w[mask])/w.sum(),impact_sq=np.sum(v[mask]),
                    contribution=np.sum(u[mask]),influence=h[mask].sum(),
                    neg_mass=np.minimum(0.,u[mask]).sum(),pos_mass=np.maximum(0.,u[mask]).sum(),
                    weighted_two=np.sum(w[mask]*b[mask].real)/w.sum()))
    chain = w.sum(1)
    out["arms"].append(dict(**tag,alpha=alpha,chains=m,fields=m*count,w_mean=w.mean(),
        w_chain_se=w.mean(1).std(ddof=1)/np.sqrt(m),min_w=w.min(),max_w=w.max(),
        w_ess=chain.sum()**2/(chain@chain),max_condition=z["condition"].max(),
        dd=int(z["dd"].sum()),midpoint=int(z["midpoint"].sum()),
        jump=int(z["jump"].sum()),different_order=int((z["jump"]!=z["midpoint"]).sum()),
        accept=z["accept"].mean(),logw0_min=(z["target"]+np.log(w)).min()))
    for ix,(lo,hi) in enumerate(zip(EDGES,EDGES[1:])):
        mask = bins==ix
        out["counts"].append(dict(**tag,lo=lo,hi=hi,fields=int(mask.sum()),
               chains=int(mask.any(1).sum()),weight_share=w[mask].sum()/w.sum(),
               dd=int(np.sum(z["dd"][mask])),jumps=int(np.sum(z["jump"][mask])),
               max_condition=z["condition"][mask].max() if mask.any() else None))


def run(small,comparison,pin,long_root,short_root,dest):
    doc = cal.verify(comparison,pin,"s1-compare/1")
    data = cal.verify(small,doc["observed"],"s1-observed/1")
    if doc["plan"] != trace.LOCK or doc["seal"] != data["seal"]:
        raise ValueError("wrong study")
    def save(stage):
        out = {k:[] for k in ("points","arms","matrix","counts","bands")}
        seen = set()
        for key,info in data["arms"].items():
            with np.load(small/(key+".npz"),allow_pickle=False) as f:
                z = dict(f)
            trace.s1.pp._fresh(z["sha"],seen)
            summarize(z,info["n"],info["slices"],info["mode"],info["alpha"],out)
        checks = {}
        for length,root in [(384,long_root),(192,short_root)]:
            seal,plan = trace.sealed(root,*trace.EXISTING[length])
            for n in (8,12):
                key = str(n)
                z,err = trace.collect(root,plan,seal["plan"],seal,key,seen)
                cfg = plan["points"][key]["config"]
                if (cfg["n"]!=n or cfg["slices"]!=length or cfg["dt"]!=.04 or cfg["g"]!=1
                      or cfg["bridge_weight"]!=.25 or cfg["relatives"]!=list(range(0,n,2))
                      or cfg["pairs"]!=[[length//2-j,length//2+j] for j in range(17)]
                      or len(z["weight"])!=(384 if length==384 else 16)):
                    raise ValueError("wrong measurement or geometry")
                checks[f"n{n}_L{length}"] = err
                summarize(z,n,length,"base",.25,out)
                del z
        if len(seen)!=340992:
            raise ValueError("missing or repeated field")
        for k,v in out.items():
            trace.write(stage/(k+".csv"),v)
        return cal.publish(stage,dict(schema="s1-bridge/1",comparison=pin,readback=checks,
                          distinct_fields=len(seen),old_inputs=trace.EXISTING))
    return protocol.publish(dest,save,long_root,short_root,small,comparison)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("small","comparison","pin","long_root","short_root","dest"):
        p.add_argument(k,type=str if k=="pin" else Path)
    print(run(**vars(p.parse_args())))
