"""Descriptive follow-up only. Recompute signed bridge strata and chain sensitivity."""
import argparse
import csv
from pathlib import Path

import numpy as np

from frontend import protocol
from . import singlet_bridge as b, singlet_trace as trace
from .singlet_compare import verify, publish


def estimate(w,t,x,y):
    """Column sums per chain. Keep complex means and pair products through subtraction."""
    def sums(z):
        a = (w*z).sum(axis=1)
        return np.r_[a.sum(),a.sum()-a]
    den = sums(1)
    a,c,d = (sums(z)/den for z in (t,x,y))
    return den,a,c,d


def balance(w,t,x,y):
    m = len(w)
    den,a,c,d = estimate(w,t,x,y)
    f = (a-c*d).real
    # Bridge strata use global means even in each delete-one estimate.
    g,p,q,s = estimate(w,t*(w<.5),x*(w<.5),y*(w<.5))
    share = (w*(w<.5)).sum(1)
    low = (p-q*d-s*c+c*d*np.r_[share.sum(),share.sum()-share]/g).real
    high = f-low
    wc = w.sum(1)
    xc,yc = ((w*z).sum(1) for z in (x,y))
    disc_cross = (xc.sum()*yc.sum()-xc@yc)/(wc.sum()**2-wc@wc)
    return dict(c=f[0],se=trace.jk(f),below=low[0],below_se=trace.jk(low),
                above=high[0],above_se=trace.jk(high),
                jk_bias=(m-1)*(f[1:].mean()-f[0]),cross_shift=(c[0]*d[0]-disc_cross).real)


def summarize(z,tag,refs,rows):
    w = z["weight"]
    for j in range(17):
        for i in range(z["one"].shape[-1]):
            k = 2*i
            a = z["two"][:,:,j,i,i]
            x,y = (z["one"][:,:,16+h*j,i] for h in (1,-1))
            vals = balance(w,a,x,y)
            row = refs[(*tag,j,k)]
            if max(abs(vals[q]-float(row[q])) for q in ("c","se"))>1.e-9:
                raise ArithmeticError("summary mismatch")
            _,h = b.centered(w,a,x,y)
            h2 = h*h
            share = h2/h2.sum()
            q = np.unravel_index(np.argmax(h2),h2.shape)
            raw = w[q]*a[q].real/w.sum()
            for t in range(3):
                block = slice(96*t,96*t+96)
                _,p,l,e = estimate(*(v[:,block] for v in (w,a,x,y)))
                part = (p-l*e).real
                vals[f"block{t+1}"] = part[0]
                vals[f"se{t+1}"] = trace.jk(part)
            rows.append(dict(n=tag[0],slices=tag[1],mode=tag[2],j=j,k=k,**vals,
                low_sq=share[w<.5].sum(),dd_sq=share[z["dd"]!=0].sum(),
                cond_below100_sq=share[z["condition"]<100].sum(),
                top_raw_part=raw,top_other_part=h[q]-raw,top_impact=h[q],
                min_h=h.min(),max_h=h.max(),chain_positive=int((h.sum(1)>0).sum())))


def run(small,summary,pin,long_root,short_root,dest):
    report = verify(summary,pin,"s1-bridge/1")
    if report["comparison"]!="685b90edd36b080e09b05ed26e5cfca06947459e88e7bc10ff27aa0d072cdd2e":
        raise ValueError("different S1 comparison")
    data = verify(small,"9f175d3be1f99fc6e1a48ab0216e76d1e288c4bc4eac39dba379bd19397c8151",
                  "s1-observed/1")
    with (summary/"points.csv").open() as f:
        refs = {(int(r["n"]),int(r["slices"]),r["mode"],int(r["j"]),int(r["k"])):r
                for r in csv.DictReader(f)}
    def save(stage):
        rows,seen = [],set()
        for key,info in data["arms"].items():
            with np.load(small/(key+".npz"),allow_pickle=False) as f:
                z = dict(f)
            trace.s1.pp._fresh(z["sha"],seen)
            summarize(z,(info["n"],info["slices"],info["mode"]),refs,rows)
        for length,root in [(384,long_root),(192,short_root)]:
            stamp,plan = trace.sealed(root,*trace.EXISTING[length])
            for n in (8,12):
                z,_ = trace.collect(root,plan,stamp["plan"],stamp,str(n),seen)
                summarize(z,(n,length,"base"),refs,rows)
                del z
        if len(rows)!=len(refs) or len(seen)!=report["distinct_fields"]:
            raise ValueError("incomplete readback")
        trace.write(stage/"balance.csv",rows)
        return publish(stage,dict(schema="s1-balance/1",bridge=pin,points=len(rows)))
    return protocol.publish(dest,save,small,summary,long_root,short_root)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("small","summary","pin","long_root","short_root","dest"):
        p.add_argument(k,type=str if k=="pin" else Path)
    print(run(**vars(p.parse_args())))
