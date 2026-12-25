"""Post-seal PP1 diagnostics only. No new choice, fit, exclusion or decision."""
import argparse
import json
from pathlib import Path

import numpy as np

from frontend import analysis, archive
from .physical_audit import _read


def _ratio(x, w):
    """One weighted numerator and denominator per full independent chain."""
    x,w = np.asarray(x),np.asarray(w)
    if len(w)<2 or x.shape!=w.shape or not np.isfinite(x).all() or not np.all(np.isfinite(w)&(w>0)):
        raise ValueError("invalid chain pair")
    mu = x.sum()/w.sum()
    square = (x-mu*w)**2
    se = np.sqrt(len(w)/(len(w)-1)*square.sum())/w.sum()
    share = np.sort(square)[::-1]/square.sum() if square.sum() else None
    return dict(mean=float(mu), se=float(se),
                first=None if share is None else float(share[0]),
                top5=None if share is None else float(share[:5].sum()))


def _odd(x,w):
    """All real antisymmetric entries before projection, over all chains."""
    i,j = np.triu_indices(x.shape[-1],1)
    a = x[:,:,i,j]-x[:,:,j,i]
    y = a.sum(0)/w.sum()
    noise = a-w[:,None,None]*y
    se = np.linalg.norm(noise,axis=0)*np.sqrt(len(w)/(len(w)-1))/w.sum()
    z = np.divide(y,se,out=np.zeros_like(y),where=se>0)
    return dict(pairs=list(zip(i.tolist(),j.tolist())),mean=y.tolist(),se=se.tolist(),
                constant=int((se==0).sum()),max_abs_z=float(abs(z).max()))


def _geometry(x):
    """Relative squared norm outside the registered two-column span at zero time."""
    c = x[:,0].sum(0)
    r = c/np.sqrt(np.diag(c)[:,None]*np.diag(c)[None,:])
    # Avoid calling any positive fraction a physical spectral weight.
    if not np.isfinite(r).all() or np.linalg.eigvalsh(r).min()<=0:
        return dict(status="indefinite")
    tail = r[2:,2:]-r[2:,:2]@np.linalg.solve(r[:2,:2],r[:2,2:])
    return dict(status="positive",correlation=r.tolist(),residual_squared=np.diag(tail).tolist())


def _channel(blocks, ch, case, payload):
    train = case["train"]
    w = blocks["weight"].sum(1)
    raw = blocks[ch].sum(1).real
    x = .5*(raw+raw.swapaxes(-1,-2))
    detail = {}
    cut = 1+len(w)
    for j,key in enumerate(case["order"]):
        v = np.array(case["rows"][key]["vector"],float)
        obs = (v@x[train:]@v)
        rec = {"fixed_direction":{str(t):_ratio(obs[:,t],w[train:]) for t in (0,8,16)}
               if np.isfinite(v).all() else None}
        for what,stat in (("snr",payload["snr"][:,j]),("late",payload["ols"][:,j,-1])):
            # Separate delete-one standard errors in the two roles. A single
            # failed deletion leaves the role's error undefined.
            rec[what+"_jk_roles"] = [float(np.sqrt((len(a)-1)*np.var(a)))
                                      if np.isfinite(a).all() else None
                                      for a in (stat[1:1+train],stat[1+train:cut])]
        if key.startswith("gevp"):
            lam = payload[key+"_transfer"][cut:]
            rec.update(undefined_transfer=int((~np.isfinite(lam).all(1)).sum()),
                       nonphysical_transfer=int(((lam<=0)|(lam>=1)).any(1).sum()))
        if key.startswith("snr"):
            choices = payload[key+"_index"][cut:]
            selected = int(case["rows"][key]["grid_index"])
            rec.update(same_index=int((choices==selected).sum()),
                       nonzero=[int((np.isfinite(a)&(a!=0)).sum()) for a in
                                payload["v"][cut:,j].T])
        detail[key] = rec
    return dict(antisymmetric=_odd(raw,w),training=_geometry(x[:train]),methods=detail)


def _scalars(root,n,ids,lock,weights):
    rows = {k:[] for k in ("energy","m2")}
    if len(ids)!=len(weights):
        raise ValueError("incomplete native chain list")
    for i,w in zip(ids,weights):
        _,identity,_,data = analysis._load(root/"runs"/f"n{n}-{i:04d}")
        if identity!=lock["chains"][str(n)][i]["chain"]:
            raise ValueError("wrong native chain")
        np.testing.assert_allclose(w,data["weight"].reshape(3,-1).sum(1),rtol=1e-12,atol=0)
        for key,x in rows.items():
            x.append(data["weight"]@data[key].real)
    return {k:_ratio(y,weights.sum(1)) for k,y in rows.items()}


def summarize(root,out,pin,seal,digest):
    plan = _read(root/"plan.json",pin)
    lock = _read(root/"seal.json",seal)
    report = _read(out/"report.json",digest)
    if (lock["plan"]!=pin or report["plan"]!=pin or report["seal"]!=seal or
            report["status"]!="PP1_PAIRED_FINITE_TIME_ONLY"):
        raise ValueError("unbound PP1 report")
    for k,h in report["files"].items():
        if Path(k).name!=k or archive.digest(out/k)!=h:
            raise ValueError("changed result "+k)
    stat = {}
    for n in (8,12):
        role = plan["points"][str(n)]
        ids = role["train"]+role["hold"]
        with np.load(out/f"n{n}_blocks.npz",allow_pickle=False) as z:
            blocks = dict(z)
        row = dict(scalars=_scalars(root,n,ids,lock,blocks["weight"]))
        for ch in ("dJ","tensor_T"):
            name = f"n{n}_{ch}"
            case = json.loads((out/(name+".json")).read_bytes())
            with np.load(out/(name+".npz"),allow_pickle=False) as f:
                row[ch] = _channel(blocks,ch,case,dict(f))
        stat[str(n)] = row
    return dict(kind="POST_SEAL_DESCRIPTIVE_ONLY",report=digest,diagnostics=stat)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("out",type=Path)
    for arg in ("pin","seal","digest"):
        parser.add_argument(arg)
    print(json.dumps(summarize(**vars(parser.parse_args())),allow_nan=False,indent=2))
