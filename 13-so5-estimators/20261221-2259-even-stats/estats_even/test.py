"""Deterministic 4x4 synthetic checks, followed by the original fresh01 replay."""
import json
from pathlib import Path
import sys

import numpy as np

from audit import (ROOT, MEANS, THIRDS, analyze, analyze_group, angles,
                   check_rows, run, save)


def require(valid, reason):
    if not valid:
        raise ValueError(reason)


def close(x, y, atol=2e-9, rtol=1e-8):
    require(np.allclose(x, y, rtol=rtol, atol=atol), "numerical_check")


def synthetic():
    rng = np.random.default_rng(20261221)
    size = (64, 12, 12)

    def noise(extra):
        return rng.normal(size=size+extra) + 1j*rng.normal(size=size+extra)

    w = rng.uniform(.2, .95, size[:2])
    one, late = .3+.2j+.01*noise((4,)), .1-.4j+.02*noise((4,))
    late[:,:,0] = one[:,:,0]
    basis = np.array([[1., .2, .3], [.5, .9, .6], [.3, -.4, .4], [.7, .5, -.9]])
    t = np.arange(12)
    poles = np.array([.92, .7, .53])**t[:,None]
    two = (late[..., :,None]*one[...,None,:]
           + np.einsum("ai,ti,bi->tab", basis, poles, basis) + .005*noise((4,4)))
    j = .87**t + .01*noise(())
    energy = .4+.1*noise(())[:,:,0]
    trace = dict(weight=w, one=one, late=late, two=two, j=j, energy=energy)
    blocks = {}
    groups = {}
    for i, name in enumerate(("all",)+THIRDS):
        sl = slice(None) if i == 0 else slice((i-1)*4,i*4)
        wg = w[:,sl]
        rows, raw = {}, {}
        for key in MEANS:
            x = trace[key][:,sl]
            total = (x*wg.reshape(wg.shape+(1,)*(x.ndim-2))).sum(1)
            raw[key] = total
            rows[key] = np.stack([total.sum(0)/wg.sum()] + [
                np.delete(total,r,0).sum(0)/np.delete(wg,r,0).sum() for r in range(64)])
        rows["disc"] = rows["late"][..., :,None]*rows["one"][...,None,:]
        rows["conn"] = rows["two"] - rows["disc"]
        groups[name] = rows
        if i:
            spin = np.zeros((64,12,8), complex)
            spin[:,:,3] = raw["j"]
            records = dict(weight=wg.sum(1), spin=spin, energy=raw["energy"][:,None],
                           singlet_two=raw["two"],
                           singlet_one=np.concatenate([raw["one"][:,::-1], raw["late"][:,1:]], 1))
            for k,v in records.items():
                blocks.setdefault(k, []).append(v)
    return trace, {k:np.stack(v,1) for k,v in blocks.items()}, groups


def tests():
    stats, seq = angles([[1.,0,0], [-1.,0,0], [1.,0,1.], [0.,0,1.]]+[[1.,0,0]]*61)
    close(seq[:3], [0.,np.pi/4,np.pi/2])
    close(stats["max_rad"], np.pi/2)
    close(angles([[3.,4.],[-4.,3.]])[1][0],np.pi/2)
    tr, blocks, groups = synthetic()
    brief, detail, series = analyze(8, tr, blocks, groups, 4)
    for name,g in detail["groups"].items():
        require(len(g["denominators"])==65, "denominators")
        for field in ("S","J","ratio"):
            key = "ratio" if field=="ratio" else "gap"
            close(g["jackknife"][field+"_main"]["se"], g["extraction"][field]["mc"][key+"_se"])
        for key in ("M0","M1","M2","M3"):
            close(g["fixed"][key]["se"],g["extraction"]["S"]["mc"]["signal"][key+"_fixed"]["se"])
    for lo,hi in (("B1","B2"),("B2","B3"),("B1","B3")):
        x = [np.asarray(detail["groups"][b]["theta"]["S_main"]) for b in (lo,hi)]
        delta = x[1]-x[0]
        se = np.sqrt(63/64*np.sum((delta[1:]-delta[1:].mean())**2))
        close(brief[f"paired_{hi}_{lo}"]["S_main"]["z"],delta[0]/se)
    v = np.r_[0.,detail["groups"]["all"]["extraction"]["S"]["anchor"]["direction"]]

    def shifted(eps):
        w = tr["weight"].copy()
        w[19,7] *= 1+eps
        a = {k: np.tensordot(w/w.sum(),tr[k],axes=2) for k in ("one","late","two")}
        c = np.einsum("i,tij,j->t",v,(a["two"]-np.einsum("ti,tj->tij",a["late"],a["one"])).real,v)
        m = [np.average(c[i:i+4],weights=[12,6,4,3]) for i in (0,2)]
        return -np.log(m[1]/m[0])/.16

    eps = .01
    close(series["S_main"][19,7],tr["weight"].sum()*(shifted(eps)-shifted(-eps))/(2*eps),
          atol=2.e-8,rtol=2.e-6)
    # Several rejected deletions must stay aligned and visible. Missing full
    # direction must also leave the independent current channel available.
    rows = {k:v.copy() for k,v in groups["all"].items()}
    rows["conn"][[3,17,62],0,3,3] = -1
    for expected in (3,64):
        b, d = analyze_group(8,rows,tr["weight"],detail["groups"]["all"]["denominators"])
        require(b["angle"]["missing"]==expected and not b["deletion"]["S_main"]["available"]
                and b["deletion"]["J_main"]["available"] and d["theta"]["ratio_main"][17] is None,
                "retained_failures")
        rows["conn"][:,0,3,3] = -1
    # Last relative mode and row alignment must be checked in the raw archive.
    for key in MEANS:
        corrupted = groups["all"].copy()
        corrupted[key] = corrupted[key].copy()
        corrupted[key][-1,...] += .25j
        try:
            check_rows(tr,slice(None),corrupted,None)
        except ValueError as exc:
            require(str(exc)=="inconsistent_"+key, "unexpected_mismatch")
        else:
            raise ValueError("corruption_not_rejected")
    require(len(detail["pair_peaks"])==16 and len(series)==33, "coverage")
    return dict(synthetic=True, angle=True, refit=True, fixed=True, paired=True,
                derivative=True, failures=True, corruption=True, coverage=True)


def regression(new):
    # Old host and new host have distinct BLAS implementations. Compare all
    # legacy dimensionless fields, requiring exact counts and missingness.
    old = json.loads((ROOT/"estats/fresh01-43210/blind.json").read_text())
    errs = []

    def compare(x, y):
        if isinstance(x,dict):
            for k,v in x.items():
                compare(v, y[k])
        elif isinstance(x,float):
            errs.append(abs(x-y)/max(1.,abs(x)))
        else:
            require(x==y,"legacy_discrete")

    compare(old,new)
    require(len(errs)>200 and np.isfinite(errs).all() and max(errs)<=2e-6,"legacy_numeric")
    return dict(passed=True, checked_float_leaves=len(errs), max_scaled_error=max(errs))


if __name__=="__main__":
    out = Path(sys.argv[1])
    save(out/"synthetic.json",tests())
    summary, _ = run(5,out)
    save(out/"legacy.json",regression(summary))
