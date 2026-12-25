"""Registered comparisons on complete, independently audited products only."""
import csv
import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import t

sys.path.insert(0,str(Path(__file__).resolve().parent))
from score import pooled, analyze, resources
from moments import LINKS, WIDTH, NAMES

SECTORS = ((0,1),(0,-1),(2,1),(1,-1),(1,1),(3,1),(2,-1))
C = float(t.ppf(1-.05/(2*16384),63))
TOL = 1e-8


def confirm(x):
    if not x:
        raise ArithmeticError("post-lock consistency")


def save(name, records):
    with open(name+".csv","x",newline="",encoding="utf-8") as stream:
        fields = list(dict.fromkeys(k for row in records for k in row))
        writer = csv.DictWriter(stream,fields)
        writer.writeheader()
        writer.writerows(records)


def jack(deleted):
    return np.sqrt((len(deleted)-1)*deleted.var(axis=0))


def half(se):
    return C*se+1e-8


def near(array, k):
    return any(abs(array[j]-array[k])<=TOL for j in (k-1,k+1) if 0<=j<len(array))


def spectrum(n, mc, ed, trial, report):
    values, errors, biases = (mc["all_"+name] for name in ("value","se","bias"))
    deleted = mc["all_deleted0"]
    all_solutions = np.vstack([values,deleted,mc["all_deleted1"],mc["all_deleted2"]])
    ref = [ed[f"E{i}"] for i in range(7)]
    e0 = ref[0][0]
    h0 = ref[3][0]-ref[1][0]
    Eunit = abs(ref[2][0]-e0)
    confirm(h0!=0. and Eunit>0.)
    exact, sums = [], []
    indices = {}
    widths = report["widths"]
    for d, row in enumerate(widths):
        H = len(exact)
        ordered = [(i,k) for i,w in enumerate(row) for k in range(w)]
        order = [(-1,0,"h")]+[(i,k,key) for key in ("E","g","D") for i,k in ordered]
        for j,label in enumerate(order):
            indices[(d,)+label] = H+j
        confirm(len(ordered)<=64)
        rr = np.concatenate([e[:w] for e,w in zip(ref,row)])
        s = [trial[f"roots{d}_{i}"] for i in range(7)]
        st = np.concatenate(s)
        hs = s[3][0]-s[1][0]
        confirm(hs!=0.)
        exact.extend(np.r_[h0, rr, rr-e0, (rr-e0)/h0])
        sums.extend(np.r_[hs, st, st-st[0], (st-st[0])/hs])
    exact, sums = np.asarray(exact), np.asarray(sums)
    for key, data in (("all_trial",sums),("all_ref",exact)):
        confirm(np.allclose(data,report[key],atol=2e-7,rtol=2e-7))

    def measure(row,d,i,k,key):
        ix = indices[d,i,k,key]
        idx = (1-d,i,k,key)
        val, a, b = values[:,ix]
        se = errors[0,ix]
        bias = biases[0,ix]
        s, ed0 = sums[ix], exact[ix]
        w = half(se)
        wrep = half(np.hypot(*errors[1:,ix]))
        scale = Eunit if key=="E" else abs(ed0)
        flags = dict(sample=abs(val-s)<=w, precision=w<=.015*scale,
                     bias_ok=abs(bias)<=.5*se+TOL, replica=abs(a-b)<=wrep,
                     space=abs(s-ed0)<=((.02,.01)[d])*scale,
                     match=abs(val-ed0)+w<=.05*scale)
        stats = dict(mc=val,s=s,ed=ed0,se=se,w=w,bias=bias,rep1=a,rep2=b,
                     wrep=wrep,scale=scale,sampling=val-s,truncation=s-ed0,error=val-ed0)
        if idx in indices:
            ia, ib = indices[0,i,k,key], indices[1,i,k,key]
            ds, dm = sums[ib]-sums[ia], values[0,ib]-values[0,ia]
            wd = half(jack(deleted[:,ib]-deleted[:,ia]))
            stats.update(mc_BA=dm,s_BA=ds,w_BA=wd)
            flags.update(stable=abs(ds)<=.015*scale,paired=abs(dm-ds)<=wd)
        if (i,k)==(0,0) and key!="E":
            confirm(val==s==ed0==0.)
            flags = {}
        else:
            flags["strict"] = all(flags.values())
        row.update({key+"_"+tag:value for tag,value in {**stats,**flags}.items()})
        return flags

    levels, calibration, counts = [], [], []
    for d, depth in enumerate("AB"):
        widths_d = widths[d]
        cal = dict(N=n,depth=depth)
        hflags = measure(cal,d,-1,0,"h")
        ih = indices[d,-1,0,"h"]
        gaps = [ix for (depth_id,i,k,key),ix in indices.items()
                if d==depth_id and key=="g" and (i,k)!=(0,0)]
        valid = np.all(all_solutions[:,[ih]+gaps]>0.,axis=1)
        cal["invalid_solutions"] = int((~valid).sum())
        cal["valid_scale"] = bool(valid.all() and cal["h_mc"]>10*cal["h_se"]
                                 and np.all(sums[[ih]+gaps]>0.) and h0>0.
                                 and all(np.all(e[(i==0)*1:]>e0) for i,e in enumerate(ref)))
        cal["strict"] = bool(cal["valid_scale"] and hflags["strict"])
        calibration.append(cal)
        for ell, x, count in ed["dims_all"]:
            i = SECTORS.index((ell,x)) if (ell,x) in SECTORS else None
            keep = 0 if i is None else widths_d[i]
            counts.append(dict(N=n,depth=depth,ell=ell,X=x,multiplicity=count,
                               covered=keep,missing=count-keep,selected=i is not None))
        for i, ((ell,x), energy) in enumerate(zip(SECTORS,ref)):
            trial_levels = trial[f"roots{d}_{i}"]
            for k,e in enumerate(energy):
                row = dict(N=n,depth=depth,ell=ell,X=x,rank=k+1,covered=k<widths_d[i],
                           multiplicity=len(energy),width=widths_d[i],ED_near=near(energy,k),
                           E_ed=e,g_ed=e-e0,D_ed=(e-e0)/h0,h_ed=h0)
                levels.append(row)
                if not row["covered"]:
                    continue
                row.update(h_mc=cal["h_mc"],h_s=cal["h_s"],h_se=cal["h_se"],h_w=cal["h_w"],
                           valid_scale=cal["valid_scale"],S_near=near(trial_levels,k))
                tests = [measure(row,d,i,k,key) for key in ("E","g","D")]
                row["match"] = all(x.get("match",True) for x in tests)
                row["strict"] = cal["strict"] and all(x.get("strict",True) for x in tests)
                ix = indices[d,i,k,"E"]
                ig = indices[d,i,k,"g"]
                adjacent = [indices[d,i,r,"E"] for r in (k-1,k+1) if 0<=r<widths_d[i]]
                row["MC_near"] = any(abs(values[0,j]-values[0,ix])
                                     -half(jack(deleted[:,j]-deleted[:,ix]))<=TOL for j in adjacent)
                row["resolved"] = not (row["MC_near"] or row["ED_near"] or row["S_near"])
                row["shift"] = values[0,indices[d,0,0,"E"]]-e0
                row["gap_term"] = row["g_error"]/h0
                row["unit_term"] = row["g_mc"]*(1./cal["h_mc"]-1./h0)
                row["gap_term_se"] = row["g_se"]/abs(h0)
                row["unit_term_se"] = jack(deleted[:,ig]*(1./deleted[:,ih]-1./h0))
                confirm(abs(row["shift"]+row["g_error"]-row["E_error"])<1e-9)
                confirm(abs(row["gap_term"]+row["unit_term"]-row["D_error"])<1e-9)
    save("levels",levels)
    save("scales",calibration)
    save("coverage",counts)
    return dict(total=len(levels),covered=sum(x["covered"] for x in levels),
                match=sum(int(x.get("match",False)) for x in levels),
                strict=sum(int(x.get("strict",False)) for x in levels))


def auxiliary(n,mc,ed,trial,report):
    exact, edinfo = analyze(n,[ed[f"E{i}"] for i in range(7)],
        {(i,j):np.array([ed[f"{s}{i}{j}"] for s in "AV"]) for i,j in LINKS})
    s, sinfo = zip(*(pooled(n,trial,d) for d in (0,1)))
    m, minfo = zip(*(pooled(n,mc,d) for d in (0,1)))
    values, errors, biases = (mc[k].reshape(3,2,WIDTH) for k in ("value","se","bias"))
    for a,b in ((values[0],m),(s,report["trial"]),(exact,report["ref"])):
        confirm(np.allclose(a,b,atol=2e-7,rtol=2e-7))
    fails = {k[5:]:mc[k].tolist() for k in mc.files if k.startswith("fail_")}
    confirm(set(fails)==set(edinfo["flags"]))
    kk, flags = [], []
    for d,depth in enumerate("AB"):
        flag = {k:obj["flags"] for k,obj in zip(("mc","s","ed"),(minfo[d],sinfo[d],edinfo))}
        for name in sorted(fails):
            flags.append(dict(N=n,depth=depth,flag=name,failed_of_259=fails[name][d],
                              **{k:x[name] for k,x in flag.items()}))
        for j,name in enumerate(NAMES):
            # Never show an absent or placeholder mode as a physical prediction.
            requires_mode = name in ("Dp","shift","gain","Fp")
            valid = {k:not requires_mode or x["mode"] for k,x in flag.items()}
            stable = valid["mc"] and (not requires_mode or not fails["mode"][d])
            unique = all(x["unique"] and x["calibration"] and x["cal_partner"]
                         for x in flag.values()) and all(
                         not fails[k][d] for k in ("unique","calibration","cal_partner"))
            row = dict(N=n,depth=depth,quantity=name,unique_calibrated=unique,usable_se=stable)
            for k,v in zip(("mc","s","ed"),(values[0,d,j],s[d][j],exact[j])):
                row[k] = v if valid[k] else None
            if stable:
                se = errors[0,d,j]
                row.update(se=se,w=half(se),bias=biases[0,d,j],
                           rep1=values[1,d,j],rep2=values[2,d,j],
                           wrep=half(np.hypot(*errors[1:,d,j])))
            if all(valid.values()):
                row.update(sampling=row["mc"]-row["s"],truncation=row["s"]-row["ed"],
                           error=row["mc"]-row["ed"])
            kk.append(row)
    save("diagnostics",kk)
    save("diagnostic_flags",flags)
    return dict(mc=minfo,s=sinfo,ed=edinfo,failed_solves=fails)


def main(n):
    report = json.loads(Path("verified.json").read_bytes())
    confirm(report["ok"] and report["n"]==n)
    with np.load("mc.npz") as mc, np.load("ed.npz") as ed, np.load("trial.npz") as trial, \
            np.errstate(invalid="raise", divide="raise", over="raise"):
        stats = spectrum(n,mc,ed,trial,report)
        details = auxiliary(n,mc,ed,trial,report)
        out = dict(n=n,critical=C,cost=resources(mc,ed,trial),summary=stats,diagnostics=details)
    with open("score.json","x") as f:
        json.dump(out,f,sort_keys=True,allow_nan=False)


if __name__=="__main__":
    main(int(sys.argv[1]))
