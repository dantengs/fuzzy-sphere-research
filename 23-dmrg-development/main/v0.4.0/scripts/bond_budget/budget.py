"""Matched DMRG truncation and label proxies. Does not import a solver."""
import argparse
import csv
import io
import json
import math
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]/"results_cluster"
DEST=ROOT/"bond_budget"
G14=1.081747608217717
PARTS=("vacuum","S","current","stress")
MODELS={"sqrt":math.sqrt,"power":math.log,"exp":float}


def need(ok,reason):
    if not ok:
        raise ValueError(reason)


def read(p):
    return json.loads(p.read_bytes())


def evidence(n,role,m,used,weight,angle,source):
    need(n in (6,7,8,10,12,14) and role in PARTS and m>0,"size, channel or cap")
    need(min(weight,angle)>=0 and math.isfinite(weight+angle),"bad diagnostics")
    return dict(N=n,role=role,M=m,actual=used,weight=weight,angle=angle,source=source)


def pair(n,records,row,source):
    m=row["M"]
    last=records[-2:]
    need(len(last)==2 and [s["direction"] for s in last]==["right","left"]
         and all(s["cap"]==m and len(s["records"])==n-1 for s in last),"incomplete return")
    cuts=[k for s in last for k in s["records"] if "loss" in k]
    for j,k in enumerate(PARTS[:2]):
        need(abs(last[-1]["aux"][j]-row["energy"][j]-8*row["L2"][j])<1.e-8,"state mismatch")
        yield evidence(n,k,m,max(c["used"] or 0 for c in cuts),
                       max(c["loss"][j] for c in cuts),abs(row["L2"][j]),source)


def single(n,role,row,source):
    return evidence(n,role,row["M"],row.get("actual",row.get("used")),
                    max(map(abs,row["discarded"][-2:])),
                    abs(row["L2"][0]-(2 if role=="current" else 6)),source)


def archive():
    # Use only DMRG columns. Two starts for run 03, both at the same M.
    with (ROOT/"small_convergence/check/levels.csv").open() as f:
        for r in csv.DictReader(f):
            k=r["role"]
            if r["run"]=="03" and k in PARTS[2:]:
                scale=4 if k=="current" else 6
                yield evidence(int(r["N"]),k,int(r["M"]),max(int(r["used0"]),int(r["used1"])),
                               float(r["weight"]),scale*float(r["spin"]),"small/03")
    ten=ROOT/"calibration_n10/dmrg"
    g=0.9435890550052864
    for p in ("confirm","wider"):
        obs=read(ten/p/"pair.json")
        res=read(ten/p/"pair/result.json")
        cfg=res["identity"]
        need(cfg["g"]==obs["g"]==g and obs["generation"]==len(res["records"]),"N10 pair identity")
        yield from pair(10,res["records"],dict(M=cfg["cap"],L2=obs["angular"],energy=obs["energy"]),p)
    for k in PARTS[2:]:
        data=read(ten/"confirm"/("N10-"+k)/"result.json")
        need(data["identity"]["target"]==k and data["identity"]["config"]["g"]==g,"N10 identity")
        for r in {r["M"]:r for r in data["records"]}.values():
            yield single(10,k,r,"confirm")
    base=ROOT/"calibration_n12/dmrg"
    for k,phases in zip(("pair","current","stress"),(("finalp","stablep"),("finalj","widerj"),
                                                     ("finalt","widert"))):
        for p in phases:
            res=read(base/p/k/"result.json")
            row=res["rows"][-1]
            need(row["g"]==1.009228795685491 and row["stable"] and row["drift"]<=5.e-5,"N12 endpoint")
            if k=="pair":
                yield from pair(12,res["records"],row,p)
            else:
                yield single(12,k,row,p)


def provisional():
    base=DEST/"observed"
    for phase,k,i in (("priorj","current",3),("retryt","stress",2),("recoverp","pair",1)):
        folder=base/phase/k
        row=read(folder/f"round-{i}.json")
        need(row["g"]==G14 and row["sweeps"]==2*i,"wrong N14 stage")
        if k=="pair":
            doc=read(folder/"checkpoints/generation_00000002/manifest.json")
            need(doc["identity"]["job"]=="44792" and doc["identity"]["g"]==G14,"pair parent")
            yield from pair(14,doc["history"],row,phase+"-2")
        else:
            yield single(14,k,row,phase+"-"+str(2*i))


def exponent(low,high,metric):
    need(low["N"]==high["N"] and low["role"]==high["role"] and low["M"]<high["M"]
         and low[metric]>high[metric]>0,"need two decreasing measurements at one size")
    return math.log(low[metric]/high[metric])/math.log(high["M"]/low["M"])


def crossing(points,metric,target):
    for lo,hi in zip(points,points[1:]):
        if lo[metric]>=target>=hi[metric]>0:
            return hi["M"]*(hi[metric]/target)**(1/exponent(lo,hi,metric))
    return None


def predict(x,y,a,b,n,model):
    u=MODELS[model]
    need(0<a<b and x>0 and y>0 and n>0,"invalid abscissa or rank")
    return y*(y/x)**((u(n)-u(b))/(u(b)-u(a)))


def match(rows):
    for k in PARTS:
        data={n:sorted([r for r in rows if r["role"]==k and r["N"]==n],
                       key=lambda r:r["M"]) for n in (6,7,8,10,12,14)}
        lo,hi=data[12]
        for metric in ("weight","angle"):
            threshold=hi[metric]
            p=exponent(lo,hi,metric)
            for n,points in data.items():
                if not points:
                    continue
                if n==14:
                    trial,=points
                    cap=trial["M"]*(trial[metric]/threshold)**(1/p)
                    how="translated"  # local N12 slope, no N14 M-pair
                elif n==12:
                    cap=hi["M"]
                    how="anchor"
                else:
                    cap=crossing(points,metric,threshold)
                    if cap is None:
                        continue
                    how="interpolated"
                yield dict(role=k,metric=metric,N=n,p12=p,target=threshold,method=how,M_equiv=cap)


def backtest(equiv):
    for k in PARTS:
        for metric in ("weight","angle"):
            matched=[r for r in equiv if (r["role"],r["metric"])==(k,metric)]
            for a,b,c in zip(matched,matched[1:],matched[2:]):
                for model in MODELS:
                    p=predict(a["M_equiv"],b["M_equiv"],a["N"],b["N"],c["N"],model)
                    yield dict(role=k,metric=metric,model=model,start=a["N"],end=b["N"],N=c["N"],
                               method=c["method"],prediction=p,M_equiv=c["M_equiv"],ratio=p/c["M_equiv"])


def forecast(equiv):
    for k in ("pair","current","stress"):
        roles=PARTS[:2] if k=="pair" else (k,)
        for metric in ("weight","angle"):
            def envelope(n):
                return max(r["M_equiv"] for r in equiv if r["N"]==n and r["role"] in roles and r["metric"]==metric)
            x,y=envelope(12),envelope(14)
            for n in (12,14,16,18,20):
                yield dict(role=k,metric=metric,N=n,M12=x,M14_proxy=y,ratio2=y/x,
                           beta=math.log(y/x)/(math.sqrt(14)-math.sqrt(12)),
                           **{m:predict(x,y,12,14,n,m) for m in MODELS})


def tables(write=False):
    samples=[*archive(),*provisional()]
    equiv=list(match(samples))
    for key,table in (("samples",samples),("equivalent",equiv),("backtest",list(backtest(equiv))),
                      ("forecast",list(forecast(equiv)))):
        out=io.StringIO()
        w=csv.DictWriter(out,fieldnames=list(table[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(table)
        target=DEST/(key+".csv")
        raw=out.getvalue().encode()
        if write:
            with target.open("xb") as f:
                f.write(raw)
        need(target.read_bytes()==raw,"changed "+key)
        print(key,len(table))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write",action="store_true")
    tables(p.parse_args().write)
