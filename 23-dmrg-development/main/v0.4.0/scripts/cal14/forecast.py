"""Finite-size g=V/U seeds. Never infer an energy or accept a match from these predictions."""
from pathlib import Path
import csv
import hashlib
import json
import math
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE/"priors"
FILES = {"ED.csv":"f707b1e0f8519af24492a1e82c1a36da1787ee5b806d0cca3573a3ea7a426fb0",
         "fit.csv":"af94bc8aa6526d0c1c382133eac715f3615f7b6da2edd1d235f1f804463e831a"}
HALF = {13:.001,14:.0015,16:.003,18:.005,20:.010}
MODEL = "a+b*N+c/N"


def need(ok,msg):
    if not ok:
        raise ValueError(msg)


def seed(history,target):
    """Input is an explicit {size: g} table. Equal weight in g, not in N*g."""
    sizes = sorted(history)
    need(type(target) is int and len(sizes)>=3 and all(type(k) is int and 0<k<target for k in sizes),
         "need at least three smaller sizes")
    g = np.array([history[k] for k in sizes],dtype=float)
    need(np.isfinite(g).all() and np.all(g>0),"nonpositive or nonfinite coupling")
    n = np.array(sizes,dtype=float)
    # Solve in a centered, scaled basis for N*g. The 1/N weights restore equal weight in g.
    x = (n-n.mean())/(n.max()-n.min())
    design = np.vander(x,3)/n[:,None]
    row = np.vander([(target-n.mean())/(n.max()-n.min())],3)[0]/target
    coeff,_,rank,_ = np.linalg.lstsq(design,g,rcond=None)
    need(rank==3,"singular fit")
    weights = np.linalg.lstsq(design.T,row,rcond=None)[0]
    y = float(row@coeff)
    need(y>0 and abs(y-float(weights@g))<1e-11,"unstable extrapolation")
    return dict(N=target,model=MODEL,train=[dict(N=k,g=float(v),weight=float(w))
                 for k,v,w in zip(sizes,g,weights)],centre=y,
                train_rmse=float(np.sqrt(np.mean((design@coeff-g)**2))),
                amplification=float(np.abs(weights).sum()),measured=False)


def last_three(history,target):
    """Closed-form recurrence for equally spaced even sizes. No other history is used."""
    need(type(target) is int and target%2==0 and target>=8,"even target required")
    ns = (target-6,target-4,target-2)
    need(all(k in history for k in ns),"missing previous even size")
    r = seed({k:history[k] for k in ns},target)
    y = sum(c*k*history[k] for c,k in zip((1,-3,3),ns))/target
    need(abs(y-r["centre"])<1e-11,"recurrence mismatch")
    r["centre"] = y
    return r


def archive():
    tables = []
    for file,sha in FILES.items():
        p = ARCHIVE/file
        need(hashlib.sha256(p.read_bytes()).hexdigest()==sha,"changed forecast archive")
        with p.open(encoding="utf-8-sig",newline="") as f:
            tables.append(list(csv.DictReader(f)))
    points,fits = tables
    need([int(x["N"]) for x in points]==list(range(5,13)),"unexpected ED input")
    g = {int(row["N"]):float(row["g"]) for row in points}
    with (HERE/"public.csv").open(encoding="utf-8") as f:
        even = {int(r["N"]):float(r["g"]) for r in csv.DictReader(f)}
    need(even=={i:g[i] for i in (6,8,10,12)},"public input differs")
    return g,fits


def forecast(target):
    """Reuse the stored g forecast and verify its smaller-size provenance independently."""
    g,fits = archive()
    selected = [r for r in fits if r["model"]==MODEL and int(r["first"])==6
                and int(r["last"])==min(12,target-1) and int(r["target"])==target]
    need(len(selected)==1,"forecast not present")
    row = selected[0]
    r = seed({k:y for k,y in g.items() if 6<=k<target},target)
    need(abs(float(row["prediction"])-r["centre"])<1e-11 and
         abs(float(row["train_rmse"])-r["train_rmse"])<1e-11,"stored fit mismatch")
    r.update(centre=float(row["prediction"]),source=FILES,kind="historical_replay" if target<=12 else "forecast")
    if target in HALF:
        r["search_half_width"] = HALF[target]
    return r


def write(out):
    out.mkdir(parents=True,exist_ok=True)
    for target in (10,11,12,13,14,16,18,20):
        if target==12:
            # Retain the lower-only design of the ongoing experiment.
            with (HERE.parent/"cal12"/"lower.csv").open(encoding="utf-8") as f:
                small = {int(v["N"]):float(v["g"]) for v in csv.DictReader(f)}
            need(list(small)==[6,8,10],"unknown lower data")
            r = dict(last_three(small,12),kind="historical_replay_even")
        else:
            r = forecast(target)
        with (out/f"N{target}.json").open("x",encoding="utf-8",newline="\n") as f:
            json.dump(r,f,indent=2,allow_nan=False)
            f.write("\n")
        print(target,r["centre"],r["amplification"],r["kind"])


if __name__=="__main__":
    write(Path(sys.argv[1]))
