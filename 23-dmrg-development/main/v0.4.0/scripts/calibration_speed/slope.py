"""Prefix replay and slope diagnostics. No ED files or solver calls."""
from itertools import product
from pathlib import Path
import sys

from cost import worker
from lift import receipts
from budget import digest, read
from match import need, summary
from resources import write_csv


def tangent(n, stage, before, now, reference=None):
    """Keep the new F in every row. Only the prediction slope changes."""
    g,F,D,d = [now[k] for k in ("g","F","gap_J","dF")]
    need(d<0 and before["dF"]<0,"unexpected tangent")
    baseline = g-F/d
    changes = [("current",d),("cached",before["dF"]),
               ("cached_0",d+before["slope"]["vacuum"]-now["slope"]["vacuum"])]
    if g!=before["g"]:
        changes.append(("secant",(F-before["F"])/(g-before["g"])))
    for label,s in changes:
        need(s<0,"non-descending predictor")
        # A posteriori sensitivity, not an assumed bound from future data.
        dg = -F/s
        trial = g+dg
        diff = trial-baseline
        mismatch = abs(dg*(s-d))/D
        need(abs(abs(diff)*abs(d)/D-mismatch)<2e-14,"wrong slope sensitivity")
        yield dict(N=n,stage=stage,method=label,g=g,F=F,used_dF=s,actual_dF=d,
                   trial_g=trial,delta_from_tangent=diff,
                   delta_from_full=trial-reference if reference is not None else None,
                   linear_R_loss=mismatch)


def prefix(n, raw, b):
    folder = raw/f"n{n}/b"
    jobs = [worker(raw,j) for j in ((44396,44397,44398) if n==6 else (44426,44427,44428))]
    pieces = []
    for role,job in zip(("current","stress","pair"),jobs):
        path = folder/role/"result.json"
        need(job["name"]==f"fg{n}-b-{role}" and b["inputs"][str(path.relative_to(raw).as_posix())]==digest(path),
             "wrong B record")
        rows = read(path)["rows"]
        need([x["sweeps"] for x in rows]==([2] if role=="pair" else [2,4]),"prefix missing")
        pieces.append(rows)
    J,T,pair = pieces
    q, = pair
    final = b["point"]
    for j,t in product(J,T):
        obs = summary(q["g"],*[[q[k][0],j[k][0],t[k][0],q[k][1]] for k in ("energy","slope")])
        need(obs["dF"]<0 and j["g"]==t["g"]==obs["g"],"bad prefix")
        if j is J[-1] and t is T[-1]:
            need(obs==final,"inconsistent B")
        terms = [c*(obs["energy"][k]-final["energy"][k]) for k,c in (("current",-3),("stress",2))]
        # Hold launch, checks, checkpoint and transfer costs fixed. Remove only observed later batches.
        removed = [0 if row is steps[-1] else steps[-1]["dmrg_s"]+steps[-1]["measure_s"]
                   for row,steps in zip((j,t,q),pieces)]
        times = [w["seconds"]-r for w,r in zip(jobs,removed)]
        need(min(times)>0,"worker estimate invalid")
        guess = obs["g"]-obs["F"]/obs["dF"]
        yield dict(N=n,J=j["sweeps"],T=t["sweeps"],pair=q["sweeps"],
                   comparable_drift=j["stable"] and t["stable"],R=obs["R"],Delta_S=obs["Delta_S"],
                   dR_B=obs["R"]-final["R"],abs_R_weight=sum(map(abs,terms))/final["gap_J"],
                   dDelta_B=obs["Delta_S"]-final["Delta_S"],trial_g=guess,
                   delta_from_full=guess-b["forecast"],modeled_s=max(times),
                   modeled_saved_s=max(w["seconds"] for w in jobs)-max(times),
                   modeled_saved_core_h=sum(w["cores"]*r for w,r in zip(jobs,removed))/3600)


def route(raw,pts):
    jobs = [worker(pts/"full",44299),
            *[worker(raw,i) for i in (44409,44410,44425,44426,44427,44428,44437)],
            *[worker(pts/"step",i) for i in (44449,44450,44451,44452)]]
    a,j,t,sa,jb,tb,pb,sb,jc,tc,pc,sc = [r["seconds"] for r in jobs]
    score = sa+sb+sc
    b,c = max(jb,tb,pb),max(jc,tc,pc)
    b0,c0 = max(jb,tb),max(jc,tc)
    for label,first in (("archived",a+max(j,t)),("already_have_pair",max(j,t)),
                        ("launch_together",max(a,j,t))):
        total = first+score+b+c
        gain = b+c-b0-c0
        yield dict(schedule=label,A_s=first,B_s=b,C_s=c,score_s=score,total_s=total,
                   warm_pair_saved_max_s=gain,warm_pair_saved_max_fraction=gain/total,
                   core_h=sum(r["core_h"] for r in jobs[int(label=="already_have_pair"):]))


def main(root,out):
    raw = root/"fastg/raw"
    pts = root/"calibration_speed/points"
    small = root/"calibration_n6/raw"
    for folder in (raw,pts,small):
        receipts(folder)
    slopes,prefixes = [],[]
    for n in (6,10):
        table = read((small if n==6 else pts/"full")/"proposal.json")
        a,b,c = [read(raw/f"n{n}"/p/"report.json") if p!="c" or n==6 else read(pts/"step/score.json")
                 for p in ("a","b","c")]
        need(a["forecast"]==b["point"]["g"] and b["forecast"]==c["point"]["g"],"wrong ABC")
        for label,p,q in (("AB",a,b),("BC",b,c)):
            slopes.extend(tangent(n,label,p["point"],q["point"]))
        for idx,hi in enumerate(table["final"]["rows"]):
            # N=6 has no early point on both ends. Only compare the cold tangent itself.
            lo = table["early"]["rows"][idx] if n==10 else hi
            rows = list(tangent(n,("lo","hi")[idx],lo,hi,table["root"]))
            slopes.extend(rows if n==10 else rows[:1])
        prefixes.extend(prefix(n,raw,b))
    write_csv(out/"slopes.csv",slopes)
    write_csv(out/"prefix.csv",prefixes)
    write_csv(out/"route.csv",list(route(raw,pts)))


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
