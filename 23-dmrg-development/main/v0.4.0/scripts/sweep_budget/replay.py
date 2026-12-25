"""Offline decision experiment using frozen DMRG measurements only."""
import csv
from pathlib import Path
import sys

import numpy as np
from scipy.interpolate import CubicHermiteSpline
from records import Sample, archived, ten, union
from budget import contributions, LABELS, need, summary
from match import interpolate
from resources import write_csv


def arrays(points):
    return [np.array([[p.point[k][label] for label in LABELS] for p in points])
            for k in ("energy","slope")]


def curve(bounds,method,*,low=None,anchor=None,reference=None):
    """Return energy and response at any g in the proposed interval.

    An anchor is a single point. No unselected high endpoint or holdout
    enters these calculations. Use the identical interpolation for all levels.
    """
    a,b = bounds
    need(a<b,"bad interval")
    if method=="both":
        ends = reference
    elif method=="linear":
        ends = None
    else:
        ends = low
    if ends:
        need([r.point["g"] for r in ends]==list(bounds),"wrong curve interval")
        y,s = arrays(ends)
        spline = CubicHermiteSpline([a,b],y,s,extrapolate=False)
    if anchor:
        x = anchor.point["g"]
        need(x in bounds,"anchor outside ends")
        ea,da = (v[0] for v in arrays([anchor]))
    def at(g):
        need(a<=g<=b,"outside scan")
        if method in ("both","raw"):
            e,d = spline(g),spline(g,1)
        elif method=="linear":
            e,d = ea+(g-x)*da,da
        elif method in ("shift","shift_slope"):
            k = da-spline(x,1) if method=="shift_slope" else np.zeros_like(da)
            e = ea+(spline(g)-spline(x))+(g-x)*k
            d = spline(g,1)+k
        elif method=="curvature":
            # Integrate a slope linear in g. The constant bias of the early
            # energies cancels; a constant bias of their slopes also cancels.
            second = (s[1]-s[0])/(b-a)
            e = ea+(g-x)*(da+.5*(g-x)*second)
            d = da+(g-x)*second
        else:
            raise ValueError("unknown method")
        return summary(g,e.tolist(),d.tolist())
    return at


def solve(bounds,f):
    ends = [f(x) for x in bounds]
    if ends[0]["F"]*ends[1]["F"]>=0:
        return None,"not_bracketed"
    try:
        root = interpolate(ends)["root"]
    except ValueError as exc:
        if str(exc) in ("turning point in Hermite interpolant","ambiguous Hermite zero"):
            return None,"ambiguous"
        raise
    pred = f(root)
    need(abs(pred["F"])<2e-12,"curve and scalar Hermite root disagree")
    return pred,"inside"


def cases(ends,levels):
    yield "full","both","both",ends,dict(reference=ends)
    for i,side in enumerate(("lo","hi")):
        yield "none","linear",side,[ends[i]],dict(anchor=ends[i])
    for label,low in levels.items():
        yield label,"raw","none",low,dict(low=low)
        for i,side in enumerate(("lo","hi")):
            for method in ("shift","shift_slope","curvature"):
                yield label,method,side,[ends[i],*low],dict(low=low,anchor=ends[i])


def compare(n,ends,levels):
    bounds = [a.point["g"] for a in ends]
    need(all(a.labels for a in ends) and not ends[0].parents and not ends[1].parents, "bad endpoints")
    count,secs = union(*ends)
    ref,status = solve(bounds,curve(bounds,"both",reference=ends))
    need(status=="inside","reference does not bracket a root")
    for kind,method,side,inputs,opts in cases(ends,levels):
        f = curve(bounds,method,**opts)
        pred,status = solve(bounds,f)
        work,paid = union(*inputs)
        need(0<work<=count and 0<paid<=secs+1.e-8, "uncovered cost")
        v = dict(N=n,low=kind,method=method,anchor=side,input_labels=all(x.labels for x in inputs),
                 root_status=status,reference_g=ref["g"],candidate_g=pred["g"] if pred else None,
                 delta_g=pred["g"]-ref["g"] if pred else None,S_pred=pred["Delta_S"] if pred else None,
                 delta_S_root=pred["Delta_S"]-ref["Delta_S"] if pred else None,
                 sweeps=work,full_sweeps=count,work_s=paid,full_work_s=secs,work_fraction=paid/secs)
        yield v,f,{k[0] for x in inputs for k in x.work}


def check(trial,f,jobs,target,tag):
    g = target.point["g"]
    need(target.labels and not {k[0] for k in target.work}.intersection(jobs),"not separate measurements")
    p = f(g)
    row = {key:trial[key] for key in ("N","low","method","anchor","input_labels","root_status")}
    c,secs = union(target)
    reachable = set(target.parents)<=jobs
    row.update(held=tag,g=g,observed_R=target.point["R"],predicted_R=p["R"],
               observed_S=target.point["Delta_S"],predicted_S=p["Delta_S"],
               held_sweeps=c,held_solver_s=secs,parents_available=reachable,
               with_check_work_fraction=(trial["work_s"]+secs)/(trial["full_work_s"]+secs)
               if reachable else None)
    for name in LABELS:
        row["delta_"+name] = p["energy"][name]-target.point["energy"][name]
    for d in contributions(tag,p,target.point):
        row["delta_"+d["observable"]] = d["signed_error"]
        row["abs_sum_"+d["observable"]] = d["sum_abs"]
    row["target_errors_small"] = max(abs(row["delta_R"]),abs(row["delta_Delta_S"]))<=1.e-4
    row["components_small"] = max(row["abs_sum_R"],row["abs_sum_Delta_S"])<=1.e-4
    return row


def tables():
    # N=6 is solely a formula check. Its second endpoint uses the first parent.
    small = [archived(q) for q in ("testlo","testhi")]
    bound = [x.point["g"] for x in small]
    small_fit,flag = solve(bound,curve(bound,"both",reference=small))
    need(flag=="inside" and abs(small_fit["g"]-interpolate([p.point for p in small])["root"])<1.e-13,
         "N=6 formula")
    predictions,errors = [],[]
    for n in (10,12):
        if n==10:
            ends = [ten(k) for k in ("lo","hi")]
            levels = {"early":[ten(k,True) for k in ("lo","hi")]}
        else:
            ends = [archived(k) for k in ("high1","high3")]
            levels = {"coarse":[archived(k) for k in ("coarse1","coarse3")],
                      "first":[archived(k,True) for k in ("high1","high3")]}
        completed = list(compare(n,ends,levels))
        # Read the observed candidate only after every prediction is built.
        targets = {"confirm":ten("confirm")} if n==10 else {k:archived(k) for k in ("final","high2")}
        need(abs(completed[0][0]["reference_g"]-next(iter(targets.values())).point["g"])<1.e-12,
             "wrong confirmation point")
        for t,f,jobs in completed:
            predictions.append(t)
            errors.extend(check(t,f,jobs,a,tag) for tag,a in targets.items())
    return predictions,errors


def report(folder):
    folder.mkdir(exist_ok=True,parents=True)
    for name,rows in zip(("models","holdouts"),tables()):
        dest = folder/(name+".csv")
        if dest.exists():
            with dest.open(encoding="utf8",newline="") as f:
                expected = list(csv.DictReader(f))
            need(expected==[{k:str(v) if v is not None else "" for k,v in row.items()} for row in rows],
                 "changed table "+name)
        else:
            write_csv(dest,rows)
        print(name,len(rows))


if __name__=="__main__":
    report(Path(sys.argv[1]))
