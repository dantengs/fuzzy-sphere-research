"""Check the extrapolation and local ED scans. The four coefficients never change."""
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"calibration"))
from budget import digest, need
from compare import check_ref
from fit import predict
from match import interpolate
from resources import load, summarize, write_csv
import json


def audit(d,reference,out):
    sources = d/"low"
    jobs = load(sources)
    old = load(reference)
    need(digest(sources/"public.csv")==digest(Path(__file__).with_name("public.csv")), "different coefficients")
    info = predict()
    values = {int(x["N"]):float(x["g"]) for x in info["public"]}
    g = values
    # Independent normal equations, including the zero weight of N=8 in this prediction.
    need(abs(info["centre"]-(-g[6]/2+g[10]/2+g[12]))<1e-14, "mismatched extrapolation")
    for k in (0,1):
        need(abs(sum(int(i)**k*y for i,y in info["residuals"].items()))<1e-12, "invalid linear fit")
    records,checks = [],[]
    for n in (6,8,10):
        if n==10:
            folder, = reference.glob("tune-*")
            job, = [j for j in old if j[0]["name"]=="ged-tune"]
        else:
            job, = [j for j in jobs if j[0]["name"]==f"low14-n{n}"]
            folder = sources/("narrow-"+job[0]["job"])
        meta,points = check_ref(folder/"reference.toml",n,"tune" if n==10 else "narrow")
        end = sorted(points)
        need(meta["job"]==job[0]["job"] and len(points)>=4 and g[n] in points,
             "unidentified local scan")
        fit = interpolate([points[end[0]],points[end[-1]]])
        measured = points[meta["g"]]
        need(abs(measured["R"])<=1e-10, "failed ED match")
        for row in points.values():
            records.append(dict(N=n,job=meta["job"],g=row["g"],R=row["R"],Delta_S=row["Delta_S"],
                                F=row["F"],dF=row["dF"],**row["energy"]))
        t = summarize([job])
        checks.append(dict(N=n,job=meta["job"],published=g[n],lo=end[0],hi=end[-1],
                           R_published=points[g[n]]["R"],g_ed=meta["g"],correction=meta["g"]-g[n],
                           g_hermite=fit["root"],R=measured["R"],Delta_S=measured["Delta_S"],
                           physical_core_h=t["physical_core_h"],seconds=t["slurm_active_union_s"],
                           worker_gib=t["max_process_gib"],evidence=digest(folder/"reference.toml")))
    out.mkdir(exist_ok=True,parents=True)
    info["new_jobs"] = summarize(jobs)
    write_csv(out/"ed_scans.csv",records)
    write_csv(out/"ed_centres.csv",checks)
    with (out/"linear.json").open("x",encoding="utf-8",newline="\n") as f:
        json.dump(info,f,allow_nan=False,indent=2)
        f.write("\n")
    print("N=14 forecast",info["centre"],"direct ED checks",[(r["N"],r["g_ed"]) for r in checks])


if __name__=="__main__":
    audit(*(Path(x) for x in sys.argv[1:]))
