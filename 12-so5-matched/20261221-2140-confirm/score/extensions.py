"""Two independent sealed comparisons. review.json contains only bounded status fields."""
import csv
import json
from pathlib import Path
import sys

from compare import CHANNELS, number, read, require, score_method

ABS = REL = 1e-9


def write_json(file, data):
    with file.open("x") as f:
        json.dump(data, f, allow_nan=False, indent=2)


def write_csv(file, rows):
    with file.open("x", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def fuzz(out):
    ref = read("ed01/continuum/truth.json")
    other = read("fuzz/r1/43179/cold.sealed.json")
    rows, status = [], {}
    for key in ("E0","S","J","Delta"):
        x, y = number(ref[key]), number(other[key])
        require(x is not None and y is not None)
        d = abs(y-x)
        rel = number(d/abs(x)) if x else None
        a = d <= ABS
        b = rel <= REL if rel is not None else d==0
        rows.append(dict(label=key,python_ed=x,fuzzified=y,absolute_error=d,relative_error=rel,
                         absolute_limit=ABS,relative_limit=REL,abs_passed=a,rel_passed=b,passed=a and b))
        status[key] = dict(passed=a and b,absolute_passed=a,relative_passed=b)
    write_csv(out/"labels.csv",rows)
    return dict(passed=all(v["passed"] for v in status.values()),labels=status)


def quality(record, stochastic):
    reasons = record["reasons"]
    require(type(record["accepted"]) is bool and record["accepted"] == (not reasons))
    d = dict(accepted=record["accepted"],reasons=reasons,relative_drift=record.get("relative_drift"))
    if stochastic:
        stats = record["mc"]
        require(stats["n_chains"] == 64)
        d.update({k:stats.get(k) for k in ("relative_drift_se","drift_upper","invalid_loo","invalid_loo_reasons")})
    return d


def route_d(out):
    job = Path("score/D.job").read_text().strip()
    require(job.isdigit())
    folder = Path("routeD/exact-43182/predictions")
    source = Path("routeD")/("mc-"+job)/"predictions/mc.json"
    plan = read("p03/plan.json")
    truth = read("ed01/continuum/truth.json")
    scored, reports = score_method("routeD", folder, source, truth, plan)
    pred = {k:read(folder/(k+".json")) for k in "abc"}
    mc = read(source)
    status, detail = {}, {}
    for row in scored:
        name = row["channel"]
        q = {k:quality(v[name],False) for k,v in pred.items()}
        q["mc"] = quality(mc[name],True)
        for k in "abc":
            require(q[k]["accepted"] == (pred[k][name][CHANNELS[name]] is not None))
        row["early_drift"] = number((q["mc"]["relative_drift"] or {}).get("early"))
        row["late_drift"] = number((q["mc"]["relative_drift"] or {}).get("late"))
        stats = mc[name]["mc"]
        if name=="ratio":
            cov = stats.get("covariance_2S_J")
            q["mc"]["covariance_2S_J"] = cov
            if cov is not None:
                require(len(cov)==2 and all(len(r)==2 for r in cov))
                offdiag = number(cov[0][1])
                require(offdiag == number(cov[1][0]))
                row["cov_2S_J"] = offdiag
                row["cov_S_J"] = None if offdiag is None else offdiag/2
        q["p06_reasons"] = reports[name]["reasons"]
        detail[name] = q
        # Never copy arbitrary strings from a sealed file to the status channel.
        causes = []
        if not row["exact_channel"]:
            causes.append("exact_gate")
        if not row["fit_accepted"]:
            causes.append("fit_rejected")
        if stats.get("invalid_loo"):
            causes.append("invalid_deletion")
        if any("drift" in r for r in mc[name]["reasons"]):
            causes.append("drift")
        if any("signal" in r for r in mc[name]["reasons"]):
            causes.append("weak_signal")
        for tag in ("invalid_estimate","matched_discrepancy","accuracy","precision"):
            if tag in reports[name]["reasons"]:
                causes.append(tag)
        status[name] = dict(passed=row["accepted"] and row["exact_channel"], failures=causes)
    write_csv(out/"spectra.csv",scored)
    write_json(out/"diagnostics.json",detail)
    return dict(passed=all(v["passed"] for v in status.values()),channels=status)


if __name__=="__main__":
    out = Path(sys.argv[2])
    status = {"D":route_d,"Fuzz":fuzz}[sys.argv[1]](out)
    write_json(out/"review.json",status)
