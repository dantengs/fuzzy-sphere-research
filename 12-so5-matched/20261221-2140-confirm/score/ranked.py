"""Independent E/F scoring under the locked D schema, with one common raw-family gate."""
import sys
from pathlib import Path
from compare import CHANNELS, number, read, require, score_method
from extensions import quality, write_csv, write_json


def causes(row, info):
    # Fixed codes only. No estimator strings, labels or fitted values in review.json.
    tags = []
    for flag,tag in ((not row["exact_channel"],"exact_gate"),(row["fit_accepted"] is False,"fit_rejected"),
                     (info.get("invalid_loo"),"invalid_deletion")):
        if flag:
            tags.append(tag)
    for text,tag in (("drift","drift"),("signal","weak_signal"),("closure","closure"),
                     ("relative_se","precision"),("residual","residual")):
        if any(text in r for r in info.get("reasons",())):
            tags.append(tag)
    return tags


def compare(case, out):
    route,scope = case["route"],case["scope"]
    require(route in ("E","F") and scope in ("old","fresh"))
    plan = read("p03/plan.json")
    truth = read("ed01/continuum/truth.json")
    folder = Path(case["exact_dir"])
    source = case["mc_json"]
    if scope=="fresh":
        decision = read("score/fresh01/decision.json")
        require(route in (decision["primary"],decision["supplementary"]))
        require(read("score/old-"+route+".case")["exact_dir"] == case["exact_dir"])
    label = "old_mc_diagnostic" if scope == "old" else "new_shared_stream"
    rows,legacy = score_method("route"+route,folder,source,truth,plan,scope=label)
    # A missing MC result is final only after a registered exact failure.
    require(source is not None or (scope == "old" and not rows[0]["exact_gate"]))
    raw = read("results01/quality.json")["raw"] if scope=="old" else read("score/fresh01/raw/review.json")
    require(raw["tests"]==602 and type(raw["passed"]) is bool)
    exact = {k:read(folder/(k+".json")) for k in "abc"}
    model = read(source) if source else None
    detail,status = {},{}
    for row in rows:
        name = row["channel"]
        q = {k:quality(d[name],False) for k,d in exact.items()}
        for k in "abc":
            require(q[k]["accepted"] == (exact[k][name][CHANNELS[name]] is not None))
        full = {}
        if model is not None:
            full = quality(model[name],True)
            q["mc"] = full
            q["p06_reasons"] = legacy[name]["reasons"]
            if name=="ratio":
                cov = model[name]["mc"].get("covariance_2S_J")
                full["covariance_2S_J"] = cov
                if cov is not None:
                    require(len(cov)==2 and all(len(x)==2 for x in cov))
                    off = number(cov[0][1])
                    require(off == number(cov[1][0]))
                    row["cov_2S_J"] = off
                    row["cov_S_J"] = off/2 if off is not None else None
        for w in ("early","late"):
            row[w+"_drift"] = number((full.get("relative_drift") or {}).get(w))
        detail[name] = q
        tags = causes(row,full)
        for k in ("invalid_estimate","matched_discrepancy","accuracy","precision"):
            if k in q.get("p06_reasons",[]) and k not in tags:
                tags.append(k)
        if model is None:
            tags.append("mc_not_run")
        status[name] = dict(passed=bool(row["accepted"] and row["exact_channel"]), failures=tags)
    write_csv(out/"spectra.csv",rows)
    write_json(out/"diagnostics.json",detail)
    write_json(out/"review.json",dict(route=route,scope=scope,raw_passed=raw["passed"],
        exact_passed=rows[0]["exact_gate"],channels=status,
        passed=raw["passed"] and all(r["passed"] for r in status.values())))


if __name__=="__main__":
    compare(read(sys.argv[1]),Path(sys.argv[2]))
