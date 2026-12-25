"""Re-evaluate a locked tangent proposal, moving g alone for one round trip."""
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

from move import doublet, single
from policy import (FINE, ROLES, anchor, combined, digest, exchange, need, next_g,
                    read, save, state_ok)

PREV = Path("../fastg-02")


def proposal(n):
    base = PREV/f"n{n}/b"
    parent = read(base/"report.json")
    old = parent["point"]
    g = parent["forecast"]
    # Legacy reports only recorded stable. This continuation is a trial, not a confirmation.
    need(parent["N"]==n and parent["phase"]=="b" and parent["labels"]
         and parent.get("search_ready",parent["stable"])
         and old["dF"] < -1e-6 and g==next_g(n,old,True) and g!=old["g"]
         and abs(g-old["g"]+old["F"]/old["dF"])<1e-14, "unreliable tangent")
    for role in ROLES:
        path = base/role/"result.json"
        need(digest(path)==parent["inputs"][str(path.relative_to(PREV))], "changed parent")
    return base, parent, g


def run(n, role):
    start = perf_counter()
    base, report, g = proposal(n)
    cfg,_,pair,_,_ = anchor(n)
    prior = report["rows"][ROLES.index(role)]
    parent = base/role
    fp = sorted((parent/"checkpoints").glob("generation_*/manifest.json"))[-1]
    ident = dict(N=n,role=role,g=g,phase="step",source=digest("inputs.sha256"),
                 job=os.environ["SLURM_JOB_ID"],parent_digest=digest(fp),plan=digest(base/"report.json"),
                 upstream=digest(PREV/"inputs.sha256"),threads=int(os.environ["SLURM_CPUS_PER_TASK"]))
    out = Path(f"n{n}")/role
    out.mkdir()
    if role=="pair":
        need(ident["threads"]==pair["identity"]["threads"],"pair threads")
        data = doublet(out,ident,pair["identity"],parent,prior)
    else:
        need(ident["threads"]==cfg["threads"] and prior["M"]==FINE[n],"AB configuration")
        with TemporaryDirectory(prefix="tangent-") as scratch:
            data = single(out,ident,cfg,parent,prior,scratch,caps=[prior["M"]],
                          source=PREV/"inputs.sha256",decide=lambda *_:"finish")
    need(digest(fp)==ident["parent_digest"] and len(data["rows"])==1,"wrong parent or sweep count")
    save(out/"result.json",dict(data,identity=ident,elapsed=perf_counter()-start))
    print("STEP",n,role,g,data["rows"][-1]["energy"],data["transfer"],flush=True)


def assess(old, obs, labels):
    dg = obs["g"]-old["g"]
    changes = {k:obs["energy"][k]-v-dg*old["slope"][k] for k,v in old["energy"].items()}
    terms = [changes["vacuum"],-3*changes["current"],2*changes["stress"]]
    relative = sum(map(abs,terms))/obs["gap_J"]
    shift = abs(obs["F"]/obs["dF"]) if obs["dF"] < -1e-6 else None
    passed = (labels and shift is not None and shift<=.0005 and abs(obs["R"])<=1e-4
              and max(map(abs,changes.values()))<=5e-5 and relative<=1e-4)
    return dict(energy_changes=changes,terms=terms,net_change=sum(terms),relative_absolute=relative,
                shift=shift,passed=passed,tight_R=abs(obs["R"])<=1e-5)


def score(n):
    base, report, g = proposal(n)
    here = Path(f"n{n}")
    rows, checks, margins = [],{},{}
    for role,old in zip(ROLES,report["rows"]):
        path = here/role/"result.json"
        data = read(path)
        meta = data["identity"]
        row, = data["rows"]
        need(meta["plan"]==digest(base/"report.json") and meta["source"]==digest("inputs.sha256")
             and meta["role"]==role and meta["upstream"]==digest(PREV/"inputs.sha256")
             and row["M"]==old["M"] and row["sweeps"]==2 and row["g"]==g, "mixed state or budget")
        rows.append(row)
        checks[str(path)] = digest(path)
        margins[role] = exchange(old["g"],g,old["aux"],row["aux"],sum(old["slope"]),sum(row["slope"]))
    point = combined(g,rows)
    ok = state_ok(rows)
    metrics = assess(report["point"],point,ok)
    result = dict(N=n,inputs=checks,plan=digest(base/"report.json"),point=point,labels=ok,
                  exchange=margins,rows=rows,**metrics)
    print("SCORE",g,point["R"],point["Delta_S"],ok,metrics,flush=True)
    if n==6:
        ed = read(PREV/"n6/ed.json")[-1]
        need(ed["sha"]==digest(PREV/"n6/c/report.json") and ed["exact"]["g"]==g, "wrong N6 ED")
        result["dE"] = {k:v-ed["exact"]["energy"][k] for k,v in point["energy"].items()}
    save(here/"score.json",result)
    if n==6:
        need(metrics["passed"] and max(map(abs,result["dE"].values()))<1e-8, "N6 single round mismatch")


if __name__=="__main__":
    n,role = int(sys.argv[1]),sys.argv[2]
    need(n in (6,10) and role in (*ROLES,"score"),"scope")
    if role=="score":
        score(n)
    else:
        run(n,role)
