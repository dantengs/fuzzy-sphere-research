"""N=6 ablation on the first proposed g. Same incoming states as the direct jump to M=1200."""
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

from move import single
from policy import anchor, combined, digest, need, read, save

PREV = Path("../fastg-02")
RUN = PREV/"n6"
LADDER = (256,384,576,864,1200)


def action(role, row, old, previous):
    """Use a strict rank-exhaustion diagnostic for this small problem only."""
    need(role in ("current","stress"), "one J/T state required")
    ell, c2 = (2.,3.) if role=="current" else (6.,0.)
    first = row["sweeps"]==2
    predicted = old["energy"][0]+(row["g"]-old["g"])*old["slope"][0]
    row["transfer_change"] = abs(row["energy"][0]-predicted)
    row["budget"] = 5.e-5
    row["stable"] = not first and row["drift"]<=row["budget"]
    retained = max(map(abs,row["discarded"]))<=1e-13
    labels = abs(row["L2"][0]-ell)<1e-6 and abs(row["C2"][0]-c2)<1e-6
    if retained and labels and row["stable"]:
        return "finish"
    if first and row["M"]==old["M"] and row["transfer_change"]<=row["budget"] and not retained:
        return "raise"
    if row["sweeps"]<6 and not row["stable"]:
        return "repeat"
    return "raise" if row["M"]<LADDER[-1] else "unresolved"


def trial(role):
    need(role in ("current","stress"),"wrong role")
    start = perf_counter()
    cfg,_,_,_,_ = anchor(6)
    proposal = read(RUN/"a/report.json")
    old = proposal["rows"][1 if role=="current" else 2]
    parent = RUN/"a"/role
    need(proposal["N"]==6 and proposal["phase"]=="a" and
         digest(parent/"result.json")==proposal["inputs"][f"n6/a/{role}/result.json"],"stale anchor")
    fp = sorted((parent/"checkpoints").glob("generation_*/manifest.json"))[-1]
    ident = dict(N=6,role=role,g=proposal["next_g"],phase="caps",source=digest("inputs.sha256"),
                 job=os.environ["SLURM_JOB_ID"],parent_digest=digest(fp),plan=digest(RUN/"a/report.json"))
    out = Path(role)
    out.mkdir()
    need(int(os.environ["SLURM_CPUS_PER_TASK"])==cfg["threads"],"thread count")
    with TemporaryDirectory(prefix="cap-test-") as scratch:
        data = single(out,ident,cfg,parent,old,scratch,caps=LADDER,source=PREV/"inputs.sha256",
                      decide=lambda *args:action(role,*args))
    need(digest(fp)==ident["parent_digest"], "changed parent")
    save(out/"result.json",dict(data,identity=ident,elapsed=perf_counter()-start))
    print("CHOICES",[(r["M"],r["sweeps"],r["action"]) for r in data["rows"]])


def score():
    ref = read(RUN/"ed.json")[1]
    need(ref["phase"]=="b" and ref["sha"]==digest(RUN/"b/report.json"), "different ED coupling")
    exact,full = ref["exact"],read(RUN/"b/report.json")
    g = exact["g"]
    logs = [read(Path(p)/"result.json") for p in ("current","stress")]
    need(all(x["identity"]["source"]==digest("inputs.sha256") and x["identity"]["g"]==g and
             x["rows"][-1]["action"]=="finish" for x in logs),"no verified stop")
    rows = []
    for name,states in (("first",[x["rows"][0] for x in logs]),
                        ("selected",[x["rows"][-1] for x in logs]),("full",full["rows"][1:])):
        q = combined(g,[full["rows"][0],*states])
        error = {k:q["energy"][k]-exact["energy"][k] for k in q["energy"]}
        row = dict(method=name,g=g,M=[r["M"] for r in states],R=q["R"],R_ED=exact["R"],
                   dE=error,delta_s=q["Delta_S"],dDelta_S=q["Delta_S"]-exact["Delta_S"],
                   match=abs(q["R"])<=1e-4,match_ed=abs(exact["R"])<=1e-4,
                   forecast=g-q["F"]/q["dF"])
        rows.append(row)
        print("SCORE",name,row)
    save("score.json",rows)
    need(max(map(abs,rows[1]["dE"].values()))<1e-8 and
         rows[1]["match"]==rows[1]["match_ed"],"small adaptive solve mismatch")


if __name__=="__main__":
    if sys.argv[1]=="score":
        score()
    else:
        trial(sys.argv[1])
