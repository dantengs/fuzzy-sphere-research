"""Mechanical admission, plan inheritance and provenance. No ED target is opened."""
import hashlib
from pathlib import Path
import sys

import numpy as np

from curves import ROOT, require, read, save
from sameven import modes, family_size, prepare as handoff
from sameven.analysis import E

MC = ROOT/"mc"
SOLVER = "pqham/v04/build/combined"
PARTS = [13,13,13,13,12]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def admitted():
    for name in (ROOT/"test/synthetic.json",ROOT/"test/review.json",
                 "sameven/replay5/synthetic.json","sameven/replay5/review.json","pairanalysis/N8/review.json"):
        require(read(name)["passed"] is True,"failed prerequisite")
    checks = read("sameven/n7checked/review.json")
    require(checks["passed"] is True and len(checks["checks"])==15 and
            all(x is True for x in checks["checks"].values()), "N7 continuous gate")
    for job,n,mode in ((43292,7,"zeros"),(43293,7,"gaussian"),(43294,8,"zeros"),(43295,8,"gaussian")):
        data = read(f"evenfield/job-{job}/checks.json")
        require((data["n"],data["mode"])==(n,mode) and data["parent"]==sha("even_plan.json")
                and all(data[k] is True for k in ("passed","bitwise","simd","initial_state","guards"))
                and data["ordered_entries"]==192 and max(data["errors"].values())<2e-8,"field gate")
    save(ROOT/"continuum/admitted.json",dict(passed=True))


def make_plan():
    plan, baseline, spec = read("p03/plan.json"), read("stage8.json"), read("even_plan.json")
    s = spec["n8_mc"]
    require(s["parts"]==PARTS and s["family"]==family_size(8)==986 and
            s["relatives"]==list(modes(8)) and s["measurements_per_chain"]==288 and
            all(s[k]==plan[k] for k in ("trace2_chains","chains","blocks")) and
            all(s[k]==plan["mc"][k] for k in ("warmup","block_length","measure_every")) and
            all(s[k]==v for k,v in baseline["overrides"].items()) and
            s["root_seed"]!=spec["field_check"]["root_seed"] and
            s["task_id"]!=spec["field_check"]["task_id"], "registration mismatch")
    plan["experiment"] = spec["id"]
    plan["measurement"] = "V0,V2,V4,V6 ordered late-early, separate VEV at each cut, M-avg J, midpoint H"
    plan["mc"].update(**baseline["overrides"], relatives=s["relatives"])
    plan["fit"] = dict(method="expanded.extract_mc", fields=["conn.real","j.real"],singlet=[2,4,6],
            rules=E.RULES["version"], estimator_sha256=spec["artifacts"]["pairanalysis/expanded.py"])
    require(plan["mc"]["n"]==8 and sha(SOLVER)==spec["artifacts"][SOLVER], "solver configuration")
    plan["expansion"] = "One 64-chain batch only. Preserve all failures."
    return plan


def check_inputs():
    registration = read(MC/"inputs.json")
    plan = read(MC/"plan.json")
    require(plan==make_plan() and set(registration)==set(map(str,range(64))), "registration")
    for key in ("run_id","seed_hash","input_sha256"):
        require(len({v[key] for v in registration.values()})==64,"repeated stream")
    for i in range(64):
        require(registration[str(i)]["cfg"]==dict(plan["mc"],chain_id=i,trace=2 if i==0 else 1),
                "changed worker input")
    save(MC/"inputs.review.json",dict(passed=True,chains=64,parts=PARTS,trace2_chains=[0]))


def audit():
    regs = read(MC/"inputs.json")
    require({x.name for x in (MC/"chains").iterdir()}==set(regs), "incomplete batch")
    jobs = set()
    for part,size in enumerate(PARTS):
        run = read(MC/f"part{part}.json")
        jobs.add(run["job"])
        require(run["ids"]==list(range(part,64,5)) and run["workers"]==size and
                run["node"].split(".")[0]==f"example-node-384-{part}", "wrong placement")
        for i in run["ids"]:
            chain = MC/"chains"/str(i)
            logs = list((chain/"logs").glob("*.json"))
            require(len(logs)==1 and not (chain/"failure_dumps").exists(),"unexpected attempt")
            receipt = read(logs[0])
            require(receipt["slurm"]["JOB_ID"]==run["job"] and receipt["node"]==run["node"]
                    and receipt["run_id"]==regs[str(i)]["run_id"] and receipt["exit_code"]==0
                    and receipt["solver"]["resumed"]==0 and receipt["status"]=="COMPLETE"
                    and receipt["solver"]["measurements"]==288 and receipt["solver"]["sweeps"]==1600,
                    "incomplete worker")
    # p05 authenticates the binary, BLAS, checkpoints, blocks, measurement traces,
    # complete field IDs across chains and every nonlinear leave-one-out operation.
    require(len(jobs)==5,"missing jobs")
    save(MC/"chains.review.json",dict(passed=True,jobs=sorted(jobs),chains=64,attempts=64))


def check_handoff():
    src = MC/"aggregate"
    meta = read(src/"meta.json")
    require(meta["chains"]==64 and meta["measurements"]==64*288 and len(meta["resources"])==64,
            "incomplete aggregate")
    with (np.load(src/"combined.npz",allow_pickle=False) as a,
          np.load(src/"blind/mc.npz",allow_pickle=False) as b):
        test = handoff(8,a,relatives=read(MC/"plan.json")["mc"]["relatives"])
        require(set(test)==set(b.files) and all(np.array_equal(test[k],b[k]) for k in test),
                "blind handoff mismatch")
    save(src/"handoff.json",dict(passed=True, fields=["conn.real","j.real"], deletions=64))


def provenance():
    # Scientific rejections remain inside the sealed prediction and pass through
    # unchanged to p06. Only schema and completeness are assessed here.
    p = read(MC/"pred/mc.json")
    require([(d["index"],d["source_row"]) for d in p["deletions"]]==[(i,i+1) for i in range(64)],
            "missing or reordered deletions")
    for name in ("S","J","ratio"):
        x = p[name]
        require(x["accepted"] is (not x["reasons"]) and x["mc"]["n_chains"]==64 and
                set(x["windows"])=={"early","main","late"}, "incomplete channel")
    save(MC/"pred/provenance.json",dict(complete=True,deletions=64,
             source_sha256=sha(MC/"aggregate/blind/mc.npz"),estimator_sha256=sha("sameven/code.lock")))


if __name__=="__main__":
    action=sys.argv[1]
    if action=="plan":
        save(MC/"plan.json",make_plan())
    else:
        {"admit":admitted,"inputs":check_inputs,"audit":audit,"handoff":check_handoff,
         "provenance":provenance}[action]()
