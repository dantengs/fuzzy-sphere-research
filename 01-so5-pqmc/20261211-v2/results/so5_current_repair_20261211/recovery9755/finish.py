"""Strict 9755 recovery. Unmodified frozen reanalysis always gets true source IDs."""
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

from migrate import (ALL, ARMS, BASE, FIX, HERE, POINT, SHARDS, SNAP, SRC, config,
                     index, path, read, require, sha, verify_code, write)

PATCHED = HERE / "checked"
MERGED = HERE / "merged"


def verified(p, baseline, ids, *, patched=False):
    d = read(p)
    expected = config(baseline)
    if patched:
        expected["source_sha256"] = dict(expected["source_sha256"], stabilization=FIX)
    require(config(d)==expected and d["planned_chain_ids"]==sorted(ids), f"wrong run {p}")
    verify_code(d, PATCHED if patched else SRC)
    data = index(d, p)
    failures = d.get("failed_chain_errors", {})
    require(set(ids)-set(data)==set(map(int,failures)), f"unexplained gap in {p}")
    for i, message in failures.items():
        require("DD projector residual" in message and f"chain {i} failed during measure" in message,
                f"unexpected numerical failure {message}")
    return d, data


def check_run(d):
    require(d["status"]=="COMPLETED_CURRENT_ARM" and not d.get("failed_chain_errors"),
            f"unresolved on {d['arm']}: {d.get('failed_chain_errors')}")


def compatible_fields(a,b):
    with np.load(a,allow_pickle=False) as x, np.load(b,allow_pickle=False) as y:
        require(set(x.files)==set(y.files),"replay keys differ")
        for key in x.files:
            require(np.array_equal(x[key],y[key]),"replay mismatch: "+key)


def select367(d):
    result = read(HERE/"checks/fixed_replay.json")
    require(result["chain"]==367 and result["sweep"]==1524 and result["status"]=="REPLAY_PASS"
            and result["checked_residual"] <= result["tolerance"] == 1e-11
            and result["stabilization_sha256"]==FIX and result["pairs"]==len(d["plan"]["pairs"]),
            "bad replay")
    checked, r = verified(path(SHARDS/"checked367","main"),d,[367],patched=True)
    check_run(checked)
    old, s = verified(path(SHARDS/"original367","main"),d,[367])
    if 367 in s:
        check_run(old)
        compatible_fields(s[367]["path"],r[367]["path"])
        return s[367], False, "both_pass_identical"
    require(old["status"]=="INCOMPLETE_FAILED_CHAINS" and "367" in old["failed_chain_errors"],
            "original replay inconclusive")
    return r[367], True, "original_failed_residual_fixed_used"


def complete_half(d, data, plan):
    failures = []
    for node, ids in plan["nodes"].items():
        part, vals = verified(path(SHARDS/("half"+node),"dt_half"),d,ids)
        require(part["status"] in ("COMPLETED_CURRENT_ARM","INCOMPLETE_FAILED_CHAINS"),"shard not finished")
        require(not set(ids).intersection(data) and not set(ids).intersection(failures),"duplicate shard")
        data.update(vals)
        failures.extend(sorted(set(ids)-set(vals)))
    require(ALL-set(data)==set(failures),"missing scheduled IDs")
    if not failures:
        return []
    # Only a recorded projector-check failure is eligible for this second pass.
    from dqcp_v2 import current_campaign as cc
    require(Path(cc.__file__).resolve()==PATCHED/"dqcp_v2/current_campaign.py","retry needs checked source")
    target = SHARDS/"checked_half"
    p = path(target, "dt_half")
    fixed = config(d)
    fixed["source_sha256"] = dict(fixed["source_sha256"],stabilization=FIX)
    verify_code(fixed, PATCHED)
    failures.sort()
    if not p.exists():
        write(p,dict(fixed,planned_chain_ids=failures,completed_chain_ids=[],checkpoint_files=[],
                     status="PREPARED",failed_chain_errors={}))
    require(read(p)["planned_chain_ids"]==failures, "retry IDs changed")
    print("retry on the identical global streams",failures,flush=True)
    cc.run_arm(fixed,target,int(os.environ["SLURM_CPUS_PER_TASK"]),failures[0],1)
    rerun, vals = verified(p,d,failures,patched=True)
    check_run(rerun)
    data.update(vals)
    return failures


def check_file(r, cid, d):
    with np.load(r["path"],allow_pickle=False) as z:
        require(z["chain_ids"].tolist()==[cid],f"wrong chain {cid}")
        n = int(d["block_length"])
        w = z["series_weight"]
        require(w.shape==(1,3*n) and np.isfinite(w).all() and np.all(w>0),f"bad weights {cid}")
        for b in range(3):
            prefix = f"B{b+1}_"
            require(z[prefix+"count"].tolist()==[n] and
                    np.isclose(z[prefix+"weight_numerator"][0],w[0,b*n:(b+1)*n].sum(),rtol=1e-13,atol=0),
                    f"bad block {cid} {b}")


def assemble(arm, baseline, data, patched):
    require(set(data)==ALL, f"incomplete {arm}")
    out = path(MERGED,arm)
    raw = out.with_name(out.stem+"_raw")
    raw.mkdir(parents=True,exist_ok=True)
    files=[]
    for cid,r in sorted(data.items()):
        check_file(r,cid,baseline)
        cp = Path(r["path"])
        to = raw / cp.name
        if not to.exists():
            temp = to.with_suffix(".partial")
            temp.write_bytes(cp.read_bytes())
            temp.replace(to)
        require(sha(to)==r["sha256"],f"merged hash mismatch {cid}")
        files.append(dict(r,path=str(to),origin=str(cp),stabilization_sha256=FIX if cid in patched else BASE))
    outdoc = dict(config(baseline),planned_chain_ids=sorted(ALL),completed_chain_ids=sorted(ALL),
                  failed_chain_errors={},status="COMPLETED_CURRENT_ARM",checkpoint_files=files,
                  validator_recovery_ids=sorted(patched))
    if patched:
        # Maintain strict source comparison, including for downstream callers.
        outdoc["source_sha256"] = dict(outdoc["source_sha256"],
            stabilization={"original":BASE,"rechecked":FIX,"ids":sorted(patched)})
    write(out,outdoc)
    return sha(out)


def main():
    plan = read(HERE/"dispatch.json")
    provenance={"dispatch_sha256":sha(HERE/"dispatch.json"),"validation_only_fix":FIX,
                "base_validator":BASE,"arms":{}}
    for arm in ARMS:
        p=path(SNAP,arm)
        require(plan["frozen"][arm]==sha(p),"snapshot changed")
        d=read(p)
        require(d["planned_chain_ids"]==sorted(ALL) and d["arm"]==arm and d["point"]==POINT,"wrong original")
        verify_code(d)
        data=index(d,p)
        fixed=[]
        if arm=="main":
            require(ALL-set(data)=={367} and set(d["failed_chain_errors"])=={"367"},"unexpected gap")
            data[367], changed, provenance["replay367"] = select367(d)
            if changed:
                fixed=[367]
        elif arm=="dt_half":
            fixed=complete_half(d,data,plan)
        else:
            check_run(d)
        digest=assemble(arm,d,data,fixed)
        provenance["arms"][arm]={"merged_sha256":digest,"validator_recovery_ids":fixed,"count":len(data)}
        print(arm,len(data),"validator repairs",fixed,flush=True)
    write(HERE/"checks/merge.json",provenance)
    report=MERGED/"reports"/(POINT+"_current.json")
    staged=report.with_name(POINT+"_strict.json")
    subprocess.run([sys.executable,"-B","-m","dqcp_v2.current_reanalysis","--campaign-root",
                    str(MERGED),"--point",POINT,"--output",str(staged)],cwd=SRC,
                    env=dict(os.environ,PYTHONPATH=str(SRC)),check=True)
    obj=read(staged)
    for arm in ARMS:
        rec=obj["records"][arm]
        require(rec["status"]=="ANALYZED" and rec["completed"]==rec["planned"]==len(ALL),
                "incomplete analysis")
    obj["recovery"]=provenance
    # Never present a mixed-source result as a same-version certification.
    if any(row["validator_recovery_ids"] for row in provenance["arms"].values()):
        require(obj["ed_validated_E_J"] is None and obj["current"]["E_J"] is None,
                "unexpected certification of mixed source")
        obj["role"]="recovery_diagnostic_mixed_validator"
    write(report,obj)
    print(report,obj["current"]["status"],obj["benchmark_status"],flush=True)


if __name__=="__main__":
    main()
