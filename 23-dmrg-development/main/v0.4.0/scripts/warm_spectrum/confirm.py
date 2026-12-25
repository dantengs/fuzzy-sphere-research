"""One cold DMRG channel at a predeclared coupling. No reference levels or parents."""
import json
import os
from pathlib import Path
import sys

# g, pair caps, J/T caps, initial support, additional support, physical cores, AB stack GiB
TASKS={
    6: (.862,[256],[1200],128,256,4,2),
    8: (.891,[1800],[1000,2048],480,1600,8,4),
    10: (.943593547472115,[1800,3000],[1000,2000,4000,6000],640,2100,16,12),
}
LADDERS=("fixed_a","raised_a","raised_b","fixed_b")


def start(n,tag):
    pair=TASKS[n][1]
    if tag=="cold":
        return pair,1410714+n
    if tag not in LADDERS:
        raise ValueError("unrecognized comparison")
    low={6:128,8:1000,10:1800}[n]
    caps=[low,pair[-1]] if tag.startswith("raised") else [pair[-1]]
    return caps,1410714+n if tag.endswith("a") else 1210702+10000*n


def plan(n,root):
    from gate import filehash
    from plans import create,validate
    from policy import read,save
    g,_,single,first,extra,cores,stack=TASKS[n]
    pair,seed=start(n,root.name)
    create(root.name,n,g,single=single,pair=pair,seed=seed,first=first,extra=extra,
           ceiling=single[-1],sectors_only=True,edge=True,dual_check=n<=8)
    template=root/"template.json"
    (root/"plan.json").rename(template)
    p=read(template)
    p["settings"].update(threads=cores,stack_gib=stack)
    p.update(pair_threads=cores,spectral_gate=True)
    if root.name in LADDERS:
        p["ladder_test"]=True
    save(root/"plan.json",validate(p))
    save(root/"locked.json",dict(plan=filehash(root/"plan.json"),template=filehash(template)))


def channel(role,root):
    if role=="pair":
        from gate import filehash
        ext=Path("v0.4.0/speed/extension").resolve()
        sys.path.insert(0,str(ext))
        import worker
        os.environ.update(DQCP_ENV_MANIFEST_SHA256=filehash(ext/"bundle.sha256"),DQCP_ENV_MIB="96")
        sys.argv=[worker.__file__,str(Path("v0.4.0/scripts/cal14/solve14.py").resolve()),root.name,role]
        worker.main()
    else:
        from solve14 import solve
        solve(root.name,role)


def combine(root):
    from policy import ROLES,read,save
    from spectral_control.decision import assemble
    from stitch import collect
    p=read(root/"plan.json")
    report=collect(root.name,root.name)
    tracks={r:read(root/r/"result.json")["rows"] for r in ROLES}
    checks,ok=assemble(tracks,{r:p["caps"][r][-1] for r in ROLES})
    report.update(checks=checks,eligible=ok,matched=ok and p["N"]==10 and report["spectral"])
    save(root/"report.json",report)
    print("POINT",ok,report["matched"],report["point"],flush=True)


def main(role,tag="cold"):
    from gate import install_guards,filehash,need
    cpus=list(map(int,os.environ["DQCP_PINNED"].split(",")))
    rev=json.loads(Path("revision.json").read_text())
    n=rev["N"]
    need((rev["order"]=="cold" and tag=="cold") or
         (rev["order"]=="ladder" and tag in LADDERS and role in ("plan","pair")),"trial mismatch")
    root=Path(tag)
    need(TASKS[n][5]==int(os.environ["SLURM_CPUS_PER_TASK"])==len(cpus) and
         set(cpus)==os.sched_getaffinity(0),"pinning")
    os.environ["OMP_PLACES"]=",".join("{%s}"%c for c in cpus)
    guard=install_guards()
    if role=="plan":
        plan(n,root)
    else:
        lock=json.loads((root/"locked.json").read_text())
        need(filehash(root/"plan.json")==lock["plan"],"modified plan")
        if role=="combine":
            combine(root)
        else:
            need(role in ("pair","current","stress"),"unexpected stage")
            channel(role,root)
    need(not guard["forbidden"],"unexpected solver")
    print("DMRG_ONLY",role,guard,flush=True)
    with (root/("guard-"+role+".json")).open("x") as f:
        json.dump(dict(counters=guard,cpus=cpus),f,sort_keys=True)


if __name__=="__main__":
    main(*sys.argv[1:])
