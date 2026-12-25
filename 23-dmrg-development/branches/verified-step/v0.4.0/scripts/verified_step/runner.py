"""Warm comparison on two new points of the same g. Never mutate or regenerate the parent."""
import os
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
G={6:.863,8:.892,10:.9441}
UP=Path("/work/example/dqcp_dmrg/confirm-warm-1224")
COLD=Path("cold")


def verify_origin(seal):
    from policy import ROLES,read,digest,need
    root=UP/seal["tag"]
    rev=read(root/"revision.json")
    need(rev["sha"]==seal["revision"] and rev["tag"]==seal["tag"] and
         (root/"job").read_text().strip()==seal["job"] and
         digest(root/"inputs.sha256")==seal["source"] and COLD.is_symlink() and
         COLD.resolve(strict=True)==root/COLD and digest(COLD/"plan.json")==seal["plan"],"wrong cold origin")
    for role in ROLES:
        source=COLD/role
        manifests=sorted((source/"checkpoints").glob("generation_*/manifest.json"))
        need(digest(source/"result.json")==seal["results"][role] and manifests and
             digest(manifests[-1])==seal["manifests"][role]==
             manifests[-1].with_name("COMPLETE").read_text().strip(),"wrong generation")


def prepare(n,seal):
    from advance import next_point
    from policy import ROLES,digest,save
    from warm_schedule import PROFILES
    COLD.symlink_to(UP/seal["tag"]/COLD,target_is_directory=True)
    verify_origin(seal)
    for name in PROFILES:
        next_point(name,COLD.name,ROLES,G[n],dual_check=n<=8,profile=name,parent_seal=seal)
        root=Path(name)
        save(root/"locked.json",dict(plan=digest(root/"plan.json")))


def pair(root,p):
    from policy import digest,need
    import bridge
    provider=p["warm_start"]["provider"]
    ext=(bridge.STOCK if provider=="stock" else Path("candidate")).resolve()
    os.environ.update(DQCP_ENV_MANIFEST_SHA256=digest(ext/"bundle.sha256"),DQCP_ENV_MIB="96")
    sys.path.insert(0,str(ext))
    import worker
    need(Path(worker.__file__).resolve()==ext/"worker.py","unapproved provider")
    sys.argv=[worker.__file__,str(HERE.parent/"cal14/solve14.py"),root.name,"pair"]
    worker.main()
    return dict(bundle=digest(ext/"bundle.sha256"),rect=bridge.counts["rect"],calls=bridge.counts["calls"])


def run(root,role):
    from policy import digest,need,read,save
    from warm_schedule import validate
    plan=root/"plan.json"
    p=read(plan)
    need(digest(plan)==read(root/"locked.json")["plan"] and root.name==p["warm_start"]["profile"],
         "wrong plan")
    validate(p,COLD)
    if role=="pair":
        native=pair(root,p)
        r=read(root/role/"result.json")
        expected=2*(p["N"]-3)*len(r["records"]) if root.name=="graduated" else 0
        need(native["rect"]==expected,"wrong rectangular dispatch count")
        save(root/role/"native.json",native)
    else:
        from solve14 import solve
        solve(root.name,role)


def measure():
    from policy import ROLES,read,save,need
    from spectral_control.decision import assemble
    from stitch import collect
    from warm_schedule import PROFILES
    for name in PROFILES:
        root=Path(name)
        p=read(root/"plan.json")
        doc=collect(name,name)
        tracks={r:read(root/r/"result.json")["rows"] for r in ROLES}
        checks,ok=assemble(tracks,{r:c[-1] for r,c in p["caps"].items()})
        need(ok==all(seq[-1]["action"]=="finish" for seq in tracks.values()),"inconsistent stop")
        save(root/"report.json",dict(doc,checks=checks,eligible=ok))
        print("POINT",name,ok,doc["point"],flush=True)


def main(name,role):
    from gate import install_guards,need
    cpus=list(map(int,os.environ["DQCP_PINNED"].split(",")))
    need(set(cpus)==os.sched_getaffinity(0) and len(cpus)==int(os.environ["SLURM_CPUS_PER_TASK"]),"affinity")
    os.environ["OMP_PLACES"]=",".join("{%s}"%v for v in cpus)
    guards=install_guards()
    from policy import ROLES,read,save
    from warm_schedule import PROFILES
    rev=read("revision.json")
    n=rev["N"]
    need(n in G and rev["order"]=="verified_step","wrong test")
    seal=read(HERE/"anchors.json")[str(n)]
    if (name,role)==("both","plan"):
        prepare(n,seal)
    else:
        verify_origin(seal)
        if (name,role)==("both","measure"):
            measure()
        else:
            need(name in PROFILES and role in ROLES,"unknown stage")
            run(Path(name),role)
    verify_origin(seal)
    need(guards["forbidden"]==0,"unexpected solver")
    save(Path("logs")/f"{name}-{role}-guard.json",dict(cpus=cpus,counters=guards))
    print("VERIFIED",name,role,flush=True)


if __name__=="__main__":
    main(*sys.argv[1:])
