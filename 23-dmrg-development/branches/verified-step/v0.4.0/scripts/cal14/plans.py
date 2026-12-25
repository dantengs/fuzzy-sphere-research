"""Immutable input and identity of one g/M step. No reference spectrum is needed."""
from pathlib import Path
import math
import re

from policy import ROLES, digest, need, read, save
from fit import predict


def initial(tag):
    if tag in ("small","warm"):
        return (6,.86 if tag=="small" else .862)
    if tag in ("mid","hi","lo"):
        field = {"mid":"centre","hi":"upper","lo":"lower"}[tag]
        return (14,predict()[field])
    return None


def supported(name,n):
    diagnostics=("cold","fixed_a","raised_a","raised_b","fixed_b")
    return n in (6,12,14) or (name in diagnostics and n in (8,10))


def validate(p):
    n, g = p["N"], p["g"]
    need((supported(p["name"],n) or (p.get("warm_start") and p.get("parent") and n in (8,10)))
         and math.isfinite(g) and g>0, "wrong system")
    need(re.fullmatch("[a-z][a-z0-9_]*",p["name"]), "invalid name")
    expected = initial(p["name"])
    if expected is not None:
        need((n,g)==expected, "changed initial point")
    for role in ROLES:
        caps = p["caps"][role]
        maximum = 10000 if role=="pair" else p["settings"]["adaptive_ceiling"]
        need(caps and all(type(m)==int and 0<m<=maximum for m in caps) and
             all(a<b for a,b in zip(caps,caps[1:])), "invalid ladder")
    need(p["settings"]["N"]==n and p["settings"]["g"]==g and
         p["settings"]["penalties"]=={"L2":8.,"C2":8.},"wrong model")
    return p


def create(name,n,g,parent=None,*,single=None,pair=None,seed=None,first=None,extra=None,ceiling=None,
           sectors_only=False,edge=False,proof=None,dual_check=False):
    need(supported(name,n), "scope")
    small = n==6
    nt = 2 if small else 16
    single = single or ([1200] if small else [1000,2000,4000])
    pair = pair or ([256] if small else [1800,3000])
    cfg = dict(N=n,g=g,seed=seed or 1200702+n*10000,keep_one=True,
               noises=[1e-5,1e-6],later_noise=1e-7,threshold=1e-14,subspace=16,
               full_fci=not sectors_only,lowmem_noise=True,penalties=dict(L2=8.,C2=8.),
               threads=nt,stack_gib=2 if small else 40,
               adaptive_ceiling=ceiling or (1200 if small else 6000))
    p = dict(name=name,N=n,g=g,settings=cfg,source=digest("inputs.sha256"),
             caps=dict(current=single,stress=single,pair=pair),parent=parent,
             init=first or (128 if small else 1280),extra=extra or (256 if small else 1600),
             pair_threads=4 if small else 16,local_tolerance=1e-9)
    if edge:
        p.update(readout="boundary",readout_sha=digest("readout.sha256"),dual_check=dual_check)
    if proof:
        p.update(proof=str(proof),proof_sha=digest(proof))
    if parent is not None:
        origin = Path(parent)
        need(origin.name==parent and parent!=name, "bad parent")
        old = read(origin/"plan.json")
        need(old["N"]==n and old["source"]==p["source"],"different experiment")
        p["parent_hashes"] = {role:digest(origin/role/"result.json") for role in ROLES}
        for role in ROLES:
            rec = read(origin/role/"result.json")
            need(rec["identity"]["plan"]==digest(origin/"plan.json") and
                 rec["rows"][-1]["M"]<=p["caps"][role][0], "unverified state or shrinking M")
    validate(p)
    Path(name).mkdir()
    save(Path(name)/"plan.json",p)
    print("PLAN",name,n,g,p["caps"],parent,digest(Path(name)/"plan.json"))


def identity(folder,role,job,threads):
    p = validate(read(folder/"plan.json"))
    cfg = p["settings"]
    need(p["source"]==digest("inputs.sha256") and p["name"]==folder.name and
         role in ROLES and threads==(p["pair_threads"] if role=="pair" else cfg["threads"]), "wrong run")
    meta = dict(N=p["N"],role=role,g=p["g"],phase=p["name"],source=p["source"],
                threads=threads,job=job,plan=digest(folder/"plan.json"))
    parent,old,fp = None,None,None
    if p["parent"]:
        parent = Path(p["parent"])/role
        path = parent/"result.json"
        need(digest(path)==p["parent_hashes"][role], "stale upstream")
        prev = read(path)
        fp = sorted((parent/"checkpoints").glob("generation_*/manifest.json"))[-1]
        upstream = p["source"]
        if p.get("warm_start"):
            import warm_schedule
            upstream = warm_schedule.validate(p,parent.parent)
            meta.update(upstream=upstream,profile=p["warm_start"]["profile"])
        need(prev["identity"]["N"]==p["N"] and prev["identity"]["role"]==role
             and prev["identity"]["source"]==upstream and prev["manifest"]==digest(fp),
             "checkpoint mismatch")
        old = prev["rows"][-1]
        meta.update(parent=str(parent),parent_digest=digest(fp))
    return p,meta,parent,old,fp
