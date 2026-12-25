"""Opt-in thresholds for equal-bond, zero-noise continuations of validated spectra."""
from pathlib import Path

from policy import ROLES,digest,need,read
from spectral_control.decision import assemble

PROFILES={
    "strict":dict(first_pair=1e-9,first_ab=1e-14,provider="stock"),
    "graduated":dict(first_pair=1e-6,first_ab=1e-10,provider="native"),
}


def equal_caps(prior):
    return {k:[prior["caps"][k][-1]] for k in ROLES}


def prepare(root,prior,g,profile,*,seal=None):
    """Pin a verified source. A version change requires explicit per-channel provenance."""
    need(profile in PROFILES and root.name==prior["name"] and
         0<abs(g-prior["g"])<=.001+1e-14,"unverified profile or coupling step")
    settings=prior["settings"]
    need(prior["local_tolerance"]==1e-9 and settings["threshold"]==1e-14 and
         settings["keep_one"] and not settings["full_fci"] and
         settings["adaptive_ceiling"]==prior["caps"]["current"][-1]==prior["caps"]["stress"][-1]
         and not prior.get("ladder_test"),"need full-cap, strict three-channel parent")
    stamp=digest(root/"plan.json")
    records={k:read(root/k/"result.json") for k in ROLES}
    hashes={k:digest(root/k/"result.json") for k in ROLES}
    if seal is None:
        need(prior["source"]==digest("inputs.sha256"),"changed source without verified parent")
    else:
        need(seal["plan"]==stamp and seal["source"]==prior["source"] and seal["results"]==hashes
             and all(r["identity"]["job"]==seal["job"] and r["manifest"]==seal["manifests"][k]
                     for k,r in records.items()),"unrecognized upstream seal")
    for role,r in records.items():
        s=r["identity"]
        need(s["plan"]==stamp and s["source"]==prior["source"] and
             s["role"]==role and s["N"]==prior["N"] and s["g"]==prior["g"] and
             s["penalty"]==(0. if role=="current" else 8.) and
             r["rows"][-1]["action"]=="finish" and r["rows"][-1]["stable"] and
             r["rows"][-1]["g"]==prior["g"],"ineligible parent")
    _,ok=assemble({k:v["rows"] for k,v in records.items()},{k:c[-1] for k,c in prior["caps"].items()})
    need(ok,"upstream last returns do not identify the requested levels")
    return dict(profile=profile,parent_plan=stamp,upstream=prior["source"],parents=hashes,
                **PROFILES[profile])


def validate(p,root):
    cfg=p["warm_start"]
    old=read(root/"plan.json")
    need(digest(root/"plan.json")==cfg["parent_plan"] and cfg["upstream"]==old["source"] and
         p["parent_hashes"]==cfg["parents"] and p["caps"]==equal_caps(old) and
         p["settings"]==dict(old["settings"],g=p["g"]) and p["extra"]==old["extra"] and
         p["local_tolerance"]==old["local_tolerance"]==1e-9 and p["spectral_gate"] and
         0<abs(p["g"]-old["g"])<=.001+1e-14 and p["readout"]=="boundary" and
         cfg["profile"] in PROFILES and all(cfg[k]==v for k,v in PROFILES[cfg["profile"]].items()),
         "altered continuation plan")
    return cfg["upstream"]
