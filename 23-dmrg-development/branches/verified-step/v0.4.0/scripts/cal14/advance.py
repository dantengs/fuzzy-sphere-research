"""Construct a new immutable point from the same physical channel of a verified parent."""
from pathlib import Path
import sys

from plans import validate
from policy import ROLES, digest, need, read, save


def next_point(name,parent,roles,g,*,ab=None,pair=None,extra=None,dual_check=False,proof=None,ceiling=None,
               round_limit=None,stack_gib=None,cache_mib=None,pair_threads=None,ab_threads=None,
               svd_retry=False,profile=None,parent_seal=None):
    root = Path(parent)
    prior = validate(read(root/"plan.json"))
    need(root.name==parent and name!=parent and Path(name).name==name,"invalid point name")
    if profile is None:
        need(prior["N"] in (6,12,14) and prior["source"]==digest("inputs.sha256") and parent_seal is None,
             "wrong parent source")
    else:
        import warm_schedule
        need(tuple(roles)==tuple(ROLES) and not any((ab,pair,extra,proof,ceiling,round_limit,stack_gib,
             cache_mib,pair_threads,ab_threads,svd_retry)), "use the verified fixed-cap schedule alone")
        schedule=warm_schedule.prepare(root,prior,g,profile,seal=parent_seal)
    p = dict(prior)
    for k in ("original","original_hash","readout","readout_sha","proof","proof_sha"):
        p.pop(k,None)
    p.update(name=name,parent=parent,parent_hashes={},g=g,settings=dict(prior["settings"],g=g,full_fci=False),
             generator=digest(Path(__file__)),caps=dict(prior["caps"]),dual_check=dual_check)
    for key in ("round_limit","extension","cache_mib","svd_retry","solver","warm_start"):
        p.pop(key,None)
    if profile is not None:
        p.update(source=digest("inputs.sha256"),warm_start=schedule,
                 spectral_gate=True,caps=warm_schedule.equal_caps(prior))
    if ab_threads is not None:
        need("pair" not in roles and type(ab_threads) is int and ab_threads>0, "invalid AB thread count")
        p["settings"]["threads"] = ab_threads
    if pair_threads is not None:
        need(roles==["pair"] and type(pair_threads) is int and pair_threads>0, "invalid pair thread count")
        p["pair_threads"] = pair_threads
    if cache_mib is not None:
        need(roles==["pair"] and cache_mib in (32,96), "environment extension applies only to pair")
        p.update(extension=digest("speed/extension/bundle.sha256"),cache_mib=cache_mib)
    if svd_retry:
        need(cache_mib==96 and roles==["pair"], "SVD recovery requires the pair extension")
        p.update(svd_retry=digest("svdretry/svd_retry.py"),solver=digest("probe/solve14.py"))
    if round_limit is not None:
        need(type(round_limit) is int and 1<=round_limit<=3, "invalid number of diagnostic rounds")
        p.update(round_limit=round_limit)
    if stack_gib is not None:
        need(type(stack_gib) is int and stack_gib>=p["settings"]["stack_gib"], "invalid solver stack")
        p["settings"]["stack_gib"] = stack_gib
    if proof:
        p.update(proof=str(proof),proof_sha=digest(proof))
    if ceiling:
        p["settings"]["adaptive_ceiling"] = ceiling
    if ab:
        p["caps"].update(current=ab,stress=ab)
    if pair:
        p["caps"].update(pair=pair)
    if extra:
        p["extra"] = extra
    if "pair" in roles:
        p.update(readout="boundary",readout_sha=digest("readout.sha256"))
    for role in roles:
        path = root/role/"result.json"
        data = read(path)
        need(data["identity"]["role"]==role and data["identity"]["plan"]==digest(root/"plan.json") and
             data["rows"][-1]["M"]<=p["caps"][role][0], "changed channel or decreasing bond dimensions")
        p["parent_hashes"][role] = digest(path)
    validate(p)
    if profile is not None:
        warm_schedule.validate(p,root)
    Path(name).mkdir()
    save(Path(name)/"plan.json",p)
    print("NEXT",name,roles,parent,g,p["caps"],digest(Path(name)/"plan.json"))


if __name__=="__main__":
    if sys.argv[1:]==["small"]:
        next_point("edge6","smallq",ROLES,.862)
    else:
        raise ValueError("use next_point with explicit roles and provenance")
