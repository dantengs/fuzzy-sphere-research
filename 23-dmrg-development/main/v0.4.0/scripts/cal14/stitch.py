"""Read separately costed singlet and AB runs at exactly the same g. Never reads ED."""
from pathlib import Path
import sys

from match import interpolate
from plans import validate
from policy import combined, digest, need, read, ROLES, save, state_ok


def folder_name(p):
    path = Path(p)
    need(path.name==p and path.is_dir(), "unknown point")
    return path


def stage(folder,role,source):
    p = validate(read(folder/"plan.json"))
    dest = folder/role
    result = read(dest/"result.json")
    v = result["identity"]
    final = result["rows"][-1]
    manifest = sorted((dest/"checkpoints").glob("generation_*/manifest.json"))[-1]
    need(v["role"]==role and v["source"]==source==p["source"] and
         v["plan"]==digest(folder/"plan.json") and p["name"]==v["phase"]==folder.name and
         p["N"]==v["N"] and p["g"]==v["g"]==final["g"] and result["manifest"]==digest(manifest)
         and v["M"]==p["caps"][role] and v["M"][-1]==final["M"], "wrong final state")
    if role=="pair":
        need(v["penalty"]==8. and final["reconstruction"]<1e-8, "pair mismatch")
    else:
        expected = [2,0,2] if role=="current" else [0,0,4]
        need(v["sector"]==expected and v["penalty"]==(0. if role=="current" else 8.)
             and final["norm_error"]<1e-8, "wrong AB state")
    for k,r in enumerate(result["rows"]):
        need(r["g"]==p["g"] and r==read(dest/f"round-{k+1}.json"),"changed physical measurement")
    return p,result


def collect(pair, ab, stress=None):
    paths = [folder_name(tag) for tag in (pair,ab,stress or ab)]
    source = digest("inputs.sha256")
    pairs = [stage(folder,role,source) for folder,role in zip(paths,ROLES)]
    configs = [a["settings"] for a,b in pairs]
    n,g = configs[0]["N"],configs[0]["g"]
    need(all(s["N"]==n and s["g"]==g and s["penalties"]==configs[0]["penalties"]
             for s in configs), "mixed physics")
    if pair!=ab and "original" in pairs[1][0] and pair==Path(pairs[1][0]["original"]).parent.name:
        need(digest(paths[0]/"plan.json")==pairs[1][0]["original_hash"] and
             dict(configs[0],full_fci=False)==configs[1], "wrong sector substitution")
    for role,(cfg,result) in zip(ROLES,pairs):
        if "original" in cfg:
            need(digest(cfg["original"])==cfg["original_hash"],"changed sector parent")
        if "proof" in cfg:
            need(digest(cfg["proof"])==cfg["proof_sha"],"changed point proposal")
        if cfg.get("parent"):
            parent = Path(cfg["parent"])/role
            r = read(parent/"result.json")
            v = result["identity"]
            need(cfg["parent_hashes"][role]==digest(parent/"result.json")
                 and v["parent"]==str(parent) and v["parent_digest"]==r["manifest"]
                 and r["identity"]["plan"]==digest(parent.parent/"plan.json")
                 and result["transfer"] is not None,"changed parent state")
    inputs = {str(path):digest(path) for folder,role in zip(paths,ROLES)
              for path in (folder/"plan.json",folder/role/"result.json")}
    trials = [x["rows"] for p,x in pairs]
    rows = [seq[-1] for seq in trials]
    obs = combined(g,rows)
    stats = dict(N=n,point=obs,rows=rows,labels=state_ok(rows),stable=all(x["stable"] for x in rows),
                 spectral=abs(obs["R"])<=1e-4,source=source,inputs=inputs,
                 jobs={k:x["identity"]["job"] for k,(p,x) in zip(ROLES,pairs)})
    for key,test in (("same",lambda r,last:r["M"]==last["M"]),
                     ("previous",lambda r,last:r["M"]<last["M"])):
        history = [next((r for r in reversed(seq[:-1]) if test(r,seq[-1])),None) for seq in trials]
        if any(x is None for x in history):
            continue
        q = combined(g,history)
        diff = {k:v-q["energy"][k] for k,v in obs["energy"].items()}
        l1 = abs(diff["vacuum"])+3*abs(diff["current"])+2*abs(diff["stress"])
        stats[key] = dict(point=q,dE=diff,B_F=l1,dF=obs["F"]-q["F"],dR=obs["R"]-q["R"],
                          dDelta_S=obs["Delta_S"]-q["Delta_S"],sign_consistent=q["F"]*obs["F"]>0)
    return stats


def predict(paths):
    points = [read(p) for p in paths]
    need(len(points)==2 and all(x["N"]==points[0]["N"] and x["source"]==digest("inputs.sha256")
                                and all(digest(k)==v for k,v in x["inputs"].items()) for x in points),
         "mixed endpoint evidence")
    rows = sorted([x["point"] for x in points],key=lambda r:r["g"])
    need(rows[0]["g"]<rows[1]["g"] and rows[0]["F"]*rows[1]["F"]<0,"missing sign change")
    fit = interpolate(rows)
    if all("previous" in p for p in points):
        other = sorted([x["previous"]["point"] for x in points],key=lambda r:r["g"])
        if other[0]["F"]*other[1]["F"]<0:
            try:
                fit["coarse_root"] = interpolate(other)["root"]
            except ValueError as err:
                fit["coarse_warning"] = str(err)
    return dict(N=points[0]["N"],inputs={str(p):digest(p) for p in paths},fit=fit,
                labels=all(x["labels"] for x in points),stable=all(x["stable"] for x in points),
                drift_margin=[abs(x["point"]["F"])-x["previous"]["B_F"]
                              if "previous" in x else None for x in points],
                measured_at_candidate=False)


if __name__=="__main__":
    action,out,a,b = sys.argv[1:]
    need(action in ("collect","predict"),"unknown operation")
    data = collect(a,b) if action=="collect" else predict([a,b])
    save(out,data)
    print(action,data.get("point",data.get("fit")),data["labels"],data["stable"])
