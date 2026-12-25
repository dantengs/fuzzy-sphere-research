"""Recompute the small adaptive-cap control and the same-cap one-round-trip extension."""
from pathlib import Path
import sys

from account import check_ref, contributions, digest, dump, load, need, read, summarize, write_csv
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"physics_jt"))
from caps import action
from policy import ROLES, combined, next_g, state_ok
from step import assess


def inspect_caps(root):
    raw, branch = root/"raw", root/"caps"
    jobs = load(branch)
    scored = read(branch/"score.json")
    traj = read(raw/"n6/b/report.json")
    first = read(raw/"n6/a/report.json")
    ref = read(raw/"n6/ed.json")[1]["exact"]
    groups = {"first":[],"selected":[],"full":traj["rows"][1:]}
    for role,old in zip(ROLES[1:],first["rows"][1:]):
        data = read(branch/role/"result.json")
        meta = data["identity"]
        need(meta["source"]==digest(branch/"inputs.sha256") and meta["upstream"]==digest(raw/"inputs.sha256")
             and meta["plan"]==digest(raw/"n6/a/report.json") and meta["g"]==ref["g"]
             and meta["role"]==role and meta["job"] in {r[0]["job"] for r in jobs},"wrong cap control")
        for i,row in enumerate(data["rows"]):
            copy = row.copy()
            need(action(role,copy,old,data["rows"][:i])==row["action"] and copy==row, "changed decision")
        groups["first"].append(data["rows"][0])
        groups["selected"].append(data["rows"][-1])
    need(len(scored)==len(groups), "missing comparison")
    for row,(name,states) in zip(scored,groups.items()):
        obs = combined(ref["g"],[traj["rows"][0],*states])
        need(row["method"]==name and row["M"]==[x["M"] for x in states] and
             row["R"]==obs["R"] and row["R_ED"]==ref["R"] and row["delta_s"]==obs["Delta_S"] and
             row["match"]==(abs(obs["R"])<=1e-4) and row["match_ed"]==(abs(ref["R"])<=1e-4),
             "cap score mismatch")
    return jobs


def inspect_step(n,root):
    raw,step = root/"raw",root/"step"
    result = read(step/f"n{n}"/"score.json")
    prior = raw/f"n{n}"/"b/report.json"
    old = read(prior)
    g = old["forecast"]
    need(result["N"]==n and result["plan"]==digest(prior) and g==next_g(n,old["point"],True)
         and g==result["point"]["g"],"wrong tangent")
    for name,sha in result["inputs"].items():
        need(digest(step/name)==sha,"step input changed")
    for role,b,c in zip(ROLES,old["rows"],result["rows"]):
        p = step/f"n{n}"/role/"result.json"
        data = read(p)
        meta = data["identity"]
        need(meta["plan"]==digest(prior) and meta["source"]==digest(step/"inputs.sha256")
             and meta["upstream"]==digest(raw/"inputs.sha256") and meta["role"]==role
             and data["rows"]==[c] and b["M"]==c["M"] and c["sweeps"]==2 and
             max(data["transfer"][k] for k in ("energy_error","slope_error"))<1e-8,"step budget")
    point = combined(g,result["rows"])
    need(point==result["point"] and result["labels"]==state_ok(result["rows"]),"point mismatch")
    metrics = assess(old["point"],point,result["labels"])
    need(all(result[k]==v for k,v in metrics.items()),"step verdict changed")
    if n==6:
        ed = read(raw/"n6/ed.json")[-1]
        need(ed["sha"]==digest(raw/"n6/c/report.json"),"changed N6 reference")
        ref = ed["exact"]
    else:
        path, = (root/"step_reference").glob("same-*/reference.toml")
        meta,points = check_ref(path,10,"same")
        need(meta["g"]==g,"wrong N10 ED")
        ref = points[g]
    return result,ref,contributions("step",point,ref)


def main(root,base,out):
    out.mkdir(exist_ok=True,parents=True)
    caps,steps,ref = inspect_caps(root),load(root/"step"),load(root/"step_reference")
    raw = load(root/"raw")
    need(len(caps)==3 and len(steps)==8 and len(ref)==1,"incomplete extensions")
    write_csv(out/"extra_jobs.csv",[j[0] for j in caps+steps+ref])
    report = {"caps":summarize(caps),"step_ed":summarize(ref)}
    contributions_by_size = []
    for n in (6,10):
        data,ed,parts = inspect_step(n,root)
        contributions_by_size.extend(dict(N=n,**r) for r in parts)
        block = [j for j in steps if j[0]["name"].startswith(f"step{n}-")]
        need(len(block)==4 and {x[0]["job"] for x in block if not x[0]["name"].endswith("score")}==
             {read(root/f"step/n{n}"/role/"result.json")["identity"]["job"] for role in ROLES}, "wrong jobs")
        batch = base/f"calibration_n{n}"/("raw" if n==6 else "dmrg")
        anchor, = [j for j in load(batch) if j[0]["name"].endswith("-lo-pair")]
        # The N6 old C is a control, never charge it to the alternative C.
        ab = [j for j in raw if j[0]["name"].startswith((f"fg{n}-a-",f"fg{n}-b-"))]
        need(len(ab)==7,"wrong initial trajectory")
        pt = data["point"]
        if n==6:
            g = read(batch/"reference-root.json")["ED_root"]
            s = None
        else:
            star = read(batch/"comparison.json")["ED_star"]
            g,s = star["g"],star["Delta_S"]
        details = dict(step=summarize(block),abc_charged=summarize([anchor,*ab,*block]),
                       point=pt,ed_at_step=ed,passed=data["passed"],tight_R=data["tight_R"],
                       dg=pt["g"]-g,dR=pt["R"]-ed["R"],delta_same=pt["Delta_S"]-ed["Delta_S"],
                       delta_total=pt["Delta_S"]-s if s is not None else None)
        report[f"n{n}"] = details
        print(n,pt["g"],pt["R"],ed["R"],details["dg"],details["delta_same"])
    write_csv(out/"step_contributions.csv",contributions_by_size)
    dump(out/"extensions.json",report)


if __name__=="__main__":
    main(*(Path(x) for x in sys.argv[1:]))
