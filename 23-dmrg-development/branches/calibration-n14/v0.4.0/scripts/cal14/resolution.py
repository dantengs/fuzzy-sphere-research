"""Compare four physical levels at identical g, including same-g warm restarts."""
from pathlib import PurePosixPath

from scalar import need
from budget import contributions
from response import rows_to_point

ROLES = ("pair","current","stress")
TARGETS = ((0,0),(2,3),(6,0))


def prior(run,runs):
    """Only follow a verified parent in the same Hamiltonian and penalty sector."""
    m = run["identity"]
    if not m.get("parent"):
        return None
    p = PurePosixPath(m["parent"])
    need(len(p.parts)==2 and p.name==m["role"],"wrong previous channel")
    prev = runs[p.parts]
    a = prev["identity"]
    need(all(a[k]==m[k] for k in ("N","source","role")) and prev["manifest"]==m["parent_digest"],
         "inconsistent parent")
    return prev if a["g"]==m["g"] and a["penalty"]==m["penalty"] else None


def earlier(run,runs):
    """Read history within the current g only. Never interpolate a missing level."""
    seen = set()
    while run is not None:
        job = run["identity"]["job"]
        need(job not in seen,"cycle in restart chain")
        seen.add(job)
        for r in reversed(run["rows"]):
            yield job,r
        run = prior(run,runs)


def checks(rows):
    labels = all(all(abs(l-x)<.01 and abs(c-y)<.01 for l,c in zip(r["L2"],r["C2"]))
                 for r,(x,y) in zip(rows,TARGETS))
    return labels,all(r["stable"] and r["drift"] is not None for r in rows)


def progress(name, selected, runs):
    """Replay successively longer prefixes at fixed caps. Preserve same-g restarts.

    Only a role already finished at that prefix may be carried forward. Repeat
    its original job/sweep ID, and charge its elapsed time just once. Prefixes
    are reconstructed comparisons, not additional simultaneous solver runs.
    """
    need(tuple(a["identity"]["role"] for a in selected)==ROLES, "mixed role order")
    n = selected[0]["identity"]["N"]
    need(all(a["identity"]["N"]==n and a["identity"]["source"]==selected[0]["identity"]["source"]
             for a in selected), "mixed size or solver")
    paths = []
    for run in selected:
        cap = run["rows"][-1]["M"]
        path = []
        for job,row in earlier(run,runs):
            if row["M"] != cap:
                need(row["M"] < cap,"decreasing cap")
                break
            need(row["g"] == run["identity"]["g"] and row["dmrg_s"] > 0
                 and row["measure_s"] >= 0,"invalid run or timing")
            path.append((job,row))
        paths.append(path[::-1])
    target = rows_to_point([path[-1][1] for path in paths])
    last = max(map(len, paths))
    result = []
    for turn in range(1,last+1):
        groups = [path[:turn] for path in paths]
        rows = [q[-1][1] for q in groups]
        p = rows_to_point(rows)
        labels,stable = checks(rows)
        out = dict(tag=name,N=n,g=p["g"],round=turn,terminal=turn==last,labels=labels,stable=stable,
                   spectral=abs(p["R"])<=1e-4,screen=labels and stable and abs(p["R"])<=1e-4)
        clocks = []
        for role,group in zip(ROLES,groups):
            job,row = group[-1]
            secs = sum(x["dmrg_s"]+x["measure_s"] for _,x in group)
            clocks.append(secs)
            out.update({role+"_job":job,role+"_M":row["M"],role+"_sweeps":2*len(group),
                        role+"_job_sweeps_at_M":row["sweeps"],role+"_s":secs})
        out.update(max_solver_s=max(clocks),sum_solver_s=sum(clocks),dF=p["dF"],dR=p["dR"],
                   g_tangent=p["g"]-p["F"]/p["dF"] if p["dF"] < -1e-8 else None)
        for item in contributions(name,p,target):
            key = item["observable"]
            out[key] = p[key]
            out["minus_last_"+key] = item["signed_error"]
            out["sum_abs_"+key] = item["sum_abs"]
        result.append(out)
    return result


def changes(name,selected,runs):
    """Keep partial tests distinct. Also compare the synchronized previous job endpoints."""
    jobs = [r["identity"]["job"] for r in selected]
    now = [r["rows"][-1] for r in selected]
    p = rows_to_point(now)
    current = list(zip(jobs,now))
    lower = [next(((j,r) for j,r in earlier(run,runs) if r["M"]<end["M"]),None)
             for run,end in zip(selected,now)]
    parents = [prior(run,runs) for run in selected]
    prev = [(r["identity"]["job"],r["rows"][-1]) if r else None for r in parents]
    cases = [("parent",prev),("lower",lower)]
    for label,idx in (("pair",(0,)),("JT",(1,2))):
        if all(lower[i] is not None for i in idx):
            cases.append((label,[lower[i] if i in idx else None for i in range(3)]))
    result = []
    for kind,items in cases:
        if not any(items):
            continue
        baseline = [other or last for other,last in zip(items,current)]
        before = [r for j,r in baseline]
        need(all(r["M"]<=last["M"] for r,last in zip(before,now)),"decreasing cap")
        old = rows_to_point(before)
        changed = [k for k,r,last in zip(ROLES,before,now) if r["M"]<last["M"]]
        if not changed:
            continue
        a,b = checks(before)
        c,d = checks(now)
        out = dict(tag=name,N=selected[0]["identity"]["N"],g=p["g"],kind=kind,
                   raised=" ".join(changed),all_raised=len(changed)==3,
                   old_labels=a,old_stable=b,labels=c,stable=d)
        for i,k in enumerate(ROLES):
            out.update({k+"_old_job":baseline[i][0],k+"_old_M":before[i]["M"],
                        k+"_job":jobs[i],k+"_M":now[i]["M"]})
        for k,e in p["energy"].items():
            out["dE_"+k] = e-old["energy"][k]
        for item in contributions(name,p,old):
            k = item["observable"]
            out[k+"_old"],out[k] = old[k],p[k]
            out["d"+k] = item["signed_error"]
            out["B_"+k] = item["sum_abs"]
        # This tests reproducibility at the two recorded resolutions, not the M->infinity error.
        out["both_matched"] = (a and b and c and d and len(changed)==3 and
                               max(abs(old["R"]),abs(p["R"]),out["B_R"])<=1e-4)
        out["sign_margin"] = abs(p["R"])-out["B_R"]
        result.append(out)
    return result
