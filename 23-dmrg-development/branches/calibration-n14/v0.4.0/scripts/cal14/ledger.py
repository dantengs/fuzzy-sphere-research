"""Audit a complete N12/N14 batch offline. Keep failed experiments and separate time from memory coverage."""
from collections import defaultdict
import json
import math
from pathlib import Path
import sys

from scalar import assess, digest, estimate, need, tangent, validate_point
from budget import read
from response import rows_to_point
from resources import load, summarize, write_csv
from resolution import changes, progress, ROLES

# These jobs have no scientific output. Ordering and exit codes are from scontrol.
INITIAL_FAILURES = {"44471":("FAILED","134:0"),"44472":("FAILED","134:0"),
                    "44474":("CANCELLED","0:15"),"44475":("CANCELLED","0:15"),
                    # Block2 reported a scratch write failure during the first M=16000 T run.
                    "44624":("FAILED","1:0"),
                    # Residual directions failed in the first uncommitted sweep. Never a parent.
                    "44782":("FAILED","1:0")}



def audit_files(raw,table):
    for k,v in table.items():
        p = raw/k
        need(p.resolve().is_relative_to(raw.resolve()) and digest(p)==v, f"receipt changed: {k}")


def audit_svd(log, cfg, policy, generator):
    active = [json.loads(line.split(" ",1)[1]) for line in log.splitlines() if line.startswith("SVD_POLICY ")]
    need(active==[{key:cfg[key] for key in ("svd_retry","solver","extension")}] and
         cfg["svd_retry"]==policy["svdretry/svd_retry.py"] and
         cfg["generator"]==policy["svdretry/advance.py"] and
         cfg["solver"]==generator["probe/solve14.py"], "changed SVD recovery program")
    pending = None
    count = 0
    for line in log.splitlines():
        if line.startswith("SVD_RETRY "):
            dims,key = line[len("SVD_RETRY "):].rsplit(" ",1)
            need(pending is None and len(key)==64 and all(c in "0123456789abcdef" for c in key),
                 "ambiguous SVD retry")
            pending = dims
        elif line.startswith("SVD_RECOVERED "):
            dims,err,bound = line[len("SVD_RECOVERED "):].rsplit(" ",2)
            shape = [int(x) for x in dims.strip("()").split(",")]
            need(pending==dims and len(shape)==2 and min(shape)>0 and
                 0<=float(err)<=float(bound)==128*sys.float_info.epsilon*max(shape),
                 "unverified QR fallback")
            count += 1
            pending = None
    need(pending is None,"unmatched SVD failure")
    return count


def digests(path):
    return {file:sha for sha,file in (row.split("  ",1) for row in path.read_text().splitlines())}


def audit_run(raw,phase,role,proc):
    where = raw/phase
    d = where/role
    cfg = read(where/"plan.json")
    data = read(d/"result.json")
    m = data["identity"]
    need(m["job"]==proc["job"] and m["phase"]==phase==cfg["name"] and role==m["role"]
         and read(d/"input.json")==cfg and m["N"]==cfg["N"] and m["g"]==cfg["g"]
         and m["M"]==cfg["caps"][role] and m["threads"]==proc["ncores"]
         and m["source"]==cfg["source"]==digest(raw/"inputs.sha256")
         and m["plan"]==digest(where/"plan.json")== (where/"locked.sha256").read_text().split()[0],
         f"solver and input differ in {d}")
    if role=="pair":
        need(m["penalty"]==8. and len(data["records"])==2*len(data["rows"]), "pair identity")
        if "svd_retry" in cfg:
            log = raw/"logs"/(proc["name"]+"-"+proc["job"]+".out")
            audit_svd(log.read_text(errors="replace"),cfg,digests(raw/"svdretry.sha256"),
                      digests(raw/"probe.sha256"))
    else:
        need(m["penalty"]==(cfg.get("aux_C2",8.) if role=="stress" else 0.)
             and m["sector"]==([0,0,4] if role=="stress" else [2,0,2]), "wrong AB quantum numbers")
    for key in ("original","proof"):
        if key in cfg:
            audit_files(raw,{cfg[key]:cfg[key+("_hash" if key=="original" else "_sha")]})
    if cfg["parent"]:
        path = raw/cfg["parent"]/role
        parent = read(path/"result.json")
        need(cfg["parent_hashes"][role]==digest(path/"result.json")
             and parent["manifest"]==m["parent_digest"] and parent["identity"]["N"]==m["N"]
             and parent["identity"]["role"]==role and m["parent"]==path.relative_to(raw).as_posix(),
             "changed parent state")
        prev = parent["rows"][-1]
        t = data["transfer"]
        need(max(t["energy_error"],t["slope_error"])<1e-8 and
             max(abs(e+g*(m["g"]-prev["g"])-b) for e,g,b in zip(
                 prev["energy"],prev["slope"],t["initial_energy"]))<1e-8,"wavefunction transfer")
    else:
        need(data["transfer"] is None, "undeclared warm start")
    seen,out = [],[]
    nlevels = 2 if role=="pair" else 1
    for j,r in enumerate(data["rows"],1):
        need(r==read(d/f"round-{j}.json") and r["g"]==m["g"]
             and all(len(r[q])==nlevels and all(map(math.isfinite,r[q]))
                     for q in ("energy","slope","C2","L2")), "missing point, root or derivative")
        if not seen or r["M"]!=seen[-1]:
            seen.append(r["M"])
            previous = None
        if previous is None:
            need(r["sweeps"]==2 and r["drift"] is None,"wrong initial sweep")
        else:
            drift = max(abs(x-y) for x,y in zip(r["energy"],previous["energy"]))
            need(r["sweeps"]==previous["sweeps"]+2 and abs(drift-r["drift"])<1e-11,"drift changed")
        need(r["stable"]==(r["drift"] is not None and r["drift"]<=r["budget"]), "incorrect stop status")
        need(r["reconstruction"]<1e-8 and r["energy"][0]<r["energy"][1] if role=="pair"
             else r["norm_error"]<1e-8,"norm, root or energy mismatch")
        for i in range(nlevels):
            out.append(dict(N=m["N"],phase=phase,role=role,state=("S" if i else "vacuum") if role=="pair" else role,
                            job=m["job"],g=r["g"],parent=cfg["parent"],penalty=m["penalty"],
                            sweep=2*j,M=r["M"],actual=r.get("actual"),sweeps_at_M=r["sweeps"],
                            H=r["energy"][i],dH=r["slope"][i],L2=r["L2"][i],C2=r["C2"][i],
                            drift=r["drift"],stable=r["stable"],action=r["action"],
                            solve_s=r["dmrg_s"] if not i else None,measure_s=r["measure_s"] if not i else None,
                            max_discard=max(r.get("discarded",[]),default=None)))
        previous = r
    need(seen==m["M"] and previous["action"] in ("finish","unresolved"), "incomplete ladder")
    return data,out


def measured_runs(data,runs):
    folders = list(data["folders"])
    need(len(folders) in (2,3),"missing channels")
    if len(folders)==2:
        folders.append(folders[-1])
    return [runs[phase,r] for phase,r in zip(folders,ROLES)]


def audit_measured(raw,tag,data,runs):
    selected = measured_runs(data,runs)
    need(all(r["identity"]["job"]==data["jobs"][role] and r["identity"]["N"]==data["N"]
             for role,r in zip(ROLES,selected)) and selected[-1]["identity"]["penalty"]==8.,
         "mismatched sectors or nonstandard T penalty")
    rows = [r["rows"][-1] for r in selected]
    need(rows==data["rows"] and data["point"]==rows_to_point(rows), "inconsistent level table")
    q = data["quality"]
    p = validate_point(data["point"])
    flags = [all(abs(l-x)<.01 and abs(c-y)<.01 for l,c in zip(r["L2"],r["C2"]))
             for r,x,y in zip(rows,(0,2,6),(0,3,0))]
    stable = all(r["stable"] for r in rows)
    need(q["labels"]==all(flags) and q["S_labels"]==all(flags[:2]) and q["stable"]==stable
         and q["spectral"]==(abs(p["R"])<=1e-4) and q["scalar_screen"]==(
             q["S_labels"] and all(r["stable"] for r in rows[:2]))
         and q["matching_screen"]==(q["labels"] and stable and q["spectral"]), "screen mismatch")
    rec = dict(N=data["N"],tag=tag,g=p["g"],scalar_screen=q["scalar_screen"],
               labels=q["labels"],stable=stable,spectral=q["spectral"],matched=q["matching_screen"])
    for role,d in zip(ROLES,selected):
        rec[role+"_job"] = d["identity"]["job"]
        rec["M_"+role] = d["rows"][-1]["M"]
        rec["sweeps_"+role] = len(d["rows"])*2
    for k,v in p.items():
        if isinstance(v,dict):
            rec.update({k+"_"+name:x for name,x in v.items()})
        else:
            rec[k]=v
    for k,v in zip(("L2_vacuum","L2_S","L2_J","L2_T"),[l for r in rows for l in r["L2"]]):
        rec[k]=v
    rec.update(C2_J=rows[1]["C2"][0],C2_T=rows[2]["C2"][0])
    for k in ("same","previous"):
        rec.update({k+"_"+v:q.get(k,{}).get(v) for v in ("B_R","B_S","dS","dR","margin")})
        if k in data:
            other = data[k]["point"]
            validate_point(other)
            for name,var in (("dS","Delta_S"),("dR","R")):
                need(abs(p[var]-other[var]-rec[k+"_"+name])<1e-12,"inconsistent change")
    return rec,changes(tag,selected,runs)


def n12_band(identity):
    limit = 3000 if identity["role"] == "pair" else 8000
    return "standard" if max(identity["M"]) <= limit else "raised"


def memory_rows(production, measured, n):
    """Use actual solve intervals. Group exact g values, never rounded labels or unrelated thread trials."""
    by_job, by_g = {}, defaultdict(list)
    for task, identity in production:
        job = task[0]["job"]
        need(job not in by_job and identity["N"] == n and identity["job"] == job
             and identity["role"] in ROLES, "duplicate job or mixed memory records")
        by_job[job] = (task, identity)
        by_g[identity["g"]].append(job)

    def report(g, tag, jobs):
        grouped = [by_job[j][0] for j in jobs]
        cost = summarize(grouped)
        rec = dict(N=n, g=g, scope=tag, jobs=" ".join(map(str, cost["jobs"])),
                   nodes=" ".join(sorted({task[0]["node"] for task in grouped})))
        for role in ROLES:
            subset = [by_job[j][0][0]["peak_kib"] for j in jobs if by_job[j][1]["role"] == role]
            rec[role+"_gib"] = max(subset)/2**20 if subset else None
        for key in ("concurrent_sample_gib", "concurrent_stage_bound_gib", "concurrent_stamp",
                    "max_gap_s", "max_process_gib", "peak_job", "physical_core_h", "slurm_active_union_s"):
            rec[key] = cost[key]
        return rec

    result = [report(g, "all_at_g", ids) for g, ids in sorted(by_g.items())]
    if n == 12:
        # At the confirmation run the wider solver began before all baseline jobs exited.
        # Preserve the actual overlap within each precision family as well as the full timeline.
        for g, ids in by_g.items():
            bands = defaultdict(list)
            for job in ids:
                bands[n12_band(by_job[job][1])].append(job)
            result.extend(report(g, label, subset) for label, subset in bands.items())
    for point in measured:
        if point["N"] != n:
            continue
        ids = [point[k+"_job"] for k in ROLES]
        need(all(j in by_job and by_job[j][1]["role"] == k and by_job[j][1]["g"] == point["g"]
                 for j, k in zip(ids, ROLES)), "inconsistent measurements in memory summary")
        result.append(report(point["g"], point["tag"], ids))
    return sorted(result, key=lambda row: (row["g"], row["scope"]))


def audit(raw,out,n,exceptions=None):
    errors = (INITIAL_FAILURES.copy() if n==14 else {}) if exceptions is None else exceptions
    jobs = load(raw,exceptions=errors)
    meta = {x[0]["job"]:x for x in jobs}
    groups = defaultdict(list)
    rows, details, runs = [],[],{}
    per_job, production = [], []
    for line in (raw/"submissions").read_text().splitlines():
        time,job,name,role,task,host,cpu,mem = line.split()
        j = meta[job]
        rec = j[0]
        need(rec["job"]==job and rec["name"]==f"g{n}-{name}-{role}" and rec["node"]==host
             and rec["ncores"]==int(cpu),"changed submission")
        if role in ROLES:
            receipt = (raw/f"logs/{job}.final").read_text()
            need("ReqB:S:C:T=0:0:*:1 " in receipt,"no single-thread-per-core request")
        groups["all"].append(j)
        per_job.append(dict(rec,phase=name,role=role,request_gib=mem))
        if job in errors:
            groups["abandoned"].append(j)
            continue
        groups["completed"].append(j)
        if role not in ROLES:
            groups["analysis"].append(j)
            continue
        data,records = audit_run(raw,name,role,rec)
        details.extend(records)
        runs[name,role] = data
        if data["identity"]["N"]==6:
            groups["pilot"].append(j)
        else:
            need(data["identity"]["N"]==n,"unexpected size")
            groups["solvers"].append(j)
            groups[f"phase_{name}"].append(j)
            if name.startswith(("p12fast","p12base","epyt","epyj")):
                groups["thread_trials"].append(j)
            elif name in {"prep14","prephi","back14","backhi"}:
                groups["T_preconditioning"].append(j)
            else:
                production.append((j, data["identity"]))
                groups["production"].append(j)
                groups["production_node_"+host].append(j)
                if n == 12:
                    groups["production_"+n12_band(data["identity"])].append(j)
                groups[role].append(j)
    forecasts,singles,resolutions,prefixes = [],[],[],[]
    for f in sorted((raw/"reports").glob("*.json")):
        t = read(f)
        audit_files(raw,t["inputs"])
        if "folders" in t:
            row,steps = audit_measured(raw,f.stem,t,runs)
            rows.append(row)
            resolutions.extend(steps)
            if t["N"] == n:
                prefixes.extend(progress(f.stem,measured_runs(t,runs),runs))
        elif "S_at_R0" in t:
            upstream, = list(t["inputs"])
            source = read(raw/upstream)
            p = validate_point(source["point"])
            need(t["point"]==source["point"] and t["quality"]==source["quality"] and
                 t["source"]==source["source"] and t["N"]==source["N"] and
                 not t["measured_at_candidate"] and abs(t["g_F"]-p["g"]+p["F"]/p["dF"])<1e-12 and
                 abs(t["g_R"]-p["g"]+p["R"]/p["dR"])<1e-12 and abs(t["S_at_R0"]-tangent(p))<1e-12,
                 "single-point forecast changed")
            singles.append(dict(N=t["N"],tag=f.stem,anchor=p["g"],R=p["R"],Y=p["Delta_S"],
                                stable=t["quality"]["stable"],labels=t["quality"]["labels"],
                                g_F=t["g_F"],g_R=t["g_R"],S_at_R0=t["S_at_R0"]))
        elif "expected" in t:
            ends = sorted([read(raw/p)["point"] for p in t["inputs"]],key=lambda p:p["g"])
            estimate0 = estimate(*ends)
            need(not t["measured_at_candidate"] and all(abs(t["expected"][k]-v)<1e-10
                 for k,v in estimate0.items()),"changed prediction")
            forecasts.append(dict(N=t["N"],tag=f.stem,screened=t["screened_endpoints"],**estimate0))
        elif "observed" in t:
            a,b = [read(raw/p) for p in t["inputs"]]
            need(t["measured_at_candidate"] and t["observed"]==b["point"]
                 and t["prediction"]==a["expected"] and a["fit"]["root"]==b["point"]["g"],
                 "wrong reference point")
            ends = sorted([read(raw/p)["point"] for p in a["inputs"]],key=lambda p:p["g"])
            scored = assess(*ends,t["observed"])
            need(all(abs(v-t["difference"][k])<1e-10 for k,v in scored.items()), "holdout mismatch")
    need(rows and details,"no levels")
    out.mkdir(exist_ok=True,parents=True)
    memory = memory_rows(production, rows, n)
    if memory:
        write_csv(out/"memory.csv", memory)
    write_csv(out/"jobs.csv",per_job)
    write_csv(out/"rounds.csv",details)
    write_csv(out/"measured.csv",sorted(rows,key=lambda r:(r["N"],r["g"],r["tag"])))
    if prefixes:
        write_csv(out/"progress.csv",prefixes)
    if resolutions:
        write_csv(out/"resolution.csv",resolutions)
    if forecasts:
        write_csv(out/"predicted.csv",forecasts)
    if singles:
        write_csv(out/"single.csv",singles)
    cost = {name:dict(summarize(group),missing_worker_data=[x[0]["job"] for x in group if not x[-1]])
            for name,group in groups.items() if any(x[-1] for x in group)}
    with (out/"cost.json").open("x",encoding="utf-8",newline="\n") as f:
        json.dump(cost,f,indent=2,allow_nan=False)
        f.write("\n")
    print("JOBS",len(jobs),"FAILED OR CANCELLED",len(errors),"ROUND OBSERVATIONS",len(details),
          "MEASURED",len(rows),"PREDICTED",len(forecasts))


if __name__=="__main__":
    audit(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]))
