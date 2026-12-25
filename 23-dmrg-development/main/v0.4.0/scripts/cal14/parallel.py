"""Audit Slurm core affinity and strong scaling on a single immutable DMRG parent per experiment."""
from itertools import combinations
import json
from pathlib import Path
import re
import sys

from scalar import digest, need
from budget import read
from resources import load, write_csv

CASES = {
    "pilot": ("pair",["p6base","p6fast1","p6fast4"]),
    "pair": ("pair",["p12base"]+[f"p12fast{p}" for p in (1,4,8,16,32)]),
    "T": ("stress",[f"epyt{p}" for p in (1,8,16,32,64)]),
    "J": ("current",[f"epyj{p}" for p in (1,8,16,32,64)]),
}


def mask(path,meta,nt):
    log = path.read_text(encoding="utf-8",errors="replace").splitlines()
    need(any("AMD EPYC 9755" in x for x in log),"not the requested processor")
    binding, = [json.loads(v.split(" ",1)[1]) for v in log if v.startswith("PHYSICAL_CORES ")]
    cpus,sib = binding["cpus"],binding["siblings"]
    need(binding["host"].split(".")[0]==meta["node"] and nt==binding["task"]==len(cpus)==len(set(sib))
         and len(sib)==len(set(cpus)) and set(cpus)<=set(binding["allowed"]),"changed CPU binding")
    for c,s in zip(cpus,sib):
        need(str(c) in s.split(",") and len(set(map(int,s.split(","))) & set(cpus))==1,
             "sibling present in allowed hardware threads")
    return binding,log


def pair_data(path,run,meta,info,ref):
    p = read(path/"profile.json")
    nt = meta["ncores"]
    need(p["plan"]==run["identity"]["plan"] and meta["job"]==p["job"] and info["cpus"]==p["cpu"]
         and digest(path.parents[1]/"profile.sha256")==p["source"],"mixed profile")
    for workers in p["threads"]:
        need(all(set(mask)<=set(p["cpu"]) for mask in workers.values()),"affinity drift")
    need(len(p["threads"])==3 and
         all({tuple(m) for m in workers.values()}=={(c,) for c in p["cpu"]}
             for workers in p["threads"][1:]), "workers are not bound one per core")
    def unpack(d):
        need([s["direction"] for s in d["records"]]==["right","left"],"incomplete round")
        rows = [r for s in d["records"] for r in s["records"]]
        need(len(rows)==2*(d["identity"]["N"]-1),"wrong number of local solves")
        return rows
    a,b = map(unpack,(run,ref))
    need([(v["k"],v["size"]) for v in a]==[(v["k"],v["size"]) for v in b],"wrong cuts")
    stats = p["stats"]
    result = dict(max_aux_difference=max(abs(x-y) for ra,rb in zip(a,b)
                    for x,y in zip(ra["aux"],rb["aux"])),max_residual=max(max(r["residual"]) for r in a),
                  max_gram=max(r["gram"] for r in a),actions=sum(r["napply"] for r in a),
                  solve_calls=stats["solve_calls"])
    need(abs(stats["sweep_s"]-run["rows"][0]["dmrg_s"])<.5 and stats["solve_calls"]==len(a)
         and result["max_residual"]<=1e-9 and result["max_gram"]<1e-9, "physical or timing mismatch")
    for key in ("sweep","pre","setup","solve","grow","image","preselect","truncate","transfer","measure"):
        result[key+"_s"] = stats[key+"_s"]
        result[key+"_cores"] = stats[key+"_cpu"]/stats[key+"_s"]
    return result


def add_scaling(rows):
    """Retain the raw wall times. Report ratios only for accuracy-matched pairs."""
    for r in rows:
        base = [p for p in rows if p["method"]==r["method"] and p["group"]==r["group"]
                and p["host"]==r["host"] and p["threads"]==1]
        need(len(base)<=1,"multiple serial references")
        valid = bool(r["matched"] and base and base[0]["matched"])
        r["scaling_ok"] = valid
        for key in ("elapsed_s","dmrg_s"):
            need(r[key]>0,"invalid timing")
            factor = base[0][key]/r[key] if valid else None
            r[key[:-2]+"_speedup"] = factor
            r[key[:-2]+"_efficiency"] = factor/r["threads"] if valid else None


def score(raw,jobs,group,names=None):
    role,defaults = CASES[group]
    if names is None:
        names = defaults
    ref = read(raw/names[0]/role/"result.json")
    base = ref["identity"]
    rows,windows,details = [],[],[]
    for name in names:
        path = raw/name/role
        d = read(path/"result.json")
        m = d["identity"]
        job = m["job"]
        meta,_,start,end,stages = jobs[job]
        nt = meta["ncores"]
        need(meta["name"]==f"g12-{name}-{role}" and nt==m["threads"] and len(stages)==1,
             "wrong job")
        cfg = read(path/"input.json")
        need(cfg==read(path.parent/"plan.json") and digest(path.parent/"plan.json")==m["plan"]
             and digest(raw/cfg["proof"])==cfg["proof_sha"] and len(d["rows"])==1,
             "changed run identity")
        need(all(m[k]==base[k] for k in ("N","g","role","M","penalty","seed","parent","parent_digest","source")),
             "not a paired comparison")
        r,old = d["rows"][0],ref["rows"][0]
        need(r["sweeps"]==2 and r["g"]==m["g"] and r["M"]==m["M"][0] and
             max(d["transfer"]["energy_error"],d["transfer"]["slope_error"])<1e-8,"changed initial state")
        info,log = mask(raw/"logs"/(meta["name"]+"-"+job+".out"),meta,nt)
        windows.append((start,end,set(info["siblings"])))
        keys = ("energy","slope","L2","C2")
        need(all(len(r[k])==len(old[k])==(2 if role=="pair" else 1) for k in keys),"changed root count")
        agg = {k:max(abs(x-y) for x,y in zip(r[k],old[k])) for k in keys}
        verified = agg["energy"]<=1e-9 and max(agg.values())<=1e-8
        if role=="pair":
            fast = "fast" in name
            need(fast==("extension" in cfg) and (not fast or cfg["cache_mib"]==96) and
                 fast==any(x.startswith("PAIR_EXTENSION ") for x in log),"mismatched optimization")
            extra = pair_data(path,d,meta,info,ref)
            details.append(dict(name=name,nt=nt,**extra))
            verified &= extra["max_aux_difference"]<=1e-8 and r["reconstruction"]<=1e-8
            need(cfg["local_tolerance"]==1e-9,"changed local precision")
            method = "optimized" if fast else "original"
        else:
            need(r["noise"]==[0.,0.] and cfg["settings"]["threshold"]==1e-14 and r["norm_error"]<1e-8,
                 "mismatched AB run")
            method = "block2"
        elapsed = stages[0]["elapsed"]
        ndav = [int(v) for line in log for v in re.findall(r"Ndav\s*=\s*(\d+)",line)]
        if role!="pair":
            need(len(ndav)==2*(2*m["N"]-1),"missing bonds")
        rows.append(dict(group=group,name=name,job=job,N=m["N"],g=m["g"],M=r["M"],method=method,
                 threads=nt,host=meta["node"],elapsed_s=elapsed,slurm_s=meta["elapsed_s"],
                 dmrg_s=r["dmrg_s"],measure_s=r["measure_s"],worker_cores=meta["cpu_s"]/elapsed,
                 cpu_fraction=meta["cpu_s"]/(nt*elapsed),worker_core_h=nt*elapsed/3600,
                 peak_gib=meta["peak_kib"]/2**20,total_ndav=sum(ndav) if ndav else None,
                 cpu_ids=" ".join(map(str,info["cpus"])),reference=names[0],matched=verified,**agg))
    need(len({r["host"] for r in rows})==1, "different machines")
    for (u,v,cores),(i,j,other) in combinations(windows,2):
        need(max(u,i)>=min(v,j) or not cores&other,"shared physical cores")
    add_scaling(rows)
    return rows,details


def controls(raw,jobs):
    rows,detail = [],[]
    for case in CASES:
        a,b = score(raw,jobs,case)
        rows.extend(a)
        detail.extend(b)
    return rows,detail


def main(raw,out):
    jobs = {j[0]["job"]:j for j in load(raw)}
    rows,detail = controls(raw,jobs)
    out.mkdir(parents=True,exist_ok=True)
    write_csv(out/"performance.csv",rows)
    write_csv(out/"pair_stages.csv",detail)
    print("PAIRED",len(rows),"MISMATCHES",[r["name"] for r in rows if not r["matched"]])


if __name__=="__main__":
    main(Path(sys.argv[1]),Path(sys.argv[2]))
