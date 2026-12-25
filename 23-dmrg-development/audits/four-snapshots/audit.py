"""Independent read-only inspection of published plans, results and logs. Standard library only."""
import ast
import csv
from hashlib import sha256
import json
import math
from pathlib import Path
import re
import subprocess
import sys


def require(value,what):
    if not value:
        raise ValueError(what)


def fetch(n,expression):
    cmd = ("set -eu; cd /work/example/dqcp_dmrg/v0.4.0/calibration-n%d-01; "
           "for x in %s;do if test -f \"$x\";then printf '\\n---READ---%%s\\n' \"$x\";cat \"$x\";fi;done"
           %(n,expression))
    raw = subprocess.check_output(["ssh","-o","BatchMode=yes","research-cluster",cmd])
    rows = {}
    for item in raw.split(b"\n---READ---")[1:]:
        name,contents = item.split(b"\n",1)
        rows[name.decode()] = contents
    return rows


def digest(x):
    return sha256(x).hexdigest()


def diff(a,b,key):
    if b is None:
        return None
    require(len(a[key])==len(b[key]) and len(a[key]),"state count mismatch")
    return max(abs(u-v) for u,v in zip(a[key],b[key]))


def save(dest,name,rows):
    path = dest/(name+".csv")
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with path.open("x",encoding="utf-8",newline="") as out:
        w = csv.DictWriter(out,fieldnames=keys,lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(name,len(rows),digest(path.read_bytes()))


def identify(n):
    if n==12:
        names = "scan[0-3],ab[1-3],ref[1-3],p12base,p12fast[0-9]*,epyt[0-9]*,epyj[0-9]*,final[jpt],wider[jpt]"
    else:
        names = "mid,hi,midq,hiq,prep14,back14,prephi,backhi,probej,probet,probehj,probeht,prior[jpt],retryt"
    raw = fetch(n,"{"+names+"}/{plan.json,pair/result.json,current/result.json,stress/result.json}")
    results = {k:json.loads(v) for k,v in raw.items() if k.endswith("/result.json")}
    jobs = [v["identity"]["job"] for v in results.values()]
    require(len(set(jobs))==len(jobs) and all(j.isdigit() for j in jobs),"job index")
    logs = ["logs/g12-"+k.split("/")[0]+"-pair-"+t["identity"]["job"]+".out" for k,t in results.items()
            if re.fullmatch(r"p12(base|fast\d+)/pair/result.json",k)]
    complete = fetch(n,"logs/{"+",".join(jobs)+"}.final")
    jobs = [j for j in jobs if f"logs/{j}.final" in complete]
    raw.update(complete)
    raw.update(fetch(n,"logs/{"+",".join(jobs)+"}-solve.{json,rss} "+" ".join(logs)))
    records = []
    for fn,t in results.items():
        phase,role,_ = fn.split("/")
        m = t["identity"]
        job = m["job"]
        if job not in jobs:
            print("skip open or missing final receipt",job)
            continue
        plan = raw[phase+"/plan.json"]
        cfg = json.loads(plan)
        require(m["phase"]==phase==cfg["name"] and m["role"]==role and m["N"]==n==cfg["N"]
                and m["plan"]==digest(plan) and m["g"]==cfg["g"] and m["M"]==cfg["caps"][role]
                and m["source"]==cfg["source"],fn)
        row = t["rows"][-1]
        require(row["g"]==m["g"] and row["M"]==m["M"][-1] and row["action"] in ("finish","unresolved"),
                "not a terminal rung")
        expect = {"pair":(0,0,2,8.),"current":(2,3,1,0.),"stress":(6,0,1,cfg.get("aux_C2",8.))}[role]
        l,c,roots,lam = expect
        require(m["penalty"]==lam and (role=="pair" or m["sector"]==
                ([2,0,2] if role=="current" else [0,0,4])),"penalty or sector mismatch")
        last = None
        for a in t["rows"]:
            require(all(len(a[k])==roots and all(map(math.isfinite,a[k])) for k in ("energy","slope","L2","C2"))
                    and (a["energy"][0]<a["energy"][1] and a["reconstruction"]<1.e-8 if roots==2 else
                         a["norm_error"]<1.e-8),"invalid measurement")
            if not last or last["M"]!=a["M"]:
                last = None
            drift = diff(a,last,"energy")
            require(a["drift"]==drift and a["stable"]==(drift is not None and drift<=a["budget"]) and
                    a["sweeps"]==(last["sweeps"]+2 if last else 2) and
                    a["g"]==m["g"],"stop condition")
            last = a
        parent = None
        parent_penalty = None
        if cfg["parent"]:
            fname = cfg["parent"]+"/"+role+"/result.json"
            ref = results[fname]
            parent = ref["rows"][-1]
            parent_penalty = ref["identity"]["penalty"]
            transfer = t["transfer"]
            require(cfg["parent_hashes"][role]==digest(raw[fname]) and m["parent_digest"]==ref["manifest"]
                    and m["parent"]==cfg["parent"]+"/"+role and
                    max(transfer["energy_error"],transfer["slope_error"])<1.e-8 and
                    max(abs(e+(m["g"]-parent["g"])*s-x) for e,s,x in
                        zip(parent["energy"],parent["slope"],transfer["initial_energy"]))<1.e-8,"transfer")
        terminal = raw["logs/"+job+".final"].decode()
        q = dict(k.split("=",1) for k in terminal.split() if "=" in k)
        timing = json.loads(raw["logs/"+job+"-solve.json"])
        require(q["JobState"]=="COMPLETED" and q["ExitCode"]=="0:0" and
                q["JobId"]==timing["job"]==job and int(q["CPUs/Task"])==m["threads"]==timing["cores"]
                and q["NodeList"]==timing["node"] and timing["returncode"]==0,"job accounting")
        hwm = max(float(x.split()[2]) for x in raw["logs/"+job+"-solve.rss"].splitlines())
        same = next((a for a in reversed(t["rows"][:-1]) if a["M"]==row["M"]),None)
        coarse = next((a for a in reversed(t["rows"][:-1]) if a["M"]<row["M"]),None)
        width = "local" if coarse else None
        if not coarse and parent and parent["g"]==row["g"] and parent["M"]<row["M"] and parent_penalty==lam:
            coarse = parent
            width = cfg["parent"]
        record = dict(N=n,phase=phase,role=role,job=job,host=timing["node"],g=m["g"],threads=timing["cores"],
                      M=row["M"],actual=row.get("actual"),penalty=lam,sweeps=2*len(t["rows"]),
                      energy=row["energy"][0],slope=row["slope"][0],L2=row["L2"][0],C2=row["C2"][0],
                      energy_S=row["energy"][1] if roots==2 else None,slope_S=row["slope"][1] if roots==2 else None,
                      L2_S=row["L2"][1] if roots==2 else None,stable=row["stable"],action=row["action"],
                      labels=all(abs(x-l)<.01 and abs(y-c)<.01 for x,y in zip(row["L2"],row["C2"])),
                      same_dE=diff(row,same,"energy"),same_dSlope=diff(row,same,"slope"),coarse=width,
                      coarse_dE=diff(row,coarse,"energy"),coarse_dSlope=diff(row,coarse,"slope"),
                      seconds=timing["elapsed"],sweep_s=sum(a["dmrg_s"] for a in t["rows"]),
                      used_cores=timing["cpu_s"]/timing["elapsed"],cpu_h=timing["cpu_s"]/3600,
                      requested_core_h=timing["elapsed"]*timing["cores"]/3600,
                      peak_gib=max(hwm,timing["peak_kib"])/2**20)
        if phase.startswith("p12"):
            lines = raw["logs/g12-"+phase+"-pair-"+job+".out"].decode().splitlines()
            profile, = [ast.literal_eval(s.split(" ",2)[2]) for s in lines if s.startswith("PROFILE ")]
            pin, = [json.loads(s[15:]) for s in lines if s.startswith("PHYSICAL_CORES ")]
            require(len(set(pin["siblings"]))==len(set(pin["cpus"]))==m["threads"],"physical mask")
            for k in ("grow","pre","image","preselect","solve","measure","transfer"):
                record[k+"_s"] = profile[k+"_s"]
                record[k+"_cores"] = profile[k+"_cpu"]/profile[k+"_s"]
            cuts = [r for x in t["records"] for r in x["records"]]
            record["actions"] = sum(r["napply"] for r in cuts)
            record["max_local"] = max(max(r["residual"]) for r in cuts)
            record["max_gram"] = max(r["gram"] for r in cuts)
        if phase.startswith(("p12","epyt","epyj")):
            label = {"pair":"p12base","stress":"epyt8","current":"epyj8"}[role]
            if label+"/"+role+"/result.json" in results:
                ref = results[label+"/"+role+"/result.json"]
                require(all(ref["identity"][k]==m[k] for k in ("g","N","seed","parent_digest","penalty","M")),
                        "changed restart")
                for key in ("energy","slope","L2","C2"):
                    record["thread_err_"+key] = diff(row,ref["rows"][-1],key)
        records.append(record)
    return records,[dict(N=n,name=k,hash=digest(v)) for k,v in sorted(raw.items())]


def n10(root):
    out = []
    physical = root/"results_cluster"/"calibration_n10"/"dmrg"
    check = json.loads((physical/"confirmation.json").read_bytes())
    for label in ("early","pretail","final","wider"):
        z = check[label]
        a,j,t,s = [z["energy"][k] for k in ("vacuum","current","stress","S")]
        f,d = a-3*j+2*t,j-a
        require(d>0 and max(abs(f-z["F"]),abs(f/d-z["R"]),abs(2*(s-a)/d-z["Delta_S"]))<1.e-12,
                "N10 arithmetic")
        out.append(dict(tag=label,g=z["g"],F=f,R=f/d,Delta_S=2*(s-a)/d))
    for name in ("pair","current","stress"):
        ov = json.loads((physical/("overlap-all-"+name+".json")).read_bytes())
        print("min overlap",name,min(min(q["diagonal"]) for q in ov["overlaps"] if "wider" not in q["points"]))
    old = root/"results_cluster"/"fastg"/"raw"/"n10"/"b"/"report.json"
    x = json.loads(old.read_bytes())
    print("N10 fastg accepted/stable/pair drift",x["accepted"],x["stable"],x["rows"][0]["drift"])
    return out


def main(out,root):
    require(not out.exists(),"destination exists")
    old = n10(root)
    data,hashes = [],[]
    for n in (12,14):
        records,meta = identify(n)
        data.extend(records)
        hashes.extend(meta)
    out.mkdir()
    save(out,"published",data)
    save(out,"inputs",hashes)
    save(out,"old10",old)


if __name__=="__main__":
    main(Path(sys.argv[1]),Path(sys.argv[2]))
