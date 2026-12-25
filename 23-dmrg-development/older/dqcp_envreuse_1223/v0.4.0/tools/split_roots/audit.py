"""Read-only verification of split-root DMRG receipts. No solver imports."""
import csv
from datetime import datetime
from hashlib import sha256
import json
import math
from pathlib import Path
import sys


TOL = 1.e-8
OBS = ("energy","slope","L2")


def need(value,what):
    if not value:
        raise ValueError(what)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def gap(a,b):
    need(len(a)==len(b) and len(a)>0,"different number of states")
    return max(abs(x-y) for x,y in zip(a,b))


def receipts(base):
    paths = set()
    for line in (base/"receipts.sha256").read_text().splitlines():
        h,name = line.split("  ",1)
        target = (base/name).resolve()
        need(target.is_relative_to(base.resolve()) and target not in paths and digest(target)==h,name)
        paths.add(target)
    need(paths=={f.resolve() for f in base.rglob("*") if f.is_file() and
                 f.name!="receipts.sha256"},"unlisted receipt")


def job(base,jid):
    line = (base/"logs"/(jid+".final")).read_text()
    meta = dict(w.split("=",1) for w in line.split() if "=" in w)
    log = (base/"logs"/("env-"+jid+".out")).read_text().splitlines()
    need(meta["JobId"]==jid and meta["NodeList"]=="example-node-384-0" and
         meta["ReqB:S:C:T"]=="0:0:*:1" and meta["JobState"]=="COMPLETED" and
         meta["ExitCode"]=="0:0" and log[-1].startswith("FINISHED "),jid)
    masks, = [json.loads(s[15:]) for s in log if s.startswith("PHYSICAL_CORES ")]
    nt = int(meta["CPUs/Task"])
    need(masks["task"]==len(set(masks["cpus"]))==len(set(masks["siblings"]))==nt and
         all(len(set(masks["cpus"])&set(map(int,s.split(","))))==1 for s in masks["siblings"]),
         "duplicate or missing physical cores")
    need(log[0].split()[0]==digest(base/"inputs.sha256"),"changed input list")
    return masks["cpus"],[json.loads(s[8:]) for s in log if s.startswith("COMPARE ")]


def mode(folder,kind,c,cpus):
    path = folder/kind
    cfg = read(path/"config.json")
    result = read(path/"result.json")
    cost = read(path/"cost.json")
    nt,n,steps = c["nt"],c["n"],c["sweeps"]
    nr = 1 if kind in ("vacuum","S") else 2
    active = cpus[:nt]
    need(cfg["mode"]==result["mode"]==kind and cfg["cpus"]==active and cfg["threads"]==nt and
         cfg["N"]==n and cfg["cap"]==c["cap"] and cfg["native_roots"]==nr and
         cfg["source"]==(folder.parent/"commit").read_text().strip() and cfg["local"]==1.e-9 and
         cfg["g"]==1.050370622536859 and cfg["seed"]==1200702+10000*n and cfg["coupling_mib"]==96,
         "worker inputs")
    if kind=="S":
        need(cfg["vacuum"]==folder.name+"/vacuum","wrong deflation source")
    masks = result["affinity"]
    need(set(active)=={m[0] for m in masks if len(m)==1} and all(set(m)<=set(active) for m in masks),
         "unbound worker")
    history = []
    for i in range(1,steps+1):
        gen = path/"checkpoints"/f"generation_{i:08d}"
        h = gen/"manifest.json"
        state = read(h)
        need(digest(h)==(gen/"COMPLETE").read_text().strip() and state["identity"]==cfg and
             state["generation"]==gen.name and state["history"][:-1]==history and
             state["rev"]==bool(i%2),"checkpoint chain")
        row = state["history"][-1]
        cuts = row["records"]
        need(row["direction"]==("right" if i%2 else "left") and row["cap"]==c["cap"] and
             sorted(x["k"] for x in cuts)==list(range(1,n)) and all(
                 "block2" in x["method"] and len(x["residual"])==nr and
                 max(x["residual"])<=cfg["local"] for x in cuts),"local solve")
        history.append(row)
    reads = result["readouts"]
    need(len(reads)==steps//2,"incomplete readout")
    for i,row in enumerate(reads,1):
        need(row["step"]==2*i and len(row["energy"])==nr and
             all(len(row[key])==nr and all(map(math.isfinite,row[key])) for key in OBS) and
             max(row["overlap"],row["norm_error"])<1.e-9 and
             (n>6 or row["direct_error"]<TOL) and
             gap(history[2*i-1]["aux"],[a+8*b for a,b in zip(row["energy"],row["L2"])])<TOL,
             "reconstruction")
        if i>1:
            need(all(gap(row[key],reads[i-2][key])==row["drift_"+key] for key in OBS),
                 "history drift")
    need(sum(r["elapsed"] for r in history)==result["sweep_s"] and cost["wall_s"]>=result["sweep_s"] and
         cost["cpu_s"]>0 and result["tiles"]>0,"timing")
    return dict(result,**cost)


def ablations(base,jid,c,cpus):
    nt = c["nt"]
    folder = base/f"split-{jid}-{nt}"
    need(read(folder/"comparison.json")==c,"record differs from log")
    for method,members in (("pair",["pair"]),("split",["vacuum","S"]),("percut",["percut"])):
        if method not in c:
            continue
        runs = [mode(folder,key,c,cpus) for key in members]
        summary = c[method]
        need(all(sum(r[k] for r in runs)==summary[k] for k in (
             "wall_s","cpu_s","init_s","env_s","sweep_s","solve_s","actions")) and
             max(r["peak_kib"] for r in runs)==1024*summary["rss_mib"],"combined cost")
        latest = [r["readouts"][-1] for r in runs]
        need(all(sum([r[key] for r in latest],[])==summary[key] for key in OBS) and
             max(r["overlap"] for r in latest)==summary["overlap"] and
             summary["energy"][0]<summary["energy"][1],"changed physical outcome")
        errors = {key:gap(summary[key],c["pair"][key]) for key in OBS}
        drift = {"drift_"+key:max(r["drift_"+key] for r in latest) for key in OBS}
        labels = max(map(abs,summary["L2"]))<.01
        equal = labels and max(errors.values())<TOL and max(map(abs,c["pair"]["L2"]))<.01
        yield dict(stage=base.name,job=jid,n=c["n"],M=c["cap"],sweeps=c["sweeps"],nt=nt,method=method,
                   matched=equal,labels=labels,**{"err_"+key:v for key,v in errors.items()},**drift,
                   max_overlap=summary["overlap"],max_local=max(r["max_local"] for r in runs),
                   max_norm=max(r["norm_error"] for r in latest),
                   **{key:summary[key] for key in ("wall_s","cpu_s","cores","rss_mib","sweep_s","env_s",
                                                    "solve_s","init_s","actions")},
                   measure_s=sum(row["measure_s"] for r in runs for row in r["readouts"]),
                   cpu_h=summary["cpu_s"]/3600,
                   requested_core_h=summary["wall_s"]*nt/3600 if nt==len(cpus) else None,
                   pair_speedup=c["pair"]["wall_s"]/summary["wall_s"] if equal else None,
                   **{k+str(i):summary[k][i] for k in OBS for i in (0,1)})


def table(root):
    rows = []
    for name in ("s1","s2"):
        base = root/name
        receipts(base)
        for jid in (base/"jobs").read_text().splitlines():
            cpus,logs = job(base,jid)
            for c in logs:
                rows.extend(ablations(base,jid,c,cpus))
    for r in rows:
        refs = [x for x in rows if x["nt"]==1 and all(x[k]==r[k] for k in ("n","M","sweeps","method"))]
        ref = next((x for x in refs if x["stage"]==r["stage"]),refs[0] if refs else None)
        ok = ref and r["matched"] and ref["matched"] and all(
            abs(r[k+str(i)]-ref[k+str(i)])<TOL for k in OBS for i in (0,1))
        r["single_job"] = ref["job"] if ref else None
        r["speedup"] = ref["wall_s"]/r["wall_s"] if ok else None
        r["efficiency"] = r["speedup"]/r["nt"] if ok else None
    base = root/"s3"
    receipts(base)
    jid, = (base/"jobs").read_text().splitlines()
    cpus,logs = job(base,jid)
    need(len(cpus)==1 and not logs,"not an independent readout")
    checks = read(base/f"split-{jid}-1"/"result.json")
    lines = (base/"logs"/f"env-{jid}.out").read_text().splitlines()
    need([json.loads(s[8:]) for s in lines if s.startswith("OVERLAP ")]==checks
         and [x["n"] for x in checks]==[6,8,10],"incomplete root checks")
    for entry in checks:
        need(max(entry["orth"],entry["max_gram"])<1.e-9 and len(entry["manifests"])==5,"bad overlap")
        for key,value in entry["manifests"].items():
            source = (base/key).resolve()
            need(source.is_relative_to(root.resolve()) and digest(source)==value,
                 "unmatched wave function manifest")
        for name,matrix in entry["overlap"].items():
            diag = min(abs(matrix[0][0]),abs(matrix[1][1]))
            off = max(abs(matrix[1][0]),abs(matrix[0][1]))
            need(diag>off and (entry["n"]==10 or min(diag,1-off)>1-TOL),"wrong root")
            for r in rows:
                if (r["n"],r["M"],r["sweeps"])==(entry["n"],entry["M"],entry["steps"]) and r["nt"]==16 and (
                        {"pair_baselines":"pair","independent":"split","local":"percut"}[name]==r["method"]):
                    r.update(check_job=jid,min_diag=diag,max_off=off)
    return rows


def resources(root):
    """Slurm occupancy includes interpreter, all measured processes and job overhead."""
    records = []
    for stage in ("s1","s2","s3"):
        base = root/stage
        for jid in (base/"jobs").read_text().splitlines():
            cpus,logs = job(base,jid)
            data = (base/"logs"/f"{jid}.final").read_text()
            meta = dict(w.split("=",1) for w in data.split() if "=" in w)
            sub,start,end = [datetime.fromisoformat(meta[k]) for k in ("SubmitTime","StartTime","EndTime")]
            duration = (end-start).total_seconds()
            require_secs = duration*len(cpus)
            items = [r[k] for r in logs for k in ("pair","split","percut") if k in r]
            if stage=="s3":
                items = [dict(x,rss_mib=x["peak_kib"]/1024.) for x in
                         read(base/f"split-{jid}-1"/"result.json")]
            need(items and duration>=0 and sub<=start,"timing")
            records.append(dict(stage=stage,job=jid,submit=sub.isoformat(),start=start.isoformat(),
                                end=end.isoformat(),node=meta["NodeList"],physical=len(cpus),
                                slurm_logical=meta["NumCPUs"],mem=meta["MinMemoryNode"],slurm_s=duration,
                                allocated_core_h=require_secs/3600,
                                observed_wall_s=sum(r["wall_s"] for r in items),
                                observed_cpu_h=sum(r["cpu_s"] for r in items)/3600,
                                max_worker_mib=max(r["rss_mib"] for r in items)))
    return records


if __name__=="__main__":
    sys.stdout.reconfigure(encoding="utf-8",newline="\n")
    root = Path(sys.argv[1])
    rows = table(root)
    if sys.argv[2:]==["--resources"]:
        rows = resources(root)
    elif sys.argv[2:]:
        raise SystemExit("audit.py ARCHIVE [--resources]")
    writer = csv.DictWriter(sys.stdout,fieldnames=list(dict.fromkeys(k for row in rows for k in row)),
                            lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
