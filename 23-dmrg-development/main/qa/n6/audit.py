"""Read successful N6 receipts without importing numerical libraries or executing archive code."""
import argparse
from datetime import datetime
import io
import json
import math
from pathlib import Path
import subprocess
import tarfile

from submit import NODE,NODES,REFERENCE,hashdata,need


ROLES = ("pair","current","stress")
POINTS = (("small",.860),("warm",.862))
OBS = ("energy","slope","L2","C2")
LIMIT = 1.e-8


def files_of(raw):
    out = {}
    with tarfile.open(fileobj=io.BytesIO(raw),mode="r:*") as tar:
        for rec in tar:
            if rec.isdir():
                continue
            need(rec.isfile() and rec.name not in out,"bad member")
            out[rec.name] = tar.extractfile(rec).read()
    return out


def listed(data):
    out = {}
    for row in data.decode().splitlines():
        h,k = row.split("  ",1)
        need(len(h)==64 and out.get(k,h)==h,"conflicting digest")
        out[k] = h
    return out


def verify_sources(files,repo,sha):
    need(listed(files["receipts.sha256"])==
         {k:hashdata(v) for k,v in files.items() if k!="receipts.sha256"},"invalid receipts")
    rev = json.loads(files["revision.json"])
    need(sha==rev["sha"] and rev["reference_sha256"]==REFERENCE==hashdata(files["qa/n6/reference.json"]),
         "revision or reference differs")
    index = listed(files["staged.sha256"])
    for key,h in rev["qa"].items():
        need(h==hashdata(files[key])==index[key],key)
    need(index["revision.json"]==hashdata(files["revision.json"]),"revision changed")
    need(files["inputs.sha256"]==files["staged.sha256"]+files["native.sha256"]+files["readout.sha256"],
         "unrelated input list")
    native = listed(files["native.sha256"])
    need(len(native)==2,"wrong native library count")
    if b"NATIVE_CACHE " in files["logs/n6-"+files["job"].decode().strip()+".out"]:
        pinned = listed(files["qa/n6/cache.sha256"])
        need(len(pinned)==6 and all({**index,**native}[k]==h for k,h in pinned.items()),
             "native inputs differ")
    if repo:
        git = ["git","-C",str(repo),"-c","core.autocrlf=false"]
        paths = files["qa/n6/sources.txt"].decode().splitlines()
        need(all(s.startswith(("v0.3.0/","v0.4.0/")) and ".." not in s.split("/") for s in paths),
             "unexpected package root")
        tree = subprocess.check_output(git+["rev-parse",sha+"^{tree}"]).decode().strip()
        snapshot = subprocess.check_output(git+["archive","--format=tar",sha,"--",*paths])
        source = files_of(snapshot)
        need(rev["tree"]==tree and hashdata(snapshot)==rev["archive_sha256"] and
             len(source)==rev["solver_files"] and all(index[k]==hashdata(v) for k,v in source.items()),
             "repository differs")
    return rev


def compare(a,b):
    need(all(len(a[k])==len(b[k])>0 and all(map(math.isfinite,a[k]+b[k])) for k in OBS),"bad root count")
    return {k:max(abs(x-y) for x,y in zip(a[k],b[k])) for k in OBS}


def audit(path,sha,repo=None):
    files = files_of(path.read_bytes())
    rev = verify_sources(files,repo,sha)
    node = rev.get("node",NODE)  # Receipts frozen before --node were restricted to node 0.
    need(node in NODES,"unsupported N6 node")
    job = files["job"].decode().strip()
    def read(name):
        return json.loads(files[name])
    def digest(name):
        return hashdata(files[name])
    ref = read("qa/n6/reference.json")["states"]
    log = files[f"logs/n6-{job}.out"].decode().splitlines()
    meta = dict(x.split("=",1) for x in files[f"logs/{job}.final"].decode().split() if "=" in x)
    need(meta["JobId"]==job and meta["JobState"]=="COMPLETED" and meta["ExitCode"]=="0:0" and
         meta["NodeList"]==node and meta["CPUs/Task"]=="4" and meta["ReqB:S:C:T"]=="0:0:*:1" and
         log[-1]=="FINISHED "+job,"unfinished or wrong allocation")
    mask = [json.loads(s[15:]) for s in log if s.startswith("PHYSICAL_CORES ")]
    need(len(mask)==10 and all(len(set(m["siblings"]))==len(set(m["cpus"]))==m["task"]==4 and
         set(m["cpus"])<=set(m["allowed"]) and m["cpus"]==mask[0]["cpus"] and
         all(str(i) in s.split(",") for i,s in zip(m["cpus"],m["siblings"])) for m in mask),"CPU pinning")
    edge = [json.loads(s.split(" ",3)[3]) for s in log if s.startswith("EDGE_CHECK ")]
    need(len(edge)==5 and all(len(a)==3 and max(map(abs,a))<LIMIT for a in edge),"missing boundary check")
    index = listed(files["inputs.sha256"])
    start,end = (datetime.fromisoformat(meta[k]) for k in ("StartTime","EndTime"))
    elapsed = (end-start).total_seconds()
    summary = dict(sha=sha,tree=rev["tree"],receipt_sha256=hashdata(path.read_bytes()),job=job,
                   node=node,allocated_core_h=elapsed*4/3600,slurm_s=elapsed,worker_s=0.,cpu_s=0.,peak_mib=0.,
                   max_labels=0.,max_reload=0.,max_local=0.,max_transfer=0.,max_errors={k:0. for k in OBS},
                   points={},states={})
    prev = 0.
    for tag,g in POINTS:
        plan = read(tag+"/plan.json")
        lock = read(tag+"/locked.json")
        template = read(tag+"/template.json")
        template["settings"]["threads"] = 4
        need(lock["plan"]==digest(tag+"/plan.json") and lock["template"]==digest(tag+"/template.json")
             and plan==template and plan["source"]==digest("inputs.sha256") and plan["N"]==6 and
             plan["g"]==g and plan["readout_sha"]==digest("readout.sha256") and
             plan["settings"]["seed"]==1260702 and plan["settings"]["threshold"]==1.e-14 and
             plan["local_tolerance"]==1.e-9 and plan["caps"]==dict(pair=[256],current=[1200],stress=[1200])
             and not plan["settings"]["full_fci"] and plan["init"]==128 and plan["extra"]==256,
             "plan mismatch")
        for action in ("plan",*ROLES,"combine"):
            guard = read(tag+"/guard-"+action+".json")
            need(not guard["counters"]["forbidden"] and guard["cpus"]==mask[0]["cpus"] and
                 all(index[k]==h for k,h in guard["modules"].items()),"unexpected module or ED attempt")
            stage = tag+"-"+action
            label = f"logs/{job}-{stage}"
            cost = read(label+".json")
            need(cost["job"]==job and cost["node"]==node and cost["cores"]==4 and
                 cost["stage"]==stage and cost["returncode"]==0 and cost["finish"]>=cost["start"]>=prev,
                 "stage identity")
            prev = cost["finish"]
            peak = max(float(s.split()[2]) for s in files[label+".rss"].splitlines())
            summary["worker_s"] += cost["elapsed"]
            summary["cpu_s"] += cost["cpu_s"]
            summary["peak_mib"] = max(summary["peak_mib"],max(peak,cost["peak_kib"])/1024)
        rows = []
        for role in ROLES:
            key = tag+"/"+role
            result = read(key+"/result.json")
            r = result["rows"][-1]
            m = result["identity"]
            old = ref[key]
            need(read(key+"/input.json")==plan and m["N"]==6 and m["role"]==role and m["job"]==job and
                 m["plan"]==lock["plan"] and m["g"]==r["g"]==old["g"]==g and
                 m["source"]==plan["source"] and m["M"]==[r["M"]]==[old["M"]] and m["threads"]==4 and
                 m["penalty"]==(0. if role=="current" else 8.) and
                 (role=="pair" or m["sector"]==([2,0,2] if role=="current" else [0,0,4])),"identity "+key)
            expected = 3 if role=="pair" and tag=="small" else 2
            need(len(result["rows"])==expected and r["action"]=="finish","missing sweeps")
            for i,a in enumerate(result["rows"]):
                drift = compare(a,result["rows"][i-1])["energy"] if i else None
                need(a==read(key+f"/round-{i+1}.json") and a["sweeps"]==2*(i+1) and
                     a["M"]==old["M"] and a["g"]==g and a["drift"]==drift and
                     a["stable"]==(drift is not None and drift<=a["budget"]),"drift "+key)
            need(r["stable"] and r["drift"]<LIMIT,"not stable")
            pair = role=="pair"
            generation = expected*(2 if pair else 1)
            cp = key+f"/checkpoints/generation_{generation:08d}/"
            manifest = read(cp+"manifest.json")
            need(digest(cp+"manifest.json")==files[cp+"COMPLETE"].decode().strip()==result["manifest"] and
                 manifest["identity"]==m,"checkpoint "+key)
            if pair:
                steps = result["records"]
                need(steps==manifest["history"] and len(steps)==generation and
                     all(s["direction"]==("left" if i%2 else "right") and len(s["records"])==5
                         for i,s in enumerate(steps)) and r["energy"][0]<r["energy"][1] and
                     max(abs(e+8*l-h) for e,l,h in zip(r["energy"],r["L2"],steps[-1]["aux"]))<LIMIT,
                     "root order or reconstruction")
                cuts = [x for s in steps for x in s["records"]]
                need(all(x["method"]=="block2-olsen" and len(x["residual"])==2 and
                         max(x["residual"])<=1.e-9 and x["gram"]<1.e-9 for x in cuts),"noniterative cut")
                summary["max_local"] = max(summary["max_local"],max(max(x["residual"]) for x in cuts))
            else:
                need(manifest["progress"]["rows"]==result["rows"] and r["norm_error"]<LIMIT,"AB norm")
            if tag=="warm":
                parent = "small/"+role
                before = read(parent+"/result.json")
                src = before["rows"][-1]
                x = result["transfer"]
                err = max(abs(e+(g-src["g"])*s-y) for e,s,y in zip(src["energy"],src["slope"],x["initial_energy"]))
                need(plan["parent_hashes"][role]==digest(parent+"/result.json") and m["parent"]==parent and
                     m["parent_digest"]==before["manifest"] and max(x["energy_error"],x["slope_error"],err)<LIMIT,
                     "transfer "+key)
                summary["max_transfer"] = max(summary["max_transfer"],x["energy_error"],x["slope_error"],err)
            else:
                need(result["transfer"] is None and plan["parent"] is None,"unexpected warm state")
            labels = {"pair":(0.,0.),"current":(2.,3.),"stress":(6.,0.)}[role]
            summary["max_labels"] = max(summary["max_labels"],max(abs(x-y) for k,y in
                                        zip(("L2","C2"),labels) for x in r[k]))
            change = compare(r,old)
            for k in OBS:
                summary["max_errors"][k] = max(change[k],summary["max_errors"][k])
            summary["max_reload"] = max(summary["max_reload"],max(compare(r,read(key+"/reload.json")["observed"]).values()))
            summary["states"][key] = {k:r[k] for k in OBS}
            rows.append(r)
        report = read(tag+"/report.json")
        p = report["point"]
        e,j,t,s = [rows[i]["energy"][a] for i,a in ((0,0),(1,0),(2,0),(0,1))]
        de,dj,dt,ds = [rows[i]["slope"][a] for i,a in ((0,0),(1,0),(2,0),(0,1))]
        gap = j-e
        f,df = e-3*j+2*t,de-3*dj+2*dt
        r,y = f/gap,2*(s-e)/gap
        physical = dict(g=g,F=f,dF=df,R=r,Delta_S=y,dR=(df-r*(dj-de))/gap,
                        dDelta_S=(2*(ds-de)-y*(dj-de))/gap)
        need(gap>0 and report["labels"] and report["stable"] and report["rows"]==rows and
             all(abs(p[k]-v)<1.e-11 for k,v in physical.items()) and
             all(digest(path)==h for path,h in report["inputs"].items()),"combined observable")
        summary["points"][tag] = physical
    need(max(summary["max_labels"],summary["max_reload"],*summary["max_errors"].values())<LIMIT,
         "N6 reconstruction or regression")
    return summary


if __name__=="__main__":
    p = argparse.ArgumentParser()
    p.add_argument("receipt",type=Path)
    p.add_argument("sha")
    p.add_argument("--repo",type=Path)
    p.add_argument("--before",nargs=2,metavar=("RECEIPT","SHA"))
    opts = p.parse_args()
    data = audit(opts.receipt,opts.sha,opts.repo)
    if opts.before:
        old = audit(Path(opts.before[0]),opts.before[1],opts.repo)
        need(old["job"]!=data["job"],"duplicate job")
        diff = [compare(data["states"][k],v) for k,v in old["states"].items()]
        data["change"] = {k:max(d[k] for d in diff) for k in OBS}
        need(max(data["change"].values())<LIMIT,"changed physical levels")
    del data["states"]
    print(json.dumps(data,indent=2,allow_nan=False))
