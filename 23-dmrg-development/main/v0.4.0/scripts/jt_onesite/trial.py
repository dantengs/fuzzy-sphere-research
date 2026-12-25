"""Read receipts and recompute every predeclared one-site comparison. No solver imports."""
import argparse
import csv
import io
import json
import math
from pathlib import Path
import re

from policy import (BASE,CROSS,G,INDEX,LIMIT,MATCH,MEM,MODES,NODE,PHASES,PROOFS,REFS,ROLES,
                    TOL,close,diff,digest,labels,need,order,parents,read,response,transfer)
from policy import GROUPS,settings
from dispatch import CLUSTER,archive,files_of,hashdata
from review import verify_sources
from audit import listed


def charge_delta(before,after):
    """Count (cut,charge) labels on the same side, and multiplicities separately."""
    old,new = before["cuts"],after["cuts"]
    need(old.keys()==new.keys() and before["side"]==after["side"],"different canonical sides")
    cuts = {}
    for key,right in new.items():
        left = old[key]
        need(left and right and all(type(n) is int and n>0 for n in (*left.values(),*right.values())),
             "empty charge sector")
        both = left.keys()&right.keys()
        cuts[key] = dict(before=len(left),after=len(right),added=len(right.keys()-left.keys()),
                         removed=len(left.keys()-right.keys()),
                         changed=sum(left[q]!=right[q] for q in both),
                         rank_l1=sum(abs(right.get(q,0)-left.get(q,0)) for q in right.keys()|left.keys()))
    return {field:sum(r[field] for r in cuts.values()) for field in next(iter(cuts.values()))}


def allocation(data,job,n,runs,*,phases=PHASES):
    meta = dict(p.split("=",1) for p in data[f"logs/{job}.final"].decode().split() if "=" in p)
    out = data[f"logs/jtone-{job}.out"].decode()
    need(meta["JobId"]==job and meta["JobState"]=="COMPLETED" and meta["ExitCode"]=="0:0"
         and meta["NodeList"]==NODE and meta["CPUs/Task"]=="16" and
         meta["MinMemoryNode"]==f"{MEM[n]}G" and meta["ReqB:S:C:T"]=="0:0:*:1"
         and out.rstrip().endswith("FINISHED "+job),"Slurm status")
    parts = out.split("\nPHYSICAL_CORES ")[1:]
    keys = [(run,phase) for run in runs for phase in phases]
    need(len(parts)==len(keys),"missing worker")
    pins = [json.loads(x.splitlines()[0]) for x in parts]
    pin = pins[0]
    cpus = pin["cpus"]
    need(all(p==pin for p in pins) and pin["host"].split(".")[0]==NODE and
         pin["task"]==len(set(cpus))==len(cpus)==len(set(pin["siblings"]))==16 and
         set(cpus)<=set(pin["allowed"]),"Slurm physical affinity")
    for cpu,siblings in zip(cpus,pin["siblings"]):
        need(set(map(int,siblings.split(","))).intersection(cpus)=={cpu},"SMT collision")
    logs = dict(zip(keys,parts))
    for (run,phase),part in logs.items():
        need(f"\nVERIFIED {n} {run} {phase}\n" in part and
             "Traceback" not in part and "skipping damaged" not in part,"worker failure")
    h,m,s = map(int,meta["RunTime"].split(":"))
    return dict(node=NODE,cpus=cpus,cores=16,slurm_s=3600*h+60*m+s,mem_gib=MEM[n]),logs


def site_updates(log):
    """Read each logged site pair, block dimension, Davidson count and elapsed seconds."""
    return re.findall(r"Site\s*=\s*(\d+)(?:-\s*(\d+))?\s*\.\.\s*Mmps\s*=\s*(\d+)"
                         r"\s+Ndav\s*=\s*(\d+).*?Tdav\s*=\s*([\d.]+)",log)


def counters(log,progress,n):
    """Check dot and the site order using block2's printed local updates."""
    dot,start = progress["dot"],progress["start"]
    seq = list(range(2*n-dot+1))
    if start:
        seq.reverse()
    directions = ["forward","backward"]
    if start:
        directions.reverse()
    sweeps = re.findall(r"Direction\s*=\s*(\w+)\s*\|\s*Bond dimension\s*=\s*(\d+)\s*\|\s*"
                        r"Noise\s*=\s*([\d.e+-]+)\s*\|\s*Dav threshold\s*=\s*([\d.e+-]+)",log)
    if "conversion_hint" in progress:
        need(progress["solve_forward"]==(start==0),"unexpected solve direction")
        if dot==1:
            edge = 2*n-1 if start else 0
            msg = f"EDGE {start} {edge} HINT {progress['conversion_hint']} SOLVE_FORWARD {start==0}"
            need(msg in log,"wrong center conversion")
        else:
            need(progress["conversion_hint"] is None and "EDGE " not in log,"unexpected conversion")
    need(len(sweeps)==2 and [s[0] for s in sweeps]==directions and
         all(int(m)==progress["cap"] and float(z)==0. and
             math.isclose(float(t),progress["cfg"]["threshold"],rel_tol=1e-12)
             for _,m,z,t in sweeps),"wrong block2 schedule")
    updates = site_updates(log)
    need([int(a) for a,_,_,_,_ in updates]==seq+seq[::-1] and
         all((b=="" if dot==1 else int(b)==int(a)+1) for a,b,_,_,_ in updates),
         "missing sites or wrong local basis")
    timings = {}
    for k in ("Time sweep","Teff","Teig","Tdm","Tsplt","Tmve"):
        raw = re.findall(r"\b"+k+r"\s*=\s*([\d.]+)",log)
        need(len(raw)==2,"missing block2 timer "+k)
        timings[k] = sum(map(float,raw))
    # One fixed six-site central interval [n-3, n+2] for either local basis.
    # The block2 per-site log rounds both times to hundredths of a second.
    local = re.findall(r"Mmps\s*=.*?Tdav\s*=\s*([\d.]+)\s+T\s*=\s*([\d.]+)",log)
    need(len(local)==len(updates),"missing printed local times")
    center = [i for i,(a,b,_,_,_) in enumerate(updates)
              if int(a)>=n-3 and int(b or a)<=n+2]
    need(len(center)==2*(7-dot),"wrong central band")
    return dict(updates=len(updates),Ndav=sum(int(x[3]) for x in updates),
                Tdav=sum(float(x[4]) for x in updates),max_M=max(int(x[2]) for x in updates),
                printed_local_s=sum(float(t) for _,t in local),
                center_Ndav=sum(int(updates[i][3]) for i in center),
                center_Tdav=sum(float(local[i][0]) for i in center),
                center_local_s=sum(float(local[i][1]) for i in center),**timings)


def costs(t,job,rev,run,phase,*,entry="step.py"):
    n = rev["N"]
    root = CLUSTER+"/"+rev["tag"]
    need(t["command"]==[root+"/snapshot/v0.4.0/scripts/cal14/pin.py",
         root+"/v0.4.0/scripts/jt_onesite/"+entry,str(n),run,phase] and
         t["job"]==job and t["stage"]==run+"-"+phase and t["node"]==NODE and
         t["returncode"]==0 and t["cores"]==16 and t["elapsed"]>0 and
         abs(t["finish"]-t["start"]-t["elapsed"])<.01 and t["cpu_s"]>0 and
         0<t["peak_kib"]<MEM[n]*2**20,"unexpected command, resource record or failure")
    return dict(wall_s=t["elapsed"],peak_gib=t["peak_kib"]/2**20,cpu_s=t["cpu_s"],
                reserved_core_h=t["elapsed"]*16/3600)


def combine(*items):
    return {k:(max if k=="peak_gib" else sum)(a[k] for a in items) for k in items[0]}


def trial(data,job,rev,run,src,logs,prior):
    n = rev["N"]
    role,mode = run[0],run[1:]
    p = prior[str(n)][role]
    sector,penalty,_,_ = ROLES[role]
    ident = dict(problem="jt-ab-onesite-v1",N=n,g=G[n],role=role,mode=mode,nroots=1,sector=sector,
                 penalty_C2=penalty,parent=p,source=hashdata(data["inputs.sha256"]),
                 revision=rev["sha"],threads=16,job=job)
    means = rev.get("group")=="combined" and mode=="22r"
    root = "runs/"+run+"/"
    stages,timers = {},{}
    for phase in PHASES:
        obj = stages[phase] = json.loads(data[root+phase+".json"])
        names = json.loads(data[root+phase+"-imports.json"])
        expected = {"fsdmrg.ed","fsdmrg.ab","fsdmrg.paired"} if phase!="check" else {
                    "fsdmrg.ed","spin_dmrg.charged_verify","spin_dmrg.jt_verify","tools.verify_join"}
        if phase=="check" and means:
            expected = {"fsdmrg.ed","fsdmrg.ab","fsdmrg.paired","fsdmrg.checkpoint"}
            need("spin_dmrg.charged_verify" not in names and "CHECK_MEANS" in logs[run,phase],
                 "unexpected verification backend")
        need(obj["identity"]==ident and expected<=names.keys() and set(names.values())<=src.keys(),
             "unverified inputs")
        t = json.loads(data[f"logs/{job}-{run}-{phase}.json"])
        timers[phase] = costs(t,job,rev,run,phase)
        need(0<obj["elapsed_s"]<t["elapsed"],"invalid phase time")
    first,strict,check = (stages[phase] for phase in PHASES)
    a,b = first["progress"],strict["progress"]
    need(transfer(p,a["initial"],G[n])==a["difference"] and
         first["after_support"]==strict["before_support"] and
         diff(b["initial"],a["final"])==b["difference"] and
         all(abs(v)<TOL for v in b["difference"].values()),"transfer or reloaded checkpoint")
    rounds = []
    for i,part in enumerate((first,strict)):
        gen = f"generation_{i+1:08d}"
        path = root+"checkpoints/"+gen+"/"
        raw = data[path+"manifest.json"]
        m = json.loads(raw)
        row = part["progress"]
        need(part["manifest"]==hashdata(raw)==data[path+"COMPLETE"].decode().strip() and
             m["generation"]==gen and m["identity"]==ident and m["progress"]==row and
             m["state"]["nroots"]==1 and m["state"]["dot"]==2 and m["state"]["center"]==row["start"]
             and row["start"] in (0,2*n-2) and m["files"],"wrong published checkpoint")
        cfg = settings(p["cfg"],mode,i)
        if mode not in MODES:
            flags = re.findall(r"^TRUNCATION (\w+) (\d+) (\d+)$",logs[run,PHASES[i]],re.M)
            need(len(flags)==1 and flags[0][0]==PHASES[i] and int(flags[0][2])>0 and
                 bool(int(flags[0][1])&int(flags[0][2]))==cfg["keep_one"],"wrong truncation flag")
        need(row["cfg"]==cfg and row["dot"]==int(mode[i]) and row["phase"]==PHASES[i] and
             row["index"]==i and row["seed"]==p["seed"]+100*i+10 and row["cap"]==p["M"] and
             row["center"]==(2*n-row["dot"] if row["start"] else 0) and
             len(row["loss"])==len(row["ritz"])==2 and all(len(x)==1 for x in row["ritz"]) and
             all(abs(row[k]["norm"]-1)<TOL and all(math.isfinite(v) for v in row[k].values())
                 for k in ("initial","final")),"wrong sweep")
        need(set(part["before_support"]["cuts"])==set(map(str,range(2,2*n-1))),"missing cut")
        charges = charge_delta(part["before_support"],part["after_support"])
        peak_rank = {side:max(sum(block.values()) for block in part[side+"_support"]["cuts"].values())
                     for side in ("before","after")}
        state = row["final"]
        start = row["initial"]
        aux_delta = state["E"]-start["E"]+penalty*(state["C2"]-start["C2"])
        aux_minus_ritz = state["E"]+penalty*state["C2"]-row["ritz"][-1][0]
        rounds.append(dict(**row,manifest=part["manifest"],support_changes=charges,
                           support_peak=peak_rank,energy_change=state["E"]-start["E"],
                           auxiliary_change=aux_delta,auxiliary_minus_last_ritz=aux_minus_ritz,
                           local=counters(logs[run,PHASES[i]],row,n),
                           **{k:v for k,v in part.items() if k.endswith("_s")}))
    val = check["measured"]
    err = diff(dict(E=val["H"],**val),b["final"])
    need(check["manifest"]==strict["manifest"] and check["generation"]==2 and
         check["target"]==[2*n,*sector] and err==check["difference"] and
         all(abs(x)<TOL for x in err.values()) and val["slope"]==-val["P"],"wrong end-state check")
    if means:
        need(set(val)=={"H","P","L2","C2","slope"} and
             max(abs(check["before"]-1),abs(check["after"]-1),abs(check["after"]-check["before"]))<TOL and
             all(check["times"][k+"_contract_s"]>0 for k in ("H","P","L2","C2")),"bad scalar check")
    else:
        need(all(abs(val[k+"_norm"]-1)<TOL and math.isfinite(val[k+"_residual"]) for k in
                 ("H","P","L2","C2")),"wrong end-state QR")
    drift = diff(b["final"],a["final"])
    solve = combine(timers["first"],timers["strict"])
    errors = {"read_error" if means else "qr_error":err}
    return dict(rounds=rounds,measured=val,**errors,drift=drift,drift_pass=close(drift,LIMIT),
                label_pass=labels(role,b["final"]),solve=solve,total=combine(solve,timers["check"]),
                **timers)

def relative(x,y):
    return dict(speedup=x["wall_s"]/y["wall_s"],saving=1-y["wall_s"]/x["wall_s"],
                peak_ratio=y["peak_gib"]/x["peak_gib"])


def audit(path,repo=False):
    raw = Path(path).read_bytes()
    data = files_of(raw)
    rev = json.loads(data["revision.json"])
    n = rev["N"]
    job = data["job"].decode().strip()
    prior = parents()
    need(prior==read(INDEX) and n in G and rev["parents"]==digest(INDEX) and rev["g"]==G[n] and
         rev["node"]==NODE and rev["mem_gib"]==MEM[n] and rev["cores"]==16 and
         Path(path).name==f"{rev['tag']}-{job}.tar.gz","wrong deployment")
    src = verify_sources(data,rev,False)
    if repo:
        blob,contents = archive(rev["sha"],combined=rev.get("group")=="combined")
        staged = listed(data["staged.sha256"])
        need(rev["archive_sha256"]==hashdata(blob) and all(staged[k]==hashdata(b)
             for k,b in contents.items()),"different measured archive")
    group = rev.get("group","onesite")
    runs = order(n,group)
    if group!="onesite":
        need(rev["runs"]==runs,"changed trial order")
    alloc,logs = allocation(data,job,n,runs)
    timing = [json.loads(data[f"logs/{job}-{run}-{phase}.json"]) for run in runs for phase in PHASES]
    need(all(a["finish"]<=b["start"] for a,b in zip(timing,timing[1:])),"overlapping phases")
    tracks = {k:trial(data,job,rev,k,src,logs,prior) for k in runs}
    record = dict(revision=rev,job=job,allocation=alloc,receipt_sha256=hashdata(raw),tracks=tracks)
    if group!="onesite":
        record["variants"] = {mode:screen(tracks,n,mode,data) for mode in GROUPS[group][1:]}
        return record
    tests,result = compare(tracks,n)
    return dict(record,tests=tests,**result)

def archived_slope(n,tracks,modes=MODES):
    """A separate pass ties both restored J slopes to earlier public DMRG measurements."""
    p = parents()[str(n)]["j"]
    if n==8:
        path = PROOFS/"parents/j8/44667/check.json"
        value = read(path)["measured"]["slope"]
    else:
        path = BASE/("response_02/response-10-1.json" if n==10 else
                     "calibration_n6/raw/confirm/pilot/current.json")
        prev = read(path)
        need(prev["fingerprint"]==p["manifest"] and prev["job"]==p["job"] and
             prev["generation"]==p["generation"] and prev["N"]==n and prev["M"]==p["M"] and
             prev["g"]==p["g"] and abs(prev["energy"][0]-p["previous"]["E"])<TOL,
             "wrong archived J response")
        value = prev["slope"][0]
    error = {mode:tracks["j"+mode]["rounds"][0]["initial"]["slope"]-value for mode in modes}
    need(all(abs(x)<TOL for x in error.values()),"wrong restored J slope")
    return dict(source=path.relative_to(BASE).as_posix(),sha256=digest(path),slope=value,error=error)


def compare(tracks,n,modes=MODES):
    tests,by_role,refs = {},{},{}
    if n in REFS:
        for role,name in (("j","current"),("t","stress"),("q","pair")):
            fp = BASE/REFS[n]/(name+".json")
            r = read(fp)
            need(r["passed"] and r["g"]==G[n] and r["role"]==name and r["N"]==n,"wrong DMRG reference")
            refs[role] = dict(E=r["energy"][0],slope=r["slope"][0],source=fp.relative_to(BASE).as_posix(),
                              job=r["job"],sha256=digest(fp))
    for role in ROLES:
        a,b = (tracks[role+mode] for mode in modes)
        tests[role+"_labels"] = a["label_pass"] and b["label_pass"]
        cross = diff(b["rounds"][-1]["final"],a["rounds"][-1]["final"])
        tests[role+"_cross"] = close(cross,CROSS)
        checks = {}
        if refs:
            checks = {mode:diff(tracks[role+mode]["rounds"][-1]["final"],refs[role],MATCH)
                      for mode in modes}
            tests[role+"_reference"] = all(close(v,MATCH) for v in checks.values())
        ratio = {k:relative(a[k],b[k]) for k in (*PHASES,"solve","total")}
        by_role[role] = dict(delta=cross,reference_delta=checks,ratios=ratio)
    delta = response(by_role["j"]["delta"],by_role["t"]["delta"])
    tests["response"] = abs(delta["F"])<=5e-5 and abs(delta["dF"])<=2.5e-4
    points = {}
    for mode in modes:
        group = [tracks[role+mode] for role in ROLES]
        x = {phase:combine(*(u[phase] for u in group)) for phase in (*PHASES,"solve","total")}
        x["parallel_if_independent_s"] = max(u["total"]["wall_s"] for u in group)
        for stage,idx in (("first_response",0),("strict_response",1)):
            y = response(*(u["rounds"][idx]["final"] for u in group))
            if refs:
                x[stage] = dict(F=y["F"]+refs["q"]["E"],dF=y["dF"]+refs["q"]["slope"])
            else:
                x[stage] = dict(F_minus_vacuum=y["F"],dF_minus_vacuum=y["dF"])
        points[mode] = x
    if refs:
        ref = points[modes[0]]["strict_response"]["dF"]
        need(abs(ref)>1e-8,"ill-conditioned matching slope")
        delta["local_root_scale"] = -delta["F"]/ref
    ratio = {phase:relative(points[modes[0]][phase],points[modes[1]][phase]) for phase in
             (*PHASES,"solve","total")}
    material = (n==10 and all(tests.values()) and ratio["total"]["saving"]>=.20 and
                all(x["ratios"]["total"]["peak_ratio"]<=1.10 for x in by_role.values()))
    return tests,dict(by_role=by_role,response_delta=delta,references=refs,points=points,
                      archived_j_slope=archived_slope(n,tracks,modes),
                      ratios=ratio,material=material)

def screen(tracks,n,mode,data):
    """Only compare each single change to the matching production threshold."""
    modes = ("22a",mode)
    tests,result = compare(tracks,n,modes)
    result.pop("material")  # The one-site trial used a different memory allowance.
    sectors = {}
    for role in ROLES:
        baseline,candidate = (tracks[role+m] for m in modes)
        row = result["by_role"][role]
        tests[role+"_physical"] = close(row["delta"],dict(E=1e-6,L2=1e-6,C2=1e-6,slope=1e-5))
        tests[role+"_stable"] = all(abs(t["drift"]["E"])<=5e-5 for t in (baseline,candidate))
        def read_stage(m,phase):
            return json.loads(data[f"runs/{role}{m}/{phase}.json"])
        left,right = [read_stage(m,"first") for m in modes]
        need(left["before_support"]==right["before_support"] and
             max(map(abs,diff(left["progress"]["initial"],right["progress"]["initial"]).values()))<TOL,
             "different starting state")
        for phase in PHASES[:2]:
            x,y = [read_stage(m,phase)["after_support"] for m in modes]
            sectors[role+"_"+phase] = charge_delta(x,y)
    reliable = all(tests.values())
    intact = all(not sectors[r+"_strict"]["removed"] for r in ROLES)
    peak_ok = all(row["ratios"]["total"]["peak_ratio"]<=1.05 for row in result["by_role"].values())
    return dict(result,tests=tests,physics=reliable,sectors=sectors,support=intact,peak_ok=peak_ok,
                material=n==10 and reliable and intact and peak_ok and result["ratios"]["total"]["saving"]>=.20)


def rejected(path,repo=False):
    """Keep the original partial N8 run. Never splice its T timing into a rerun."""
    raw = Path(path).read_bytes()
    d = files_of(raw)
    job = d["job"].decode().strip()
    rev = json.loads(d["revision.json"])
    need(job=="44786" and rev["N"]==8 and rev["sha"]=="9088fe02c0aa131897cc8a80f042d3fac0bb9f22" and
         b" JobState=FAILED " in d["logs/44786.final"] and
         b" ExitCode=1:0 " in d["logs/44786.final"],"wrong failed receipt")
    verify_sources(d,rev,False)
    if repo:
        blob,src = archive(rev["sha"])
        stage = listed(d["staged.sha256"])
        need(hashdata(blob)==rev["archive_sha256"] and all(stage[k]==hashdata(v) for k,v in src.items()),
             "wrong failed archive")
    out = d["logs/jtone-44786.out"].decode()
    worker = json.loads(d["logs/44786-j12-first.json"])
    tail = out.rsplit("\nPHYSICAL_CORES ",1)[-1]
    need(worker["returncode"]==1 and "ValueError: conversion changed charge support" in tail
         and "START_STATE first" in tail and "Sweep =" not in tail and
         not any(k.startswith("runs/j") for k in d),"failure moved")
    for tag in ("t22","t12"):
        final = json.loads(d[f"runs/{tag}/strict.json"])
        c = json.loads(d[f"runs/{tag}/check.json"])
        need(final["manifest"]==c["manifest"] and all(abs(x)<TOL for x in c["difference"].values()),
             "missing completed T readout")
    return dict(job=job,status="failed_before_j_sweep",revision=rev,receipt_sha256=hashdata(raw),
                failed_stage=worker["stage"],terminal_status="FAILED")


def compact(records):
    for r in records:
        n = r["revision"]["N"]
        for run,t in r["tracks"].items():
            a,b = t["rounds"]
            ratio = r["by_role"][run[0]]["ratios"]["total"]
            row = dict(job=r["job"],N=n,g=G[n],role=run[0],mode=run[1:],M=a["cap"],
                       label_pass=t["label_pass"],drift_pass=t["drift_pass"],
                       all_physics=all(r["tests"].values()),**b["final"],
                       max_qr_error=max(map(abs,t["qr_error"].values())),
                       **{"strict_delta_"+k:v for k,v in t["drift"].items()})
            for i,stage in enumerate((a,b)):
                prefix = PHASES[i]+"_"
                row.update({prefix+k:stage[k] for k in ("dot","dmrg_s","initial_s","measure_s",
                            "checkpoint_s","convert_in_s","convert_out_s","actual")})
                row[prefix+"support_M_before"] = stage["support_peak"]["before"]
                row[prefix+"support_M_after"] = stage["support_peak"]["after"]
                row[prefix+"DW_max"] = max(stage["loss"])
                row[prefix+"energy_change"] = stage["energy_change"]
                row[prefix+"auxiliary_change"] = stage["auxiliary_change"]
                row[prefix+"auxiliary_minus_last_ritz"] = stage["auxiliary_minus_last_ritz"]
                row.update({prefix+k:v for k,v in stage["local"].items()})
                row.update({prefix+k:v for k,v in stage["support_changes"].items()})
            for phase in (*PHASES,"solve","total"):
                row.update({phase+"_"+k:v for k,v in t[phase].items()})
            row.update(route_speedup=ratio["speedup"],route_peak_ratio=ratio["peak_ratio"],
                       combined_saving=r["ratios"]["total"]["saving"],
                       delta_F=r["response_delta"]["F"],delta_dF=r["response_delta"]["dF"])
            yield row


def campaign(records,failed):
    """Counterexamples remain in the archive and cannot be replaced by selected timings."""
    need([r["job"] for r in failed]==["44786"],"missing failed direction check")
    expected = [("44785",6,"9088fe02c0aa131897cc8a80f042d3fac0bb9f22"),("44787",6,"691c35e9de728715c624a7fc686544047002fd77"),
                ("44788",8,"691c35e9de728715c624a7fc686544047002fd77"),("44789",10,"691c35e9de728715c624a7fc686544047002fd77")]
    got = [(row["job"],row["revision"]["N"],row["revision"]["sha"]) for row in records]
    need(got==expected,"unsealed or incomplete measurement campaign")
    need(all(all(r["tests"].values()) for r in records[:-1]),"invalid promotion")
    need(len({r["revision"]["archive_sha256"] for r in records[1:]})==1,
         "deployed source changed during size promotion")


def tables(records,failed):
    campaign(records,failed)
    buf = io.StringIO()
    rows = list(compact(records))
    writer = csv.DictWriter(buf,list(rows[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    report = dict(completed=records,rejected=failed)
    return {"summary.json":json.dumps(report,allow_nan=False,sort_keys=True,indent=1)+"\n",
            "comparison.csv":buf.getvalue()}


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipts",nargs="*",type=Path)
    parser.add_argument("--repo",action="store_true")
    parser.add_argument("--tables",action="store_true")
    args = parser.parse_args()
    paths = args.receipts or sorted(PROOFS.glob("*.tar.gz"))
    need(paths,"no archived jobs")
    completed,failed = [],[]
    variants_ok=True
    for p in paths:
        if p.name.endswith("-44786.tar.gz"):
            failure = rejected(p,args.repo)
            failed.append(failure)
            print(failure["job"],failure["status"])
            continue
        r = audit(p,args.repo)
        if "variants" in r:
            for mode,x in r["variants"].items():
                print(r["job"],mode,x["tests"],x["ratios"]["total"],"support",x["support"],
                      "peak_ok",x["peak_ok"],"material",x["material"])
                variants_ok &= x["physics"] and x["support"] and x["peak_ok"]
        else:
            completed.append(r)
            print(r["job"],r["tests"],r["ratios"]["total"],"material",r["material"])
    completed.sort(key=lambda x:int(x["job"]))
    if args.tables:
        need(not args.receipts and completed and failed,"report requires full archive")
        for name,body in tables(completed,failed).items():
            path = PROOFS/name
            if not path.exists():
                with path.open("xb") as f:
                    f.write(body.encode("utf8"))
            need(path.read_bytes()==body.encode("utf8"),"different report "+name)
    need(variants_ok and all(all(r["tests"].values()) for r in completed),"failed physical or support gate")
