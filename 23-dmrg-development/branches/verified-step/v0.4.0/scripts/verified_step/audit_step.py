"""Replay two fixed-parent cal14 continuations without live files or a new solve."""
import argparse
from datetime import datetime
import json
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parent/"warm_spectrum")]
import runner
import stage
import audit_confirm as cold
from report import PREFIX,bridge,listed,sha,unpack
from spectral_control.decision import MATCH,TARGET,assemble,require

OUT=HERE.parents[1]/"results_cluster/verified_step"
REV="e9ec51554c43116340602a173ccd05a61cfbc81a"
RUNS={6:"vs6a-44916",8:"vs8a-44917",10:"vs10a-44918"}
STAGES=("both-plan","strict-pair","graduated-pair","graduated-current",
        "strict-current","strict-stress","graduated-stress","both-measure")
PROFILES={"strict":dict(first_pair=1e-9,first_ab=1e-14,provider="stock"),
          "graduated":dict(first_pair=1e-6,first_ab=1e-10,provider="native")}
LIMITS=dict(energy=1e-6,slope=1e-5,L2=1e-6,C2=1e-6)


def read(f,key):
    return json.loads(f["logs/"+key+".json"])


def inputs(f,n,tag,job):
    require(listed(f["receipts.sha256"])=={k:sha(v) for k,v in f.items() if k!="receipts.sha256"}
            and job==f["job"].decode().strip(),"wrong receipt")
    i=json.loads(f["revision.json"])
    archive,index,tree=stage.cluster.snapshot(REV,n,extra=stage.EXTRA)
    index["revision.json"]=sha(f["revision.json"])
    require(i["N"]==n and i["tag"]==tag and i["order"]=="verified_step" and i["sha"]==REV and
            i["library"]==stage.LIB and i["tree"]==tree and i["archive"]==sha(archive) and
            i["node"]==stage.NODE and listed(f["staged.sha256"])==index,"unrecognized job or source")
    code=unpack(archive)
    cache=listed(f["qa/n6/cache.sha256"])
    native={k:v for k,v in cache.items() if k.endswith(".so")}
    stock={k[len(PREFIX):]:v for k,v in code.items() if k.startswith(PREFIX)}
    cand=bridge.derive(stock)
    edge="v0.4.0/scripts/calibration_speed/boundary.py"
    require(sha(f["qa/n6/cache.sha256"])==index["qa/n6/cache.sha256"] and len(native)==2 and
            listed(f["native.sha256"])=={**native,"walk.so":stage.LIB} and
            listed(f["candidate.sha256"])=={"candidate/"+k:sha(v) for k,v in cand.items()} and
            f["candidate/bundle.sha256"]==cand["bundle.sha256"] and
            f[PREFIX+"bundle.sha256"]==stock["bundle.sha256"] and
            listed(f["readout.sha256"])=={edge:index[edge]} and
            f["inputs.sha256"]==b"".join(f[k+".sha256"] for k in ("staged","native","candidate","readout"))
            and b"not found" not in f["logs/links"] and b"undefined symbol" not in f["logs/links"],
            "changed native or readout provider")
    workers=[json.loads(l.split(" ",1)[1]) for l in f[f"logs/path-{job}.out"].decode().splitlines()
             if l.startswith("PAIR_EXTENSION ")]
    require(len(workers)==2,"need both pair workers")
    folder=stage.BASE+"/"+tag+"/"
    for x,path in zip(workers,(PREFIX,"candidate/")):
        manifest=f[path+"bundle.sha256"]
        overlays={k[8:]:v for k,v in listed(manifest).items() if k.startswith("overlay/")}
        require(x["bundle"]==sha(manifest) and x["overrides"]==overlays and x["coupling_mib"]==96 and
                x["solver"]==folder+"v0.4.0/scripts/cal14/solve14.py" and
                x["solver_sha256"]==index["v0.4.0/scripts/cal14/solve14.py"] and
                x["channels"]==folder+"v0.4.0/spin_dmrg/channels.py" and
                x["channels_sha256"]==index["v0.4.0/spin_dmrg/channels.py"],"wrong loaded extension")
    return json.loads(code["v0.4.0/scripts/verified_step/anchors.json"])[str(n)]


def parent(seal,n):
    path=cold.OUT/(cold.CASES[(n-6)//2]+".tar.gz")
    bill,_,_,tracks=cold.inspect(path,n)
    f=unpack(path.read_bytes())
    require(bill["eligible"] and bill["receipt"]==seal["receipt"] and bill["job"]==seal["job"] and
            seal["revision"]==cold.SHA and path.name==seal["tag"]+"-"+seal["job"]+".tar.gz" and
            sha(f["logs/cold/plan.json"])==seal["plan"] and sha(f["inputs.sha256"])==seal["source"] and
            all(sha(f["logs/cold/"+r+"/result.json"])==seal["results"][r] and
                read(f,"cold/"+r+"/result")["manifest"]==seal["manifests"][r] for r in TARGET),
            "different parent")
    return read(f,"cold/plan"),tracks


def times(f,n,tag,job):
    nt,mem=stage.cluster.SIZES[n]
    meta=dict(x.split("=",1) for x in f[f"logs/{job}.final"].decode().split() if "=" in x)
    folder=stage.BASE+"/"+tag
    require(meta["JobId"]==job and meta["NodeList"]==stage.NODE and meta["WorkDir"]==folder and
            meta["JobState"]=="COMPLETED" and meta["ExitCode"]=="0:0" and
            meta["ReqB:S:C:T"]=="0:0:*:1" and int(meta["CPUs/Task"])==nt and
            meta["MinMemoryNode"]==f"{mem}G","allocation or exit")
    lines=f[f"logs/path-{job}.out"].decode().splitlines()
    pins=[json.loads(x.split(" ",1)[1]) for x in lines if x.startswith("PHYSICAL_CORES ")]
    verified=[x[9:].replace(" ","-") for x in lines if x.startswith("VERIFIED ")]
    require(lines[-1]=="FINISHED "+job and tuple(verified)==STAGES and len(pins)==len(STAGES) and
            all(x==pins[0] for x in pins),"missing or reordered stage")
    pin=pins[0]
    cpus=pin["cpus"]
    require(pin["task"]==nt==len(cpus)==len(set(cpus))==len(pin["siblings"]) and
            pin["host"].split(".")[0]==stage.NODE and set(cpus)<=set(pin["allowed"]) and
            all(set(map(int,s.split(",")))&set(cpus)=={c} for c,s in zip(cpus,pin["siblings"])),
            "SMT collision")
    ticks={}
    prev=0.
    for key in STAGES:
        t=read(f,job+"-"+key)
        guard=read(f,key+"-guard")
        entry=folder+"/v0.4.0/scripts/"
        require(guard["cpus"]==cpus and guard["counters"]["forbidden"]==0 and
                t["job"]==job and t["node"]==stage.NODE and t["cores"]==nt and t["stage"]==key and
                t["command"]==[entry+"cal14/pin.py",entry+"verified_step/runner.py",*key.split("-")] and
                t["returncode"]==0 and t["start"]>=prev and min(t["elapsed"],t["cpu_s"])>0 and
                0<t["peak_kib"]<mem*2**20 and abs(t["finish"]-t["start"]-t["elapsed"])<.02,
                "stage or timing")
        prev=t["finish"]
        ticks[key]=dict(wall_s=t["elapsed"],peak_gib=t["peak_kib"]/2**20,cpu_s=t["cpu_s"])
    sec=(datetime.fromisoformat(meta["EndTime"])-datetime.fromisoformat(meta["StartTime"])).total_seconds()
    edges=[json.loads(x.split(" ",3)[3]) for x in lines if x.startswith("EDGE_CHECK ")]
    require(all(len(v)==3 and all(0<=x<1e-8 for x in v) for v in edges),"full-chain discrepancy")
    return ticks,edges,sec

def transfer(rec,old):
    row=rec["rows"][0]
    tr=rec["transfer"]
    expected=[e+(row["g"]-old["g"])*s for e,s in zip(old["energy"],old["slope"])]
    err=max(abs(a-b) for a,b in zip(expected,tr["initial_energy"]))
    require(old["M"]==row["M"] and len(expected)==len(tr["initial_energy"]) and
            0<=tr["energy_error"]<1e-8 and 0<=tr["slope_error"]<1e-8 and
            abs(tr["energy_error"]-err)<1e-13,"failed to import the same parent state")


def generations(f,root,rec,role):
    seq=rec["records"] if role=="pair" else rec["rows"]
    for ix in range(1,len(seq)+1):
        gen=f"generation_{ix:08d}"
        path=root+"/checkpoints/"+gen+"/"
        raw=f["logs/"+path+"manifest.json"]
        m=json.loads(raw)
        require(sha(raw)==f[path+"COMPLETE"].decode().strip() and m["identity"]==rec["identity"] and
                m["generation"]==gen and
                (m["history"] if role=="pair" else m["progress"]["rows"])==seq[:ix],
                "generation or history changed")


def trial(f,n,job,name,seal,prior,base,ticks):
    p=read(f,name+"/plan")
    g=runner.G[n]
    idx=listed(f["staged.sha256"])
    cfg=dict(profile=name,parent_plan=seal["plan"],upstream=seal["source"],parents=seal["results"],
             **PROFILES[name])
    caps={k:prior["caps"][k][-1] for k in TARGET}
    expected=dict(prior,name=name,g=g,source=sha(f["inputs.sha256"]),parent="cold",
                  settings=dict(prior["settings"],g=g),caps={k:[v] for k,v in caps.items()},
                  generator=idx["v0.4.0/scripts/cal14/advance.py"],warm_start=cfg,
                  parent_hashes=seal["results"],readout_sha=sha(f["readout.sha256"]),dual_check=n<=8)
    require(p==expected and read(f,name+"/locked")["plan"]==sha(f["logs/"+name+"/plan.json"]),
            "wrong plan or schedule")
    tracks,workers={},[]
    for role in TARGET:
        root=name+"/"+role
        rec=read(f,root+"/result")
        transfer(rec,base[role][-1])
        rows=cold.track(f,role,p,job,parent_manifest=seal["manifests"][role])
        generations(f,root,rec,role)
        if role=="pair":
            for sweep in rec["records"]:
                order=list(range(1,n))
                if sweep["direction"]=="left":
                    order.reverse()
                added=[c["expansion"][s]["added"] for c in sweep["records"][1:-1] for s in ("left","right")]
                require([c["k"] for c in sweep["records"]]==order and
                        all(type(x) is int and 0<=x<=p["extra"] for x in added) and
                        (n!=10 or max(added)==p["extra"]),"cut order or enrichment")
            provider=read(f,root+"/native")
            path=PREFIX if name=="strict" else "candidate/"
            count=0 if name=="strict" else 2*(n-3)*len(rec["records"])
            require(provider["bundle"]==sha(f[path+"bundle.sha256"]) and provider["rect"]==count and
                    (provider["calls"]>0)==bool(count),"unexpected kernel")
        tracks[role]=rows
        t=ticks[name+"-"+role]
        net=sum(r["dmrg_s"] for r in rows)
        meas=sum(r["measure_s"] for r in rows)
        require(0<net+meas<=t["wall_s"]+.01,"inconsistent time attribution")
        workers.append(dict(N=n,job=job,g=g,profile=name,role=role,M=caps[role],sweeps=2*len(rows),
                            **t,utilization=t["cpu_s"]/t["wall_s"]/prior["pair_threads"],
                            sweep_s=net,measure_s=meas,other_s=t["wall_s"]-net-meas,
                            first_s=rows[0]["dmrg_s"],later_s=net-rows[0]["dmrg_s"],
                            last_drift=rows[-1]["drift"],action=rows[-1]["action"]))
    check,ok=assemble(tracks,caps)
    result=read(f,name+"/report")
    obs=cold.point(tracks)
    prev=cold.point({r:s[:-1] for r,s in tracks.items()})
    keys=[name+"/plan.json"]+[name+"/"+r+"/result.json" for r in TARGET]
    require(result["inputs"]=={k:sha(f["logs/"+k]) for k in keys} and result["source"]==p["source"] and
            result["jobs"]=={r:job for r in TARGET} and result["N"]==n and
            result["rows"]==[tracks[r][-1] for r in TARGET] and result["checks"]==check and
            result["eligible"]==ok and result["point"]==obs and result["same"]["point"]==prev and
            result["spectral"]==(abs(obs["R"])<=MATCH) and
            ok==all(v[-1]["action"]=="finish" for v in tracks.values()),"point or decision changed")
    level=dict(N=n,job=job,g=g,profile=name,eligible=ok,**cold.flatten(obs),
               last_R=obs["R"]-prev["R"],last_Delta_S=obs["Delta_S"]-prev["Delta_S"])
    return tracks,workers,level


def compare(a,b):
    ta,wa,la=a
    tb,wb,lb=b
    require(all(la[k]==lb[k] for k in ("g","N","job")) and la["profile"]=="strict" and
            lb["profile"]=="graduated" and len(wa)==len(wb)==len(TARGET),"unpaired comparison")
    n=la["N"]
    diffs=[]
    for r,x,y in zip(TARGET,wa,wb):
        require(all(w["role"]==r and w["N"]==n and w["g"]==la["g"] and w["job"]==la["job"]
                    for w in (x,y)) and x["M"]==y["M"],"crossed workers")
        delta={k:max(abs(c-d) for c,d in zip(ta[r][-1][k],tb[r][-1][k])) for k in LIMITS}
        diffs.append(dict(N=n,job=la["job"],role=r,**delta,
                          strict_s=x["wall_s"],graduated_s=y["wall_s"],saving=1-y["wall_s"]/x["wall_s"],
                          strict_gib=x["peak_gib"],graduated_gib=y["peak_gib"],
                          peak_ratio=y["peak_gib"]/x["peak_gib"],
                          physics=all(delta[k]<=v for k,v in LIMITS.items())))
    valid=la["eligible"] and lb["eligible"] and all(d["physics"] and d["peak_ratio"]<=1.05 for d in diffs)
    out=dict(N=n,job=la["job"],g=la["g"],physics_and_memory=valid,
             all_faster=all(d["saving"]>0 for d in diffs))
    for field in ("wall_s","sweep_s","first_s","later_s","measure_s","other_s","cpu_s","peak_gib"):
        op=max if field=="peak_gib" else sum
        x,y=[op(w[field] for w in rows) for rows in (wa,wb)]
        out.update({"strict_"+field:x,"graduated_"+field:y,"saving_"+field:1-y/x})
    for k in ("F","R","Delta_S"):
        out["change_"+k]=lb[k]-la[k]
    out["recommended"]=(valid and out["all_faster"] and out["graduated_wall_s"]<=.90*out["strict_wall_s"]
                        if n==10 else None)
    return diffs,out


def tables(sizes=(6,8,10)):
    require(tuple(sizes)==tuple(RUNS)[:len(sizes)] and sizes,"check sizes in order")
    result=dict(jobs=[],workers=[],levels=[],differences=[],summary=[])
    for n in sizes:
        tag,job=RUNS[n].split("-")
        raw=(OUT/(RUNS[n]+".tar.gz")).read_bytes()
        f=unpack(raw)
        seal=inputs(f,n,tag,job)
        prior,base=parent(seal,n)
        ticks,edges,sec=times(f,n,tag,job)
        pair=[trial(f,n,job,k,seal,prior,base,ticks) for k in PROFILES]
        for tracks,workers,level in pair:
            result["levels"].append(level)
            result["workers"].extend(workers)
        diffs,out=compare(*pair)
        require(len(edges)==(sum(len(t["pair"]) for t,_,_ in pair) if n<=8 else 0),"dual check count")
        result["differences"].extend(diffs)
        result["summary"].append(out)
        nt,mem=stage.cluster.SIZES[n]
        result["jobs"].append(dict(N=n,job=job,node=stage.NODE,physical_cores=nt,requested_gib=mem,
                                   parent=seal["job"],receipt=sha(raw),revision=REV,allocation_s=sec,
                                   allocated_core_h=sec*nt/3600,plan_s=ticks["both-plan"]["wall_s"],
                                   assemble_s=ticks["both-measure"]["wall_s"],
                                   max_edge_err=max((x for v in edges for x in v),default=None)))
    if len(sizes)==3:
        result["summary"][-1]["recommended"] &= all(v["physics_and_memory"] for v in result["summary"])
    return result


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write",action="store_true")
    args=ap.parse_args()
    data=tables()
    for k,rows in data.items():
        cold.write_table(OUT/(k+".csv"),rows,args.write)
    print(data["summary"][-1])
