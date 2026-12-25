"""Rebuild the matched-wall and peak table from the Git archive and raw receipts."""
from collections import Counter
import csv
import argparse
from datetime import datetime
import io
import json
import math
from pathlib import Path
import re
import sys
import tarfile

sys.path.insert(0,str(Path(__file__).resolve().parent))
from audit import compare, distance, need
import bridge
import cluster
import edge as boundary
from cluster import hashdata as sha
OBS=("energy","slope","L2")
SCHEDULE={6:(128,256,256,4),8:(480,1600,1800,8),10:(1280,1600,1800,16)}
G=1.050370622536859

BASE=cluster.ROOT/"v0.4.0/results_cluster/env_path"
PREFIX="v0.4.0/speed/extension/"
CAMPAIGN=("build01-44751","a1-44755","a2-44756","a3-44757","e1-44758")


def unpack(data):
    files={}
    with tarfile.open(fileobj=io.BytesIO(data)) as tar:
        for item in tar:
            if item.isdir():
                continue
            need(item.isfile() and item.name not in files, "duplicate member")
            files[item.name]=tar.extractfile(item).read()
    return files


def listed(data):
    rows={}
    for line in data.decode().splitlines():
        h,k=line.split("  ",1)
        need(re.fullmatch("[a-f0-9]{64}",h) and k not in rows,"bad digest list")
        rows[k]=h
    return rows


def open_trial(file,*,extra=(),solver=None,expected_node="example-node-384-0"):
    """Validate the immutable allocation, source and runtime before reading any physics."""
    f=unpack(file.read_bytes())
    need(listed(f["receipts.sha256"])=={k:sha(v) for k,v in f.items() if k!="receipts.sha256"},
         "changed receipt")
    info=json.loads(f["revision.json"])
    job=f["job"].decode().strip()
    n=info["N"]
    synthetic=info.get("edge",False)
    transfer=info.get("transfer",False)
    need(transfer==(solver is not None) and not (transfer and synthetic),"wrong trial family")
    if synthetic:
        need(n==6 and info["order"]=="ab","unexpected boundary fixture")
    meta=dict(k.split("=",1) for k in f[f"logs/{job}.final"].decode().split() if "=" in k)
    cores,mem=cluster.SIZES[n] if n else (1,2)
    need(meta["JobId"]==job and meta["JobState"]=="COMPLETED" and meta["ExitCode"]=="0:0"
         and meta["NodeList"]==(expected_node if n else "example-node-384-3")
         and (not n or info.get("node","example-node-384-0")==expected_node)
         and meta["CPUs/Task"]==str(cores) and meta["ReqB:S:C:T"]=="0:0:*:1"
         and meta["MinMemoryNode"]==f"{mem}G","allocation or exit")
    elapsed=(datetime.fromisoformat(meta["EndTime"])-datetime.fromisoformat(meta["StartTime"])).total_seconds()
    archive,index,tree=cluster.snapshot(info["sha"],n,synthetic,extra)
    index["revision.json"]=sha(f["revision.json"])
    need(index==listed(f["staged.sha256"]) and sha(archive)==info["archive"] and tree==info["tree"],
         "Git source mismatch")
    need(b"x86_64" in f["logs/cpu"] and b"not found" not in f["logs/links"]
         and b"undefined symbol" not in f["logs/links"],"incompatible native library")
    bill=dict(job=job,tag=info["tag"],kind="boundaries" if synthetic else "DMRG" if n else "build",
              N=n if not synthetic and n else None,node=meta["NodeList"],threads=cores,
              memory_gib=mem,slurm_s=elapsed,physical_core_h=cores*elapsed/3600,
              sha=info["sha"],tree=tree,receipt=sha(file.read_bytes()))
    if not n:
        native=listed(f["build.sha256"])
        need(f["inputs.sha256"]==f["staged.sha256"]+f["build.sha256"]
             and native[cluster.HERE+"walk.cpp"]==index[cluster.HERE+"walk.cpp"]
             and b"-march=x86-64" in f[f"logs/build-{job}.out"],"unexpected build")
        return bill,f,info,{},archive
    stock={k[len(PREFIX):]:v for k,v in unpack(archive).items() if k.startswith(PREFIX)}
    candidate=bridge.derive(stock)
    need({"candidate/"+k:sha(v) for k,v in candidate.items()}==listed(f["candidate.sha256"])
         and f["candidate/bundle.sha256"]==candidate["bundle.sha256"],"candidate mismatch")
    inventory=f["staged.sha256"]+f["native.sha256"]+f["candidate.sha256"]
    need(f["inputs.sha256"]==inventory+(f["parent.sha256"] if transfer else b""),"input list")
    inputs=listed(f["inputs.sha256"])
    need(sha(f["qa/n6/cache.sha256"])==inputs["qa/n6/cache.sha256"]
         and listed(f["qa/n6/cache.sha256"]).items()<=inputs.items()
         and inputs["walk.so"]==info["library"],"native mismatch")
    log=f[f"logs/path-{job}.out"].decode().splitlines()
    need(log[-1]=="FINISHED "+job and log[-2].startswith(f"PASS {n} "),"unfinished trial")
    pin,=[json.loads(s[15:]) for s in log if s.startswith("PHYSICAL_CORES ")]
    need(cores==pin["task"]==len(set(pin["cpus"]))==len(set(pin["siblings"]))
         and all(len(set(map(int,x.split(","))) & set(pin["cpus"]))==1 for x in pin["siblings"]),
         "shared physical cores")
    providers=[json.loads(s.split(" ",1)[1]) for s in log if s.startswith("PAIR_EXTENSION ")]
    modes=["a","b"] if synthetic else ([] if transfer else ["parent"])+[
        c+str(i+1) for i,c in enumerate(info["order"])]
    need(len(modes)==len(providers),"missing worker")
    for mode,provider in zip(modes,providers):
        prefix="logs/"+mode+"/"
        def read(name):
            return json.loads(f[prefix+name+".json"])
        guard=read("guard")
        native=mode.startswith(("b","z"))
        source="candidate/" if native else PREFIX
        expected=listed(f[source+"bundle.sha256"])
        modules=guard["modules"]
        need(guard["counters"]["forbidden"]==0 and guard["cpus"]==pin["cpus"]
             and modules.items()<=inputs.items() and all(source+k in modules for k in expected if k.endswith(".py"))
             and all("v0.4.0/spin_dmrg/"+k+".py" in modules for k in ("channels","checkpoint","davidson"))
             and provider["bundle"]==inputs[source+"bundle.sha256"]
             and provider["solver_sha256"]==inputs[solver or cluster.HERE+"trial.py"]
             and provider["channels_sha256"]==inputs["v0.4.0/spin_dmrg/channels.py"]
             and provider["overrides"]=={k.split("/")[-1]:h for k,h in expected.items() if k.startswith("overlay/")}
             and provider["coupling_mib"]==96,"loaded provider or solver")
        if synthetic:
            need(cluster.HERE+"edge.py" in modules and not any(guard["counters"].values()),
                 "unexpected solver activity")
    return bill,f,info,dict(zip(modes,providers)),archive


def verify(file):
    bill,f,info,providers,_=open_trial(file)
    n,job=info["N"],bill["job"]
    if not n:
        return bill,listed(f["build.sha256"])
    synthetic=info.get("edge",False)
    parent=None
    ref=None
    outputs=[]
    matched=[]
    for mode,provider in providers.items():
        prefix="logs/"+mode+"/"
        def read(name):
            return json.loads(f[prefix+name+".json"])
        native=mode.startswith("b")
        if synthetic:
            outputs.append(read("edge"))
            continue
        cfg,cost,r=map(read,("config","cost","result"))
        need(cfg["mode"]==r["mode"]==mode and cfg["job"]==job and cfg["inputs"]==sha(f["inputs.sha256"])
             and cfg["bundle"]==provider["bundle"] and cfg["budget"]==96
             and cfg["N"]==n and cfg["g"]==G and cfg["source"]==info["sha"] and cfg["space"]==32
             and cfg["tol"]==1.e-9 and cfg["seed"]==1200702+10000*n and cfg.get("parent")==parent
             and (cfg["init"],cfg["extra"],cfg["cap"],cfg["threads"])==SCHEDULE[n],"changed trial settings")
        hist=[]
        digests=[]
        totals=Counter()
        need(len(r["steps"])==len(r["edges"])==2,"missing measurements")
        for gen,(step,edge) in enumerate(zip(r["steps"],r["edges"]),1):
            key=f"generation_{gen:08d}"
            doc=read(key)
            complete=f[f"states/{mode}/checkpoints/{key}/COMPLETE"].decode().strip()
            need(sha(f[prefix+key+".json"])==complete and doc["generation"]==key and doc["identity"]==cfg
                 and doc["history"][:-1]==hist and len(doc["history"])==gen,"changed generation")
            hist=doc["history"]
            digests.append(doc["sha256"])
            shot=hist[-1]
            cuts=shot["records"]
            need(shot["direction"]==("right" if gen==1 else "left") and
                 [c["k"] for c in cuts]==list(range(1,n))[::1 if gen==1 else -1] and
                 shot["cap"]==cfg["cap"] and all(c["method"]=="block2-olsen" and len(c["residual"])==2
                 and all(0<=z<=1.e-9 for z in c["residual"]) and 0<=c["gram"]<=1.e-9
                 and len(c["aux"])==2 and c["aux"][0]<c["aux"][1] for c in cuts),"local solve")
            reconstruction=distance(shot["aux"],[e+8*l for e,l in zip(edge["energy"],edge["L2"])])
            need(len(edge["energy"])==len(edge["L2"])==2 and edge["energy"][0]<edge["energy"][1]
                 and reconstruction==edge["reconstruction"]<1.e-8,"root identity")
            need(all(abs(step[k]-sum(c[k] for c in cuts))<1.e-9 for k in ("env","setup","solve"))
                 and all(math.isfinite(x) and x>=0 for x in step.values())
                 and step["pre_calls"]==n-3 and step["rect_calls"]==2*(n-3)
                 and step["aux_calls"]==2*(n-1) and step["physical_calls"]==n-2
                 and step.get("native_rect",0)==(2*(n-3) if native else 0)
                 and step["tiles"]==sum(step[g+"_tiles"] for g in ("aux","physical","rect")),
                 "profile mismatch")
            totals.update(step)
        if mode=="parent":
            parent=complete
            origin=r["measured"]
        else:
            need(all(r["drift"][k]==distance(origin[k],r["measured"][k]) for k in OBS),"drift mismatch")
        need(all(distance(edge[k],r["measured"][k])<1.e-9 for k in ("energy","L2")),"readout")
        if n<=8:
            need(max(distance(r["measured"][k],r["direct"][k]) for k in OBS)<1.e-8,"whole-chain cross-check")
        if mode!="parent" and ref is None:
            ref=(r,hist)
            reference_state=digests
        delta=compare(ref,(r,hist)) if ref else {}
        if ref:
            matched.append((r,hist))
            if len(matched)%2==0:
                compare(*matched[-2:])
        row=summary(n,mode,cost,totals,r,hist,delta,digests==reference_state if ref else None,bill)
        row.update(parent_manifest=cfg.get("parent"),state1=digests[0],state2=digests[1],
                   whole_chain_error=max(distance(r["measured"][k],r["direct"][k]) for k in OBS)
                   if n<=8 else None)
        outputs.append(row)
    if synthetic:
        boundary.check(*outputs)
        return bill,[]
    return bill,outputs


def summary(n,mode,cost,t,r,hist,delta,states_equal,bill):
    cuts=[c for shot in hist for c in shot["records"]]
    init=r["initial"]
    measured=r["measured"]
    growth=sum(t[key+"_s"] for key in ("aux","rect","physical"))
    outside=growth-t["flush_s"]-t["large_s"]
    need(outside>=0 and 0<t["sweep_s"]<cost["wall_s"]<=bill["slurm_s"]+1 and cost["cpu_s"]>0
         and 0<r["peak_kib"]<=r["final_kib"]<=bill["memory_gib"]*1024**2,"bad duration or peak")
    stats=dict(job=bill["job"],N=n,mode=mode,threads=bill["threads"],M=hist[-1]["cap"],
               wall_s=cost["wall_s"],cpu_s=cost["cpu_s"],cpu_h=cost["cpu_s"]/3600,
               wall_cores=cost["cpu_s"]/cost["wall_s"],peak_mib=r["final_kib"]/1024,
               sweep_peak_mib=r["peak_kib"]/1024,restore_s=init.get("restore_s",0.),
               init_s=init["init_s"],init_aux_s=init.get("aux_s",0.),
               init_physical_s=init.get("physical_s",0.),
               forward_s=hist[0]["elapsed"],backward_s=hist[1]["elapsed"],
               sweep_s=t["sweep_s"],sweep_cpu_s=t["sweep_cpu"],sweep_cores=t["sweep_cpu"]/t["sweep_s"],
               env_s=t["env"],setup_s=t["setup"],solve_s=t["solve"],save_s=t["save_s"],
               edge_s=t["edge_s"],readout_s=r["finish"]["readout_s"],
               reload_s=r["finish"]["reload_s"],whole_chain_s=r["finish"].get("check_s",0.),
               growth_s=growth,outside_queue_s=outside)
    for name in ("pre","rect","image","preselect","aux","physical","flush","large","solver","truncate"):
        stats[name+"_s"]=t[name+"_s"]
        stats[name+"_cores"]=t[name+"_cpu"]/t[name+"_s"] if t[name+"_s"] else None
    for key in ("rect","aux","physical"):
        stats[key+"_flush_s"]=t[key+"_flush_s"]
        stats[key+"_tiles"]=t[key+"_tiles"]
    for key in ("tiles","batches","large","native_calls","native_blocks","native_misses","native_spill_hits"):
        stats[key]=t[key]
    stats.update(actions=sum(c["napply"] for c in cuts),max_local=max(max(c["residual"]) for c in cuts),
                 max_gram=max(c["gram"] for c in cuts),max_loss=max(max(c.get("loss",[0.])) for c in cuts),
                 max_reconstruction=max(p["reconstruction"] for p in r["edges"]),
                 same_states=states_equal,max_difference=max(delta.values()) if delta else None)
    for k in OBS:
        stats.update({k+"0":measured[k][0],k+"1":measured[k][1],
                      "drift_"+k:r["drift"].get(k),"difference_"+k:delta.get(k)})
    stats["gap"]=measured["energy"][1]-measured["energy"][0]
    return stats


def assemble(paths):
    bills=[]
    profiles=[]
    native=None
    sources=set()
    engines=set()
    for path in paths:
        bill,data=verify(path)
        bills.append(bill)
        if isinstance(data,dict):
            need(native is None,"unexpected extra build")
            native=data
            continue
        need(native is not None,"include compiled library receipt first")
        f=unpack(path.read_bytes())
        manifest=listed(f["inputs.sha256"])
        need(native.items()<=manifest.items(),"not the measured build")
        engines.add(tuple(manifest[k] for k in (cluster.HERE+"bridge.py",PREFIX+"bundle.sha256",
                         "candidate/bundle.sha256","qa/n6/cache.sha256","v0.4.0/tools/env_batch/benchmark.py")))
        if bill["kind"]=="DMRG":
            sources.add(bill["sha"])
        profiles.extend(data)
    need(len(sources)==1,"different measurement sources")
    need(len(engines)==1,"boundary and measurement dispatchers differ")
    return bills,profiles


def decision(profiles):
    # The promotion gate was fixed in PLAN.md before submitting the work.
    last=[p for p in profiles if p["N"]==10 and p["mode"]!="parent"]
    need([p["mode"] for p in last]==["a1","b2","b3","a4"] and
         len({p["job"] for p in last})==1,"need one matched ABBA run")
    pairs=[(last[0],last[1]),(last[3],last[2])]
    ratios={}
    for k in ("sweep_s","wall_s","peak_mib"):
        ratios[k]=[b[k]/a[k] for a,b in pairs]
    total=sum(b["wall_s"] for a,b in pairs)/sum(a["wall_s"] for a,b in pairs)
    passed=max(ratios["sweep_s"]+ratios["wall_s"])<1 and total<=.97 and max(ratios["peak_mib"])<=1.05
    return dict(recommend_new_trial=passed,ratios=ratios,combined_wall_ratio=total)


def emit(table):
    out=io.StringIO()
    writer=csv.DictWriter(out,list(table[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(table)
    return out.getvalue().encode("utf-8")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true",help="write tables once in a new archive")
    parser.add_argument("--receipts",nargs="+",type=Path,help="verify a new build followed by measurements")
    args=parser.parse_args()
    if args.receipts:
        need(not args.write,"separate new receipts from the archived campaign")
        bills,profiles=assemble(args.receipts)
        print(emit(bills).decode(),end="")
        print(emit(profiles).decode(),end="")
        if [p["mode"] for p in profiles if p["N"]==10]==["parent","a1","b2","b3","a4"]:
            print(json.dumps(decision(profiles),indent=2))
        return
    bills,profiles=assemble([BASE/(tag+".tar.gz") for tag in CAMPAIGN])
    need([p["kind"] for p in bills]==["build","DMRG","DMRG","DMRG","boundaries"],
         "missing or unexpected job")
    need([p["N"] for p in profiles if p["mode"]=="parent"]==[6,8,10],"missing staged evidence")
    for filename,table in (("jobs.csv",bills),("workers.csv",profiles)):
        raw=emit(table)
        path=BASE/filename
        if args.write:
            with path.open("xb") as fp:
                fp.write(raw)
        need(path.read_bytes()==raw,"archived table differs: "+filename)
        print(filename,len(table),sha(raw))
    print(json.dumps(decision(profiles),indent=2))


if __name__=="__main__":
    main()
