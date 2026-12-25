"""Re-read immutable public transfer jobs without importing numerical packages."""
import argparse
from datetime import datetime
import json
import math
from pathlib import Path
import re
import subprocess
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
import anchor
from anchor import need,sha
from compare import OBS,TOL,compare,distance,first_tolerance,physical,verify
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"env_path"))
from report import BASE as PRIOR,cluster,emit,listed,open_trial,unpack,verify as verify_path

BASE=cluster.ROOT/"v0.4.0/results_cluster/pair_transfer"
EXCLUDED="t6a-44762"
RUNS=("t6b-44763","t8a-44765","t10a-44767")


def parent_files(f,spec):
    d=f"parent/checkpoints/generation_{spec['generation']:08d}/"
    need(f[d+"COMPLETE"]==spec["manifest"].encode(),"parent incomplete")
    return {"logs/parent.json":spec["manifest"],"logs/anchor.json":sha(f["logs/anchor.json"]),
            d+"COMPLETE":sha(f[d+"COMPLETE"]),d+"manifest.json":spec["manifest"],d+"state.npz":spec["tensor"]}


def allocation(bill,f,accepted,base=anchor.BASE,node="example-node-384-0"):
    meta=dict(k.split("=",1) for k in f["logs/"+bill["job"]+".final"].decode().split() if "=" in k)
    nt=bill["threads"]
    need(meta["JobId"]==bill["job"] and meta["JobState"]=="COMPLETED" and meta["ExitCode"]=="0:0"
         and meta["WorkDir"]==base+"/"+bill["tag"] and meta["CPUs/Task"]==str(nt)
         and meta["NodeList"]==node,
         "unexpected job")
    billed=int(re.search(r"(?:^|,)billing=([0-9]+)",meta["AllocTRES"])[1])
    bill.update(accepted=accepted,start=meta["StartTime"],end=meta["EndTime"],
                slurm_billing_units=billed,slurm_unit_hours=billed*bill["slurm_s"]/3600)
    return bill


def excluded():
    # Never route an improperly formatted inventory to the performance results.
    raw=(BASE/(EXCLUDED+".tar.gz")).read_bytes()
    need(sha(raw)=="3b8cfa412c4a5b7073fb253069038dc0df5347469c2e42a388ef928045b23216","changed exclusion")
    f=unpack(raw)
    info=json.loads(f["revision.json"])
    meta=dict(k.split("=",1) for k in f["logs/44762.final"].decode().split() if "=" in k)
    elapsed=(datetime.fromisoformat(meta["EndTime"])-datetime.fromisoformat(meta["StartTime"])).total_seconds()
    need(b"WARNING: 5 lines are improperly formatted" in f["logs/path-44762.out"],"missing failure evidence")
    spec=json.loads(f["logs/anchor.json"])
    bad=f["parent.sha256"].decode().splitlines()
    need(len(bad)==5 and {k:h for line in bad for h,k in [line.split(" ",1)]}==parent_files(f,spec),
         "changed malformed lines")
    bill=dict(job="44762",tag="t6a",kind="DMRG",N=6,node=meta["NodeList"],threads=4,memory_gib=12,
              slurm_s=elapsed,physical_core_h=4*elapsed/3600,sha=info["sha"],tree=info["tree"],receipt=sha(raw))
    return allocation(bill,f,False)


def inspect(file,*,tolerances=False,policy=None,combined=False):
    support=policy is not None
    need(sum(map(bool,(tolerances,support,combined)))<=1,"ambiguous trial family")
    variable=tolerances or support or combined
    n=json.loads(unpack(file.read_bytes())["revision.json"])["N"]
    extra=anchor.files(n)
    base,order=anchor.BASE,"abba" if n==10 else "ab"
    if tolerances:
        extra.append(anchor.HERE+"TOLERANCE.md")
        base,order=base.replace("pair-transfer","pair-tolerance"),"axyyxa" if n==10 else "axy"
    if support:
        base=anchor.SUPPORT_BASE
        order,proof=anchor.support_inputs(n,policy)
        extra.extend(proof)
    node=anchor.NODES[policy] if support else "example-node-384-0"
    if combined:
        base,node=anchor.COMBINED_BASE,anchor.COMBINED_NODE
        order,proof=anchor.combined_inputs(n)
        extra.extend(proof)
    bill,f,info,providers,source=open_trial(file,extra=extra,solver=anchor.HERE+"transfer.py",
                                             expected_node=node)
    job=bill["job"]
    allocation(bill,f,True,base,node)
    log=f[f"logs/path-{job}.out"]
    need(info["order"]==order and b"WARNING:" not in log,"bad run order or warning")
    spec=anchor.validate(n,unpack(source),f["logs/parent.json"])
    need(spec==json.loads(f["logs/anchor.json"]) and listed(f["parent.sha256"])==parent_files(f,spec),
         "changed parent or input manifest")
    _,native=verify_path(PRIOR/"build01-44751.tar.gz")
    need(native.items()<=listed(f["inputs.sha256"]).items() and info["library"]==anchor.LIB,"wrong native build")
    _,g,init,extra,cap,nt,_,_,_=anchor.TASKS[n]
    workers=[]
    rounds=[]
    evidence=[]
    for mode,provider in providers.items():
        prefix="logs/"+mode+"/"
        def read(key):
            return json.loads(f[prefix+key+".json"])
        guard=read("guard")
        modules=guard["modules"]
        need(all(k in modules for k in (anchor.HERE+"transfer.py",anchor.HERE+"compare.py",
             anchor.HERE+"anchor.py",cluster.HERE+"bridge.py",cluster.HERE+"trial.py",
             "v0.4.0/scripts/calibration_speed/boundary.py","v0.4.0/scripts/fastg/move.py",
             "v0.4.0/scripts/cal14/solve14.py")),"unexpected transfer modules")
        if support:
            need((anchor.HERE+"pair_support.py" in modules)==anchor.restricted(mode,0),
                 "unexpected support policy")
        cfg=read("config")
        result=read("result")
        cost=read("cost")
        need(cfg==result["identity"]==dict(N=n,g=g,role="pair",threads=nt,cap=cap,
             seed=1200702+10000*n,init=init,extra=extra,penalty=8.,tol=TOL,space=32,mode=mode,budget=96,
             parent=spec["manifest"],source=info["sha"],inputs=sha(f["inputs.sha256"]),
             bundle=provider["bundle"],job=job,
             **({"first_tol":first_tolerance(mode)} if first_tolerance(mode)!=TOL else {})),
             "wrong parent, source or solver settings")
        hist=[]
        digests=[]
        for ix,row in enumerate(result["rows"],1):
            need(row==read(f"round-{ix}") and row["M"]==cap,"edited round")
            for gen in (2*ix-1,2*ix):
                key=f"generation_{gen:08d}"
                doc=read(key)
                complete=f[f"states/{mode}/checkpoints/{key}/COMPLETE"].decode()
                need(sha(f[prefix+key+".json"])==complete and doc["generation"]==key
                     and doc["identity"]==cfg and doc["schema"]=="spin-dmrg-v0.4.0/1"
                     and doc["rev"]==bool(gen%2) and len(doc["history"])==gen and doc["history"][:-1]==hist
                     and re.fullmatch("[0-9a-f]{64}",doc["sha256"]),"changed checkpoint")
                digests.append(doc["sha256"])
                hist=doc["history"]
            rounds.append(round_record(job,cfg,row,hist[-2:],digests[-2:]))
        need({k for k in f if k.startswith(prefix+"generation_")}==
             {prefix+f"generation_{j:08d}.json" for j in range(1,len(hist)+1)}
             and {k for k in f if k.startswith(prefix+"round-")}==
             {prefix+f"round-{j}.json" for j in range(1,len(hist)//2+1)},
             "unaccounted rounds or checkpoints")
        verify(result,hist,spec,mode.startswith(("b","z")))
        evidence.append((result,hist))
        if support:
            from pair_support import verify_support
            for pos,one in enumerate(hist):
                verify_support(one,anchor.restricted(mode,pos))
                if policy=="e":
                    from compare import verify_limit
                    verify_limit(one,mode,pos,cfg["extra"])
        if not variable and len(evidence)%2==0:
            compare(*evidence[-2:])
        diffs=(physical if variable else compare)(evidence[0],evidence[-1])
        if len(evidence)==1:
            first=digests
        worker=measurements(bill,cfg,cost,result,hist,diffs,digests==first,spec)
        if variable:
            for prefix,steps in (("first",hist[:2]),("strict",hist[2:])):
                cuts=[c for h in steps for c in h["records"]]
                worker.update({prefix+"_solve_s":sum(c["solve"] for c in cuts),
                               prefix+"_actions":sum(c["napply"] for c in cuts),
                               prefix+"_max_residual":max(max(c["residual"]) for c in cuts)})
                if support or combined:
                    worker[prefix+"_max_added"]=max(c["expansion"][side]["added"]
                        for c in cuts if c["expansion"] for side in ("left","right"))
                    worker[prefix+"_max_local_size"]=max(c["size"] for c in cuts)
                    worker[prefix+"_env_s"]=sum(c["env"] for c in cuts)
                    worker[prefix+"_sweep_s"]=sum(h["elapsed"] for h in steps)
                    worker[prefix+"_max_rebuilt"]=max(max(c["expansion"].get(
                        "loss_rebuilt",[0.])) for c in cuts)
            worker["first_tol"]=first_tolerance(mode)
        workers.append(worker)
    need(sum(w["wall_s"] for w in workers)<=bill["slurm_s"]+1,"bad Slurm time envelope")
    return bill,workers,rounds


def round_record(job,cfg,row,hist,digests):
    output=dict(job=job,N=cfg["N"],g=cfg["g"],M=cfg["cap"],mode=cfg["mode"],
                sweeps=row["sweeps"],stable=row["stable"],action=row["action"],labels=row["labels"],
                reconstruction=row["reconstruction"],right_s=hist[0]["elapsed"],left_s=hist[1]["elapsed"],
                tiles=row["tiles"],batches=row["batches"],large=row["large"],native_rect=row["native_rect"])
    for name in OBS:
        output.update({name+"0":row[name][0],name+"1":row[name][1],"drift_"+name:row["changes"].get(name)})
    output.update(gap=row["energy"][1]-row["energy"][0],right_tensor=digests[0],left_tensor=digests[1])
    return output


def measurements(bill,cfg,cost,result,hist,diffs,same,spec):
    times=result["times"]
    wall,cpu=cost["wall_s"],cost["cpu_s"]
    cuts=[c for h in hist for c in h["records"]]
    n=cfg["N"]
    need(all(h["elapsed"]>0 and sum(c[k] for c in h["records"] for k in ("env","setup","solve"))
             <=h["elapsed"] for h in hist) and
         all(c["env"]>=0 and c["setup"]>=0 and c["solve"]>0 and
             min(c["size"],c["napply"],c["npaths"],c["iterations"])>0 for c in cuts),
         "invalid component timing or work count")
    need(all(math.isfinite(x) and x>=0 for x in times.values()) and
         0<times["sweeps"]<=sum(times.values())<=wall and math.isfinite(wall) and 0<cpu<=wall*cfg["threads"]*1.03
         and sum(h["elapsed"] for h in hist)<=times["sweeps"] and
         max(h["peak_kib"] for h in hist)<=result["peak_kib"]<=bill["memory_gib"]*1024**2,"cost mismatch")
    row=dict(job=bill["job"],N=n,parent_job=spec["job"],parent_g=spec["old"]["g"],g=cfg["g"],
             parent_manifest=spec["manifest"],mode=cfg["mode"],threads=cfg["threads"],M=cfg["cap"],
             sweeps=len(hist),wall_s=wall,cpu_s=cpu,cpu_h=cpu/3600,avg_cores=cpu/wall,
             peak_mib=result["peak_kib"]/1024,sweep_s=times["sweeps"],env_s=sum(c["env"] for c in cuts),
             setup_s=sum(c["setup"] for c in cuts),solve_s=sum(c["solve"] for c in cuts),
             actions=sum(c["napply"] for c in cuts),max_local=max(max(c["residual"]) for c in cuts),
             max_gram=max(c["gram"] for c in cuts),max_loss=max(max(c.get("loss",[0.])) for c in cuts),
             max_reconstruction=max(x["reconstruction"] for x in result["rows"]),
             transfer_method=result["transfer"]["method"],max_transfer=max(result["errors"].values()),
             same_states=same,max_difference=max(diffs.values()),direct_error=None)
    if n<=8:
        row["direct_error"]=max(distance(result["direct"][k],result["rows"][-1][k]) for k in OBS)
    for key in ("restore","rebuild","transfer","save","readout","reload","direct"):
        row[key+"_s"]=times.get(key,0.)
    return row


def decision(workers):
    need([w["mode"] for w in workers]==["a1","b2","b3","a4"] and
         all(w["N"]==10 and w["sweeps"]>=4 for w in workers) and
         len({(w["parent_manifest"],w["sweeps"],w["M"],w["job"],w["g"],w["threads"]) for w in workers})==1,
         "need same-parent and same-sweep N10 ABBA")
    pairs=[(workers[0],workers[1]),(workers[3],workers[2])]
    ratios={k:[b[k]/a[k] for a,b in pairs] for k in ("wall_s","sweep_s","peak_mib")}
    total=sum(b["wall_s"] for a,b in pairs)/sum(a["wall_s"] for a,b in pairs)
    ok=max(ratios["wall_s"]+ratios["sweep_s"])<1 and total<=.97 and max(ratios["peak_mib"])<=1.05
    return dict(recommend_isolated_point=ok,ratios=ratios,combined_wall_ratio=total)


def cold_check(commit,rows):
    """Existing public DMRG at the target g. Used only after the stopping decision."""
    def get(name):
        data=subprocess.check_output(["git","-C",str(cluster.ROOT),"show",
                                      commit+":v0.4.0/results_cluster/calibration_n10/dmrg/hi/"+name])
        return json.loads(data)
    cold=get("pair.json")
    cfg=get("pair/input.json")
    need(cold["job"]==cold["target_job"]=="44300" and cold["point"]=="hi"
         and cold["role"]=="pair" and cold["N"]==cfg["N"]==10 and cold["passed"]
         and cfg["cap"]==3000 and cfg["penalty"]==8. and cold["generation"]==cfg["sweeps"]==6
         and cfg["source"]==cold["source"] and cold["g"]==cfg["g"]==.9441,
         "wrong independent cold DMRG")
    out=[]
    for row in rows:
        if row["N"]!=10 or not row["stable"]:
            continue
        need(row["g"]==cold["g"] and row["M"]==cfg["cap"],"cold comparison setup")
        result=dict(mode=row["mode"],job=row["job"],cold_job=cold["job"],g=row["g"],M=row["M"])
        for k in OBS:
            for i,value in enumerate(cold["angular" if k=="L2" else k]):
                result["cold_"+k+str(i)]=value
                result["warm_minus_cold_"+k+str(i)]=row[k+str(i)]-value
        out.append(result)
    need(len(out)==4,"missing post-run DMRG comparison")
    return out


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    action=parser.add_mutually_exclusive_group()
    action.add_argument("--write",action="store_true")
    action.add_argument("--receipt",type=Path,help="verify a single new receipt without changing any files")
    args=parser.parse_args()
    if args.receipt:
        for rows in inspect(args.receipt):
            print(emit([rows] if isinstance(rows,dict) else rows).decode(),end="")
        return
    jobs=[excluded()]
    workers=[]
    rounds=[]
    for name in RUNS:
        bill,w,r=inspect(BASE/(name+".tar.gz"))
        jobs.append(bill)
        workers.extend(w)
        rounds.extend(r)
    need([j["N"] for j in jobs[1:]]==[6,8,10] and len({j["sha"] for j in jobs[1:]})==1
         and all(a["end"]<=b["start"] for a,b in zip(jobs,jobs[1:])),"mixed or overlapping campaign")
    verdict=decision(w)
    independent=cold_check(jobs[-1]["sha"],rounds)
    for name,table in (("jobs",jobs),("workers",workers),("rounds",rounds),("independent",independent)):
        path=BASE/(name+".csv")
        expected=emit(table)
        if args.write:
            with path.open("xb") as f:
                f.write(expected)
        need(path.read_bytes()==expected,"changed "+name+" table")
        print(name,len(table),sha(expected))
    print(json.dumps(verdict,indent=2))


if __name__=="__main__":
    main()
