"""Reconstruct the frozen-root cold confirmation from closed Slurm receipts, offline."""
from datetime import datetime
from pathlib import Path
import argparse
import csv
import io
import json
import sys

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parent),str(HERE.parents[1]/"tools/env_path")]
from confirm import TASKS,LADDERS,start
from stage_confirm import BASE,EXTRA,cluster
from report import unpack,listed,sha
from spectral_control.decision import assemble,classify,require,MATCH,TARGET
sys.path.insert(0,str(HERE.parent/"calibration"))
from budget import summary

OUT=HERE.parents[1]/"results_cluster/warm_spectrum"
SHA="43ef40cbb7bf1cbd316858e4aa3162a3f5bcbdf9"
LADDER_SHA="e53e76931d9cf6eb57b34f25a6e3ce922bd33d8c"
NODES="example-node-384-4"
CASES=("cf6a-44899","cf8a-44900","cf10a-44901")
STAGES=("plan",*TARGET,"combine")


def check_plan(p,n,f,name="cold"):
    g,_,single,init,extra,nt,stack=TASKS[n]
    pair,seed=start(n,name)
    cfg=dict(N=n,g=g,seed=seed,keep_one=True,noises=[1e-5,1e-6],later_noise=1e-7,
             threshold=1e-14,subspace=16,full_fci=False,lowmem_noise=True,penalties=dict(L2=8.,C2=8.),
             threads=nt,stack_gib=stack,adaptive_ceiling=single[-1])
    require(p==dict(name=name,N=n,g=g,settings=cfg,source=sha(f["inputs.sha256"]),
                    caps=dict(pair=pair,current=single,stress=single),parent=None,init=init,extra=extra,
                    pair_threads=nt,local_tolerance=1e-9,readout="boundary",readout_sha=sha(f["readout.sha256"]),
                    dual_check=n<=8,spectral_gate=True,
                    **({"ladder_test":True} if name!="cold" else {})),"unregistered cold start")
    require(json.loads(f[f"logs/{name}/locked.json"])==dict(plan=sha(f[f"logs/{name}/plan.json"]),
            template=sha(f[f"logs/{name}/template.json"])),"different plan")


def sources(f,n,tag,*,ladder=False):
    require(listed(f["receipts.sha256"])=={k:sha(v) for k,v in f.items() if k!="receipts.sha256"},
            "changed receipts")
    info=json.loads(f["revision.json"])
    commit,order=(LADDER_SHA,"ladder") if ladder else (SHA,"cold")
    archive,index,tree=cluster.snapshot(commit,n,extra=EXTRA)
    index["revision.json"]=sha(f["revision.json"])
    require(info==dict(sha=commit,tag=tag,N=n,order=order,archive=sha(archive),tree=tree,
                       cache=cluster.CACHE,library=None,build=None) and
            listed(f["staged.sha256"])==index,"changed source")
    cache=listed(f["qa/n6/cache.sha256"])
    native={k:v for k,v in cache.items() if k.endswith(".so")}
    code="v0.4.0/scripts/calibration_speed/boundary.py"
    require(sha(f["qa/n6/cache.sha256"])==index["qa/n6/cache.sha256"] and
            len(native)==2 and listed(f["native.sha256"])==native and
            listed(f["readout.sha256"])=={code:index[code]} and
            f["inputs.sha256"]==f["staged.sha256"]+f["native.sha256"]+f["readout.sha256"],"wrong inputs")


def allocation(f,job,tag,n,*,ladder=False):
    meta=dict(x.split("=",1) for x in f[f"logs/{job}.final"].decode().split() if "=" in x)
    nt,mem=cluster.SIZES[n]
    folder=BASE+"/"+tag
    require(meta["JobId"]==job and meta["NodeList"]==NODES and meta["WorkDir"]==folder and
            meta["JobState"]=="COMPLETED" and meta["ExitCode"]=="0:0" and
            meta["ReqB:S:C:T"]=="0:0:*:1" and int(meta["CPUs/Task"])==nt and
            meta["MinMemoryNode"]==f"{mem}G","allocation or exit code")
    seconds=(datetime.fromisoformat(meta["EndTime"])-datetime.fromisoformat(meta["StartTime"])).total_seconds()
    lines=f[f"logs/cold-{job}.out"].decode().splitlines()
    require(lines[-1]=="FINISHED "+job and not any("Traceback" in line for line in lines),"unfinished job")
    pins=[json.loads(line.partition(" ")[2]) for line in lines if line.startswith("PHYSICAL_CORES ")]
    stages=([(name,role) for name in LADDERS for role in ("plan","pair")] if ladder
            else [("cold",role) for role in STAGES])
    require(len(pins)==len(stages) and all(x==pins[0] for x in pins),"changed placement")
    pin=pins[0]
    cpus=pin["cpus"]
    require(pin["task"]==nt==len(cpus)==len(set(cpus))==len(set(pin["siblings"])) and
            pin["host"].split(".")[0]==NODES and set(cpus)<=set(pin["allowed"]) and
            all(set(map(int,p.split(",")))&set(cpus)=={cpu} for cpu,p in zip(cpus,pin["siblings"])),
            "SMT collision")
    ticks={}
    prev=0
    for name,role in stages:
        stage=name+"-"+role if ladder else role
        guard=json.loads(f[f"logs/{name}/guard-{role}.json"])
        require(guard["cpus"]==cpus and guard["counters"]["forbidden"]==0 and
                sum(l.startswith("DMRG_ONLY "+role+" ") for l in lines)==(len(LADDERS) if ladder else 1),
                "wrong guard")
        t=json.loads(f[f"logs/{job}-{stage}.json"])
        entry=folder+"/v0.4.0/scripts/"
        require(t["job"]==job and t["node"]==NODES and t["stage"]==stage and t["cores"]==nt and
                t["command"]==[entry+"cal14/pin.py",entry+"warm_spectrum/confirm.py",role]+
                ([name] if ladder else []) and
                t["returncode"]==0 and 0<t["peak_kib"]<mem*2**20 and t["start"]>=prev and
                abs(t["finish"]-t["start"]-t["elapsed"])<.02 and min(t["elapsed"],t["cpu_s"])>0,
                "unverified stage time")
        prev=t["finish"]
        ticks[stage]=dict(wall_s=t["elapsed"],cpu_s=t["cpu_s"],peak_gib=t["peak_kib"]/2**20,
                          average_cores=t["cpu_s"]/t["elapsed"])
    edges=[json.loads(l.split(" ",3)[3]) for l in lines if l.startswith("EDGE_CHECK ")]
    require(all(len(v)==3 and all(0<=x<1e-8 for x in v) for v in edges),"wrong full-chain cross-check")
    return seconds,ticks,edges


def plan_row(role,p,rows,i,*,warm=False):
    row=rows[i]
    n=p["N"]
    caps=p["caps"][role]
    m=row["M"]
    first=i==0 or rows[i-1]["M"]!=m
    expected=2 if first else rows[i-1]["sweeps"]+2
    require(m in caps and row["sweeps"]==expected<=6 and row["g"]==p["g"] and
            row["budget"]==5e-5*(caps[-1]/m)**2 and min(row["dmrg_s"],row["measure_s"])>0,
            "missing or inconsistent return")
    if role!="pair":
        noise=([1e-5,1e-6] if i==0 else [1e-7,0.]) if first and not warm else [0.,0.]
        require(row["noise"]==noise and row["actual"]>0 and len(row["discarded"])==2 and
                all(0<=x<1 for x in row["discarded"]),"AB history")
    status=classify(role,rows[:i+1],caps[-1])
    delta=status["drift"]
    require(row["drift"]==delta and row["stable"]==(delta is not None and delta<=row["budget"]),
            "incorrect energy drift")
    if p.get("ladder_test"):
        require(role=="pair" and i<3,"unexpected diagnostic")
        if i==2:
            action="finish" if status["eligible"] else "unresolved"
        else:
            action="repeat" if m==caps[-1] else "raise"
    elif m==caps[-1]:
        finish=status["eligible"] and (warm or n!=6 or expected>=6)
        action="finish" if finish else ("repeat" if expected<6 else "unresolved")
    else:
        action="raise" if role=="pair" or m>1000 or expected>=4 else "repeat"
    require(row["action"]==action and (i+1==len(rows))==(action in ("finish","unresolved")),
            "wrong stop or continuation")
    if i+1<len(rows):
        require(rows[i+1]["M"]==(m if action=="repeat" else caps[caps.index(m)+1]),"skipped cap")
    return status


def track(f,role,p,job,*,parent_manifest=None):
    """Replay a cold track, or a continuation with an independently verified parent."""
    warm=parent_manifest is not None
    n=p["N"]
    name=p["name"]
    root=name+"/"+role+"/"
    def get(name):
        return json.loads(f["logs/"+root+name+".json"])
    record=get("result")
    ident=record["identity"]
    if warm:
        require(ident["parent_digest"]==parent_manifest and ident["parent"]==p["parent"]+"/"+role and
                ident["profile"]==name and ident["upstream"]==p["warm_start"]["upstream"] and
                record["transfer"] is not None and len(p["caps"][role])==1,"wrong parent")
    else:
        require(record["transfer"] is None and "parent" not in ident and "warm_start" not in p,
                "expected a cold worker")
    require(get("input")==p and
            ident["job"]==job and ident["N"]==n and ident["role"]==role and ident["phase"]==name and
            ident["plan"]==sha(f[f"logs/{name}/plan.json"]) and ident["source"]==p["source"] and
            ident["threads"]==p["pair_threads"] and ident["g"]==p["g"] and ident["M"]==p["caps"][role] and
            ident["seed"]==p["settings"]["seed"]+dict(pair=0,current=101,stress=102)[role] and
            ident["penalty"]==(0. if role=="current" else 8.),"unrecognized worker")
    rows=record["rows"]
    require(rows and rows[0]["M"]==ident["M"][0] and rows[-1]["M"]==ident["M"][-1],"incomplete ladder")
    for i,row in enumerate(rows):
        require(row==get("round-"+str(i+1)),"changed round")
        plan_row(role,p,rows,i,warm=warm)
        if warm and role!="pair":
            first=p["warm_start"]["first_ab"]
            require(ident["first_threshold"]==first and row["threshold"]==
                    (first if i==0 else p["settings"]["threshold"]),"wrong AB threshold")
    if role=="pair":
        hist=record["records"]
        require(len(hist)==2*len(rows) and ident["init"]==p["init"] and
                ident["extra"]==p["extra"] and ident["readout_sha"]==p["readout_sha"],"pair history")
        for i,s in enumerate(hist):
            r=rows[i//2]
            tol=p["warm_start"]["first_pair"] if warm and i<2 else p["local_tolerance"]
            if warm:
                require(r["tolerance"]==tol,"wrong doublet threshold")
            require(s["cap"]==r["M"] and s["direction"]==("right","left")[i%2] and
                    len(s["records"])==n-1 and all(
                    v["method"]=="block2-olsen" and len(v["residual"])==2 and v["gram"]<1e-8 and
                    all(0<=x<=tol for x in v["residual"]) for v in s["records"]),
                    "wrong local solve")
            if i%2:
                err=max(abs(x+8*l-z) for x,l,z in zip(r["energy"],r["L2"],s["aux"]))
                require(len(s["aux"])==2 and err<1e-8 and abs(err-r["reconstruction"])<1e-13 and
                        r["C2"]==[0.,0.],"incorrect physical doublet")
    else:
        require(ident["sector"]==([2,0,2] if role=="current" else [0,0,4]),"wrong charge sector")
    count=len(rows)*(2 if role=="pair" else 1)
    prefix=root+f"checkpoints/generation_{count:08d}/"
    raw=f["logs/"+prefix+"manifest.json"]
    manifest=json.loads(raw)
    require(sha(raw)==record["manifest"]==f[prefix+"COMPLETE"].decode().strip() and
            manifest["identity"]==ident and
            (manifest["history"]==hist if role=="pair" else manifest["progress"]["rows"]==rows),
            "unsealed last generation")
    return rows


def point(tracks):
    rows=[tracks[k][-1] for k in TARGET]
    v,j,t=rows
    def ordered(key):
        return [v[key][0],j[key][0],t[key][0],v[key][1]]
    require(j["energy"][0]>v["energy"][0],"non-positive current gap")
    return summary(v["g"],ordered("energy"),ordered("slope"))


def inspect(path,n):
    raw=path.read_bytes()
    f=unpack(raw)
    tag,job=CASES[(n-6)//2].split("-")
    require(path.name==f"{tag}-{job}.tar.gz" and f["job"].decode().strip()==job,"wrong receipt")
    sources(f,n,tag)
    slurm,times,edges=allocation(f,job,tag,n)
    p=json.loads(f["logs/cold/plan.json"])
    check_plan(p,n,f)
    tracks={r:track(f,r,p,job) for r in TARGET}
    require(len(edges)==(len(tracks["pair"]) if n<=8 else 0),"missing dual check")
    caps={r:x[-1] for r,x in p["caps"].items()}
    checks,ok=assemble(tracks,caps)
    obs=point(tracks)
    report=json.loads(f["logs/cold/report.json"])
    matched=ok and n==10 and abs(obs["R"])<=MATCH
    require(report["checks"]==checks and report["point"]==obs and report["eligible"]==ok and
            report["matched"]==matched and all((tracks[r][-1]["action"]=="finish")==c["eligible"]
            for r,c in checks.items()),"different point decision")
    nt,gb=cluster.SIZES[n]
    jobs=dict(N=n,g=p["g"],job=job,receipt=sha(raw),cores=nt,requested_gib=gb,slurm_s=slurm,
              worker_sum_s=sum(t["wall_s"] for t in times.values()),
              reserved_core_h=slurm*nt/3600,peak_gib=max(t["peak_gib"] for t in times.values()),
              max_edge_err=max((x for v in edges for x in v),default=None),eligible=ok,
              matched=matched if n==10 else None)
    workers=[dict(N=n,g=p["g"],job=job,role=r,M=caps[r],sweeps=2*len(rows),**times[r],
                  max_drift=checks[r]["drift"],L2_err=checks[r]["L2_error"],C2_err=checks[r]["C2_error"],
                  decision=checks[r]["action"]) for r,rows in tracks.items()]
    return jobs,workers,obs,tracks

def write_table(path,rows,write):
    buf=io.StringIO()
    w=csv.DictWriter(buf,list(rows[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    data=buf.getvalue().encode()
    if write and not path.exists():
        with path.open("xb") as stream:
            stream.write(data)
    require(path.read_bytes()==data,"different "+path.name)
    print(path.name,len(rows),sha(data))


def flatten(obs):
    return {**{k:v for k,v in obs.items() if k not in ("energy","slope","g")},
            **obs["energy"],**{"d_"+k:v for k,v in obs["slope"].items()}}


def locked_prediction():
    raw=(OUT/"proposed.json").read_bytes()
    require(sha(raw)=="c954117059c2254bba67cd4897f02a4f5133f25a516368cc5f3e0aefbf69e1d3","unrecognized prediction")
    frozen=json.loads(raw)
    prediction=frozen["proposal"]
    require(abs(prediction["F"])<1e-12 and prediction["g"]==TASKS[10][0] and
            prediction["Delta_S"]==2.8312076719705583,"unexpected target")
    return prediction


def tables():
    from budget import contributions
    estimate=locked_prediction()
    jobs,workers,levels=[],[],[]
    for n,name in zip(TASKS,CASES):
        job,w,obs,tracks=inspect(OUT/(name+".tar.gz"),n)
        jobs.append(job)
        workers.extend(w)
        levels.append(dict(job=job["job"],N=n,g=obs["g"],eligible=job["eligible"],**flatten(obs)))
        if n==10:
            require(job["eligible"],"target unresolved, cannot certify the point")
            errors=contributions("cold-minus-frozen",obs,estimate)
            previous=point({k:t[:-1] for k,t in tracks.items()})
            errors.extend(contributions("cold-last-minus-previous",obs,previous))
            deltas=[dict(label=k,prediction=estimate["energy"][k],measured=energy,
                         difference=energy-estimate["energy"][k],d_prediction=estimate["slope"][k],
                         d_measured=obs["slope"][k],d_difference=obs["slope"][k]-estimate["slope"][k])
                    for k,energy in obs["energy"].items()]
    return dict(cold_jobs=jobs,cold_workers=workers,cold_levels=levels,
                cold_terms=errors,cold_differences=deltas)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    args=parser.parse_args()
    results=tables()
    for key,rows in results.items():
        write_table(OUT/(key+".csv"),rows,args.write)
    print(results["cold_jobs"][-1])
    print(results["cold_levels"][-1])
