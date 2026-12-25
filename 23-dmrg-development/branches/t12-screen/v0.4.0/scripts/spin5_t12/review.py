"""Offline audit of immutable trial receipts, including failed starts and independent readout."""
import argparse
import csv
import io
import json
import math
from pathlib import Path
import re
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from launch import NODE,PILOT,RESULTS,ROOT,SPEC,files_of,hashdata,need,snapshot,submit
from audit import listed

FIX="35c9c86f6cd4da7014110df544a69cf89c6982c6"
JOBS={"tq6":("44800",PILOT,6),"tq12":("44801",PILOT,12),
      "tp6":("44802",FIX,6),"tp12":("44803",FIX,12)}
MEAN1="5714a0c794bdfe4c3ed70ca508e06e965061ffe1"
MEAN2="c3a647973acba33873d1dde8208f0579cdfc7ad3"
MEANS={"tm6":("44819",MEAN1,6),"tm12":("44820",MEAN1,12),
       "ts6":("44821",MEAN2,6),"ts12":("44822",MEAN2,12)}
OBS=("E","L2","C2","slope")
JOIN="8a18ba557227c33f2a013e1c26f148e9d7d8c272d4492dfe5f8d8f2f3c453fb8"


def auxiliary(tag):
    """Copy samples and commit markers only. The cluster tensors stay in place."""
    job,_,_={**JOBS,**MEANS}[tag]
    cmd=f'''set -euo pipefail
cd {submit.target(tag)}
test "$(cat job)" = "{job}"
test -s logs/{job}.final
find small -type f \\( -name '*.rss' -o -name COMPLETE \\) | LC_ALL=C sort |tar -czf - -T -
'''
    raw=submit.ssh(cmd)
    files=files_of(raw)
    need(files and all(re.fullmatch(r"small/[a-zA-Z0-9_/-]+/(?:COMPLETE|[a-z0-9-]+[.]rss)",s)
                       for s in files),"unexpected supplemental member")
    with (RESULTS/f"{tag}-{job}-rss.tar.gz").open("xb") as fp:
        fp.write(raw)
    print(tag,len(files),hashdata(raw))


def read_archive(tag):
    job,sha,n=JOBS[tag]
    nt,gb,g,caps,extra=SPEC[n]
    raw=(RESULTS/f"{tag}-{job}.tar.gz").read_bytes()
    data=files_of(raw)
    need(listed(data.pop("receipts.sha256"))=={k:hashdata(v) for k,v in data.items()},
         "changed receipt")
    ext=(RESULTS/f"{tag}-{job}-rss.tar.gz").read_bytes()
    samples=files_of(ext)
    staged=snapshot(sha,n,tag)
    need(all(staged[k]==data[k] for k in ("snapshot/source.sha256","staged.sha256",
                                          "inputs.sha256","revision.json","qa/n6/cache.sha256")),"staging")
    expected=listed(data["qa/n6/cache.sha256"])
    expected["v0.4.0/tools/verify_native/join.so"]=JOIN
    need(listed(data["snapshot/native.sha256"])==expected,"native inputs")
    meta=dict(item.split("=",1) for item in data[f"logs/{job}.final"].decode().split() if "=" in item)
    success=tag!="tq12"
    oom=tag=="tp12"
    state="OUT_OF_MEMORY" if oom else ("COMPLETED" if success else "FAILED")
    code="0:125" if oom else ("0:0" if success else "1:0")
    need(all(meta[k]==v for k,v in {"JobId":job,"WorkDir":submit.target(tag),"NodeList":NODE,
         "CPUs/Task":str(nt),"MinMemoryNode":str(gb)+"G","ReqB:S:C:T":"0:0:*:1",
         "JobState":state,"ExitCode":code}.items()),
         "wrong allocation")
    msg=data[f"logs/t-smoke-{job}.out"].decode()
    pins=[json.loads(s.split(" ",1)[1]) for s in msg.splitlines() if s.startswith("PHYSICAL_CORES ")]
    need(len(pins)==(2 if success else 1) and all(p==pins[0] for p in pins) and
         nt==len(set(pins[0]["cpus"]))==len(set(pins[0]["siblings"])) and
         all(len(set(map(int,p.split(",")))&set(pins[0]["cpus"]))==1 for p in pins[0]["siblings"]),
         "changed physical cores")
    bill=dict(tag=tag,job=job,N=n,sha=sha,receipt=hashdata(raw),samples=hashdata(ext),ok=state=="COMPLETED",
              cores=nt,allocated_gib=gb,start=meta["StartTime"],end=meta["EndTime"])
    for phase,mode in (("trial-04","solve"),("check-spin","check")):
        key="small/"+phase+"/"
        stage=json.loads(data[key+"logs/"+job+"-"+phase+".json"])
        inputs=data[key+"inputs.sha256"]
        status=-9 if oom and mode=="check" else (0 if success else 1)
        need(inputs==data["snapshot/source.sha256"]+data["snapshot/native.sha256"]
             and stage["job"]==job and stage["node"]==NODE and stage["cores"]==nt and
             stage["stage"]==phase and stage["elapsed"]>0 and stage["returncode"]==status,
             "time or inputs")
        trace=[list(map(float,r.split())) for r in
               samples[key+"logs/"+job+"-"+phase+".rss"].decode().splitlines()]
        need(trace and all(stage["start"]-.01<=t<=stage["finish"]+.01 and 0<=rss<=hwm
                           for t,rss,hwm in trace),"bad RSS sample")
        peak=max(stage["peak_kib"],max(hwm for _,_,hwm in trace))/2**20
        need(0<peak<gb,"excessive memory")
        bill.update({mode+"_s":stage["elapsed"],mode+"_peak_gib":peak,mode+"_cpu":stage["cpu_s"]})
        if not success:
            need("ValueError: only released N=4..8 and N=10 are enabled" in msg and
                 "ROUND " not in msg and all(not k.endswith("result.json") for k in data),"unexpected failure")
            break
        if oom and mode=="check":
            need("oom_kill event" in msg and not any(s.endswith("check.json") for s in data),
                 "unverified OOM")
            break
        imp=json.loads(data[key+"imports.json"])
        modules=imp["loaded"]
        need(imp["mode"]==mode and set(modules.values())<=listed(data["snapshot/source.sha256"]).keys()
             and modules["spin_dmrg.sweep"]=="v0.4.0/spin_dmrg/sweep.py"
             and stage["command"][2:]==[imp["root"],mode,*imp["args"]],"changed interpreter")
        if mode=="check":
            need({"spin_dmrg.charged_verify","tools.verify_join"}<=modules.keys(),"missing independent QR")
    bill.setdefault("check_s",None)
    bill.setdefault("check_peak_gib",None)
    bill.setdefault("check_cpu",None)
    bill["wall_s"]=bill["solve_s"]+(bill["check_s"] or 0.)
    bill["peak_gib"]=max(bill["solve_peak_gib"],bill["check_peak_gib"] or 0.)
    if not success:
        return bill,[]
    need(oom or msg.rstrip().endswith("FINISHED "+job),"missing completion")
    root=f"small/trial-04/trial-{job}/"
    solved=json.loads(data[root+"result.json"])
    hist=json.loads(data[root+"sweeps.json"])
    rows=solved["rows"]
    ident=solved["identity"]
    need(ident["N"]==n and ident["g"]==g and ident["nroots"]==1 and ident["sector"]==[0,0,4] and
         ident["single"]==[0,0,0,-4] and ident["penalty_C2"]==0. and ident["tol"]==1.e-7 and
         ident["threads"]==nt and ident["seed"]==1200702+n*10000+102 and ident["source"]==hashdata(inputs)
         and ident["settings"]==dict(N=n,algo="spin",caps=caps,extra=extra,center="after-cold",audit=False)
         and len(rows)==len(caps)==len(hist)/2,"wrong sector or budget")
    for i,(r,cap) in enumerate(zip(rows,caps)):
        key=root+f"cp/generation_{i+1:08d}/"
        doc=json.loads(data[key+"manifest.json"])
        need(doc["identity"]==ident and doc["history"]==hist[:2*i+2] and not doc["rev"]
             and doc["generation"]==f"generation_{i+1:08d}" and re.fullmatch("[0-9a-f]{64}",doc["sha256"])
             and samples[key+"COMPLETE"].decode().strip()==hashdata(data[key+"manifest.json"]),"parent chain")
        need(r==json.loads(data[root+f"step-{i:02d}.json"]) and r["M"]==cap and r["index"]==i
             and r["sweeps"]==2*i+2 and abs(r["norm"]-1)<1.e-8 and r["C2"]==0.
             and all(math.isfinite(r[k]) for k in OBS) and r["L2"]>6.-1.e-8
             and abs(r["E"]-hist[2*i+1]["aux"][0])<1.e-8,"bad round")
        for j in (2*i,2*i+1):
            step=hist[j]
            seq=list(range(1,n))
            if j%2:
                seq.reverse()
            cuts=step["records"]
            need(step["direction"]==("left" if j%2 else "right") and step["cap"]==cap and
                 [c["k"] for c in cuts]==seq and all(c["method"] in ("scalar","block2-olsen") and
                 0<=c["residual"][0]<=ident["tol"] and 0<=c["gram"]<=1.e-10 and len(c["aux"])==1
                 for c in cuts) and [c["k"] for c in cuts if c["expansion"]]==([n//2] if j else []),
                 "changed local solve or central schedule")
    if oom:
        bill.update(max_QR=None,C2=None,drift=abs(rows[-1]["E"]-rows[-2]["E"]),labels=False)
        return bill,rows
    check=json.loads(data[f"small/check-spin/trial-{job}/check.json"])
    need(check["generation"]==len(rows) and check["round"]==rows[-1] and check["N"]==n
         and check["worker_job"]==check["input_job"]==job and check["target"]==[2*n,0,0,-4]
         and check["manifest"]==hashdata(data[key+"manifest.json"])
         and check["method"]=="spin" and check["reflected"],"wrong QR state")
    measured=check["measured"]
    errors={k:measured["H" if k=="E" else k]-rows[-1][k] for k in OBS}
    need(measured["slope"]==-measured["P"] and errors==check["difference"]
         and max(map(abs,errors.values()))<1.e-8,"QR readout discrepancy")
    if n==6:
        old=(ROOT/"qa/spin5_t/receipts/t-44727.tar.gz").read_bytes()
        need(hashdata(old)=="b06033a14dcb9264f720299befa0a2cd479508821429a503c010e20a919ece3e","wrong control")
        previous=json.loads(files_of(old)["trial-04/trial-44727/result.json"])["rows"]
        need(len(previous)==len(rows) and max(abs(x[k]-y[k]) for x,y in zip(rows,previous)
                                               for k in OBS)<1.e-8,"N6 pilot changed")
    bill.update(max_QR=max(map(abs,errors.values())),C2=measured["C2"],
                drift=abs(rows[-1]["E"]-rows[-2]["E"]),
                labels=abs(measured["L2"]-6.)<.01 and abs(measured["C2"])<.01)
    return bill,rows


def test_point(bill,row):
    """Insert the same measured T at the two available spectator resolutions."""
    from copy import deepcopy
    sys.path[:0]=[str(ROOT/"v0.3.0"),str(ROOT/"v0.4.0/scripts/calibration")]
    sys.modules["fsdmrg.ed"]=None
    from match import summary
    for tag in ("final","wider"):
        folder=RESULTS.parent/"calibration_n12/dmrg"
        old=json.loads((folder/"reports"/(tag+".json")).read_bytes())
        need(all(hashdata((folder/k).read_bytes())==h for k,h in old["inputs"].items())
             and old["quality"]["matching_screen"] and old["point"]["g"]==SPEC[12][2],"inconsistent spectra")
        p=old["point"]
        q=deepcopy(p)
        q["energy"]["stress"]=row["E"]
        q["slope"]["stress"]=row["slope"]
        labels=("vacuum","current","stress","S")
        r=summary(p["g"],[q["energy"][k] for k in labels],[q["slope"][k] for k in labels])
        delta=r["energy"]["stress"]-p["energy"]["stress"]
        need(p["Delta_S"]==r["Delta_S"] and abs(r["R"]-p["R"]-2*delta/p["gap_J"])<1.e-13,
             "unexpected spectator shift")
        yield dict(tag=tag,N=bill["N"],job=bill["job"],g=p["g"],old_T=p["energy"]["stress"],
                   new_T=row["E"],dT=delta,old_R=p["R"],new_R=r["R"],dR=r["R"]-p["R"],
                   Delta_S=r["Delta_S"],slope=row["slope"],g_F=r["g"]-r["F"]/r["dF"],
                   matched=abs(r["R"])<=1.e-4,passes=bill["labels"] and bill["drift"]<=5.e-5 and
                   bill["ok"] and abs(delta)<=2.e-4 and abs(r["R"])<=1.e-4)


def read_means(tag,rows):
    """Check the parent, pinning, measured timing and all four means, including failed attempts."""
    from recover import MEAN_NODE,snapshot_mean
    job,sha,n=MEANS[tag]
    nt,gb,*_=SPEC[n]
    parent="tp"+str(n)
    pid=JOBS[parent][0]
    source=files_of((RESULTS/f"{parent}-{pid}.tar.gz").read_bytes())
    raw=(RESULTS/f"{tag}-{job}.tar.gz").read_bytes()
    data=files_of(raw)
    need(listed(data.pop("receipts.sha256"))=={k:hashdata(v) for k,v in data.items()},
         "changed scalar receipt")
    ext=(RESULTS/f"{tag}-{job}-rss.tar.gz").read_bytes()
    staged=snapshot_mean(sha,n,tag)
    need(all(staged[k]==data[k] for k in ("snapshot/source.sha256","staged.sha256",
              "inputs.sha256","revision.json","qa/n6/cache.sha256")),"scalar inputs")
    need(data["snapshot/native.sha256"]==source["snapshot/native.sha256"],"native build changed")
    meta=dict(pair.split("=",1) for pair in data[f"logs/{job}.final"].decode().split() if "=" in pair)
    ok=tag!="tm12"
    state,code=("COMPLETED","0:0") if ok else ("FAILED","134:0")
    need(all(meta[k]==v for k,v in {"JobId":job,"WorkDir":submit.target(tag),"NodeList":MEAN_NODE,
        "CPUs/Task":str(nt),"MinMemoryNode":str(gb)+"G","ReqB:S:C:T":"0:0:*:1",
        "JobState":state,"ExitCode":code}.items()),"changed resources or status")
    msg=data[f"logs/t-smoke-{job}.out"].decode()
    pins=[json.loads(s.split(" ",1)[1]) for s in msg.splitlines() if s.startswith("PHYSICAL_CORES ")]
    need(len(pins)==1 and nt==len(set(pins[0]["cpus"]))==len(set(pins[0]["siblings"]))
         and all(len(set(map(int,p.split(",")))&set(pins[0]["cpus"]))==1 for p in pins[0]["siblings"]),
         "unexpected CPU binding")
    key="small/check-spin/"
    base=key+f"logs/{job}-check-spin"
    stage=json.loads(data[base+".json"])
    need(data[key+"inputs.sha256"]==data["snapshot/source.sha256"]+data["snapshot/native.sha256"]
         and stage["job"]==job and stage["node"]==MEAN_NODE and stage["cores"]==nt
         and stage["stage"]=="check-spin" and stage["elapsed"]>0 and stage["returncode"]==(0 if ok else -6)
         and stage["command"][3:]==["check",submit.target(parent),pid,str(n)],"wrong solver or stage")
    trace=[list(map(float,r.split())) for r in files_of(ext)[base+".rss"].decode().splitlines()]
    need(trace and all(stage["start"]-.01<=t<=stage["finish"]+.01 and 0<=rss<=hwm
                       for t,rss,hwm in trace),"bad scalar RSS sample")
    peak=max(stage["peak_kib"],max(hwm for _,_,hwm in trace))/2**20
    need(0<peak<gb,"scalar memory limit")
    workers=nt//(2 if sha==MEAN1 else 4)
    out=dict(tag=tag,job=job,N=n,parent=pid,sha=sha,receipt=hashdata(raw),samples=hashdata(ext),ok=ok,
             cores=nt,workers=workers,allocated_gib=gb,start=meta["StartTime"],end=meta["EndTime"],
             check_s=stage["elapsed"],peak_gib=peak,check_cpu=stage["cpu_s"],
             norm=None,after=None,E=None,L2=None,C2=None,slope=None,max_error=None,vs_QR=None)
    name=key+f"trial-{job}/check.json"
    if not ok:
        need(name not in data and "exceeding allowed memory" in msg and "STEP C2" in msg
             and "STEP P" not in msg,"unexpected scalar failure")
        return out
    imp=json.loads(data[key+"imports.json"])
    modules=imp["loaded"]
    need(imp["mode"]=="check" and set(modules.values())<=listed(data["snapshot/source.sha256"]).keys()
         and {"fsdmrg.paired","spin_dmrg.charged_verify"}<=modules.keys()
         and stage["command"][2:]==[imp["root"],"check",*imp["args"]]
         and msg.rstrip().endswith("FINISHED "+job),"wrong scalar readout")
    check=json.loads(data[name])
    ident=json.loads(data["revision.json"])
    need(check["generation"]==len(rows) and check["round"]==rows[-1] and check["N"]==n
         and check["worker_job"]==job and check["input_job"]==pid and check["target"]==[2*n,0,0,-4]
         and check["manifest"]==ident["manifest"] and check["workers"]==workers
         and check["method"]=="AB means" and check["reflected"]
         and max(abs(check[k]-1.) for k in ("norm","after"))<1.e-8
         and abs(check["norm"]-check["after"])<1.e-8,"wrong scalar state")
    m=check["measured"]
    if sha==MEAN2:
        parts=[s.split()[1:] for s in msg.splitlines() if s.startswith("PART ")]
        need([(name,int(i)) for name,i,_ in parts]==[(name,i) for name in ("L2","C2","P","H")
             for i in range(4 if name in ("P","H") else 1)] and
             {name:float(v) for name,i,v in parts}=={k:m[k] for k in ("L2","C2","P","H")},
             "incomplete scalar partitions")
    v={k:m["H" if k=="E" else k] for k in OBS}
    err={k:v[k]-rows[-1][k] for k in OBS}
    need(m["slope"]==-m["P"] and err==check["difference"] and all(abs(x)<1.e-8 for x in err.values()),
         "wrong scalar contraction")
    out.update(v,norm=check["norm"],after=check["after"],max_error=max(map(abs,err.values())))
    if n==6:
        qr=json.loads(source[key+f"trial-{pid}/check.json"])
        out["vs_QR"]=max(abs(m[k]-qr["measured"][k]) for k in ("H","P","L2","C2","slope"))
        need(qr["manifest"]==check["manifest"] and out["vs_QR"]<1.e-8,"QR control mismatch")
    return out


def audit(write=False):
    jobs=[]
    details=[]
    states={}
    for tag in JOBS:
        j,rows=read_archive(tag)
        states[tag]=rows
        jobs.append(j)
        for r in rows:
            details.append(dict(job=j["job"],N=j["N"],**{k:v for k,v in r.items()
                                 if isinstance(v,(float,int))}))
    need(all(a["end"]<=b["start"] for a,b in zip(jobs,jobs[1:])),"overlapping trials")
    means=[read_means(tag,states["tp"+str(n)]) for tag,(_,_,n) in MEANS.items()]
    need(all(a["end"]<=b["start"] for a,b in zip(jobs[-1:]+means,means)),"overlapping scalar trials")
    result=means[-1]
    need(result["ok"] and result["parent"]==j["job"] and result["N"]==12,"missing scalar values")
    # A scalar check cannot turn a failed QR trial into a successful one.
    labels=abs(result["L2"]-6.)<.01 and abs(result["C2"])<.01
    comparisons=list(test_point(dict(j,labels=labels),result))
    for r in comparisons:
        r.update(readout=result["job"],scalar_labels=labels,full_qr=j["ok"])
    for name,records in (("jobs",jobs),("rounds",details),("means",means),("matching",comparisons)):
        target=RESULTS/(name+".csv")
        output=io.StringIO()
        writer=csv.DictWriter(output,fieldnames=list(records[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
        expected=output.getvalue().encode()
        if write:
            with target.open("xb") as f:
                f.write(expected)
        need(expected==target.read_bytes(),"table mismatch")
        print(name,len(records),hashdata(expected))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--copy-samples",choices={**JOBS,**MEANS})
    p.add_argument("--write",action="store_true")
    args=p.parse_args()
    if args.copy_samples:
        auxiliary(args.copy_samples)
    else:
        audit(args.write)
