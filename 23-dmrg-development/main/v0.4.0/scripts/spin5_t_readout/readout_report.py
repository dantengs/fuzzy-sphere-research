"""Offline audit of T measurement trials and their matching, earlier QR proofs."""
import argparse
import csv
import io
import json
import math
from pathlib import Path

from seal import EXPECTED,G,INDEX,METHODS,NODE,OBS,PEAK,TOL,need,read,seal
from replay import CLUSTER,MEM_GIB,PROOFS,archive,files,files_of,hashdata
from review import PROOFS as WARM_PROOFS,resource,review,compare_repeats
from audit import listed


FIRST = "9e012e240fac85d0fafd2b8c08069c74e5d8f93f"
REDUCED = "ed18ef86a2bacd091fdc660b5b93d61c5d5a3cfc"
SERIES = {FIRST:("44768","44769","44770"),REDUCED:("44773","44774","44775","44776")}


def sources(data,rev,repo):
    stage = listed(data["staged.sha256"])
    snap = listed(data["snapshot/source.sha256"])
    need(len(stage)==rev["files"]+1 and stage["revision.json"]==hashdata(data["revision.json"]),
         "missing deployed file")
    need(snap=={dest:h for h,dest,src in files()} and all(stage[k]==h for h,_,k in files()),
         "changed snapshot")
    need(listed(data["inputs.sha256"])=={**stage,**{"snapshot/"+k:v for k,v in snap.items()}},
         "wrong sources")
    if repo:
        raw,src = archive(rev["sha"])
        need(hashdata(raw)==rev["archive_sha256"] and all(hashdata(v)==stage[k] for k,v in src.items()),
             "deployment does not match Git")
    return snap


def allocation(data,job,n,order,sha):
    """Adapt warm.review.allocation to the two measurement processes."""
    meta = dict(x.split("=",1) for x in data[f"logs/{job}.final"].decode().split() if "=" in x)
    out = data[f"logs/mean-{job}.out"].decode().splitlines()
    need(meta["JobId"]==job and meta["JobState"]=="COMPLETED" and meta["ExitCode"]=="0:0"
         and meta["NodeList"]==NODE and meta["CPUs/Task"]=="16" and
         meta["MinMemoryNode"]==f"{MEM_GIB[n]}G" and meta["ReqB:S:C:T"]=="0:0:*:1"
         and out[-1]=="FINISHED "+job,"invalid allocation")
    pins = [json.loads(s.split(" ",1)[1]) for s in out if s.startswith("PHYSICAL_CORES ")]
    need(len(pins)==2 and pins[0]==pins[1],"different or missing affinity")
    pin = pins[0]
    cpus = pin["cpus"]
    need(pin["host"].split(".")[0]==NODE and pin["task"]==len(set(cpus))==len(cpus)==
         len(set(pin["siblings"]))==16 and set(cpus)<=set(pin["allowed"]),"wrong physical cores")
    for cpu,siblings in zip(cpus,pin["siblings"]):
        need(set(map(int,siblings.split(","))).intersection(cpus)=={cpu},"SMT overlap")
    need([s.split()[2] for s in out if s.startswith("VERIFIED ")]==order,"verification order")
    threads = [int(s.split()[1]) for s in out if s.startswith("NATIVE_THREADS ")]
    need(threads==([8 if k=="spin" else 16 for k in order] if sha==REDUCED else []),
         "unverified worker count")
    h,m,s = map(int,meta["RunTime"].split(":"))
    return dict(node=NODE,cpus=cpus,slurm_s=3600*h+60*m+s,logical_allocated=int(meta["NumCPUs"]),
                requested_cores=16,mem_gib=MEM_GIB[n])


def physical(m,old):
    """Compare to both the archived full verifier and in-solver readings, on one generation."""
    values = m["values"]
    qr,row = old["measured"],old["rounds"][-1]
    need(set(values)==set(OBS) and m["slope"]==-values["P"] and qr["slope"]==-qr["P"],
         "wrong means or slope")
    norm = max(abs(m["norm"]-1.),abs(m["after"]-1.),abs(m["norm"]-m["after"]))
    need(math.isfinite(m["norm"]+m["after"]) and norm<TOL,"bad norm")
    delta = {k:values[k]-qr[k] for k in OBS}
    need(delta==m["error"] and all(abs(v)<TOL for v in delta.values()),"QR disagreement")
    check = dict(E=values["H"]-row["E"],slope=m["slope"]-row["slope"],
                 L2=values["L2"]-row["L2"],C2=values["C2"]-row["C2"])
    need(all(abs(v)<TOL for v in check.values()),"in-process disagreement")
    return dict(norm_error=norm,vs_qr=delta,vs_solver=check,values=values,slope=m["slope"])


def track(data,job,rev,method,t,source,parent,original):
    n = rev["N"]
    m = json.loads(data[f"mean/{method}.json"])
    spin = method=="spin"
    need(m["method"]==method and m["job"]==job and m["revision"]==rev["sha"] and
         m["source"]==hashdata(data["inputs.sha256"]) and m["parent"]==parent and
         m["target"]==[2*n,0,0,-4 if spin else 4] and
         parent[method]["manifest"]==original["rounds"][-1]["manifest"],"wrong endpoint")
    need(t["command"]==[f"{CLUSTER}/{rev['tag']}/snapshot/v0.4.0/scripts/cal14/pin.py",
         f"{CLUSTER}/{rev['tag']}/v0.4.0/scripts/spin5_t_readout/measure.py",rev["parent"],method],
         "incorrect worker command")
    names = {"fsdmrg.paired","fsdmrg.ab","fsdmrg.ed"}
    if spin:
        names.add("spin_dmrg.charged_verify")
    need(m["versions"]["block2"]=="0.5.4" and set(m["modules"].values())<=source.keys() and
         names<=m["modules"].keys(),"missing dependency")
    workers = 8 if spin and rev["sha"]==REDUCED else 16
    need(m.get("native_threads")== (workers if rev["sha"]==REDUCED else None),"threads")
    physics = physical(m,original)
    cost = resource(t,job,n,method)
    times = m["times"]
    parts = sum(times[k+suffix] for k in OBS for suffix in ("_build_s","_contract_s"))
    parts += times["init_s"]+times["load_and_conversion_s"]+times["norm_s"]
    need(all(math.isfinite(x) and x>=0 for x in times.values()) and
         0<parts<m["elapsed_s"]<cost["wall_s"] and
         abs(t["finish"]-t["start"]-cost["wall_s"])<.01 and cost["cpu_s"]>0,"inconsistent times")
    base = original["check"]
    estimate = {k:(max if k=="peak_gib" else sum)((original["solve"][k],cost[k])) for k in cost}
    return dict(**physics,manifest=parent[method]["manifest"],native_threads=workers,times=times,
                qr=base,means=cost,solve=original["solve"],previous_total=original["total"],
                estimated_total=estimate,readout_speedup=base["wall_s"]/cost["wall_s"],
                readout_peak_ratio=cost["peak_gib"]/base["peak_gib"],
                memory_gate=cost["peak_gib"]<=PEAK[n],peak_limit_gib=PEAK[n])


def audit(receipt,index,prior,repo=False):
    raw = receipt.read_bytes()
    data = files_of(raw)
    job = data["job"].decode().strip()
    rev = json.loads(data["revision.json"])
    n,parent = rev["N"],rev["parent"]
    item,old = index[parent],prior[parent]
    need(n==item["N"]==EXPECTED[parent] and rev["cores"]==16 and rev["node"]==NODE and
         rev["mem_gib"]==MEM_GIB[n] and rev["parent_receipt"]==old["receipt_sha256"]==
         item["receipt"] and job in SERIES[rev["sha"]] and
         receipt.name==f"{rev['tag']}-{job}.tar.gz","wrong readout receipt")
    source = sources(data,rev,repo)
    order = old["order"]
    alloc = allocation(data,job,n,order,rev["sha"])
    alloc["same_cpus_as_qr"] = alloc["cpus"]==old["allocation"]["cpus"]
    timing = {k:json.loads(data[f"logs/{job}-{k}.json"]) for k in order}
    need(timing[order[0]]["finish"]<=timing[order[1]]["start"],"overlap or wrong order")
    tracks = {k:track(data,job,rev,k,timing[k],source,item,old[k]) for k in METHODS}
    pair = [tracks[k]["estimated_total"] for k in METHODS]
    return dict(job=job,N=n,g=G[n],parent=parent,revision=rev,receipt_sha256=hashdata(raw),
                order=order,allocation=alloc,passed=all(t["memory_gate"] for t in tracks.values()),
                estimated_speedup=pair[0]["wall_s"]/pair[1]["wall_s"],
                estimated_peak_ratio=pair[1]["peak_gib"]/pair[0]["peak_gib"],**tracks)


def sequence(rows):
    seen = {x["job"]:x for x in rows}
    need(len(seen)==len(rows) and set(seen)=={j for series in SERIES.values() for j in series},
         "missing or duplicate receipt")
    for sha,jobs in SERIES.items():
        for j,parent in zip(jobs,EXPECTED):
            x = seen[j]
            need(x["parent"]==parent and x["revision"]["sha"]==sha,"wrong sequence")
            if parent=="44759":
                a = seen[jobs[-2]]
                need(a["passed"] and a["spin"]["readout_speedup"]>=1.25 and
                     x["order"]==a["order"][::-1],"reverse without qualifying trial")
            if j=="44770":
                need(not x["spin"]["memory_gate"] and x["ab"]["memory_gate"] and
                     not x["passed"],"missing memory counterexample")
            else:
                need(x["passed"],"failed measurement gate")
    return [seen[j] for j in sorted(seen,key=int)]


def audit_all(repo=False):
    index = read(INDEX)
    need(index==seal(),"frozen endpoint changed")
    prior = [review(p,repo) for p in WARM_PROOFS.glob("transfer*.tar.gz")]
    compare_repeats(prior)
    by_job = {x["job"]:x for x in prior}
    return sequence([audit(path,index,by_job,repo) for path in PROOFS.glob("*.tar.gz")])


def compact(records):
    for r in records:
        for k in METHODS:
            t = r[k]
            row = dict(job=r["job"],parent=r["parent"],N=r["N"],g=r["g"],method=k,
                       position=1+r["order"].index(k),threads=t["native_threads"],
                       peak_gate=t["memory_gate"],norm_error=t["norm_error"],**t["values"],
                       slope=t["slope"],max_vs_qr=max(map(abs,t["vs_qr"].values())),
                       max_vs_solver=max(map(abs,t["vs_solver"].values())),
                       readout_speedup=t["readout_speedup"],readout_peak_ratio=t["readout_peak_ratio"])
            for part in ("qr","means","solve","previous_total","estimated_total"):
                row.update({part+"_"+key:v for key,v in t[part].items()})
            yield row


def tables(records):
    buf = io.StringIO()
    rows = list(compact(records))
    writer = csv.DictWriter(buf,list(rows[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return {"summary.json":json.dumps(records,sort_keys=True,indent=1,allow_nan=False)+"\n",
            "comparison.csv":buf.getvalue()}


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo",action="store_true",help="also check exact deployed Git archives")
    parser.add_argument("--tables",action="store_true",help="create absent or verify existing tables")
    args = parser.parse_args()
    records = audit_all(args.repo)
    for row in compact(records):
        print(row["job"],row["method"],"max QR error",row["max_vs_qr"],"peak gate",row["peak_gate"])
    if args.tables:
        for filename,body in tables(records).items():
            path = PROOFS/filename
            if not path.exists():
                with path.open("xb") as f:
                    f.write(body.encode("utf8"))
            need(path.read_bytes()==body.encode("utf8"),"different table "+filename)
