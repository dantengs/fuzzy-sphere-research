"""Compare a scalar readout with the locked solver and QR of the very same MPS."""
from pathlib import Path
import argparse
import csv
import io
import json
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from policy import BASE,G,INDEX,MEM,NODE,ROLES,TOL,digest,need,order,read
from scalar_seal import INDEX as LOCK,seals
from trial import allocation,archive,combine,costs,files_of,hashdata,listed,verify_sources
from warm_report import read_all

OUT=BASE/"jt_scalar"
SHA="1d0943da051b54ac8e6b739e1ee5b3b1e5a3fac5"
NAMES=("H","P","L2","C2")


def compare(measured,old):
    a=measured["values"]
    p=old["rounds"][-1]["final"]
    q=old["measured"]
    b=dict(H=p["E"],P=-p["slope"],L2=p["L2"],C2=p["C2"])
    need(set(a)==set(NAMES) and measured["slope"]==-a["P"] and
         all(abs(measured[k]-1.)<TOL for k in ("before","after")) and
         abs(measured["before"]-measured["after"])<TOL,"norm or observables")
    errors={source+"_"+k:a[k]-v[k] for source,v in (("qr",q),("dmrg",b)) for k in NAMES}
    need(all(abs(x)<TOL for x in errors.values()),"different scalar on the same state")
    return errors


def row(path,reference,index):
    raw=path.read_bytes()
    data=files_of(raw)
    job=data["job"].decode().strip()
    rev=json.loads(data["revision.json"])
    n=reference["revision"]["N"]
    runs=order(n,"s1")
    need(rev["N"]==n and rev["g"]==G[n] and rev["sha"]==SHA and rev["group"]=="scalar" and
         rev["runs"]==runs and rev["parents"]==digest(INDEX) and rev["sealed"]==digest(LOCK) and
         rev["node"]==NODE and rev["cores"]==16 and rev["mem_gib"]==MEM[n] and
         path.name==f"{rev['tag']}-{job}.tar.gz","wrong scalar deployment")
    src=verify_sources(data,rev,False)
    blob,contents=archive(SHA,scalar=True)
    need(rev["archive_sha256"]==hashdata(blob) and listed(data["staged.sha256"])==
         {**{k:hashdata(v) for k,v in contents.items()},"revision.json":hashdata(data["revision.json"])},
         "changed Git archive")
    alloc,logs=allocation(data,job,n,runs,phases=("mean",))
    timing=[json.loads(data[f"logs/{job}-{k}-mean.json"]) for k in runs]
    need(all(a["finish"]<=b["start"] for a,b in zip(timing,timing[1:])),"overlap")
    tracks=[]
    for run,t in zip(runs,timing):
        obs=json.loads(data[f"runs/{run}/mean.json"])
        imported=json.loads(data[f"runs/{run}/mean-imports.json"])
        need({"fsdmrg.ab","fsdmrg.paired","fsdmrg.checkpoint"}<=imported.keys() and
             all(k in src for k in imported.values()) and
             "spin_dmrg.charged_verify" not in imported,"unexpected modules")
        need(obs["job"]==job and obs["revision"]==SHA and obs["source"]==hashdata(data["inputs.sha256"])
             and obs["target"]==[2*n,*ROLES[run[0]][0]] and obs["run"]==run and
             obs["N"]==n and obs["g"]==G[n] and obs["parent"]==reference["job"]==index["job"] and
             obs["seal"]==index["runs"][run] and 0<obs["elapsed_s"]<=t["elapsed"] and
             logs[(run,"mean")].count("SCALAR ")==4,"wrong worker or generation")
        old=reference["tracks"][run]
        need(old["rounds"][-1]["manifest"]==obs["seal"]["manifest"],"different source state")
        err=compare(obs,old)
        cost=costs(t,job,rev,run,"mean",entry="scalar.py")
        combined=combine(old["first"],old["strict"],cost)
        qr=old["check"]
        tracks.append(dict(N=n,job=job,old_job=reference["job"],run=run,g=G[n],
                           manifest=obs["seal"]["manifest"],**obs["values"],slope=obs["slope"],**err,
                           max_error=max(map(abs,err.values())),qr_s=qr["wall_s"],read_s=cost["wall_s"],
                           qr_peak=qr["peak_gib"],read_peak=cost["peak_gib"],
                           qr_cpu_s=qr["cpu_s"],read_cpu_s=cost["cpu_s"],full_s=old["total"]["wall_s"],
                           recombined_s=combined["wall_s"],full_peak=old["total"]["peak_gib"],
                           recombined_peak=combined["peak_gib"],**obs["times"]))
    return dict(N=n,job=job,original=reference["job"],node=NODE,slurm_s=alloc["slurm_s"],
                cores=16,receipt=hashdata(raw),original_receipt=reference["receipt_sha256"]),tracks


def compare_costs(tracks):
    n=tracks[0]["N"]
    need([r["run"] for r in tracks]==order(n,"s1") and all(r["N"]==n for r in tracks),"incomplete set")
    baseline=sum(r["full_s"] for r in tracks if r["run"].endswith("a"))
    for m in ("22a","22r"):
        x=[r for r in tracks if r["run"][1:]==m]
        qr,mean,total,now=[sum(r[k] for r in x) for k in ("qr_s","read_s","full_s","recombined_s")]
        faster=all(r["read_s"]<r["qr_s"] for r in x)
        ratio=max(r["recombined_peak"]/r["full_peak"] for r in x)
        yield dict(N=n,mode=m,qr_s=qr,read_s=mean,saving=1-mean/qr,full_s=total,recombined_s=now,
                   same_solver_saving=1-now/total,vs_strict_qr_saving=1-now/baseline,
                   peak_ratio=ratio,max_gib=max(r["recombined_peak"] for r in x),
                   max_error=max(r["max_error"] for r in x),memory=ratio<=1.05,
                   material=ratio<=1.05 and faster and mean<=.8*qr)


def replay(paths):
    reference=read_all()
    locked=seals(reference)
    need(locked==read(LOCK),"changed input generations")
    data=dict(jobs=[],tracks=[],comparisons=[])
    for i,path in enumerate(paths):
        n=reference[i]["revision"]["N"]
        job,tracks=row(path,reference[i],locked[str(n)])
        data["jobs"].append(job)
        data["tracks"].extend(tracks)
        data["comparisons"].extend(compare_costs(tracks))
    return data


def verify(paths,write=False):
    data=replay(paths)
    print(*data["comparisons"],sep="\n")
    if len(paths)==3:
        for k,rows in data.items():
            buf=io.StringIO()
            w=csv.DictWriter(buf,fieldnames=list(rows[0]),lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
            raw=buf.getvalue().encode()
            f=OUT/(k+".csv")
            if write and not f.exists():
                with f.open("xb") as stream:
                    stream.write(raw)
            need(raw==f.read_bytes(),"changed "+k)
            print(k,len(rows),hashdata(raw))
    return data


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipts",nargs="+",type=Path)
    parser.add_argument("--write",action="store_true")
    a=parser.parse_args()
    need(1<=len(a.receipts)<=3,"N=6, then 8, then 10")
    verify(a.receipts,a.write)
