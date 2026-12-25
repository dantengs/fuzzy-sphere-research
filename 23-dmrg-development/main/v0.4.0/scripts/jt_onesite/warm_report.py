"""Offline audit of the separate threshold and KeepOne controls, on DMRG receipts only."""
import argparse
import csv
from hashlib import sha256
import io
import json

from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from policy import BASE,ROLES,need
from trial import audit,compact

OUT=BASE/"jt_warm_policy"
REVISION="21ff391be35468c9ca5026362b2ce224f15f9217"
CASES=(("w6a","44875",6,"both"),("w8a","44876",8,"both"),("w10a","44877",10,"s1"))


def validation(records):
    need(len(records)==len(CASES),"missing a complete size")
    live={"22k","22r"}
    for r,(tag,job,n,group) in zip(records,CASES):
        i=r["revision"]
        need(i["sha"]==REVISION and i["tag"]==tag and r["job"]==job and i["N"]==n and
             i["group"]==group and set(r["variants"])==live,"wrong job or strategy")
        need({role+mode for role in ROLES for mode in live|{"22a"}}==set(r["tracks"]),
             "control absent or counted twice")
        for mode,x in r["variants"].items():
            ok=all(x["tests"].values())
            keep=not any(x["sectors"][role+"_strict"]["removed"] for role in ROLES)
            mem=all(x["by_role"][role]["ratios"]["total"]["peak_ratio"]<=1.05 for role in ROLES)
            need((ok,keep,mem)==(x["physics"],x["support"],x["peak_ok"]),"wrong screening flags")
            for m in ("22a",mode):
                tracks=[r["tracks"][role+m] for role in ROLES]
                total=x["points"][m]["total"]
                need(abs(sum(t[p]["wall_s"] for t in tracks for p in ("first","strict","check"))
                         -total["wall_s"])<1.e-7 and
                     max(t["total"]["peak_gib"] for t in tracks)==total["peak_gib"],
                     "timing or peak mismatch")
            saving=1-x["points"][mode]["total"]["wall_s"]/x["points"]["22a"]["total"]["wall_s"]
            need(abs(saving-x["ratios"]["total"]["saving"])<1e-12 and
                 x["material"]==(ok and keep and mem and n==10 and saving>=.2),"incorrect decision")
            if not ok or not keep:
                live.remove(mode)


def pair_rows(records):
    for r in records:
        for mode,x in sorted(r["variants"].items()):
            base,candidate=[x["points"][m] for m in ("22a",mode)]
            row=dict(N=r["revision"]["N"],job=r["job"],candidate=mode,
                     physics=x["physics"],support=x["support"],peak_ok=x["peak_ok"],
                     material=x["material"],failed_tests=" ".join(k for k,v in x["tests"].items() if not v),
                     delta_F=x["response_delta"]["F"],delta_dF=x["response_delta"]["dF"])
            for stage in ("first","strict","solve","check","total"):
                row[stage+"_control_s"]=base[stage]["wall_s"]
                row[stage+"_candidate_s"]=candidate[stage]["wall_s"]
                row[stage+"_saving"]=x["ratios"][stage]["saving"]
            for label,p in (("control",base),("candidate",candidate)):
                for k in ("cpu_s","reserved_core_h","peak_gib"):
                    row[label+"_"+k]=p["total"][k]
            for role in ROLES:
                d=x["by_role"][role]
                row[role+"_peak_ratio"]=d["ratios"]["total"]["peak_ratio"]
                for k in ("E","L2","C2","slope"):
                    row[role+"_delta_"+k]=d["delta"][k]
                for phase in ("first","strict"):
                    row[role+"_"+phase+"_removed"]=x["sectors"][role+"_"+phase]["removed"]
            yield row


def tracks(records):
    # The 22a control is shown once per comparison. Do not sum these rows
    # across comparisons. Actual billed jobs are summarized separately.
    for r in records:
        for mode,x in sorted(r["variants"].items()):
            group={k:t for k,t in r["tracks"].items() if k[1:] in ("22a",mode)}
            for item in compact([dict(r,**x,tracks=group)]):
                yield dict(comparison=mode,**item)


def allocations(records):
    for r in records:
        runs=list(r["tracks"].values())
        a=r["allocation"]
        seconds=sum(t["total"]["wall_s"] for t in runs)
        need(seconds<=a["slurm_s"]+1,"process time outside job")
        yield dict(N=r["revision"]["N"],job=r["job"],node=a["node"],cores=a["cores"],
                   slurm_s=a["slurm_s"],reserved_core_h=a["slurm_s"]*a["cores"]/3600,
                   unique_workers=len(runs),process_s=seconds,peak_gib=max(t["total"]["peak_gib"] for t in runs),
                   receipt=r["receipt_sha256"])


def table(rows):
    rows=list(rows)
    stream=io.StringIO()
    w=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return stream.getvalue().encode()


def read_all():
    records=[audit(OUT/(tag+"-"+job+".tar.gz"),True) for tag,job,_,_ in CASES]
    validation(records)
    return records


def report(write=False):
    records=read_all()
    outputs={"comparisons.csv":table(pair_rows(records)),"tracks.csv":table(tracks(records)),
             "jobs.csv":table(allocations(records)),
             "summary.json":(json.dumps(records,sort_keys=True,allow_nan=False,indent=1)+"\n").encode()}
    for name,data in outputs.items():
        path=OUT/name
        if write and not path.exists():
            with path.open("xb") as f:
                f.write(data)
        need(path.read_bytes()==data,"changed "+name)
        print(name,sha256(data).hexdigest())


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write",action="store_true")
    report(p.parse_args().write)
