"""Retrospective check on the actual N14 continuation. Never update the old fit."""
from hashlib import sha256
from pathlib import Path
import argparse
import csv
import io
import json
import sys

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parent/"spectral_control")]
from budget import DEST,G14,PARTS,need,pair,single,match,archive,provisional
from cost_projection import anchor,estimate
from inputs import FINE,FINE_JOBS,OUT,RAW,SNAP,members,snapshot
from evidence import spectra
from decision import classify


def compare(files,snap):
    groups,_=spectra(files,snap)
    cfg={q["role"]:q for q in anchor()}
    observed=[]
    costs=[]
    for role,jid in FINE_JOBS.items():
        rows=groups["fine"][role]
        group=f"{FINE}/fine14/{role}"
        t=json.loads(files[f"{FINE}/logs/{jid}-{role}.json"])
        item,=[s for s in snap["items"] if str(s["job"])==jid]
        m=item["plan"]["caps"][role][-1]
        q=classify(role,rows,m)
        need(t==item["timer"] and t["returncode"]==0 and t["stage"]==role and
             t["job"]==jid and t["cores"]==32 and t["node"].startswith("example-node-384-") and
             t["elapsed"]>0 and t["peak_kib"]>0 and q["eligible"] and
             all(r["M"]==m and r["g"]==G14 for r in rows) and rows[-1]["stable"],
             "not an eligible 32-core raised run")
        use=sum(x["dmrg_s"]+x["measure_s"] for x in rows)
        need(0<use<=t["elapsed"]+1,"incomparable timings")
        if role=="pair":
            raw=files[f"{group}/checkpoints/generation_{2*len(rows):08d}/manifest.json"]
            observed.extend(pair(14,json.loads(raw)["history"],rows[-1],jid))
        else:
            observed.append(single(14,role,rows[-1],jid))
        h,u=estimate(14,m,cfg[role])
        rss=t["peak_kib"]/2**20
        costs.append(dict(job=jid,role=role,node=t["node"],M=m,actual=observed[-1]["actual"],
                          returns=len(rows),model_return_s=h*3600,observed_mean_s=use/len(rows),
                          observed_over_model_time=use/(len(rows)*3600*h),worker_s=t["elapsed"],
                          model_gib=u,observed_gib=rss,observed_over_model_rss=rss/u,
                          mean_cores=t["cpu_s"]/t["elapsed"]))
    need(tuple(x["role"] for x in observed)==PARTS,"spectrum missing")
    trained=list(match([*archive(),*provisional()]))
    accuracy=[]
    for point in observed:
        for metric in ("weight","angle"):
            spec,=[x for x in trained if x["N"]==14 and x["role"]==point["role"] and x["metric"]==metric]
            target=spec["target"]
            proxy=spec["M_equiv"]
            expected=target*(proxy/point["M"])**spec["p12"]
            accuracy.append(dict(job=point["source"],role=point["role"],metric=metric,M=point["M"],
                                 actual=point["actual"],equivalent_estimate=proxy,target_N12=target,
                                 predicted=expected,observed=point[metric],
                                 observed_over_model=point[metric]/expected,
                                 observed_over_target=point[metric]/target,at_target=point[metric]<=target))
    return dict(raised_costs=costs,raised_diagnostics=accuracy)


def check(write=False):
    data=compare(members(RAW.read_bytes()),snapshot((OUT/SNAP).read_bytes()))
    for key,rows in data.items():
        stream=io.StringIO()
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
        raw=stream.getvalue().encode()
        dst=DEST/(key+".csv")
        if write and not dst.exists():
            with dst.open("xb") as f:
                f.write(raw)
        need(dst.read_bytes()==raw,"changed "+key)
        print(key,len(rows),sha256(raw).hexdigest())


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    check(parser.parse_args().write)
