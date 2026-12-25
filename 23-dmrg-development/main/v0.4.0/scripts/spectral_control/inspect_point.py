"""Read closed cal14/cal1416 worker outputs. No fitting, checkpoint writes or submissions."""
import argparse
import json
from pathlib import Path
import re

from decision import TARGET,MATCH,require
from report import decompose,digest,point,projection,read


def workers(folders):
    require(len(folders)==3,"expected pair, current and stress")
    tracks,caps,jobs={}, {}, {}
    systems=set()
    for role,path in zip(TARGET,folders):
        plan_path=path.parent/"plan.json"
        plan=read(plan_path)
        source=path/"result.json"
        doc=read(source)
        i,rows=doc["identity"],doc["rows"]
        require(i["role"]==role and i["plan"]==digest(plan_path) and
                i["N"]==plan["N"] and i["source"]==plan["source"] and
                i["g"]==plan["g"] and i["M"]==plan["caps"][role] and
                re.fullmatch("[0-9a-f]{64}",doc["manifest"]) and rows,"wrong input or job")
        require(i["penalty"]==(0. if role=="current" else 8.),"wrong penalty")
        if role!="pair":
            require(i["sector"]==([2,0,2] if role=="current" else [0,0,4]),"wrong charge sector")
        for ix,row in enumerate(rows,1):
            require(row==read(path/f"round-{ix}.json") and row["g"]==i["g"] and row["M"] in i["M"],
                    "inconsistent measurement history")
        require(rows[-1]["action"] in ("unresolved","finish"),"no terminal record")
        systems.add((i["N"],i["g"],i["source"]))
        tracks[role]=rows
        caps[role]=i["M"][-1]
        jobs[role]=dict(job=i["job"],sha256=digest(source),terminal=rows[-1]["action"])
    require(len(systems)==1,"incompatible solver, size or coupling")
    n,g,source=systems.pop()
    decisions,obs=point(tracks,caps)
    result=dict(N=n,g=g,source=source,jobs=jobs,caps=caps,checks=decisions,measured=obs,
                matched=(abs(obs["R"])<=MATCH if obs else None))
    if obs and min(abs(obs["dR"]),abs(obs["dF"]))>1e-8:
        result["tangent_only"]=projection(obs)
    return result


def inspect(a,raised=None):
    first=workers(a)
    result=dict(original=first)
    if raised:
        second=workers(raised)
        require(first["N"]==second["N"] and first["g"]==second["g"] and
                first["source"]==second["source"] and
                all(first["caps"][k]<=second["caps"][k] for k in TARGET) and
                first["caps"]!=second["caps"],"not the same point with increasing caps")
        result["raised"]=second
        if all("tangent_only" in s for s in (first,second)):
            result["differences"]=decompose("raised",first["measured"],second["measured"])
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("workers",type=Path,nargs=3,metavar="WORKER")
    p.add_argument("--raised",type=Path,nargs=3,metavar=("PAIR","J","T"))
    args=p.parse_args()
    print(json.dumps(inspect(args.workers,args.raised),indent=2,allow_nan=False))
