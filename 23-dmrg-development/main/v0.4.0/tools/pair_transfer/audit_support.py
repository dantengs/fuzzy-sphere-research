"""Replay support and enrichment trials, keeping paired process costs separate."""
from pathlib import Path
from datetime import datetime
import argparse
import json
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from audit_tolerance import BASE,emit,inspect,need,pairs,sha
from audit_transfer import anchor,listed,unpack

OUT=BASE.parent/"pair_support"
FAILED="su6a-44880.tar.gz"
SERIES={
    "c":("5fb5caf92d6b78ea7070df26011111f52b1e88ae",("su6b-44881","su8a-44882","su10a-44883")),
    "d":("e6dbf4b03c9f91ee3b2bcbdfafb3112c10bb3660",("so6a-44886","so8a-44888","so10a-44891")),
    "e":("50a37331541f2f010adde13a93126f1dafe10e29",("se6a-44896","se8a-44897","se10a-44898")),
}


def rejected():
    raw=(OUT/FAILED).read_bytes()
    need(sha(raw)=="5931943cb237230b6a4a7dea013f65624100bcf3ce55d5a7ce00e226a5cc872d","failed job changed")
    f=unpack(raw)
    need(listed(f["receipts.sha256"])=={k:sha(v) for k,v in f.items() if k!="receipts.sha256"},
         "failed receipt mismatch")
    meta=dict(k.split("=",1) for k in f["logs/44880.final"].decode().split() if "=" in k)
    i=json.loads(f["revision.json"])
    log=f["logs/path-44880.out"]
    need(meta["JobId"]=="44880" and meta["JobState"]=="FAILED" and meta["ExitCode"]=="1:0"
         and meta["WorkDir"]==anchor.SUPPORT_BASE+"/su6a" and meta["NodeList"]==anchor.SUPPORT_NODE
         and i["sha"]=="2a2fa48101801459eab28d6cf840e595600e5e07" and
         b"ImportError: cannot import name 'exchange'" in log and b"SWEEP " not in log
         and not any(path.endswith("result.json") for path in f),"wrong failed launch")
    elapsed=(datetime.fromisoformat(meta["EndTime"])-datetime.fromisoformat(meta["StartTime"])).total_seconds()
    return dict(job="44880",N=6,tag="su6a",sha=i["sha"],receipt=sha(raw),accepted=False,
                start=meta["StartTime"],end=meta["EndTime"],node=meta["NodeList"],
                slurm_s=elapsed,physical_core_h=int(meta["CPUs/Task"])*elapsed/3600)


def decision(rows,mode):
    need(mode in SERIES or mode=="z","unknown mode")
    need([(r["N"],r["baseline"],r["mode"]) for r in rows]==
         [(n,"a1",mode+"2") for n in (6,8,10)]+[(10,"a4",mode+"3")],"missing paired order")
    need(all(x["physics"] and x["memory"] for x in rows[:2]),"not eligible for N=10")
    big=rows[2:]
    base=sum(x["baseline_s"] for x in big)
    trial=sum(x["trial_s"] for x in big)
    passed=all(r["physics"] and r["memory"] for r in big)
    faster=all(x["trial_s"]<x["baseline_s"] for x in big)
    return dict(N=10,policy=mode,original_s=base/2,candidate_s=trial/2,saving=1-trial/base,
                both_faster=faster,physics_and_memory=passed,eligible=passed and faster and trial<=.9*base)


def series(policy):
    jobs,workers,rounds,diffs=[],[],[],[]
    revision,cases=SERIES[policy]
    opts={"policy":policy}
    for name in cases:
        job,w,r=inspect(OUT/(name+".tar.gz"),**opts)
        need(job["sha"]==revision and name==job["tag"]+"-"+job["job"],"different job")
        compared=list(pairs(w,r,**opts))
        # Generic allocation.accepted refers to a usable scheduler receipt.
        # Name the columns so it cannot be mistaken for a physical decision.
        job["receipt_verified"]=job.pop("accepted")
        job["physics_and_memory"]=all(q["physics"] and q["memory"] for q in compared)
        jobs.append(job)
        workers.extend(w)
        rounds.extend(r)
        diffs.extend(compared)
    need(all(a["end"]<=b["start"] for a,b in zip(jobs,jobs[1:])),"overlap within one series")
    return dict(jobs=jobs,workers=workers,rounds=rounds,comparisons=diffs,outcome=[decision(diffs,policy)])


def tables():
    failure=rejected()
    blocks={name:series(name) for name in SERIES}
    need(failure["end"]<=blocks["c"]["jobs"][0]["start"] and
         len(set(anchor.NODES.values()))==len(blocks) and
         all({j["node"] for j in items["jobs"]}=={anchor.NODES[mode]} for mode,items in blocks.items()),
         "unexpected overlap or placement")
    data={"failed":[failure]}
    for name,items in blocks.items():
        for key,rows in items.items():
            data.setdefault(key,[]).extend(dict(r,policy=name) for r in rows)
    return data


def audit(write=False):
    data=tables()
    for key,table in data.items():
        raw=emit(table)
        path=OUT/(key+".csv")
        if write and not path.exists():
            with path.open("xb") as stream:
                stream.write(raw)
        need(path.read_bytes()==raw,"changed "+key)
        print(key,len(table),sha(raw))
    print(*data["outcome"],sep="\n")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    select=ap.add_mutually_exclusive_group()
    select.add_argument("--write",action="store_true")
    select.add_argument("--series-json",choices=tuple(SERIES),help="verified measurements, including negative results")
    args=ap.parse_args()
    if args.series_json:
        print(json.dumps(series(args.series_json),allow_nan=False))
    else:
        audit(args.write)
