"""Verify the full-support native + graduated-tolerance transfer in both orders."""
import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from audit_support import decision
from audit_tolerance import BASE,emit,inspect,need,pairs,sha

OUT=BASE.parent/"pair_combined"
REV="9b29a4e97a8ca6a53161e2eecc3901e6d6b06877"
TRIALS=("z6a-44910","z8a-44911","z10a-44912")


def limits(n,workers,rounds):
    for worker in workers:
        mode=worker["mode"]
        native=mode.startswith("z")
        target=1e-6 if native else 1e-9
        rows=[r for r in rounds if r["mode"]==mode]
        need(len(rows)>=2 and worker["first_tol"]==target and worker["first_max_residual"]<=target and
             worker["strict_max_residual"]<=1e-9 and
             all(worker[x+"_max_added"]>0 for x in ("first","strict")) and
             all(row["native_rect"]==(4*(n-3) if native else 0) for row in rows) and
             len(rows)*2==worker["sweeps"] and rows[-1]["action"]=="finish",
             "wrong kernel, expansion or residual")
        if n==10:
            need(worker["first_max_added"]==worker["strict_max_added"]==2100,"incomplete expansion")


def replay():
    jobs,workers,rounds,comparisons=[],[],[],[]
    for n,name in zip((6,8,10),TRIALS):
        bill,w,r=inspect(OUT/(name+".tar.gz"),combined=True)
        need(name==bill["tag"]+"-"+bill["job"] and bill["N"]==n and bill["sha"]==REV,
             "wrong submission")
        limits(n,w,r)
        bill["receipt_verified"]=bill.pop("accepted")
        paired=list(pairs(w,r,policy="z"))
        bill["physics_and_memory"]=all(x["physics"] and x["memory"] for x in paired)
        jobs.append(bill)
        workers.extend(w)
        rounds.extend(r)
        comparisons.extend(paired)
    need(all(a["end"]<=b["start"] for a,b in zip(jobs,jobs[1:])),"overlap")
    result=decision(comparisons,"z")
    big=[w for w in workers if w["N"]==10]
    for key in ("sweep_s","env_s","solve_s","cpu_s","first_solve_s","strict_solve_s","peak_mib"):
        op=max if key=="peak_mib" else lambda vals:sum(vals)/2
        x,y=[op(w[key] for w in big if w["mode"].startswith(m)) for m in ("a","z")]
        result.update({"a_"+key:x,"z_"+key:y,"saving_"+key:1-y/x})
    return dict(jobs=jobs,workers=workers,rounds=rounds,comparisons=comparisons,outcome=[result])


def verify(write=False):
    data=replay()
    for k,v in data.items():
        raw=emit(v)
        f=OUT/(k+".csv")
        if write and not f.exists():
            with f.open("xb") as stream:
                stream.write(raw)
        need(f.read_bytes()==raw,"changed "+k)
        print(k,len(v),sha(raw))
    print(data["outcome"][0])


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    flags=ap.add_mutually_exclusive_group()
    flags.add_argument("--write",action="store_true")
    flags.add_argument("--json",action="store_true")
    args=ap.parse_args()
    if args.json:
        print(json.dumps(replay(),allow_nan=False))
    else:
        verify(args.write)
