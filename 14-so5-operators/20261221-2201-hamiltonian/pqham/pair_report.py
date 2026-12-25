"""Check the locked shadow and AB BA AB replay order before reporting timings."""
import json
from pathlib import Path
from statistics import median
import sys


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def checked(root, order):
    rows = json.loads((root/"timing.json").read_bytes())
    require([r["name"] for r in rows]==[f"{i:02d}-{b}" for i,b in enumerate(order)],"order")
    for row in rows:
        label = row["name"]
        result = json.loads((root/(label+".check.json")).read_bytes())
        receipt = json.loads((root/(label+".json")).read_bytes())
        require(result==dict(bitwise=True,differences=[],fields=60,storage=True,inputs=True),
                "full replay differs")
        require(row["bitwise"] and row["arrays"]==60 and row["solver"]["sweeps"]==1600
                and row["solver"]["measurements"]==288 and row["solver"]["resumed"]==0
                and len(row["affinity"])==1 and row["affinity"]==rows[0]["affinity"]
                and receipt["log"]["node"].split(".")[0]=="example-node-384-0"
                and receipt["log"]["solver"]==row["solver"],"wrong replay or CPU")
    return rows


def metrics(row):
    values = {key:row[key] for key in ("wall_s","cpu_s","user_s","sys_s","launch_s",
                                       "max_rss_kib","block_in","block_out")}
    t = row["solver"]
    values.update({key:value for key,value in t.items() if key.endswith("_s")})
    values.update({key:value for key,value in t["sampling_profile"].items() if key.endswith("_s")})
    return values


def describe(x):
    return dict(median=median(x),min=min(x),max=max(x))


def main():
    shadow = checked(Path(sys.argv[1]),["shadow"])[0]
    audit = shadow["overlap_audit"]
    profile = shadow["solver"]["sampling_profile"]
    require(audit["passed"]==audit["checked"]>0 and audit["mismatched"]==0
            and audit["passed"]+audit["fallback"]==1920000 and
            profile["r_shadow_checks"]==profile["r_screen_pass"]>0 and
            profile["r_shadow_mismatches"]==0 and profile["r_screen_mode"]==2,"shadow")
    if len(sys.argv)==2:
        print("shadow verified",audit,flush=True)
        return
    root = Path(sys.argv[2])
    rows = checked(root,["solver","combined","combined","solver","solver","combined"])
    pairs = [(rows[i],rows[j]) for i,j in ((0,1),(3,2),(4,5))]
    comparison = {}
    for a,b in pairs:
        orig = a["solver"]["sampling_profile"]
        fast = b["solver"]["sampling_profile"]
        require(orig["svd_calls"]-fast["svd_calls"]==audit["passed"],"unexpected SVD count")
    for key in metrics(rows[0]):
        a,b = zip(*[(metrics(x)[key],metrics(y)[key]) for x,y in pairs])
        comparison[key] = dict(solver=describe(a),combined=describe(b),
                               speedup=median(a)/median(b) if min(b)>0 and key.endswith("_s") else None,
                               pair_wins=[y<x for x,y in zip(a,b)])
    report = dict(order="AB BA AB",A="solver",B="combined",shadow=audit,metrics=comparison,
                  affinity=rows[0]["affinity"],bitwise=True)
    with (root/"summary.json").open("x") as f:
        json.dump(report,f,indent=2,allow_nan=False)
    print(json.dumps(comparison["wall_s"]))


if __name__=="__main__":
    main()
