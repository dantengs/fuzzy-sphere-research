"""Report medians only after all registered replays and timings."""
import json
import statistics
import sys

with open(sys.argv[1]) as f:
    rows = [json.loads(line) for line in f]
checks = [x["replay"] for x in rows if x.get("bitwise")]
runs = [x for x in rows if "round" in x]
if checks != list(range(4)) or [(x["round"],x["legacy"]) for x in runs] != [
        (i, (i+j+1)%2) for i in range(7) for j in (0,1)]:
    raise ValueError("incomplete validation/timing")
for x in runs:
    if x["profile"]["qr_calls"] == 0:
        raise ValueError("no QR")
stats = {}
for key in ("total_s","propagation_s","layer_guard_s","local_s","history_s","collective_s","rng_s"):
    timings = [[1000/3*(x[key] if key=="total_s" else x["profile"][key])
                for x in runs if x["legacy"]==flag] for flag in (1,0)]
    old, new = map(statistics.median,timings)
    stats[key[:-2]] = dict(original_ms=old, candidate_ms=new, ratio=old/new,
                           faster_pairs=sum(a>b for a,b in zip(*timings)))
stats["faster"] = all(stats[k]["ratio"]>1 for k in ("total","propagation"))
print(json.dumps(stats,indent=2))
