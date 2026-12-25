"""Read only the sealed new and historical predictions and their blind inputs."""
import json
from pathlib import Path
import numpy as np

old = Path("score/fresh01")
new = Path("sameven/replay5")
with np.load(new/"inputs.npz",allow_pickle=False) as a, np.load(old/"aggregate/blind/mc.npz",allow_pickle=False) as b:
    inputs = (set(a.files) == set(b.files) == {"c","j","loo_c","loo_j"}
              and all(a[k].dtype==b[k].dtype and np.array_equal(a[k],b[k]) for k in a.files))
pred = (new/"mc.json").read_bytes()
original = (old/"pred-E/mc.json").read_bytes()
x, y = json.loads(pred), json.loads(original)
checks = dict(blind_handoff=inputs, complete_bytes=pred==original,
              alignment=[(d["index"],d["source_row"]) for d in x["deletions"]]==[(i,i+1) for i in range(64)],
              every_deletion=x["deletions"] == y["deletions"],
              direction_and_condition=x["S"]["anchor"]==y["S"]["anchor"])
for k in ("S","J","ratio"):
    checks[k+"_errors_and_signal"] = x[k]["mc"] == y[k]["mc"]
    checks[k+"_windows"] = x[k]["windows"] == y[k]["windows"]
    checks[k+"_decision"] = all(x[k][q]==y[k][q] for q in ("accepted","reasons"))
with (new/"review.json").open("x") as f:
    json.dump(dict(passed=all(checks.values()),checks=checks), f, indent=2)
