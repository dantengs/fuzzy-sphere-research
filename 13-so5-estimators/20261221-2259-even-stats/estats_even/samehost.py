"""Pair the old and new estimators on the exact same EPYC9755 node.
Input data consist solely of N=5 MC thirds, their hashes and the 43301 MC refits.
"""
from pathlib import Path
import hashlib
import json
import sys
import numpy as np

sys.path.insert(0,"estats/v1")
from audit import load_route

out = Path(sys.argv[1])
prev = Path("estats_even/job-43301")
receipt = json.loads((prev/"receipt.json").read_text())
src = Path("score/fresh01/aggregate/thirds.npz")
if hashlib.sha256(src.read_bytes()).hexdigest() != receipt["inputs"]["thirds"]:
    raise ValueError("changed_input")
route = load_route()
old = json.loads((prev/"sealed/evidence.json").read_text())["groups"]
report = {}
with np.load(src,allow_pickle=False) as f:
    for seg in ("B1","B3"):
        c, j = f[seg+"_conn"].real, f[seg+"_j"].real
        if c.shape != (65,12,3,3) or j.shape != (65,12):
            raise ValueError("wrong_layout")
        result = route.extract_mc(c[0],j[0],c[1:],j[1:])
        source = old[seg]["extraction"]
        checks = {}
        for obj in (result,source):
            if [(r["index"],r["source_row"]) for r in obj["deletions"]] != [(i,i+1) for i in range(64)]:
                raise ValueError("row_order")
        for name in ("J","S","ratio"):
            def fields(obj):
                return [obj[name]]+[r[name] for r in obj["deletions"]]
            def values(group):
                key = "ratio" if name=="ratio" else "gap"
                return np.array([[row["windows"][k][key] for k in ("early","main","late")]
                                 for row in group],dtype=float)
            a,b = fields(result),fields(source)
            checks[name] = dict(identical=json.loads(json.dumps(a, allow_nan=False,
                                                         default=lambda x:x.tolist()))==b,
                                max_abs=float(np.max(abs(values(a)-values(b)))))
        report[seg] = checks
ok = all(v["identical"] and v["max_abs"]==0 for checks in report.values() for v in checks.values())
with (out/"pair.json").open("x") as f:
    json.dump(dict(passed=ok, checks=report, rows=65, same_input=True, aligned=True),
              f, allow_nan=False, indent=2)
if not ok:
    raise ValueError("same_node_mismatch")
