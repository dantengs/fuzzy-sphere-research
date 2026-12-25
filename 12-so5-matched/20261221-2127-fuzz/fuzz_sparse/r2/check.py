"""Read locked reference only AFTER worker exit. Never print any energies."""
import csv
import hashlib
import json
import math
from pathlib import Path

reference = Path("../../../fuzz/r1/43179/cold.sealed.tsv")
digest = "da15cc72a04f94d9a05c5de123799b4ae8f25ed1d922eeec90a8e7786f957110"
if hashlib.sha256(reference.read_bytes()).hexdigest() != digest:
    raise RuntimeError("reference fingerprint")

with reference.open() as f:
    rows = [tuple(map(float, r)) for r in list(csv.reader(f, delimiter="\t"))[1:]]
if len(rows) != 2420 or not all(math.isfinite(v) for row in rows for v in row):
    raise RuntimeError("missing or nonfinite reference")
rows.sort()
ground, ll, cc, parity, rel = rows[0]
if (ll, cc, rel) != (0, 0, 1) or rows[1][0] - ground <= 1e-9:
    raise RuntimeError("reference ground state")
if not all(a * parity == b for _, _, _, a, b in rows):
    raise RuntimeError("reference parity")

def gap(l2, c2, multiplicity):
    values = [e-ground for e, l, c, _, r in rows[1:] if (l, c, r) == (l2, c2, 1)]
    cluster = [e for e in values if abs(e-values[0]) <= 1e-9]
    if len(cluster) != multiplicity:
        raise RuntimeError("reference multiplicity")
    return math.fsum(cluster)/len(cluster)

s = gap(0, 0, 1)
j = gap(2, 3, 2)
truth = dict(E0=ground, S=s, J=j, Delta=2*s/j)
flags = {}
for name in ("start1", "start2"):
    record = json.loads(Path(name+".sealed.json").read_text())
    if set(record) != set(truth):
        raise RuntimeError("wrong prediction fields")
    for key, target in truth.items():
        error = abs(record[key]-target)
        flags[name+"_"+key+"_abs_lt_1e-10"] = math.isfinite(error) and error < 1e-10
        flags[name+"_"+key+"_abs_lt_1e-11"] = math.isfinite(error) and error < 1e-11
    flags[name+"_ratio_consistent"] = abs(record["Delta"]-2*record["S"]/record["J"]) < 1e-12
flags["gate_pass"] = all(ok for k,ok in flags.items() if not k.endswith("1e-11"))
with open("comparison.json","x") as f:
    json.dump(flags, f, sort_keys=True, indent=2)
if not flags["gate_pass"]:
    raise SystemExit(1)
