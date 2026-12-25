"""Cross-sector test of the CG factors on production data.

The same physical channel (N, insertion, rank, X multiplet, Z multiplet) is measured in several SO(4) sectors
(s0_s0, s1_s1, s2_s2, half), each divided by its own CG factor.  If every factor is right, lambda_iso agrees.
Only clean modes (sigmaE <= 1e-6 on both sides), normalisation ok, CG supported, |lambda| > 1e-6.
States are matched by (C2, L, Delta to 1e-6); the s0_s0 factors are independently verified separately.
"""
import sys
from collections import defaultdict
import numpy as np, pandas as pd

df = pd.read_csv(sys.argv[1], low_memory=False)
ok = (df.normalization_status == "ok") & (df.cg_status == "supported") & \
     (df.X_sigmaE.abs() <= 1e-6) & (df.Z_sigmaE.abs() <= 1e-6) & (df.lambda_iso_magnitude.abs() > 1e-6)
d = df[ok].copy()
d["Xk"] = d.X_Delta.round(6); d["Zk"] = d.Z_Delta.round(6)
key = ["N", "insertion", "rank", "X_C2", "X_L", "Xk", "Z_C2", "Z_L", "Zk"]
groups = 0; worst = 0.0; per_cg = defaultdict(list); bad = []
for k, g in d.groupby(key):
    secs = g.groupby(["namespace", "sector"]).lambda_iso_magnitude.median()
    if len(secs) < 2:
        continue
    groups += 1
    ref = float(np.median(secs.values))
    for (ns, sec), v in secs.items():
        r = abs(v / ref - 1)
        worst = max(worst, r)
        cgkey = g[(g.namespace == ns) & (g.sector == sec)].cg_key.iloc[0] if "cg_key" in g else f"{sec}"
        per_cg[(ns, sec, int(k[3]), k[1], int(k[6]))].append(r)
        if r > 1e-8:
            bad.append((k, ns, sec, v, ref, r))
print(f"channels measured in >= 2 sectors: {groups}; max relative spread {worst:.2e}")
print("per (namespace, sector, X_C2, insertion, Z_C2): n, max relative deviation from the channel median")
cover = set()
for (ns, sec, xc, ins, zc), rs in sorted(per_cg.items()):
    cover.add((sec, xc, ins, zc))
    print(f"  {ns:20s} {sec:6s} X_C2={xc:2d} {ins:8s} Z_C2={zc:2d}  n={len(rs):4d}  max={max(rs):.1e}")
print("deviations > 1e-8:", len(bad))
for b in bad[:15]:
    print("  ", b)
# which supported CG keys of the table are exercised by a cross-sector comparison
used = df[(df.cg_status == "supported")].groupby(["sector", "X_C2", "insertion", "Z_C2"]).size()
tested = sum(1 for k in used.index if (k[0], int(k[1]), k[2], int(k[3])) in cover)
print(f"supported (sector, X_C2, insertion, Z_C2) combinations in the data: {len(used)}; covered by a cross-sector test: {tested}")
