import sys
import numpy as np, pandas as pd
df = pd.read_csv(sys.argv[1], low_memory=False)
ok = (df.normalization_status == "ok") & (df.cg_status == "supported") & \
     (df.X_sigmaE.abs() <= 1e-6) & (df.Z_sigmaE.abs() <= 1e-6) & (df.lambda_iso_magnitude.abs() > 1e-6)
d = df[ok].copy(); d["Xk"] = d.X_Delta.round(6); d["Zk"] = d.Z_Delta.round(6)
key = ["N", "insertion", "rank", "X_C2", "X_L", "Xk", "Z_C2", "Z_L", "Zk"]
cover = set()
for k, g in d.groupby(key):
    s = g.groupby(["namespace", "sector"]).size()
    if len(s) >= 2:
        for ns, sec in s.index: cover.add((sec, int(k[3]), k[1], int(k[6])))
sup = df[df.cg_status == "supported"]
rows = sup.groupby(["sector", "X_C2", "insertion", "Z_C2", "X_rep", "insertion_rep", "Z_rep"]).agg(
    rows=("raw_row_id", "size"), publishable=("physical_publication_allowed", lambda x: int(x.astype(str).eq("True").sum())),
    cg=("cg_iso", "first")).reset_index()
rows["covered"] = [(a, int(b), c, int(e)) in cover for a, b, c, e in zip(rows.sector, rows.X_C2, rows.insertion, rows.Z_C2)]
s0_indep = {"1", "5", "14", "30", "55"}
rows["s0_s0_independent"] = [(s == "s0_s0" and {str(x), str(o), str(z)} <= s0_indep) for s, x, o, z in zip(rows.sector, rows.X_rep, rows.insertion_rep, rows.Z_rep)]
u = rows[~rows.covered]
print(u.to_string(index=False))
print("uncovered:", len(u), "of which independently recomputed (s0_s0):", int(u.s0_s0_independent.sum()),
      "| rows", int(u.rows.sum()), "publishable rows", int(u.publishable.sum()))
