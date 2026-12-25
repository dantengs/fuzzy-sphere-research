"""K02b (N-general copy; target_frontier None with nt==target_dim means complete target space). Per-eigenstate test of ||P s||^2 - ||K s||^2 = 6*Delta for every source column of the N=10 KK export.

Uses only the saved exports (no cluster): edges O1,O2 [nt,ns], G[2,2,ns] (float64 LE column-major), the same calibrated
generator c1*O1+c2*O2, and the same definitions as n10_exact_image.jl (K: E_t < E_s - atol, Z: |E_t - E_s| <= atol,
P = G s - K s - Z s, so ||P s||^2 = ||G s||^2 - 2 Re <G s|W> + ||W||^2 with W = K s + Z s).
Run:  python -X utf8 k02b_percolumn.py EXPORT_N10_DIR OUT_DIR
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np

exp = Path(sys.argv[1])
out = Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
meta = json.load(open(exp / "meta.json", encoding="utf8"))
cal = meta["calibration"]
alpha, E0 = float(cal["alpha"]), float(cal["E0"])
c1, c2 = (float(x) for x in cal["coefficients"])
edges = {(e["a"], e["b"], e["li"], e["lf"]): e for e in meta["edges"]}


def load_edge(e):
    nt, ns = int(e["nt"]), int(e["ns"])
    raw = np.fromfile(exp / e["bin"], dtype="<f8")
    assert raw.size == 2 * nt * ns + 4 * ns, (e["key"], raw.size)
    O1 = raw[: nt * ns].reshape((nt, ns), order="F")
    O2 = raw[nt * ns : 2 * nt * ns].reshape((nt, ns), order="F")
    G = raw[2 * nt * ns :].reshape((2, 2, ns), order="F")
    return O1, O2, G


rows = []
blocks = sorted({(a, b, li) for (a, b, li, lf) in edges})
for (a, b, li) in blocks:
    req = [1] if li == 0 else [li - 1, li, li + 1]
    if not all((a, b, li, lf) in edges for lf in req):
        continue
    e0 = edges[(a, b, li, req[0])]
    sE = np.array(e0["source_E"], float)
    sC2 = np.array(e0["source_C2"], float)
    ns = sE.size
    K2 = np.zeros(ns)
    P2 = np.zeros(ns)
    G2 = np.zeros(ns)
    guard = np.ones(ns, bool)
    margin = np.full(ns, np.inf)
    for lf in req:
        e = edges[(a, b, li, lf)]
        O1, O2, G = load_edge(e)
        tE = np.array(e["target_E"], float)
        atol = float(e["energy_atol"])
        M = c1 * O1 + c2 * O2
        Gfull = c1 * c1 * G[0, 0] + c1 * c2 * (G[0, 1] + G[1, 0]) + c2 * c2 * G[1, 1]
        low = tE[:, None] < sE[None, :] - atol
        z = np.abs(tE[:, None] - sE[None, :]) <= atol
        W = M * (low | z)
        w = (2 * lf + 1) / (2 * li + 1)
        K2 += w * np.sum((M * low) ** 2, axis=0)
        P2 += w * (Gfull - 2 * np.sum(M * W, axis=0) + np.sum(W**2, axis=0))
        G2 += w * Gfull
        fr = float("inf") if e["target_frontier"] is None and int(e["nt"]) == int(e["target_dim"]) else float(e["target_frontier"])
        guard &= sE + atol < fr
        margin = np.minimum(margin, (fr - sE) * alpha)  # distance to frontier in Delta units
    for i in range(ns):
        D = alpha * (sE[i] - E0)
        rows.append(dict(a=a, b=b, L=li, idx=i, C2=round(sC2[i], 3), Delta=D, K2=K2[i], P2=P2[i], G2=G2[i],
                         P_minus_K=P2[i] - K2[i], six_Delta=6 * D,
                         ratio=(P2[i] - K2[i]) / (6 * D) if D > 0.05 else float("nan"),
                         resid=P2[i] - K2[i] - 6 * D, guarded=bool(guard[i]), margin_Delta=float(margin[i])))

cols = list(rows[0].keys())
with open(out / "k02b_percolumn.csv", "w", newline="", encoding="utf8") as f:
    wr = csv.DictWriter(f, fieldnames=cols)
    wr.writeheader()
    wr.writerows(rows)

g = [r for r in rows if r["guarded"] and not np.isnan(r["ratio"])]
print("blocks", len(blocks), "columns", len(rows), "guarded with Delta>0.05:", len(g))


def stats(sel, label):
    r = np.array([x["ratio"] for x in sel])
    if r.size == 0:
        print(label, "none")
        return
    q = np.percentile(r, [10, 25, 50, 75, 90])
    print(f"{label:34s} n={r.size:4d}  ratio median {q[2]:.4f}  IQR [{q[1]:.4f},{q[3]:.4f}]  10-90% [{q[0]:.4f},{q[4]:.4f}]")


stats(g, "all guarded")
for L in range(0, 5):
    stats([x for x in g if x["L"] == L], f"L={L}")
for c in sorted({x["C2"] for x in g}):
    sel = [x for x in g if x["C2"] == c]
    if len(sel) >= 5:
        stats(sel, f"C2={c}")
for lo, hi in ((0, 2), (2, 3.5), (3.5, 5), (5, 6.5), (6.5, 99)):
    stats([x for x in g if lo <= x["Delta"] < hi], f"Delta in [{lo},{hi})")
# low-lying controls: first few states of s0_s0 L0, L1
print("--- lowest states, s0_s0 (a=b=0)")
for r in sorted([x for x in rows if x["a"] == 0 and x["b"] == 0 and x["L"] in (0, 1, 2)], key=lambda x: (x["L"], x["Delta"]))[:0]:
    pass
for L in (0, 1, 2):
    sel = sorted([x for x in rows if x["a"] == 0 and x["b"] == 0 and x["L"] == L], key=lambda x: x["Delta"])[:6]
    for x in sel:
        print(f"L={L} C2={x['C2']:7.3f} Delta={x['Delta']:8.4f} K2={x['K2']:10.4g} P-K={x['P_minus_K']:9.4f} 6D={x['six_Delta']:8.4f} resid={x['resid']:9.4f} guard={x['guarded']}")
