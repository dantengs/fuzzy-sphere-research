"""Probe 2: Delta L = 0 convention, guarded-row sign determination and its consistency."""
import sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from coh_gauge import blocks, indexed, deltas, L, match_rows  # noqa  (re-runs probe 1 output)

print("\n== Delta L = 0 reused edges: A[t,s]/A[s,t]")
for a, out in sorted(indexed.items()):
    item = out.get(L(a))
    if item is None or item["edge"]["target_status"] != "reused_run_window":
        continue
    A = item["matrix"]
    big = np.abs(A) > 1e-2 * np.abs(A).max()
    both = big & big.T
    r = A[both] / A.T[both]
    print(a, "n", both.sum(), "ratio range", r.min(), r.max())

print("\n== guarded row signs from reverse reused edges")
sigma = {}
for T in sorted({it["target"] for out in indexed.values() for it in out.values()
                 if it["edge"]["target_status"] == "guarded_lowest_window" and it["target"] in blocks}):
    est = {}
    for a, out in indexed.items():
        item = out.get(L(T))
        if item is None or item["target"] != T or a == T:
            continue
        rev = indexed[T].get(L(a))
        if rev is None or rev["edge"]["target_status"] != "reused_run_window":
            continue
        rows = match_rows(item)           # guarded T rows -> T block positions
        A, B = item["matrix"], rev["matrix"]  # A[T_g, a_s], B[a_s, T_blk]
        for j, t in enumerate(rows):
            if t < 0:
                continue
            x, y = A[j, :], B[:, t]
            # least squares sign: sigma_t = -sign(<x,y>) with x = sigma * (-c) * y
            dot = float(x @ y)
            est.setdefault(j, []).append((a, -np.sign(dot), abs(dot) / max(np.linalg.norm(x) * np.linalg.norm(y), 1e-300),
                                          np.linalg.norm(x)))
    rows = match_rows(next(it for out in indexed.values() for it in out.values() if it["target"] == T
                           and it["edge"]["target_status"] == "guarded_lowest_window"))
    n_match = int((rows >= 0).sum())
    agree = bad = single = 0
    worst = 1.0
    for j, lst in est.items():
        s = {e[1] for e in lst if e[3] > 1e-6}
        if len(s) > 1:
            bad += 1
        elif len(lst) > 1:
            agree += 1
        else:
            single += 1
        for e in lst:
            if e[3] > 1e-6:
                worst = min(worst, e[2])
    print(T, "guarded rows", len(rows), "matched", n_match, "estimated", len(est),
          "two-source agree", agree, "conflict", bad, "single", single, "min |cos|", round(worst, 9))
    sig = {}
    for j, lst in est.items():
        good = [e for e in lst if e[3] > 1e-6]
        if good:
            sig[j] = good[0][1]
    sigma[T] = (rows, sig)

print("\n== Delta L = 0 guarded edges after sign alignment: W[t,s] vs W[s,t]")
for T, (rows, sig) in sigma.items():
    item = indexed.get(T, {}).get(L(T))
    if item is None or item["edge"]["target_status"] != "guarded_lowest_window":
        continue
    A = item["matrix"]
    n = len(blocks[T]["energy"])
    M = np.full((n, n), np.nan)
    for j, t in enumerate(rows):
        if t >= 0 and j in sig:
            M[t, :] = sig[j] * A[j, :]
    ok = np.isfinite(M) & np.isfinite(M.T)
    big = ok & (np.abs(np.nan_to_num(M)) > 1e-2 * np.nanmax(np.abs(M)))
    big = big & big.T
    r = M[big] / M.T[big]
    raw = np.zeros_like(M)
    print(T, "pairs", big.sum(), "ratio range", r.min(), r.max(),
          "max |M - M^T| / max|M|", np.nanmax(np.abs(np.where(ok, M - M.T, 0))) / np.nanmax(np.abs(M)))
