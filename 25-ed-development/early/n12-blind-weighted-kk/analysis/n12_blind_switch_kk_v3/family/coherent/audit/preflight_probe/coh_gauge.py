"""Pre-freeze data-property probe for the coherent family check: sign conventions and gauges of KK edges."""
import sys
from pathlib import Path
import numpy as np

V3 = Path(r"X:/research/SO5 DQCP fuzzy sphere/n12-blind-weighted-kk/analysis/n12_blind_switch_kk_v3")
sys.path.insert(0, str(V3))
import run  # noqa

old = Path(sys.argv[1])
blocks, indexed, parity, cuts, _, alpha, e0 = run.load(old / "inputs", old / "threshold_from_raw.json", V3 / "freeze.json")
deltas = {k: alpha * (np.asarray(b["energy"]) - e0) for k, b in blocks.items()}


def L(k):
    return int(k.rsplit("L", 1)[1])


def match_rows(item):
    """row index in the target window -> block position (or -1)."""
    tgt = item["target"]
    out = np.full(len(item["delta"]), -1)
    if tgt not in blocks:
        return out
    c2t = np.asarray(item["edge"]["target_C2"])
    for j in range(len(out)):
        cand = np.flatnonzero((np.abs(deltas[tgt] - item["delta"][j]) < 1e-6)
                              & (np.abs(np.asarray(blocks[tgt]["c2"]) - c2t[j]) < 1e-4))
        if len(cand) == 1:
            out[j] = cand[0]
        elif len(cand) > 1:
            out[j] = -2
    return out


# 1. guarded gauges per target block
gg = {}
for src, out in indexed.items():
    for lf, item in out.items():
        e = item["edge"]
        if e["target_status"] == "guarded_lowest_window":
            gg.setdefault(item["target"], []).append((src, tuple(e["target_colsha"])))
for tgt, lst in sorted(gg.items()):
    print("guarded target", tgt, "edges", [s for s, _ in lst], "same colsha:", len({c for _, c in lst}) == 1)

# 2. reverse-pair ratios. For each ordered pair (src a -> tgt b) and (src b -> tgt a) with both rows in block gauge
print("\n== reverse ratio  A[b_t, a_s] / B[a_s, b_t]  over large elements")
for a, out in sorted(indexed.items()):
    for lf, item in sorted(out.items()):
        b = item["target"]
        if b not in indexed or b == a:
            continue
        rev = indexed[b].get(L(a))
        if rev is None:
            continue
        ra, rb = match_rows(item), match_rows(rev)   # rows of A are b-states, rows of B are a-states
        A, B = item["matrix"], rev["matrix"]
        ratios, coords = [], []
        for j, t in enumerate(ra):
            if t < 0:
                continue
            for i, s in enumerate(rb):
                if s < 0:
                    continue
                x, y = A[j, s], B[i, t]
                if max(abs(x), abs(y)) > 1e-2 * max(np.abs(A).max(), 1e-12):
                    ratios.append(x / y)
                    coords.append((s, t))
        ratios = np.array(ratios)
        sa, sb = item["edge"]["target_status"][:7], rev["edge"]["target_status"][:7]
        expect = np.sqrt((2 * L(a) + 1) / (2 * L(b) + 1))
        mag = np.abs(ratios)
        print(f"{a}->{b} [{sa}] vs {b}->{a} [{sb}]  n={len(ratios)}  |r|/sqrt((2La+1)/(2Lb+1)) in "
              f"[{mag.min()/expect:.6f},{mag.max()/expect:.6f}]  signs +:{(ratios>0).sum()} -:{(ratios<0).sum()}")
