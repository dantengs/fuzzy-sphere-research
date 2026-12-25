"""F06-F09: two-state analysis of the t, l=2 doublet (C2=5, L=2) for N=5..10 from the saved KK export.

For each N and replica block (s0_s0, s1_s1):
  * doublet = the two C2=5 L2 source columns nearest the raw energies in t_L2_N5至12双支证据.csv;
  * K^2 restricted to the doublet (2x2, lowering targets per column, weights (2lf+1)/(2li+1), frozen calibration);
    its lowest eigenvector = projected primary p, the other = projected descendant d; report <Delta>, spread, K^2;
  * PPt: raise t (lowest C2=5 L0 column) to L1 sources and then to L2 targets with the same generator, keep only
    raising targets, map onto the doublet; report captured fraction and overlap of d with the normalised PPt direction;
  * compare <Delta>_d with Delta_t + 2.
Run: python -I -X utf8 t_doublet_2state.py EXPORT_DIR DOUBLET_CSV OUT_CSV
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np

exp, dcsv, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
raw = {}
for r in csv.DictReader(open(dcsv, encoding="utf-8-sig")):
    raw.setdefault(int(r["N"]), []).append(float(r["raw_id"].split(":")[-1]))


def load(exp_n):
    meta = json.load(open(exp_n / "meta.json", encoding="utf8"))
    cal = meta["calibration"]
    c1, c2 = (float(x) for x in cal["coefficients"])
    return meta, float(cal["alpha"]), float(cal["E0"]), c1, c2, {(e["a"], e["b"], e["li"], e["lf"]): e for e in meta["edges"]}


def edge_M(exp_n, e, c1, c2):
    nt, ns = int(e["nt"]), int(e["ns"])
    a = np.fromfile(exp_n / e["bin"], dtype="<f8")
    O1 = a[: nt * ns].reshape((nt, ns), order="F")
    O2 = a[nt * ns: 2 * nt * ns].reshape((nt, ns), order="F")
    return c1 * O1 + c2 * O2


rows = []
for N in sorted(raw):
    exp_n = exp / f"N{N}"
    if not exp_n.exists():
        continue
    meta, alpha, E0, c1, c2, edges = load(exp_n)
    D = lambda E: alpha * (np.asarray(E) - E0)
    for ab in ((0, 0), (1, 1)):
        a, b = ab
        if (a, b, 2, 1) not in edges or (a, b, 0, 1) not in edges or (a, b, 1, 2) not in edges:
            continue
        e21 = edges[(a, b, 2, 1)]
        sE2 = np.array(e21["source_E"], float)
        sC2 = np.array(e21["source_C2"], float)
        idx = [int(np.argmin(np.abs(sE2 - E) + 1e3 * (np.abs(sC2 - 5) > 1e-3))) for E in raw[N]]
        if max(abs(sE2[i] - E) for i, E in zip(idx, raw[N])) > 1e-5:
            continue
        # K^2 on the doublet
        K2 = np.zeros((2, 2))
        for lf in (1, 2, 3):
            e = edges.get((a, b, 2, lf))
            if e is None:
                raise SystemExit(f"N{N} {ab} missing edge L2->L{lf}")
            M = edge_M(exp_n, e, c1, c2)[:, idx]
            tE = np.array(e["target_E"], float)
            low = tE[:, None] < sE2[idx][None, :] - float(e["energy_atol"])
            Kv = M * low
            K2 += (2 * lf + 1) / 5 * Kv.T @ Kv
        H = np.diag(D(sE2[idx]))
        w, U = np.linalg.eigh(K2)
        p, d = U[:, 0], U[:, 1]
        # PPt
        e01 = edges[(a, b, 0, 1)]
        sE0 = np.array(e01["source_E"], float)
        sC0 = np.array(e01["source_C2"], float)
        cand = [i for i in range(sE0.size) if abs(sC0[i] - 5) < 1e-3]
        it = min(cand, key=lambda i: sE0[i])
        tE1 = np.array(e01["target_E"], float)
        M01 = edge_M(exp_n, e01, c1, c2)[:, it]
        up1 = tE1 > sE0[it] + float(e01["energy_atol"])
        e12 = edges[(a, b, 1, 2)]
        sE1 = np.array(e12["source_E"], float)
        # map L1 targets of the L0->L1 edge onto L1 source columns by energy
        v1 = np.zeros(sE1.size)
        lost1 = 0.0
        for k in np.where(up1)[0]:
            j = np.argmin(np.abs(sE1 - tE1[k]))
            if abs(sE1[j] - tE1[k]) < 1e-7:
                v1[j] += M01[k]
            else:
                lost1 += M01[k] ** 2
        M12 = edge_M(exp_n, e12, c1, c2)
        tE2 = np.array(e12["target_E"], float)
        up2 = tE2[:, None] > sE1[None, :] + float(e12["energy_atol"])
        v2 = (M12 * up2) @ v1
        # doublet columns are L2 sources; map them onto L2 targets of the L1->L2 edge
        tj = [int(np.argmin(np.abs(tE2 - sE2[i]))) for i in idx]
        ok = all(abs(tE2[j] - sE2[i]) < 1e-7 for j, i in zip(tj, idx))
        nv = np.linalg.norm(v2)
        cap = v2[tj] / nv if ok and nv > 0 else np.full(2, np.nan)
        capture = float(cap @ cap)
        ov_d = float(abs(d @ cap) / np.sqrt(capture)) if capture > 0 else np.nan
        Dt = float(D(sE0[it]))
        for name, v, k2 in (("primary", p, w[0]), ("descendant", d, w[1])):
            mD = float(v @ H @ v)
            sD = float(np.sqrt(max(v @ H @ H @ v - mD ** 2, 0)))
            rows.append(dict(N=N, block=f"s{a}_s{b}", mode=name, Delta=mD, sigma_Delta=sD, K2=float(k2),
                             w_low=float(v[0] ** 2), raw_Delta_low=float(D(sE2[idx[0]])),
                             raw_Delta_high=float(D(sE2[idx[1]])), Delta_t=Dt, Delta_t_plus_2=Dt + 2,
                             PPt_capture_in_doublet=capture, overlap_desc_with_PPt=ov_d,
                             PPt_L1_lost_norm2=lost1, t_L0_index=it))

cols = list(rows[0].keys())
with open(out, "w", newline="", encoding="utf8") as f:
    wr = csv.DictWriter(f, fieldnames=cols)
    wr.writeheader()
    wr.writerows(rows)
for r in rows:
    print(f"N{r['N']} {r['block']} {r['mode']:10s} Delta={r['Delta']:.5f} sig={r['sigma_Delta']:.4f} K2={r['K2']:.3e} "
          f"w_low={r['w_low']:.3f} Dt+2={r['Delta_t_plus_2']:.5f} PPt_cap={r['PPt_capture_in_doublet']:.4f} "
          f"ov(d,PPt)={r['overlap_desc_with_PPt']:.4f}")
