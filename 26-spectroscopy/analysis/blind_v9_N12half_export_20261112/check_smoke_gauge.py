"""Sign-gauge-invariant comparison of the smoke N8 export (lean v2 run) with the old N8 export (v1 run).
Eigenvector signs are arbitrary per window state, so an edge transforms as M_new[t,s] = sig_lf[t] sig_li[s] M_old[t,s].
We fit one sign per window state (L, index) from the largest entries, then require every edge, every OPE edge source/target
and every KK mode coefficient vector to agree after that single sign assignment (mode sign free)."""
import json, pathlib, numpy as np
H = pathlib.Path(__file__).parent
OLD = pathlib.Path(r"E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline\inputs\stageB_export_20261021\exportB\half\N8")
NEW = H / "download_7289/extract/smoke_N8/exportB_half_N8"
ma, mb = (json.loads((d / "stageB_meta.json").read_text(encoding="utf-8")) for d in (OLD, NEW))
f = lambda d, e: np.fromfile(d / e["bin"], dtype="<f8")
nwin = {int(k[1:]): v["n"] for k, v in ma["windows"].items()}
src_idx = {}
for e in ma["kk_edges"]:
    W = np.array(ma["windows"][f"L{e['li']}"]["energy"])
    src_idx[int(e["li"])] = np.array([int(np.argmin(np.abs(W - x))) for x in e["source_E"]])
sig = {L: np.zeros(n) for L, n in nwin.items()}
ea = {e["name"]: e for e in ma["kk_edges"]}
parts = []
for e in mb["kk_edges"]:
    o = ea[e["name"]]; ns, nt = e["ns"], e["nt"]; x, y = f(OLD, o), f(NEW, e)
    A = [x[p*nt*ns:(p+1)*nt*ns].reshape((nt, ns), order="F") for p in range(2)]
    B = [y[p*nt*ns:(p+1)*nt*ns].reshape((nt, ns), order="F") for p in range(2)]
    G = (x[2*nt*ns:], y[2*nt*ns:])
    parts.append((int(e["li"]), int(e["lf"]), A, B, G))
# fix signs: anchor first source of each li to +1 relative to old, propagate by largest |entries|
for it in range(6):
    for li, lf, A, B, _ in parts:
        si = src_idx[li]
        for M, N_ in zip(A, B):
            for s in range(M.shape[1]):
                if sig[li][si[s]] == 0:
                    t = int(np.argmax(np.abs(M[:, s])))
                    if sig[lf][t] != 0: sig[li][si[s]] = np.sign(N_[t, s] / M[t, s]) * sig[lf][t]
                    elif it == 0 and s == 0: sig[li][si[s]] = 1.0
            for t in range(M.shape[0]):
                if sig[lf][t] == 0:
                    s = int(np.argmax(np.abs(M[t, :])))
                    if sig[li][si[s]] != 0 and abs(M[t, s]) > 1e-8: sig[lf][t] = np.sign(N_[t, s] / M[t, s]) * sig[li][si[s]]
worst = 0.0; gw = 0.0; unfixed = 0
for li, lf, A, B, G in parts:
    si = src_idx[li]
    for M, N_ in zip(A, B):
        D = np.outer(sig[lf], sig[li][si])
        ok = D != 0; unfixed += int((~ok & (np.abs(M) > 1e-8)).sum())
        worst = max(worst, float(np.max(np.abs((N_ - D * M)[ok]))) / max(float(np.max(np.abs(M))), 1e-300))
    gw = max(gw, float(np.max(np.abs(G[0] - G[1]))) / max(float(np.max(np.abs(G[0]))), 1e-300))
print(f"KK edges: worst rel diff after one sign per window state = {worst:.2e}; image Gram rel diff = {gw:.2e}; "
      f"unfixed nonzero entries = {unfixed}")
cw = 0.0
for L in ma["kk_modes"]:
    l = int(L[1:])
    for x, y in zip(ma["kk_modes"][L]["modes"], mb["kk_modes"][L]["modes"]):
        a, b = np.array(x["coeff"]), sig[l] * np.array(y["coeff"])
        s = np.sign(a @ b) if a @ b != 0 else 1.0
        cw = max(cw, float(np.max(np.abs(a - s * b))))
print(f"KK modes: max |coeff diff| after window signs and a free mode sign = {cw:.2e}")
ow = 0.0
for e in mb["ope_edges"]:
    o = next(z for z in ma["ope_edges"] if z["name"] == e["name"])
    x, y = np.abs(f(OLD, o)), np.abs(f(NEW, e))
    ow = max(ow, float(np.max(np.abs(x - y))) / max(float(np.max(x)), 1e-300))
print(f"OPE edges (production modes, sign-free |entries|): worst rel diff = {ow:.2e}")
# sign-free |entry| comparisons (complete coverage; the fitted-sign check above covers only the propagated states)
aw = max(max(float(np.max(np.abs(np.abs(N_) - np.abs(M)))) / max(float(np.max(np.abs(M))), 1e-300) for M, N_ in zip(A, B))
         for _, _, A, B, _ in parts)
mw = max(float(np.max(np.abs(np.abs(np.array(x["coeff"])) - np.abs(np.array(y["coeff"])))))
         for L in ma["kk_modes"] for x, y in zip(ma["kk_modes"][L]["modes"], mb["kk_modes"][L]["modes"]))
ew = max(abs(float(x["energy"]) - float(y["energy"])) for L in ma["kk_modes"] for x, y in zip(ma["kk_modes"][L]["modes"], mb["kk_modes"][L]["modes"]))
print(f"KK edges |entries|: worst rel diff = {aw:.2e};  KK modes |coeff| max diff = {mw:.2e}, mode energy max diff = {ew:.2e}")
