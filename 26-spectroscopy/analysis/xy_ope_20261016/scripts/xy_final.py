# Final scalar x scalar -> O table: cross-N tracking, route choice, extrapolation with errors.  usage: python3 xy_final.py DATA_DIR OUT_CSV
import sys, math, numpy as np, pandas as pd
sys.path.insert(0, "/tmp/claude-0/-home-claude/c5748245-5074-54e5-a3b8-272a341a9b0b/scratchpad")
from isolib import cg_iso, DIM
D, OUT = sys.argv[1], sys.argv[2]
B = pd.read_csv(f"{D}/xy_best_rows.csv")
B = B[(B.X != "1") & (B.Z != "1")]                       # vacuum legs = normalisation, not OPE data
ROUTE_OP = {"phi": "phi", "T": "T", "S": "S"}
REPOF = {}
for r in B.itertuples(): REPOF[r.X] = r.Xrep; REPOF[r.Z] = r.Zrep
REPOF.update({"phi": "5", "T": "14", "S": "1"})
B["A"], B["Bop"] = zip(*[sorted([x, ROUTE_OP[o]]) for x, o in zip(B.X, B.route)])
B["C"] = B.Z
B["chan"] = B.A + " x " + B.Bop + " -> " + B.C + np.where(B.l > 0, " (l=" + B.l.astype(str) + ")", "")
B["sym"] = [" ".join(sorted([a, b, c])) + f"|l={l}" for a, b, c, l in zip(B.A, B.Bop, B.C, B.l)]
B["val"] = np.where(B.signed, B.lam_3j, B.lam_3j.abs())
def fit(x, y, deg=1):
    A = np.vstack([x ** p for p in range(deg + 1)]).T; c = np.linalg.lstsq(A, y, rcond=None)[0]; r = y - A @ c; dof = len(y) - deg - 1
    se = math.sqrt((r @ r / dof) * np.linalg.inv(A.T @ A)[0, 0]) if dof > 0 else np.nan
    return c[0], se
def extrap(s):
    N = np.array(s.index, float); y = s.values.astype(float)
    def win(lo, hi, deg=1):
        m = (N >= lo) & (N <= hi); return fit(1 / N[m], y[m], deg) if m.sum() >= deg + 2 else (np.nan, np.nan)
    a, se = win(6, 11); a510, _ = win(5, 10); a711, _ = win(7, 11); q, _ = win(5, 11, 2)
    if not np.isfinite(a): a, se = win(5, 99)
    alts = [v for v in (a510, a711, q) if np.isfinite(v)]
    sysd = max((abs(v - a) for v in alts), default=np.nan)
    return a, a510, math.sqrt(se ** 2 + (sysd if np.isfinite(sysd) else 0) ** 2), se, sysd
rows = []
for (sym, route), g in B.groupby(["sym", "route"]):
    s = g.groupby("N").val.first().sort_index()
    if len(s) < 4: continue
    dz = g.groupby("N").Z_Delta.first(); jump = dz.diff().abs().max()
    a, a510, err, se, sysd = extrap(s)
    r0 = g.iloc[0]
    rows.append(dict(sym=sym, route=route, chan=r0.chan, A=r0.A, B=r0.Bop, C=r0.C, l=int(r0.l), Arep=REPOF[r0.A], Brep=REPOF[r0.Bop], Crep=r0.Zrep,
                     C_Delta_N11=dz.get(11, np.nan), C_Delta_last=dz.iloc[-1], nN=len(s), Nmax=int(s.index.max()), Delta_jump=jump,
                     maxmix=float(max(g.X_mix.max(), g.Z_mix.max())), signed=bool(r0.signed),
                     **{f"lam3j_N{int(n)}": v for n, v in s.items()}, lam3j_inf=a, lam3j_inf_N5_10=a510, err_fit=err, se=se, sys_window=sysd))
R = pd.DataFrame(rows)
pref = {"phi": 0, "T": 1, "S": 2}
R["pref"] = R.route.map(pref)
R = R.sort_values(["sym", "pref"])
best = R.drop_duplicates("sym").copy()
alt = R[R.duplicated("sym")].groupby("sym").apply(lambda g: g.iloc[0])
best["alt_route"] = best.sym.map(alt.route) if len(alt) else np.nan
best["alt_lam3j_inf"] = best.sym.map(alt.lam3j_inf) if len(alt) else np.nan
best["route_diff"] = (best.lam3j_inf.abs() - best.alt_lam3j_inf.abs()).abs()
best["err_total"] = np.sqrt(best.err_fit ** 2 + best.route_diff.fillna(0) ** 2)
# conventions: lambda_iso(A x B -> C) = lam3j / sqrt(dim C); trace for symmetric reps
DL = {}
for r in B.itertuples():
    DL.setdefault(r.X, r.X_Delta); DL.setdefault(r.Z, r.Z_Delta)
DL.update({"phi": DL.get("phi", 0.58), "T": DL.get("T", 1.45), "S": DL.get("S", 2.8)})
def rename(r):
    three = [r.A, r.B, r.C]
    if r.l > 0: c = r.C; ab = [r.A, r.B]
    else:
        c = max(three, key=lambda x: DL.get(x, 0)); ab = list(three); ab.remove(c)
    ab = sorted(ab); return pd.Series(dict(A=ab[0], B=ab[1], C=c, Arep=REPOF[ab[0]], Brep=REPOF[ab[1]], Crep=REPOF[c],
        chan=f"{ab[0]} x {ab[1]} -> {c}" + (f" (l={r.l})" if r.l else "")))
best[["A", "B", "C", "Arep", "Brep", "Crep", "chan"]] = best.apply(rename, axis=1)
best["iso_inf"] = best.lam3j_inf / np.sqrt(best.Crep.map(DIM))
KS = {'1': 0, '5': 1, '14': 2, '30': 3, '55': 4}
CGT = {(0,1,1):1.0,(1,1,2):0.894427190999916,(2,1,3):0.845154254728516,(3,1,4):0.816496580927726,(0,2,2):1.0,(1,2,1):0.894427190999916,
       (1,2,3):0.845154254728516,(2,2,2):0.670820393249937,(2,2,4):0.771516749810460,(3,2,3):0.574988908499946,(4,2,4):0.521749194749951}
def ktrace(a, b, c):
    if not all(x in KS for x in (a, b, c)): return np.nan
    k = (KS[a], KS[b], KS[c]); t = next((CGT[p] for p in [(k[0],k[1],k[2]),(k[1],k[0],k[2]),(k[0],k[2],k[1]),(k[1],k[2],k[0]),(k[2],k[0],k[1]),(k[2],k[1],k[0])] if p in CGT), np.nan)
    if b == '1' or a == '1': t = 1.0 if (a == c or b == c) else np.nan
    ci = cg_iso(a, b, c, "s0_s0")
    return math.sqrt(DIM[c]) * t / ci if ci and ci > 0 else np.nan
best["K_trace"] = [ktrace(a, b, c) for a, b, c in zip(best.Arep, best.Brep, best.Crep)]
best["trace_inf"] = best.lam3j_inf / best.K_trace
best["rel_err"] = best.err_total / best.lam3j_inf.abs()
best["quality"] = np.select([best.rel_err < 0.05, best.rel_err < 0.15, best.rel_err < 0.4], ["A", "B", "C"], "D")
best["flag"] = ""
lamcols = [c for c in best.columns if c.startswith("lam3j_N")]
zero = best[lamcols].abs().max(axis=1) < 1e-8
best.loc[zero, ["quality", "flag"]] = ["0", "exactly zero (parity / Bose / selection rule)"]
best.loc[~zero & (best.lam3j_inf * best[lamcols].ffill(axis=1).iloc[:, -1] < 0), "flag"] = "extrapolation crosses zero: consistent with 0"
best.loc[best.maxmix > 0.05, "flag"] += "; KK-mixed state(s)"
best.loc[best.Delta_jump > 0.35, "flag"] += "; level tracking uncertain"
best.drop(columns=["pref"]).to_csv(OUT, index=False)
print("channels:", len(best), " with alt route:", best.alt_route.notna().sum())
