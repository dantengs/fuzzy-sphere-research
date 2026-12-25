# Build scalar x scalar -> any three-point coefficients from xy_blocks output.  usage: python3 xy_build.py DATA_DIR N1 N2 ...
import sys, glob, math, tomllib, numpy as np, pandas as pd
sys.path.insert(0, "/tmp/claude-0/-home-claude/c5748245-5074-54e5-a3b8-272a341a9b0b/scratchpad")
from isolib import cg_iso, REPC2, DIM
D = sys.argv[1]; NS = [int(a) for a in sys.argv[2:]]
OREP = {"gamma2": "5", "tensorG": "14", "singlet": "1"}
KSYM = {'1': 0, '5': 1, '14': 2, '30': 3, '55': 4}
CGT = {(0,1,1):1.0,(1,1,2):0.894427190999916,(2,1,3):0.845154254728516,(3,1,4):0.816496580927726,(0,2,2):1.0,(1,2,1):0.894427190999916,
       (1,2,3):0.845154254728516,(2,2,2):0.670820393249937,(2,2,4):0.771516749810460,(3,2,3):0.574988908499946,(4,2,4):0.521749194749951,
       (0,0,0):1.0,(1,0,1):1.0,(2,0,2):1.0,(3,0,3):1.0,(4,0,4):1.0}
def cg_trace(a, b, c):
    k = sorted([KSYM[a], KSYM[b], KSYM[c]]);
    for p in [(k[0],k[1],k[2]),(k[1],k[0],k[2]),(k[0],k[2],k[1]),(k[1],k[2],k[0]),(k[2],k[0],k[1]),(k[2],k[1],k[0])]:
        if p in CGT: return CGT[p]
    return np.nan
spin_factor = lambda l: math.sqrt(np.prod(range(1, 2*l+2, 2)) / math.factorial(l))
NAMES = {('1',0,1,1):'1', ('1',0,1,2):'S', ('1',0,1,3):"S'", ('1',0,-1,1):'S-', ('5',0,-1,1):'phi', ('5',0,-1,2):"phi'", ('5',0,-1,3):"phi''",
         ('14',0,1,1):'T', ('14',0,1,2):"T'", ('14',0,1,3):"T''", ('30',0,-1,1):'M6pi', ('55',0,1,1):'M8pi', ('10',1,1,1):'J', ('1',2,1,1):'stress'}
out = []
for N in NS:
    rows = pd.read_csv(f"{D}/xyb_N{N}.csv"); o3 = tomllib.load(open(f"{D}/ope3_N{N}.toml", "rb"))
    kk = pd.read_csv(f"{D}/parity_kk_N{N}.csv"); kk = kk[kk.threshold == 0.25].copy()
    kk["C2i"] = kk.C2.round().astype(int); kk["rep"] = kk.C2i.map(REPC2)
    kk = kk.dropna(subset=["rep"]).sort_values("sigmaE")
    kk["key"] = kk.rep + "|" + kk.L.astype(str) + "|" + kk.P.astype(str) + "|" + kk.Delta.round(3).astype(str)
    prim = kk.drop_duplicates("key").sort_values("Delta").copy()
    prim["rank"] = prim.groupby(["rep", "L", "P"]).cumcount() + 1
    def ident(rep, L, Dl):
        c = prim[(prim.rep == rep) & (prim.L == L) & ((prim.Delta - Dl).abs() < 0.02)]
        if c.empty: return None
        r = c.iloc[(c.Delta - Dl).abs().argmin()]
        nm = NAMES.get((rep, int(L), int(r.P), int(r["rank"])), f"{rep}{'+' if r.P > 0 else '-'}_L{int(L)}#{int(r['rank'])}")
        return nm, int(r.P), float(r.Delta), float(r.sigmaE), float(r.K2), abs(r.Delta - Dl)
    Zphi = o3["phi_normalization"]; ZT = o3["Z_T"]; beta = o3["beta"]; v0 = o3["vacuum_expectation_Os"]; zS = o3["gates"]["Z_S_raw"]
    rows["Xr"] = rows.X_C2.round().astype(int).map(REPC2); rows["Zr"] = rows.Z_C2.round().astype(int).map(REPC2)
    rows = rows.dropna(subset=["Xr", "Zr"])
    for r in rows.itertuples():
        l = int(r.rank); O = OREP[r.insertion]
        if r.insertion == "gamma2": me = r.me_1; ZO = Zphi
        elif r.insertion == "tensorG": me = r.me_1 + (-1) ** l * r.me_2; ZO = ZT
        else: me = beta[0] * r.me_1 + beta[1] * r.me_2; ZO = zS
        cg = cg_iso(r.Xr, O, r.Zr, r.sector)
        if not (cg > 1e-12): continue
        X = ident(r.Xr, 0, r.X_Delta); Z = ident(r.Zr, l, r.Z_Delta)
        if X is None or Z is None: continue
        diag = (r.sector != "half" and r.X_label == r.Z_label and l == 0)
        if r.insertion == "singlet" and diag: me = me - v0
        signed = diag and r.insertion in ("tensorG", "singlet")
        lam_iso = spin_factor(l) * (me if signed else abs(me)) / ((ZO if r.insertion == "singlet" else abs(ZO)) if signed else abs(ZO)) / cg
        lam3 = lam_iso * math.sqrt(DIM[r.Zr])
        oname = {"gamma2": "phi", "tensorG": "T", "singlet": "S"}[r.insertion]
        out.append(dict(N=N, sector=r.sector, route=oname, l=l, X=X[0], Z=Z[0], Xrep=r.Xr, Zrep=r.Zr, X_Delta=r.X_Delta, Z_Delta=r.Z_Delta,
                        X_mix=X[3], Z_mix=Z[3], X_match=X[5], Z_match=Z[5], Z_P=Z[1], me=me, cg_iso=cg, lam_iso=lam_iso, lam_3j=lam3, signed=signed))
A = pd.DataFrame(out)
A.to_csv(f"{D}/xy_all_rows.csv", index=False)
# triple key: inputs {X, O} scalars, produced Z (spin l)
A["triple"] = [" x ".join(sorted([x, o])) + f" -> {z}" + (f" (l={l})" if l else "") for x, o, z, l in zip(A.X, A.route, A.Z, A.l)]
A["sym"] = [" ".join(sorted([x, o, z])) + f" |l={l}" for x, o, z, l in zip(A.X, A.route, A.Z, A.l)]
pri = {"s0_s0": 0, "s1_s1": 1, "half": 2, "s2_s2": 3}
A["p"] = A.sector.map(pri)
# cross-sector consistency (same route, same X,Z,l)
cons = A.groupby(["N", "route", "X", "Z", "l"]).lam_3j.agg(lambda s: (s.abs().max() - s.abs().min()) / max(s.abs().max(), 1e-300))
print("max cross-sector relative spread (pure states):", float(cons[cons.notna()].max()))
best = A.sort_values("p").drop_duplicates(["N", "route", "X", "Z", "l"])
best.to_csv(f"{D}/xy_best_rows.csv", index=False)
print("rows:", len(A), " unique (N,route,X,Z,l):", len(best))
