"""T20 pure-blind (R0 = pre-unblinding rules, R1 = v0.5.1 rules on pure-blind data path) vs blind_v9 (v0.5.1, per_N_rows).
Only our own frozen outputs are read.  Sections:
  A  raw-level classes (integer raw_levels_classified, stageB half/11ext stageB_raw_levels), per N, by phys_level_key / level key
  B  primary tracks: set of blind names, Delta intercepts
  C  OPE curves: keys, per-N lambda_iso, intercepts, fit status
  D  R1 final classes after S3/S4 (resolve) vs v9 resolve"""
import pathlib, numpy as np, pandas as pd
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40); pd.set_option("display.max_rows", 300)
PB = pathlib.Path(r"X:\research\fuzzy sphere\DQCP_pure_blind\outputs")
V9 = pathlib.Path(r"X:\research\fuzzy sphere计算优化\analysis\blind_v9_N12half_export_20261112\runs\blind_v9")
RUNS = {"v9": V9 / "run", "R1": PB / "R1" / "run", "R0": PB / "R0" / "run"}
rd = lambda k, f: pd.read_csv(RUNS[k] / f)

print("== A. raw-level classes")
for f, key in (("raw_levels_classified.csv", ["phys_level_key"]), ("stageB_raw_levels.csv", ["sector", "N", "L", "block", "basis_index"])):
    t = {k: rd(k, f) for k in RUNS}
    base = t["v9"][key + ["N", "cls"] if "N" not in key else key + ["cls"]].rename(columns={"cls": "cls_v9"})
    for k in ("R1", "R0"):
        m = base.merge(t[k][key + ["cls"]].rename(columns={"cls": f"cls_{k}"}), on=key, how="outer", indicator=True)
        both = m[m._merge == "both"]; ch = both[both.cls_v9 != both[f"cls_{k}"]]
        print(f"{f} {k} vs v9: levels v9 {len(t['v9'])}, {k} {len(t[k])}, matched {len(both)}, only v9 {int((m._merge=='left_only').sum())}, "
              f"only {k} {int((m._merge=='right_only').sum())}, class changed {len(ch)}")
        if len(ch):
            print("   changes by N:", ch.groupby("N").size().to_dict())
            print("   transitions:", ch.groupby(["cls_v9", f"cls_{k}"]).size().sort_values(ascending=False).head(10).to_dict())

print("\n== B. primary tracks")
tr = {k: rd(k, "primary_tracks.csv") for k in RUNS}
for k in ("R1", "R0"):
    m = tr["v9"].merge(tr[k], on="blind_name", how="outer", suffixes=("_v9", f"_{k}"), indicator=True)
    b = m[m._merge == "both"]
    d = (b[f"fit_intercept_{k}"] - b.fit_intercept_v9).abs()
    dN = (b[f"nN_{k}"] != b.nN_v9).sum()
    print(f"{k}: tracks v9 {len(tr['v9'])} {k} {len(tr[k])}; only v9 {m[m._merge=='left_only'].blind_name.tolist()}; only {k} {m[m._merge=='right_only'].blind_name.tolist()}; "
          f"nN differs {dN}; max |d Delta intercept| {d.max():.2e}")
    big = b.assign(d=d).sort_values("d", ascending=False).head(5)
    if d.max() > 1e-9:
        print(big[["blind_name", "nN_v9", f"nN_{k}", "fit_intercept_v9", f"fit_intercept_{k}", "d"]].to_string(index=False))

print("\n== C. OPE curves")
cu = {k: rd(k, "ope_curves.csv") for k in RUNS}
K = ["route", "rank", "X_blind_name", "Z_blind_name", "source"]
for k in ("R1", "R0"):
    m = cu["v9"].merge(cu[k], on=K, how="outer", suffixes=("_v9", f"_{k}"), indicator=True)
    b = m[m._merge == "both"].copy()
    lam = [f"lambda_iso_N{n}" for n in range(5, 13)]
    rel = np.nanmax(np.abs(np.stack([(b[f"{c}_{k}"] - b[f"{c}_v9"]) / b[f"{c}_v9"].abs().where(b[f"{c}_v9"].abs() > 1e-12) for c in lam], 1)), axis=1)
    absd = np.nanmax(np.abs(np.stack([(b[f"{c}_{k}"].abs() - b[f"{c}_v9"].abs()) / b[f"{c}_v9"].abs().where(b[f"{c}_v9"].abs() > 1e-12) for c in lam], 1)), axis=1)
    b["max_rel_signed"] = rel; b["max_rel_abs"] = absd
    b["d_int"] = b[f"iso_intercept_{k}"] - b.iso_intercept_v9
    print(f"{k}: curves v9 {len(cu['v9'])}, {k} {len(cu[k])}; both {len(b)}; only v9 {int((m._merge=='left_only').sum())}; only {k} {int((m._merge=='right_only').sum())}")
    print(f"   per-N lambda_iso: identical (rel<1e-9) {int((b.max_rel_signed < 1e-9).sum())}; equal up to sign only {int(((b.max_rel_signed >= 1e-9) & (b.max_rel_abs < 1e-9)).sum())}; "
          f"magnitude differs {int((b.max_rel_abs >= 1e-9).sum())}; all-NaN {int(np.isnan(rel).sum())}")
    print("   fit status transitions:", b.groupby([f"iso_fit_status_v9", f"iso_fit_status_{k}"]).size().to_dict())
    dm = b[b.max_rel_abs >= 1e-9]
    if len(dm):
        print("   magnitude-differing curves by route/source:", dm.groupby(["route", "source"]).size().to_dict())
        print(dm.sort_values("max_rel_abs", ascending=False)[K + ["max_rel_abs", "iso_intercept_v9", f"iso_intercept_{k}"]].head(10).to_string(index=False))
    sg = b[(b.max_rel_signed >= 1e-9) & (b.max_rel_abs < 1e-9)]
    if len(sg):
        print("   sign-only curves by route/rank/source:", sg.groupby(["route", "rank", "source"]).size().to_dict())
    for side, mm in (("only v9", m[m._merge == "left_only"]), (f"only {k}", m[m._merge == "right_only"])):
        if len(mm):
            print(f"   {side} by route/source:", mm.groupby(["route", "source"]).size().to_dict())
            print(mm[K].head(8).to_string(index=False))
    b.to_csv(f"ope_curves_v9_vs_{k}.csv", index=False)

print("\n== D. R1 final classes (resolve S4) vs v9")
fz, fv = pd.read_csv(PB / "R1" / "resolve" / "S4_levels_final.csv"), pd.read_csv(V9 / "resolve" / "S4_levels_final.csv")
print("columns:", fv.columns.tolist()[:12])
key = [c for c in ("phys_level_key", "sector", "N", "L", "block", "basis_index") if c in fv.columns and c in fz.columns]
fc = [c for c in fv.columns if "final" in c or c == "cls_final"]
print("key", key, "final cols", fc)
if fc:
    c = fc[0]; m = fv[key + [c]].merge(fz[key + [c]], on=key, how="outer", suffixes=("_v9", "_R1"), indicator=True)
    b = m[m._merge == "both"]; ch = b[b[c + "_v9"] != b[c + "_R1"]]
    print(f"levels: v9 {len(fv)}, R1 {len(fz)}, matched {len(b)}, changed {len(ch)}");
    if len(ch): print(ch.groupby([c + "_v9", c + "_R1"]).size().to_dict()); print(ch.groupby("N").size().to_dict() if "N" in ch else "")
