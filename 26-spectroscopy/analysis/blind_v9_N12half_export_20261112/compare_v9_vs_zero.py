"""blind_v9 (half 5-12) against the zero check (identical inputs, half 5-11): what adding the N12 half sector changes.
Reads only our own blind outputs (no published tables).
  1. stageB gates of half_N12;
  2. N12 half primaries / raw levels / OPE rows (counts by L and class);
  3. byte-level file comparison of run/ harden/ resolve/;
  4. primary tracks: new N12 points, changed fits;  5. OPE curves: changed N12 values and fits."""
import hashlib, json, pathlib, sys
import pandas as pd
H = pathlib.Path(__file__).parent
Z, V = H / "runs/zero_check", H / "runs/blind_v9"
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30); pd.set_option("display.max_rows", 200)

g = json.loads((V / "run/gates.json").read_text(encoding="utf-8"))["stageB"]
print("== 1. stageB gates half_N12")
h = g["half_N12"]
print(json.dumps({k: (v if k != "ope_regression" else {kk: vv for kk, vv in v.items() if kk != "source_order"}) for k, v in h.items()}, indent=1))

print("\n== 2. N12 half sector content")
sp = pd.read_csv(V / "run/stageB_primaries.csv"); sp = sp[(sp.N == 12) & (sp.sector == "half")]
print(f"primaries: {len(sp)}  by L: {sp.groupby('L').size().to_dict()}  mapped to integer phys_id: {sp.phys_id.notna().sum()}")
sr = pd.read_csv(V / "run/stageB_raw_levels.csv"); sr = sr[(sr.N == 12) & (sr.sector == "half")]
print("raw levels by (L, cls):"); print(sr.groupby(["L", "cls"]).size().unstack(fill_value=0))
so = pd.read_csv(V / "run/ope_rows_stageB_exact.csv"); so = so[(so.N == 12) & (so.sector == "half")]
print(f"stageB OPE rows N12: {len(so)}; contraction_status: {so.contraction_status.value_counts().to_dict()}")

print("\n== 3. file comparison (blind_v9 vs zero check)")
same, diff = [], []
for f in sorted(p for p in Z.rglob("*") if p.is_file()):
    q = V / f.relative_to(Z)
    (same if q.exists() and sha(f) == sha(q) else diff).append(str(f.relative_to(Z)))
print(f"identical {len(same)}, changed {len(diff)}:"); print("  " + "\n  ".join(diff))

print("\n== 4. primary tracks")
tz, tv = (pd.read_csv(d / "run/primary_tracks.csv") for d in (Z, V))
print(f"tracks: zero {len(tz)}, v9 {len(tv)}")
key = ["blind_name"]
m = tz.merge(tv, on=key, how="outer", suffixes=("_z", "_v"), indicator=True)
print("only in zero:", m[m._merge == "left_only"].blind_name.tolist()); print("only in v9:", m[m._merge == "right_only"].blind_name.tolist())
b = m[m._merge == "both"].copy()
b["dN"] = b.nN_v - b.nN_z
b["d_int"] = b.fit_intercept_v - b.fit_intercept_z
ch = b[(b.dN != 0) | (b.Delta_N12_z.fillna(-1) != b.Delta_N12_v.fillna(-1)) | (b.d_int.abs() > 1e-12) |
       (b.fit_fit_status_z != b.fit_fit_status_v)]
cols = ["blind_name", "C2_v", "L_v", "P_v", "nN_z", "nN_v", "Delta_N11_v", "Delta_N12_v", "fit_fit_status_z", "fit_fit_status_v",
        "fit_intercept_z", "fit_intercept_v", "fit_err_with_model_z", "fit_err_with_model_v"]
print(f"tracks changed: {len(ch)}"); print(ch[cols].sort_values(["L_v", "C2_v", "Delta_N12_v"]).to_string(index=False))

print("\n== 5. OPE curves")
cz, cv = (pd.read_csv(d / "run/ope_curves.csv") for d in (Z, V))
k = ["route", "rank", "X_blind_name", "Z_blind_name", "source"]
m = cz.merge(cv, on=k, how="outer", suffixes=("_z", "_v"), indicator=True)
print(f"curves: zero {len(cz)}, v9 {len(cv)}; only zero {int((m._merge == 'left_only').sum())}, only v9 {int((m._merge == 'right_only').sum())}")
b = m[m._merge == "both"].copy()
ch = b[(b.nN_z != b.nN_v) | (b.lambda_iso_N12_z.fillna(1e99) != b.lambda_iso_N12_v.fillna(1e99)) |
       ((b.iso_intercept_z - b.iso_intercept_v).abs() > 1e-12) | (b.iso_fit_status_z != b.iso_fit_status_v)]
cols = ["route", "rank", "X_blind_name", "Z_blind_name", "source", "nN_z", "nN_v", "lambda_iso_N11_v", "lambda_iso_N12_v",
        "iso_fit_status_z", "iso_fit_status_v", "iso_intercept_z", "iso_intercept_v", "iso_err_main_z", "iso_err_main_v"]
print(f"curves changed: {len(ch)}"); print(ch[cols].to_string(index=False))
new = m[m._merge == "right_only"]
if len(new):
    print("new curves:"); print(new[[c for c in cols if not c.endswith("_z")]].to_string(index=False))
