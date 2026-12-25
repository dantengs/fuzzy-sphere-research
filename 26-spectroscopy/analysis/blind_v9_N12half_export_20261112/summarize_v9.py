"""Summary of blind_v9 vs the zero check: changed OPE curves by source/route/status, the phi-phi-J curve, N12 half rows."""
import pandas as pd, pathlib
H = pathlib.Path(__file__).parent; Z, V = H / "runs/zero_check/run", H / "runs/blind_v9/run"
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40)
cz, cv = pd.read_csv(Z / "ope_curves.csv"), pd.read_csv(V / "ope_curves.csv")
k = ["route", "rank", "X_blind_name", "Z_blind_name", "source"]
m = cz.merge(cv, on=k, suffixes=("_z", "_v"))
num = [c for c in cz.columns if c not in k and pd.api.types.is_numeric_dtype(cz[c])]
oth = [c for c in cz.columns if c not in k and c not in num]
# change detection on the raw CSV text (pandas dtype inference differs between the two files for all-NaN columns)
import csv
def rows(p):
    r = list(csv.reader(open(p, encoding="utf-8-sig"))); h = r[0]
    return {tuple(x[h.index(c)] for c in k): x for x in r[1:]}
tz, tv = rows(Z / "ope_curves.csv"), rows(V / "ope_curves.csv")
changed = {kk for kk in tz if tz[kk] != tv.get(kk)}
chg = m.apply(lambda r: (r.route, str(r["rank"]), r.X_blind_name, r.Z_blind_name, r.source) in changed, axis=1)
c = m[chg]
print("changed curves:", len(c), "| by source:", c.source.value_counts().to_dict(), "| by route:", c.route.value_counts().to_dict())
print("status transitions:", c.groupby(["iso_fit_status_z", "iso_fit_status_v"]).size().to_dict())
print("nN transitions:", c.groupby(["nN_z", "nN_v"]).size().to_dict())
d = (c.iso_intercept_v - c.iso_intercept_z)
print(f"|d intercept|: median {d.abs().median():.4f}, max {d.abs().max():.4f}; |d|/err_v median {(d.abs()/c.iso_err_main_v).median():.2f}, max {(d.abs()/c.iso_err_main_v).max():.2f}")
big = c.assign(dint=d, ratio=d.abs() / c.iso_err_main_v).sort_values("ratio", ascending=False).head(8)
print(big[k[:4] + ["nN_v", "iso_intercept_z", "iso_intercept_v", "iso_err_main_v", "ratio"]].to_string(index=False))
print("\nphi-phi-J candidates (X = 5|L0|P-1, Z in rep 10 at L1, rank 1):")
for name, df in (("zero", cz), ("v9", cv)):
    s = df[(df.X_blind_name.str.startswith("5|L0|P-1")) & (df.Z_blind_name.str.startswith("10|L1")) & (df["rank"] == 1)]
    cols = ["route", "X_blind_name", "Z_blind_name", "source", "nN"] + [f"lambda_iso_N{n}" for n in (10, 11, 12)] + \
           ["iso_fit_status", "iso_intercept", "iso_err_main", "iso_quadratic_intercept"]
    print(name); print(s[[x for x in cols if x in s.columns]].to_string(index=False))
r = pd.read_csv(V / "ope_rows_stageB_exact.csv")
h = r[r.sector == "half"]
print("\nhalf stageB rows by N (all / with contraction_status / publishable-like exact):")
print(h.groupby("N").agg(rows=("me", "size"), with_status=("contraction_status", lambda s: s.notna().sum())).T.to_string())
