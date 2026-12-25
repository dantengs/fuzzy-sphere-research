"""Compare blind_v0.3.3 (N5-10) with blind_v0.3.4 (N5-11): N<=10 invariance, tracks, curves, key channels, N11 summary."""
import sys, json, numpy as np, pandas as pd
A, B, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
import os; os.makedirs(OUT, exist_ok=True)
rep = {}
NAMECOL = lambda c: ('track' in c) or ('blind_name' in c)
for f in ["primaries_per_N.csv", "raw_levels_classified.csv", "ope_rows_integer_exact.csv", "ope_rows_stageB_exact.csv",
          "stageB_primaries.csv", "cross_sector_classification.csv", "ope_rows_half_production.csv", "primary_modes_all_copies.csv",
          "raw_levels_all_copies.csv", "stageB_raw_levels.csv", "family_spans.csv", "borderline_levels.csv"]:
    try:
        a = pd.read_csv(f"{A}/{f}", low_memory=False); b = pd.read_csv(f"{B}/{f}", low_memory=False)
    except FileNotFoundError:
        continue
    if "N" not in a.columns:
        rep[f] = "no N column"; continue
    b10 = b[b.N <= 10]
    cols = [c for c in a.columns if c in b.columns and not NAMECOL(c)]
    sa = a[cols].astype(str).apply("|".join, axis=1).sort_values().reset_index(drop=True)
    sb = b10[cols].astype(str).apply("|".join, axis=1).sort_values().reset_index(drop=True)
    same = len(sa) == len(sb) and bool((sa == sb).all())
    na = a[[c for c in a.columns if NAMECOL(c)]].astype(str).apply("|".join, axis=1).sort_values().reset_index(drop=True) if any(NAMECOL(c) for c in a.columns) else None
    nb = b10[[c for c in a.columns if NAMECOL(c)]].astype(str).apply("|".join, axis=1).sort_values().reset_index(drop=True) if na is not None else None
    names_same = None if na is None else (len(na) == len(nb) and bool((na == nb).all()))
    rep[f] = dict(rows_v033=len(a), rows_v034_Nle10=len(b10), rows_v034_N11=int((b.N == 11).sum()),
                  physical_columns_identical_Nle10=same, track_names_identical_Nle10=names_same)
# tracks
ta = pd.read_csv(f"{A}/primary_tracks.csv"); tb = pd.read_csv(f"{B}/primary_tracks.csv")
m = ta.merge(tb, on="blind_name", suffixes=("_a", "_b"))
d = (m.fit_intercept_b - m.fit_intercept_a)
rep["tracks"] = dict(v033=len(ta), v034=len(tb), common_names=len(m), with_N11=int(tb.Delta_N11.notna().sum()),
                     intercept_change_abs_median=float(d.abs().median()), q90=float(d.abs().quantile(.9)), max=float(d.abs().max()),
                     new_names=sorted(set(tb.blind_name) - set(ta.blind_name)), lost_names=sorted(set(ta.blind_name) - set(tb.blind_name)))
m[["blind_name", "Delta_N10_a", "Delta_N11", "fit_intercept_a", "fit_err_main_a", "fit_intercept_b", "fit_err_main_b", "fit_model_dominated_b"]]\
    .assign(change=d).sort_values("change", key=abs, ascending=False).to_csv(f"{OUT}/tracks_v033_vs_v034.csv", index=False)
# curves
ca = pd.read_csv(f"{A}/ope_curves.csv"); cb = pd.read_csv(f"{B}/ope_curves.csv")
k = ["route", "rank", "X_blind_name", "Z_blind_name", "source"]
mc = ca.merge(cb, on=k, how="outer", suffixes=("_a", "_b"), indicator=True)
both = mc[mc._merge == "both"]; dd = (both.iso_intercept_b - both.iso_intercept_a).abs()
rel = dd / both.iso_intercept_a.abs().clip(lower=1e-3)
rep["curves"] = dict(v033=len(ca), v034=len(cb), common=len(both), only_v033=int((mc._merge == "left_only").sum()), only_v034=int((mc._merge == "right_only").sum()),
                     with_N11=int(cb.lambda_iso_N11.notna().sum()), fitted_v033=int(ca.iso_intercept.notna().sum()), fitted_v034=int(cb.iso_intercept.notna().sum()),
                     abs_change_median=float(dd.median()), q90=float(dd.quantile(.9)), max=float(dd.max()),
                     rel_change_median=float(rel.median()), rel_q90=float(rel.quantile(.9)),
                     within_err_main_v033=int((dd <= both.iso_err_main_a).sum()), n_compared=int(dd.notna().sum()))
both.assign(abs_change=dd, rel_change=rel)[k + ["lambda_iso_N10_a", "lambda_iso_N11", "iso_intercept_a", "iso_err_main_a", "iso_intercept_b", "iso_err_main_b", "abs_change", "rel_change"]]\
    .sort_values("abs_change", ascending=False).to_csv(f"{OUT}/curves_v033_vs_v034.csv", index=False)
key = {"phiphiS": ("phi", 0, "5|L0|P-1|b1", "1|L0|P+1|b2"), "phiphiT": ("phi", 0, "5|L0|P-1|b1", "14|L0|P+1|b1"),
       "phiphiJ": ("phi", 1, "5|L0|P-1|b1", "10|L1|P+1|b1"), "phiphistress": ("phi", 2, "5|L0|P-1|b1", "1|L2|P+1|b1"),
       "SSS": ("S", 0, "1|L0|P+1|b2", "1|L0|P+1|b2"), "TTS(S ins)": ("S", 0, "14|L0|P+1|b1", "14|L0|P+1|b1")}
rows = []
for name, (r, rk, X, Z) in key.items():
    s = both[(both.route == r) & (both["rank"] == rk) & (both.X_blind_name == X) & (both.Z_blind_name == Z)]
    for _, x in s.iterrows():
        rows.append(dict(channel=name, source=x.source, lam_N10=x.lambda_iso_N10_a, lam_N11=x.lambda_iso_N11,
                         v033=x.iso_intercept_a, v033_err=x.iso_err_main_a, v034=x.iso_intercept_b, v034_err=x.iso_err_main_b,
                         v034_model_dominated=x.iso_model_dominated_b))
pd.DataFrame(rows).to_csv(f"{OUT}/key_channels.csv", index=False); rep["key_channels"] = rows
# N11 summary
rl = pd.read_csv(f"{B}/raw_levels_classified.csv", low_memory=False)
rep["class_counts"] = {int(n): g.cls.value_counts().to_dict() for n, g in rl.groupby("N") if n >= 9}
cs = pd.read_csv(f"{B}/cross_sector_classification.csv")
rep["cross_sector_agree"] = {int(n): float((g.cls_stageB == g.cls_integer).mean()) for n, g in cs.groupby("N")}
ga = json.load(open(f"{A}/gates.json")); gb = json.load(open(f"{B}/gates.json"))
rep["kappa_threshold"] = [ga["kappa_threshold"], gb["kappa_threshold"]]
rep["gates_N11"] = {kk: (v.get("11") if isinstance(v, dict) and "11" in v else None) for kk, v in gb.items() if isinstance(v, dict)}
json.dump(rep, open(f"{OUT}/compare_summary.json", "w"), indent=1, default=str)
print(json.dumps(rep, indent=1, default=str)[:9000])
