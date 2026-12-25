"""Dry-run report of descendant_span_v1 (dry_run_acceptance of config/descendant_span_v1.json).
python tools/ds_dryrun_report.py <gate090_run> <v041_run> <v041_harden> <results_dir> <out_dir>
results_dir holds run_ds_{B,A,S1prime} and resolve_ds_{B,A,S1prime}.  No published table is read."""
import json, os, sys, hashlib
import numpy as np
import pandas as pd

G90, V41, H41, RES, OUT = sys.argv[1:6]
os.makedirs(OUT, exist_ok=True)
rd = lambda d, f: pd.read_csv(os.path.join(d, f), low_memory=False)
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
OPTS = ["B", "A", "S1prime"]
K = ["N", "block", "L", "basis_index"]
SK = ["N", "block", "L", "C2", "X", "P"]
rep = {}

base = rd(G90, "raw_levels_all_copies.csv")
dual = base[base.guarded & (base.w_primary >= 0.9) & (base.w_descendant >= 0.9)].copy()
rep["dual_pass_copies"] = len(dual); rep["dual_pass_levels"] = int(dual.phys_level_key.nunique())
h41 = rd(H41, "T7_levels_revised.csv")
split_keys = list(h41[h41.cross_copy_split].phys_level_key)
rep["cross_copy_split_levels"] = split_keys

R, S, C, Dr, L4 = {}, {}, {}, {}, {}
for o in OPTS:
    R[o] = rd(os.path.join(RES, f"resolve_ds_{o}"), "S3_raw_copies_resolved.csv")
    L4[o] = rd(os.path.join(RES, f"resolve_ds_{o}"), "S4_levels_final.csv").set_index("phys_level_key")
    C[o] = rd(os.path.join(RES, f"run_ds_{o}"), "descendant_span_conflicts.csv")
    C[o] = C[o][C[o].sector == "integer"].set_index("conflict_id")
    Dr[o] = rd(os.path.join(RES, f"run_ds_{o}"), "descendant_span_dropped.csv")
    Dr[o] = Dr[o][Dr[o].sector == "integer"]
    S[o] = json.load(open(os.path.join(RES, f"resolve_ds_{o}", "SUMMARY.json")))

# ---- case table: 24 dual-pass copies
cases = []
for d in dual.itertuples():
    row = dict(N=d.N, block=d.block, L=d.L, basis_index=d.basis_index, rep=d.rep, P=d.P, X=d.X, Delta=round(d.Delta, 6),
               phys_level_key=d.phys_level_key, w_P_v035=d.w_primary, w_D_v035=d.w_descendant, cls_v035=d.cls)
    for o in OPTS:
        r = R[o].merge(pd.DataFrame([{k: getattr(d, k) for k in K}]), on=K)
        if len(r) != 1:
            row[f"{o}_cls_S2"] = "MISSING"; continue
        r = r.iloc[0]
        drops = Dr[o][(Dr[o].N == d.N) & (Dr[o].block == d.block) & (Dr[o].L == d.L) & (Dr[o].C2 == d.C2) &
                      (Dr[o].X == d.X) & (Dr[o].P == d.P)]
        cid = r.conflict_id if isinstance(r.conflict_id, str) else None
        cr = C[o].loc[cid] if cid is not None and cid in C[o].index else None
        row.update({f"{o}_applied": bool(r.ds_applied), f"{o}_overcomplete": bool(r.sector_overcomplete),
                    f"{o}_n_dropped_in_sector": len(drops),
                    f"{o}_min_dropped_s2": float(drops.s2_or_residual2.min()) if len(drops) else np.nan,
                    f"{o}_w_D_S1": r.w_descendant_S1, f"{o}_w_D_final": r.w_descendant, f"{o}_w_Qclean": r.w_primary_clean,
                    f"{o}_n_conflicts_in_sector": int(r.sector_n_conflicts), f"{o}_conflict_cos2": cr.cos2 if cr is not None else np.nan,
                    f"{o}_conflict_parent": (f"pid{int(cr.parent_pid)} n{int(cr.parent_level)} D0={cr.parent_Delta:.4f} L0={int(cr.parent_L)}"
                                             if cr is not None and pd.notna(cr.parent_pid) else "-"),
                    f"{o}_K2_d": cr.K2_d if cr is not None else np.nan, f"{o}_lambda": cr.lambda_pred if cr is not None else np.nan,
                    f"{o}_cls_S2": r.cls, f"{o}_S3_a": r.S3_a, f"{o}_S3_b": r.S3_b, f"{o}_S3_c": r.S3_c,
                    f"{o}_cls_copy_final": r.cls_final,
                    f"{o}_cls_level_final": L4[o].loc[d.phys_level_key, "cls_final_phys"]})
    cases.append(row)
cases = pd.DataFrame(cases).sort_values(["N", "block", "L", "Delta"])
cases.to_csv(os.path.join(OUT, "dual_pass_cases.csv"), index=False)
rep["cases_B_S2"] = cases.B_cls_S2.value_counts().to_dict()
rep["cases_B_copy_final"] = cases.B_cls_copy_final.value_counts().to_dict()
rep["cases_B_level_final_by_level"] = cases.drop_duplicates("phys_level_key").B_cls_level_final.value_counts().to_dict()
for o in ("A", "S1prime"):
    rep[f"cases_{o}_copy_final"] = cases[f"{o}_cls_copy_final"].value_counts().to_dict()
    rep[f"cases_{o}_differs_from_B"] = int((cases[f"{o}_cls_copy_final"] != cases.B_cls_copy_final).sum())

# cross-copy split level(s)
sp = []
for k in split_keys:
    for o in OPTS:
        g = R[o][R[o].phys_level_key == k]
        sp.append(dict(phys_level_key=k, option=o, copies=";".join(f"{b}:{c}->{f}" for b, c, f in zip(g.block, g.cls, g.cls_final)),
                       level_final=L4[o].loc[k, "cls_final_phys"] if k in L4[o].index else "-",
                       classes_v035=L4[o].loc[k, "classes_v035"] if k in L4[o].index else "-"))
pd.DataFrame(sp).to_csv(os.path.join(OUT, "cross_copy_split_case.csv"), index=False)

# ---- scope checks and attribution of every class change (per raw copy, integer sectors)
for o in OPTS:
    r = R[o].copy()
    drop_sec = set(map(tuple, Dr[o][SK].values.tolist()))
    r["sector_has_dropped"] = [tuple(x) in drop_sec for x in r[SK].values.tolist()]
    r["changed_S2"] = r.cls != r.cls_v035; r["changed_final"] = r.cls_final != r.cls_v035
    dw = (r.w_descendant - r.w_descendant_v035).abs()
    untouched = ~r.sector_has_dropped & (r.sector_n_conflicts == 0)
    chk = dict(rows=len(r), untouched_rows=int(untouched.sum()),
               untouched_class_changes=int((untouched & r.changed_S2).sum()),
               untouched_max_abs_dwD=float(dw[untouched].max()) if untouched.any() else 0.0,
               untouched_rows_dwD_gt_1em12=int((untouched & (dw > 1e-12)).sum()))
    src = np.where(~r.changed_final, "unchanged", np.where(r.sector_n_conflicts > 0,
                   np.where(r.cls_final != r.cls, "S2+S3", "S2"), np.where(r.sector_has_dropped, "S1", "unexplained")))
    r["change_source"] = src
    chk["change_source_counts"] = pd.Series(src).value_counts().to_dict()
    if o == "A":
        na = ~r.ds_applied.astype(bool)
        chk["A_not_applied_rows"] = int(na.sum())
        chk["A_not_applied_class_changes"] = int((na & r.changed_final).sum())
        chk["A_not_applied_max_abs_dwD"] = float(dw[na].max()) if na.any() else 0.0
    tr = r[r.changed_final].groupby(["cls_v035", "cls_final", "change_source"]).size().rename("n").reset_index()
    tr.to_csv(os.path.join(OUT, f"class_changes_{o}.csv"), index=False)
    r[r.changed_final].to_csv(os.path.join(OUT, f"changed_copies_{o}.csv"), index=False)
    rep[f"scope_{o}"] = chk

# S1' vs B
m = R["B"].merge(R["S1prime"], on=K, suffixes=("_B", "_S1p"))
diff = m[(m.cls_B != m.cls_S1p) | (m.cls_final_B != m.cls_final_S1p)]
diff[K + ["Delta_B", "rep_B", "cls_v035_B", "cls_B", "cls_S1p", "cls_final_B", "cls_final_S1p", "w_descendant_B", "w_descendant_S1p"]].to_csv(
    os.path.join(OUT, "S1prime_vs_B_differences.csv"), index=False)
rep["S1prime_vs_B_copies_differing"] = len(diff)

# ---- physical-level transitions (B) vs the v0.3.5 baseline
b0 = rd(G90, "raw_levels_classified.csv").set_index("phys_level_key").cls
for o in OPTS:
    t = pd.crosstab(L4[o].index.map(b0).fillna("-"), L4[o].cls_final_phys)
    t.to_csv(os.path.join(OUT, f"level_transitions_{o}.csv"))
rep["S4_B_levels"] = S["B"]["S4_level_classes"]

# ---- quantities that must not change (B vs v0.4.1 run): byte identity / column identity
eq = {}
for f in ("primary_tracks.csv", "ope_rows_integer_exact.csv", "ope_curves.csv", "ope_rows_stageB_exact.csv", "tracking_sensitivity.csv"):
    eq[f] = sha(os.path.join(RES, "run_ds_B", f)) == sha(os.path.join(V41, f))
g_b = json.load(open(os.path.join(RES, "run_ds_B", "gates.json"))); g_v = json.load(open(os.path.join(V41, "gates.json")))
eq["kappa_threshold"] = g_b["kappa_threshold"] == g_v["kappa_threshold"]
for f in ("primary_modes_all_copies.csv", "primaries_per_N.csv"):
    a, b = rd(V41, f), rd(os.path.join(RES, "run_ds_B"), f)
    eq[f + " (v0.4.1 columns)"] = bool(a.equals(b[a.columns]))
rep["unchanged_B_vs_v041"] = eq

# ---- summaries
rep["summaries"] = S
sens = {}
for o, d in (("v041", V41), ("B", os.path.join(RES, "run_ds_B"))):
    s = rd(d, "sensitivity_scan.csv"); sens[o] = s.to_dict("records")
rep["sensitivity_scan"] = sens
json.dump(rep, open(os.path.join(OUT, "DRYRUN_SUMMARY.json"), "w"), indent=1, default=str)
print(json.dumps({k: v for k, v in rep.items() if k not in ("summaries", "sensitivity_scan")}, indent=1, default=str))
