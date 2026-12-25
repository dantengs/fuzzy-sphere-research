"""Result tables (workbook + CSV) from a blind run and its unblind directory (v2: sizes taken from the run, so N11 is included).
python3 tools/make_tables_v2.py <blind_dir> <unblind_dir> <out_dir>
Changes vs make_tables.py: Ns from raw_levels_classified (N5-11 for v0.3.4); T2c = per-level table of the largest N;
T3 also carries lambda_iso at the largest N.  Selections (Delta_N10 <= 6.25, Z_Delta_N10 <= 4.6) are unchanged."""
import json, os, sys
import numpy as np, pandas as pd


def main(B, U, out):
    os.makedirs(out, exist_ok=True)
    trk = pd.read_csv(f"{B}/primary_tracks.csv"); raw = pd.read_csv(f"{B}/raw_levels_classified.csv")
    cur = pd.read_csv(f"{B}/ope_curves.csv"); sens = pd.read_csv(f"{B}/sensitivity_scan.csv")
    tsen = pd.read_csv(f"{B}/tracking_sensitivity.csv"); gates = json.load(open(f"{B}/gates.json"))
    Ns = sorted(int(n) for n in raw.N.unique()); Nmax = Ns[-1]
    # T1 primary spectrum
    t1 = trk[(trk.nN >= 5) & (trk.Delta_N10 <= 6.25)].sort_values("Delta_N10").copy()
    cols = ["blind_name", "rep", "L", "P", "Ns"] + [f"Delta_N{n}" for n in Ns] + \
           ["fit_intercept", "fit_err_main", "fit_model_diff", "fit_err_with_model", "fit_model_dominated",
            "max_sigma_Delta", "all_kappa_stable", "any_ambiguous", "fit_fit_status"]
    t1 = t1[[c for c in cols if c in t1.columns]].rename(columns={"fit_intercept": "Delta_inf", "fit_err_main": "err_main",
                                                                  "fit_model_diff": "model_diff", "fit_err_with_model": "err_with_model",
                                                                  "fit_model_dominated": "model_dominated", "fit_fit_status": "fit_status"})
    # T2 classification
    t2a = pd.crosstab(raw.N, raw.cls); t2a["total"] = t2a.sum(axis=1); t2a = t2a.reset_index()
    t2b = raw[raw.N == 10].sort_values(["Delta"])[["rep", "L", "P", "Delta", "cls", "w_primary", "w_descendant", "w_primary_thr_lo",
                                                   "w_primary_thr_hi", "parent_blind_name", "parent_level", "primary_blind_name",
                                                   "gate_band", "n_copies", "copy_class_consistent"]]
    t2c = raw[raw.N == Nmax].sort_values(["Delta"])[t2b.columns.tolist()]
    # T3 key OPE
    names = trk.set_index("blind_name").Delta_N10.to_dict()
    cur["Z_Delta_N10"] = cur.Z_blind_name.map(names); cur["X_Delta_N10"] = cur.X_blind_name.map(names)
    key = cur[cur.X_blind_name.isin(["5|L0|P-1|b1", "14|L0|P+1|b1", "1|L0|P+1|b2"]) & (cur.Z_Delta_N10 <= 4.6) &
              (cur.iso_fit_status == "ok") & (cur.physical_status == "finite_window_estimate")].copy()
    key = key.sort_values(["source", "route", "X_blind_name", "Z_Delta_N10", "rank"])
    t3 = key[["source", "route", "rank", "X_blind_name", "Z_blind_name", "Z_Delta_N10", "phase_convention", "sector_used",
              "lambda_iso_N10"] + ([f"lambda_iso_N{Nmax}"] if Nmax != 10 else []) + ["iso_intercept", "iso_err_main", "iso_model_diff", "iso_err_with_model",
              "cross_sector_abs_spread"]].rename(columns={"iso_intercept": "lambda_iso_inf", "iso_err_main": "err_main",
                                                          "iso_model_diff": "model_diff", "iso_err_with_model": "err_with_model"})
    # T4 sensitivity
    t4 = sens.pivot_table(index="variant", columns="N", values="class_changes").reset_index()
    t4f = sens[sens.primary_descendant_flips > 0][["N", "variant", "primary_descendant_flips", "flipped_levels"]]
    # unblind
    s = json.load(open(f"{U}/UNBLIND_SUMMARY.json"))
    t6 = pd.read_csv(f"{U}/tableVI_comparison_N10.csv"); dos = pd.read_csv(f"{U}/disputed_states_dossier.csv")
    t7 = pd.read_csv(f"{U}/tableIII_comparison.csv")
    g = pd.DataFrame([dict(item=k, value=json.dumps(v, default=float)[:3000]) for k, v in gates.items()])
    extra = {}
    for f, name in (("normalization_constants.csv", "N1_normalization_ledger"), ("cg_table.csv", "N2_cg_table"),
                    ("convention_factors.csv", "N3_convention_factors"), ("cross_sector_classification.csv", "X1_cross_sector_class")):
        if os.path.exists(f"{B}/{f}"):
            extra[name] = pd.read_csv(f"{B}/{f}")
    if "N1_normalization_ledger" in extra:
        led = extra["N1_normalization_ledger"]
        extra["N1b_normalization_wide"] = led.pivot(index="quantity", columns="N", values="value").reset_index().merge(
            led.drop_duplicates("quantity")[["quantity", "definition", "source"]], on="quantity")
    if "X1_cross_sector_class" in extra:
        xs = extra["X1_cross_sector_class"]
        extra["X2_cross_sector_summary"] = pd.crosstab([xs.sector, xs.cls_integer], xs.cls_stageB).reset_index()
    if os.path.exists(f"{B}/stageB_primaries.csv"):
        sp = pd.read_csv(f"{B}/stageB_primaries.csv"); sp = sp[sp.Delta <= 6.25]
        extra["S1_stageB_primary_mapping"] = sp.groupby(["sector", "N"]).agg(primaries=("pid", "size"),
            mapped_to_integer=("phys_id", lambda x: int(x.notna().sum())), max_dDelta=("dDelta_to_integer", "max")).reset_index()
    sheets = {"T1_primary_spectrum": t1, "T2a_classes_per_N": t2a, "T2b_levels_N10": t2b, **({f"T2c_levels_N{Nmax}": t2c} if Nmax != 10 else {}), "T3_key_OPE": t3,
              "T4_sensitivity": t4, "T4b_PD_flips": t4f, "T5_tracking_sensitivity": tsen,
              "U1_tableIII": t7, "U2_tableVI_N10": t6, "U3_disputed_dossier": dos, "G_gates": g, **extra}
    ver = json.load(open(f"{B}/MANIFEST.json"))["pipeline_version"]
    with pd.ExcelWriter(f"{out}/blind_v{ver}_results.xlsx") as xw:
        for k, v in sheets.items():
            v.to_excel(xw, sheet_name=k[:31], index=False)
    for k, v in sheets.items():
        v.to_csv(f"{out}/{k}.csv", index=False)
    print({k: len(v) for k, v in sheets.items()})


if __name__ == "__main__":
    main(*sys.argv[1:4])
