"""Read-only audit of the inserted figures/tables against their numerical sources."""
from pathlib import Path
import csv
import hashlib
import json
import re

import numpy as np
import pandas as pd
import pdfplumber

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
P = ROOT / "fuzzy_figures_update/project"
BRANCH = Path(r"E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline\results\weight_gate_085_20261025")
raw = pd.read_csv(BRANCH / "baseline_090/raw_levels_classified.csv")
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
main_before = sha(P / "main.tex")
snap = json.loads((ROOT / "curated_slots/data/frozen_FS.json").read_text(encoding="utf-8"))
report = {}

family = pd.read_csv(ROOT / "curated_slots/data/family_eigenlevels.csv")
rep = {"phi": "5", "J": "10", "T": "14"}
family_errors = []
for row in family.itertuples():
    group = raw[(raw.N == row.N) & (raw.rep == rep[row.family]) & (raw.L == row.L) & (raw.P == row.P)]
    hit = group.loc[(group.Delta-row.Delta).abs().idxmin()]
    assert abs(hit.Delta-row.Delta) < 1e-10
    if hit.cls != ("primary" if row.kind == "P" else "descendant"):
        family_errors.append([row.spectrum_id, row.N, "classification"])
    if row.kind == "D" and hit.parent_track != row.parent_track:
        family_errors.append([row.spectrum_id, row.N, "parent"])
assert not family_errors
report["families"] = {"matched_eigenlevels": len(family), "classification_and_parent_errors": family_errors,
                      "scope": "three representative families, not a complete spectrum", "size_window": "N5-11"}

stable = pd.read_csv(BRANCH / "stable_090/stable_PD_spectrum.csv").set_index("谱ID")
old_stable = pd.read_csv(ROOT / "curated_slots/data/stable_spectra.csv").set_index("id")
assert set(stable.index) == set(old_stable.index)
max_spectral_difference = 0.
for sid, row in old_stable.iterrows():
    assert row.category == stable.loc[sid, "KK分类"]
    for n in range(5, 12):
        max_spectral_difference = max(max_spectral_difference, abs(row[f"Delta_N{n}"]-stable.loc[sid, f"Δ_N{n}"]))
assert max_spectral_difference < 1e-11
report["appendix_stable_spectrum_tables"] = {"rows": 115, "P_including_vacuum": 38, "D": 77,
    "max_difference_from_current_090_baseline": max_spectral_difference,
    "scope": "stable cross-size trajectories; distinct from the 63 single-N nonvacuum primaries"}

ope_new = pd.read_csv(BRANCH / "stable_090/stable_OPE.csv").set_index("OPE_ID")
ope_old = pd.read_csv(ROOT / "curated_slots/data/stable_OPE.csv").set_index("id")
assert set(ope_new.index) == set(ope_old.index)
max_ope_difference = 0.
for oid, row in ope_old.iterrows():
    assert (row.X, row.route.replace("phi", "φ"), row.Z) == tuple(ope_new.loc[oid, ["谱ID_X", "插入算符", "谱ID_Z"]])
    for n in range(5, 12):
        max_ope_difference = max(max_ope_difference, abs(row[f"lambda_iso_N{n}"]-ope_new.loc[oid, f"λ_N{n}"]))
assert max_ope_difference < 1e-10
report["appendix_OPE_table"] = {"routes": 76, "max_difference_from_current_090_baseline": max_ope_difference,
    "scope": "retained routes, not 76 independent continuum tensor structures"}

accepted = snap["ope"]["accepted"]
def curve(route, x, z):
    matches = [a for a in accepted if (a["route"], a["X_spectrum_id"], a["Z_spectrum_id"]) == (route, x, z)]
    assert len(matches) == 1
    return {int(n): float(v) for n, v in matches[0]["values"].items()}
v, s, t = "S0024", "S0003", "S0098"
vvt_t = {n: x/14**.25 for n, x in curve("T", v, v).items()}
vvt_v = {n: x*14**.25/np.sqrt(5) for n, x in curve("phi", v, t).items()}
ratios = {
    "vvs_over_vvt": {n: x/vvt_t[n] for n, x in curve("S", v, v).items()},
    "vvs_alt": {n: x/np.sqrt(5)/vvt_v[n] for n, x in curve("phi", v, s).items()},
    "stt_over_vvt": {n: x/vvt_t[n] for n, x in curve("S", t, t).items()},
    "stt_alt": {n: x/vvt_t[n] for n, x in curve("T", s, t).items()},
    "ttt_over_vvt": {n: x/14**.25/vvt_t[n] for n, x in curve("T", t, t).items()},
    "sss_over_vvt": {n: x/vvt_t[n] for n, x in curve("S", s, s).items()}}
saved_ratios = pd.read_csv(ROOT / "source_data/scalar_OPE_routes.csv").set_index("N")
ratio_error = max(abs(value-saved_ratios.loc[n, key]) for key, series in ratios.items() for n, value in series.items())
assert ratio_error < 1e-12
table = (P / "paper_scalar_ope.tex").read_text(encoding="utf-8")
parameters = pd.read_csv(ROOT / "curated_slots/data/VST_parameters.csv").set_index("quantity")["L23_Gt4"]
comparisons = {}
for triple in ["vvs", "ttt", "stt", "sss"]:
    line = next(line for line in table.splitlines() if line.startswith(r"$\beta_{" + triple + "}"))
    for n in [10, 11]:
        assert f"{ratios[triple+'_over_vvt'][n]:.6f}" in line
    vst = float(parameters[triple+"/vvt"])
    assert f"{vst:.6f}" in line
    comparisons[triple] = {"VST": vst, "FS_N11": ratios[triple+"_over_vvt"][11],
        "relative_difference_percent": 100*(ratios[triple+"_over_vvt"][11]/vst-1)}
report["main_scalar_OPE_table_and_appendix_ratio_figure"] = {"reproduced_main_values": 8,
    "reproduced_ratio_figure_points": 42, "max_ratio_error": ratio_error,
    "N11_comparison": comparisons,
    "interpretation": "finite-size and insertion-route differences remain substantial for some coefficients"}

core = pd.read_csv(ROOT / "curated_slots/data/core_OPE_iso.csv")
core_error = 0.
current_id = next(a["id"] for a in snap["records"] if a["primary_blind_name"] == "10|L1|P+1|b1")
for channel, target in [("T", t), ("S", s), ("J", current_id), ("stress", "S0013")]:
    rows = core[core.channel == channel]
    if not len(rows):
        continue
    for row in rows.itertuples():
        value = abs(curve("phi", v, target)[row.N])
        core_error = max(core_error, abs(value-row.lambda_iso))
assert core_error < 1e-10
report["appendix_core_OPE_figure"] = {"source_rows": len(core), "max_canonical_curve_error": core_error,
    "convention": "canonical isometric CG; independent of the scalar beta-ratio normalization"}

tuning = pd.read_csv(ROOT / "source_data/FS_singlet_tuning.csv").set_index("N")
singlet = pd.read_csv(ROOT / "original_slots/01_singlet/source_data.csv").set_index("N")
singlet_error = max(abs(singlet.loc[n, "Delta_s_effective"]-tuning.loc[n, "Delta_S"]) for n in singlet.index)
assert singlet_error < 1e-12
assert np.max(abs(tuning.alpha*(tuning.E_J-tuning.E0)-2)) < 1e-12
assert np.max(abs(tuning.alpha*(tuning.E_S-tuning.E0)-tuning.Delta_S)) < 1e-12
assert np.max(abs(singlet.VST_L23_coordinate-parameters.Delta_s)) < 1e-12
report["singlet_figure"] = {"points": 8, "max_source_difference": singlet_error,
    "N12": "targeted eigenlevel, explicitly distinguished from the N<=11 full classification"}

order_dir = ROOT / "fuzzy_figures_update/data"
order = pd.read_csv(order_dir / "source_data_211_points.csv")
fits = pd.read_csv(order_dir / "FSS_all_windows.csv")
assert len(order) == 211 and not order.duplicated(["N", "g"]).any()
indexed = order.set_index(["N", "g"])
fit_error = 0.
for fit in fits.itertuples():
    ns = np.array([int(n) for n in fit.Ns.split(";")])
    vals = np.array([indexed.loc[(n, fit.g), fit.observable] for n in ns])
    slope = np.linalg.lstsq(np.column_stack([np.ones(len(ns)), np.log(ns)]), np.log(vals), rcond=None)[0][1]
    fit_error = max(fit_error, abs(-slope*(1 if fit.observable == "m2_component" else 2)-fit.Delta_effective))
assert fit_error < 1e-12
report["order_parameter_figure"] = {"measurement_points": 211, "recomputed_fits": len(fits),
    "max_exponent_difference": fit_error, "classification_filter": "none; observables, not a primary catalogue",
    "interpretation": "fixed-coupling finite-window exponents, not thermodynamic critical dimensions"}

assets = ["paper_families", "fig_singlet_physics", "appendix_scalar_routes", "appendix_core_ope"]
assert all(sha(P/(name+".pdf")) == sha(ROOT/"curated_slots/project"/(name+".pdf")) for name in assets)
new_pdf = HERE / "figure3_complete_primary.pdf"
with pdfplumber.open(new_pdf) as pdf:
    assert len(pdf.pages) == 1
    text = pdf.pages[0].extract_text()
    assert "63" in text and "0.90" in text
    report["new_figure_pdf"] = {"pages": 1, "width_mm": pdf.pages[0].width*25.4/72,
        "height_mm": pdf.pages[0].height*25.4/72, "searchable_text": True}
assert sha(P / "main.tex") == main_before
assert hashlib.sha256((P / "main.tex").read_text(encoding="utf-8").encode()).hexdigest() == "fb0af6c152ccfeb82324222ea8df7e9891f1e26072c16daefecda7c4420b984b"
report["manuscript_and_other_figures_modified"] = False
(HERE / "other_figures_audit.json").write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
print(json.dumps(report, indent=2, ensure_ascii=False))
