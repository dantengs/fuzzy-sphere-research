"""Compare one frozen N12 spectrum with the shared VST symmetry channels."""
from pathlib import Path
import hashlib
import json
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
import pdfplumber
import scienceplots

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
DATA = HERE / "data"
DATA.mkdir(exist_ok=True)
SOURCE = Path(r"E:\CodeXFiles\fuzzy sphere计算事务\N12_blind_dual_gate_20261025")
OVERLAY = ROOT / "tableVI_N11_N12_conflict_checked_20261025"
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
manuscript = ROOT / "fuzzy_figures_update/project/main.tex"
manuscript_hash = sha(manuscript)

receipt = json.loads((SOURCE / "FROZEN.json").read_text(encoding="utf-8"))
assert all(sha(SOURCE/name) == digest for name, digest in receipt["sha256"].items())
checks = {}
for gate in ["090", "085"]:
    folder = SOURCE / ("runs/gate" + gate)
    manifest = json.loads((folder / "MANIFEST.json").read_text(encoding="utf-8"))
    assert manifest["pipeline_version"] == "0.3.5"
    assert manifest["config"]["raw_class_weight"] == int(gate)/100
    assert all(sha(folder/name) == digest for name, digest in manifest["outputs"].items())
    raw = pd.read_csv(folder / "raw_levels_classified.csv")
    raw = raw[raw.N == 12].copy()
    assert len(raw) == 264 and raw.phys_level_key.is_unique
    copies = pd.read_csv(folder / "raw_levels_all_copies.csv")
    copies = copies[copies.N == 12].copy()
    copies["P_test"] = copies.guarded & (copies.w_primary >= int(gate)/100)
    copies["D_test"] = copies.w_descendant >= int(gate)/100
    tests = copies.groupby("phys_level_key").agg(P_any=("P_test", "any"), D_any=("D_test", "any"))
    tests["conflict"] = tests.P_any & tests.D_any
    raw = raw.merge(tests, left_on="phys_level_key", right_index=True, validate="one_to_one")
    raw["frozen_cls"] = raw.cls
    raw.loc[raw.conflict, "cls"] = "ambiguous_primary_descendant_overlap"
    assert int(raw.conflict.sum()) == 4
    supplied = pd.read_csv(OVERLAY / ("N12_gate"+gate+"_full_window.csv")).set_index("phys_level_key")
    assert (raw.set_index("phys_level_key").cls.sort_index() == supplied.cls.sort_index()).all()
    raw.to_csv(DATA / ("N12_gate"+gate+"_conflict_checked.csv"), index=False, encoding="utf-8-sig")
    shutil.copy2(folder / "MANIFEST.json", DATA / ("MANIFEST_gate"+gate+".json"))
    checks[gate] = {"verified_outputs": len(manifest["outputs"]), "manifest_sha256": sha(folder/"MANIFEST.json"),
                    "N12_rows": len(raw), "conflicts": int(raw.conflict.sum()), "data": raw}
for name in ["VST_EFM.csv", "VST_parameters.csv"]:
    shutil.copy2(ROOT / "curated_slots/data" / name, DATA/name)
shutil.copy2(ROOT / "source_data/FS_singlet_tuning.csv", DATA/"tuning.csv")
shutil.copy2(OVERLAY / "DATA_AUDIT.json", DATA/"conflict_reporting_audit.json")

REPS = ["1", "5", "14", "10", "30", "35", "35p", "55", "81"]
LABELS = {"1": (0, 0), "5": (1, 0), "14": (2, 0), "10": (0, 2), "30": (3, 0),
          "35": (1, 2), "35p": (0, 4), "55": (4, 0), "81": (2, 2)}
# Intrinsic parity from P(v)=-1, P(s)=P(t)=+1 and scalar-pair selection rules.
PARITY = {"1": 1, "5": -1, "14": 1, "10": 1, "30": -1, "35": -1,
          "35p": 1, "55": 1, "81": 1}
efm_all = pd.read_csv(DATA / "VST_EFM.csv")
efm_window = efm_all[(efm_all.dataset == "L23_Gt4") & (efm_all.spin <= 3)].copy()
efm_window["rep"] = efm_window.physical_representation.str.replace("'", "p", regex=False)
# Channel support is read before selecting non-boundary roots: the absence of a
# reconstructed root in the plotted Delta window is not an exclusion criterion.
support = {(r.rep, int(r.spin)) for r in efm_window.itertuples() if r.rep in REPS}
assert {rep for rep, spin in support} == set(REPS)
bs = efm_window[(efm_window.rep.isin(REPS)) & (efm_window.is_boundary == 0) &
                (efm_window.delta > 0) & (efm_window.delta <= 6.25)].copy()
parameters = pd.read_csv(DATA / "VST_parameters.csv").set_index("quantity")["L23_Gt4"]
tuning = pd.read_csv(DATA / "tuning.csv").set_index("N").loc[12]
audit = json.loads((DATA / "conflict_reporting_audit.json").read_text(encoding="utf-8"))
assert abs(tuning.g - audit["tables"]["12"]["coupling"]) < 1e-12

def exclusions(row):
    reasons = []
    if row.Delta <= 1e-8:
        reasons.append("vacuum")
    if row.conflict:
        reasons.append("P_D_conflict")
    elif row.cls != "primary":
        reasons.append(row.cls)
    if row.rep not in PARITY:
        reasons.append("irrep_outside_VST")
    elif (row.rep, int(row.L)) not in support:
        reasons.append("spin_channel_outside_VST")
    if row.rep in PARITY and row.P != PARITY[row.rep]:
        reasons.append("parity_channel_outside_VST")
    if row.L > 3 or row.Delta > 6.25:
        reasons.append("outside_common_window")
    return ";".join(reasons)

for gate in ["090", "085"]:
    frame = checks[gate]["data"]
    frame["exclusion_reasons"] = [exclusions(row) for row in frame.itertuples()]
    selected = frame[frame.exclusion_reasons == ""].copy()
    assert selected.guarded.all() and not selected.conflict.any()
    assert selected.P_any.all() and not selected.D_any.any()
    checks[gate]["selected"] = selected
    frame.to_csv(HERE / ("selection_ledger_gate"+gate+".csv"), index=False, encoding="utf-8-sig")
fs = checks["090"]["selected"]
assert len(fs) == 35 and len(checks["085"]["selected"]) == 38
assert np.max(abs(tuning.alpha*(fs.energy-tuning.E0)-fs.Delta)) < 1e-10
assert set(fs.N) == {12}
assert set(fs.rep) == set(REPS)

caption = (
    r"Mixed VST reconstruction compared with the $N_{\rm orb}=12$ spherical spectrum in common symmetry channels. "
    r"Panels are labelled by SO(5) representation dimension; $\mathbf{35}$ and $\mathbf{35}'$ distinguish the representations with $C_2=6$ and $8$, respectively. "
    r"The compared intrinsic parity is $\mathcal P=-1$ in $\mathbf5$, $\mathbf{30}$ and $\mathbf{35}$, and $\mathcal P=+1$ in the remaining panels. "
    r"Blue circles show non-boundary EFM roots at $\Lambda=23$ and the three optimized external dimensions. "
    r"Orange squares show 35 primary-classified energy eigenlevels at $V/U=1.009238$, using the frozen v0.3.5 run with weight threshold 0.90 and the independent P/D-conflict check. "
    r"Both methods are restricted to $\ell\leq3$, $0<\Delta\leq6.25$ and the representation, spin and parity channels supported by the mixed system. "
    r"The selection does not require OPE data. Small horizontal offsets separate nearby symbols at the same integer spin. "
    r"P/D-conflicting, mixed and unguarded states are not counted as primaries. The available N12 KK coverage is partial, so a missing spherical point does not establish an absent operator. "
    r"The current and stress are calibration controls; proximity of dimensions alone does not identify operators."
)
(HERE / "figure3_caption.tex").write_text("\\caption{"+caption+"}\n", encoding="utf-8")

def spread(frame, spin_column, delta_column, offset):
    result = {}
    for ell, group in frame.groupby(spin_column):
        clusters = []
        for idx, row in group.sort_values(delta_column).iterrows():
            if not clusters or row[delta_column]-clusters[-1][-1][1] >= .18:
                clusters.append([])
            clusters[-1].append((idx, row[delta_column]))
        for cluster in clusters:
            for (idx, delta), displacement in zip(cluster, (np.arange(len(cluster))-(len(cluster)-1)/2)*.09):
                result[idx] = ell + offset + displacement
    return result

BLUE, ORANGE = "#3C5488", "#A7652E"
rc = {"font.family": "serif", "font.serif": ["STIXGeneral"], "mathtext.fontset": "stix",
      "font.size": 7.5, "axes.labelsize": 8, "axes.titlesize": 9, "xtick.labelsize": 7,
      "ytick.labelsize": 7, "axes.linewidth": .6, "legend.fontsize": 7.5, "legend.frameon": False,
      "pdf.fonttype": 42, "svg.fonttype": "none", "savefig.bbox": None, "text.usetex": False}
ledger = []
with plt.style.context(["science", "no-latex"]), matplotlib.rc_context(rc):
    fig, axes = plt.subplots(3, 3, figsize=(178/25.4, 139/25.4))
    fig.subplots_adjust(left=.07, right=.985, bottom=.075, top=.86, hspace=.39, wspace=.17)
    for index, (ax, rep) in enumerate(zip(axes.flat, REPS)):
        a, b = LABELS[rep]
        title = r"$\mathbf{35}^{\prime}$" if rep == "35p" else rf"$\mathbf{{{rep}}}$"
        ax.set_title(title)
        bp = bs[bs.rep == rep]
        bx = spread(bp, "spin", "delta", -.14)
        for row in bp.itertuples():
            ax.plot(bx[row.Index], row.delta, ls="none", marker="o", color=BLUE, ms=3.6, mew=.55)
            ledger.append(dict(method="VST_L23", rep=rep, dynkin=f"[{a},{b}]", spin=row.spin, parity=PARITY[rep],
                               Delta=row.delta, x_plot=bx[row.Index], source_id=f"{row.sector}:{row.root_index}", status="nonboundary_EFM_root"))
        for key, external_rep in [("s", "1"), ("v", "5"), ("t", "14")]:
            if rep == external_rep:
                delta = float(parameters["Delta_"+key])
                ax.plot(-.14, delta, ls="none", marker="o", color=BLUE, ms=3.6)
                ax.annotate("$"+key+"$", (-.14, delta), xytext=(5, 4), textcoords="offset points", fontsize=7)
                ledger.append(dict(method="VST_L23", rep=rep, dynkin=f"[{a},{b}]", spin=0, parity=PARITY[rep],
                                   Delta=delta, x_plot=-.14, source_id=key, status="external_coordinate"))
        subset = fs[fs.rep == rep]
        fx = spread(subset, "L", "Delta", .14)
        for row in subset.itertuples():
            ax.plot(fx[row.Index], row.Delta, ls="none", marker="s", mfc="white", mec=ORANGE, ms=3.9, mew=.85, zorder=4)
            ledger.append(dict(method="FS_N12", rep=rep, dynkin=f"[{a},{b}]", spin=row.L, parity=row.P,
                               Delta=row.Delta, x_plot=fx[row.Index], source_id=row.phys_level_key, status="primary_090_conflict_checked"))
        if rep in ["1", "10"]:
            ell, delta, name = (2, 3, r"$T_{\mu\nu}$") if rep == "1" else (1, 2, r"$J_\mu$")
            ax.hlines(delta, ell-.31, ell+.32, color=".58", lw=.65, zorder=0)
            ax.annotate(name, (ell+.14, delta), xytext=(6, -8), textcoords="offset points", color=".38", fontsize=7)
        ax.set(xlim=(-.38, 3.38), ylim=(0, 6.5), xticks=range(4), yticks=[0, 2, 4, 6])
        ax.text(-.14, 1.045, "abcdefghi"[index], transform=ax.transAxes, fontsize=8.5, fontweight="bold")
        ax.text(.99, 1.045, rf"$n_{{\rm P}}={len(subset)}$", transform=ax.transAxes, ha="right", color=ORANGE, fontsize=6.5)
        if index % 3 == 0:
            ax.set_ylabel(r"$\Delta$")
        else:
            ax.set_yticklabels([])
        if index >= 6:
            ax.set_xlabel(r"Spin $\ell$")
    handles = [Line2D([], [], ls="none", marker="o", color=BLUE, ms=4, label=r"Mixed VST, $\Lambda=23$"),
               Line2D([], [], ls="none", marker="s", mfc="white", mec=ORANGE, ms=4, label=r"Fuzzy-sphere primaries, $N_{\rm orb}=12$")]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.53, .995), ncol=2, columnspacing=3, handletextpad=.5)
    fig.text(.53, .94, r"Fuzzy sphere: $V/U=1.009238$, $w_{\rm P}\geq0.90$; P/D conflicts excluded", ha="center", fontsize=7.5)
    fig.text(.53, .91, r"Shared SO(5) channels; $\ell\leq3$, $\Delta\leq6.25$; labels denote representation dimensions", ha="center", fontsize=7.2)
    for ext in ["pdf", "svg"]:
        fig.savefig(HERE / ("figure3_N12_VST_shared."+ext), bbox_inches=None, facecolor="white")
    fig.savefig(HERE / "figure3_N12_VST_shared.png", dpi=400, bbox_inches=None, facecolor="white")
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    assert all(t.get_window_extent(renderer).x0 >= -1 and t.get_window_extent(renderer).x1 <= fig.bbox.width+1
               for t in fig.findobj(matplotlib.text.Text) if t.get_visible() and t.get_text())
    plt.close(fig)

points = pd.DataFrame(ledger)
plotted = points[points.method == "FS_N12"]
assert set(plotted.source_id) == set(fs.phys_level_key) and len(plotted) == len(fs) == 35
assert len(points[points.method == "VST_L23"]) == len(bs)+3 == 57
assert all((row.rep, row.spin) in support and row.parity == PARITY[row.rep] for row in points.itertuples())
points.to_csv(HERE / "figure3_points.csv", index=False, encoding="utf-8-sig")
fs.to_csv(HERE / "figure3_N12_primary_levels.csv", index=False, encoding="utf-8-sig")
with pdfplumber.open(HERE / "figure3_N12_VST_shared.pdf") as pdf:
    assert len(pdf.pages) == 1
    assert abs(pdf.pages[0].width*25.4/72-178) < 1e-6
    assert "12" in pdf.pages[0].extract_text()
assert sha(manuscript) == manuscript_hash
qa = {"N": 12, "coupling": float(tuning.g), "version": "0.3.5", "weight_gate": .90,
      "classification_reporting": "independent P and D tests across every copy; double passes withheld",
      "N12_frozen_receipt_sha256": sha(SOURCE/"FROZEN.json"),
      "verified_run_outputs": sum(checks[g]["verified_outputs"] for g in checks),
      "raw_N12_levels": 264, "P_D_conflicts_withheld": 4,
      "shared_primary_points": len(fs), "shared_primary_counts_by_rep": fs.rep.value_counts().to_dict(),
      "sensitivity_only_shared_primary_count_gate085": len(checks["085"]["selected"]),
      "EFM_roots": len(bs), "VST_external_coordinates": 3,
      "common_ell_max": 3, "common_Delta_max": 6.25,
      "exact_channel_support": {r: sorted(ell for rep, ell in support if rep == r) for r in REPS},
      "parity_selection": PARITY, "OPE_filter": False, "nearest_dimension_matching": False,
      "N12_partial_KK_coverage_disclosed": True, "no_N11_points": True,
      "manuscript_and_other_figures_unchanged": True, "manuscript_sha256_bytes": manuscript_hash,
      "source_sha256": {p.name: sha(p) for p in DATA.iterdir() if p.is_file()}}
(HERE / "QA.json").write_text(json.dumps(qa, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
print(json.dumps({k:v for k,v in qa.items() if k != "source_sha256"}, indent=2, ensure_ascii=False))
