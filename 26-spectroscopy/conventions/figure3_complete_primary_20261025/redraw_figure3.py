"""Preview one complete finite-size primary-spectrum comparison."""
from pathlib import Path
import argparse
import hashlib
import json
import shutil
import string

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
import scienceplots

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
parser = argparse.ArgumentParser()
parser.add_argument("--dynkin", action="store_true")
args = parser.parse_args()
STEM = "figure3_complete_primary" + ("_dynkin" if args.dynkin else "")
DATA = HERE / "data"
DATA.mkdir(exist_ok=True)
BRANCH = Path(r"E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline\results\weight_gate_085_20261025")
RUN = BRANCH / "baseline_090"

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

manifest = json.loads((RUN / "MANIFEST.json").read_text(encoding="utf-8"))
assert manifest["pipeline_version"] == "0.3.4"
assert manifest["config"]["raw_class_weight"] == .90
for name, digest in manifest["outputs"].items():
    assert sha(RUN / name) == digest, name
for src, name in [(RUN / "raw_levels_classified.csv", "raw_levels_classified.csv"),
                  (RUN / "MANIFEST.json", "classification_MANIFEST.json"),
                  (ROOT / "curated_slots/data/VST_EFM.csv", "VST_EFM.csv"),
                  (ROOT / "curated_slots/data/VST_parameters.csv", "VST_parameters.csv"),
                  (ROOT / "source_data/FS_singlet_tuning.csv", "tuning.csv")]:
    shutil.copy2(src, DATA / name)

raw = pd.read_csv(DATA / "raw_levels_classified.csv")
window = raw[(raw.N == 11) & (raw.L <= 4) & (raw.Delta <= 6.25)]
fs = window[(window.cls == "primary") & (window.Delta > 1e-8)].copy()
vacuum = window[(window.cls == "primary") & (window.Delta.abs() <= 1e-8)]
assert len(fs) == 63 and len(vacuum) == 1
assert fs.phys_level_key.is_unique and fs.guarded.all()
assert fs.copy_class_consistent.all()
assert (fs.w_primary >= .90).all()
assert set(fs.N) == {11}
# No OPE file is loaded, and no OPE property enters point selection.
efm = pd.read_csv(DATA / "VST_EFM.csv")
bs = efm[(efm.dataset == "L23_Gt4") & (efm.is_boundary == 0) &
         (efm.spin <= 4) & (efm.delta > 0) & (efm.delta <= 6.25)].copy()
params = pd.read_csv(DATA / "VST_parameters.csv").set_index("quantity")["L23_Gt4"]
tuning = pd.read_csv(DATA / "tuning.csv").set_index("N").loc[11]
REP_ORDER = ["1", "5", "14", "10", "30", "35", "35p", "55", "81", "105",
             "C2=15{84|154}", "C2=20{231|91}"]
assert set(fs.rep) == set(REP_ORDER)
DYNDATA = {"1": (0, 0), "5": (1, 0), "14": (2, 0), "10": (0, 2),
           "30": (3, 0), "35": (1, 2), "35p": (0, 4), "55": (4, 0),
           "81": (2, 2), "105": (1, 4)}
for rep, (a, b) in DYNDATA.items():
    assert (a+1)*(b+1)*(a+b+2)*(2*a+b+3)//6 == int(rep.replace("p", ""))

caption = (
    r"Complete primary-classified spherical spectrum and mixed-correlator reconstruction. "
    r"Blue circles show non-boundary EFM roots at $\Lambda=23$, together with the three optimized external dimensions. "
    r"Orange squares ($\mathcal P=+1$) and diamonds ($\mathcal P=-1$) show all 63 non-vacuum energy eigenlevels classified as primary at "
    r"$N_{\rm orb}=11$, $V/U=0.975348$, within $\ell\leq4$ and $0<\Delta\leq6.25$, using the frozen v0.3.4 baseline with primary-subspace weight threshold 0.90. "
    r"Selection is independent of OPE coverage. Small horizontal offsets separate symbols at the same integer spin. Panels (k,l) retain primary-classified states whose quadratic Casimir does not uniquely fix the SO(5) representation. "
    r"The current and stress are calibration controls. Dimensions are finite-size eigenlevel estimates, and EFM roots are reconstruction estimates; no one-to-one operator assignment is implied."
)
if args.dynkin:
    caption = caption.replace("Blue circles show", r"Channels are labelled by $B_2$ Dynkin labels $[a,b]$, with $\mathbf5=[1,0]$ and $\mathbf4=[0,1]$. Blue circles show")
(HERE / ("figure3_caption_dynkin.tex" if args.dynkin else "figure3_caption.tex")).write_text("\\caption{" + caption + "}\n", encoding="utf-8")

blue, orange = "#3C5488", "#A7652E"
def separate_close_points(rows, spin_column, delta_column, offset):
    positions = {}
    for ell, group in rows.groupby(spin_column):
        ordered = group.sort_values(delta_column)
        clusters = []
        for index, row in ordered.iterrows():
            if not clusters or row[delta_column] - clusters[-1][-1][1] >= .18:
                clusters.append([])
            clusters[-1].append((index, row[delta_column]))
        for cluster in clusters:
            displacements = (np.arange(len(cluster)) - (len(cluster)-1)/2) * .09
            for (index, _), displacement in zip(cluster, displacements):
                positions[index] = ell + offset + displacement
    return positions

rc = {"font.family": "serif", "font.serif": ["STIXGeneral"], "mathtext.fontset": "stix",
      "font.size": 7.5, "axes.labelsize": 8, "axes.titlesize": 9,
      "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.linewidth": .6,
      "legend.fontsize": 7.2, "legend.frameon": False, "pdf.fonttype": 42,
      "svg.fonttype": "none", "savefig.bbox": None, "text.usetex": False}
ledger = []
with plt.style.context(["science", "no-latex"]), matplotlib.rc_context(rc):
    fig, axes = plt.subplots(4, 3, figsize=(178/25.4, 174/25.4))
    fig.subplots_adjust(left=.068, right=.985, bottom=.063, top=.875, hspace=.40, wspace=.17)
    for index, (ax, rep) in enumerate(zip(axes.flat, REP_ORDER)):
        label = string.ascii_lowercase[index]
        bp = bs[bs.physical_representation == rep.replace("p", "'")]
        blue_x = separate_close_points(bp, "spin", "delta", -.14)
        for row in bp.itertuples():
            x = blue_x[row.Index]
            ax.plot(x, row.delta, marker="o", ms=3.5, color=blue, ls="none", mew=.55, zorder=3)
            ledger.append(dict(method="VST_L23", rep=rep, spin=row.spin, parity="", Delta=row.delta,
                               x_plot=x, source_id=f"{row.sector}:{row.root_index}", status="nonboundary_EFM_root"))
        for key, rrep in [("s", "1"), ("v", "5"), ("t", "14")]:
            if rep == rrep:
                delta = float(params["Delta_" + key])
                ax.plot(-.13, delta, marker="o", ms=3.5, color=blue, ls="none", zorder=3)
                ax.annotate("$" + key + "$", (-.13, delta), xytext=(5, 4), textcoords="offset points", fontsize=7)
                ledger.append(dict(method="VST_L23", rep=rep, spin=0, parity="", Delta=delta,
                                   x_plot=-.13, source_id=key, status="external_coordinate"))
        subset = fs[fs.rep == rep].sort_values(["L", "Delta", "P"])
        orange_x = separate_close_points(subset, "L", "Delta", .14)
        for row in subset.itertuples():
            marker = "s" if row.P == 1 else "D"
            x = orange_x[row.Index]
            ax.plot(x, row.Delta, ls="none", marker=marker, mfc="white", mec=orange,
                    ms=3.7 if row.P == 1 else 3.4, mew=.8, zorder=4)
            ledger.append(dict(method="FS_N11", rep=rep, spin=row.L, parity=row.P, Delta=row.Delta,
                               x_plot=x, source_id=row.phys_level_key, status="primary_gate_090"))
        if rep in ["1", "10"]:
            ell, delta, text = (2, 3, r"$T_{\mu\nu}$") if rep == "1" else (1, 2, r"$J_\mu$")
            ax.hlines(delta, ell-.33, ell+.34, color=".58", lw=.65, zorder=1)
            ax.annotate(text, (ell+.13, delta), xytext=(6, -8), textcoords="offset points", color=".38", fontsize=7)
        if rep.startswith("C2="):
            c2 = int(rep.split("=")[1].split("{")[0])
            title = rf"$C_2={c2}$"
            if args.dynkin:
                title = r"$[0,6]$ or $[3,2]$" if c2 == 15 else r"$[5,0]$ or $[1,6]$"
            uncertainty = rf"$C_2={c2}$; irrep unresolved" if args.dynkin else "irrep unresolved"
            ax.text(.97, .05, uncertainty, transform=ax.transAxes, ha="right", fontsize=6.5, color=".35")
        else:
            title = r"$\mathbf{35}^{\prime}$" if rep == "35p" else rf"$\mathbf{{{rep}}}$"
            if args.dynkin:
                a, b = DYNDATA[rep]
                title = rf"$[{a},{b}]$"
        ax.set(title=title, xlim=(-.38, 4.38), ylim=(0, 6.5), xticks=range(5), yticks=[0, 2, 4, 6])
        ax.text(-.13, 1.045, label, transform=ax.transAxes, fontweight="bold", fontsize=8.5)
        ax.text(.99, 1.045, rf"$n_{{\rm P}}={len(subset)}$", transform=ax.transAxes, ha="right", fontsize=6.5, color=orange)
        if index % 3 == 0:
            ax.set_ylabel(r"$\Delta$")
        else:
            ax.set_yticklabels([])
        if index >= 9:
            ax.set_xlabel(r"Spin $\ell$")
        if index >= 9:
            ax.set_facecolor("#FAFAFA")
    handles = [Line2D([], [], ls="none", marker="o", color=blue, ms=4, label=r"VST $\Lambda=23$"),
               Line2D([], [], ls="none", marker="s", mfc="white", mec=orange, ms=4, label=r"FS $\mathcal{P}=+1$"),
               Line2D([], [], ls="none", marker="D", mfc="white", mec=orange, ms=3.8, label=r"FS $\mathcal{P}=-1$")]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.53, .995), ncol=3,
               columnspacing=2.2, handletextpad=.45)
    fig.text(.53, .945, r"Fuzzy sphere: $N_{\rm orb}=11$, $V/U=0.975348$, $w_{\rm P}\geq0.90$ (v0.3.4)",
             ha="center", fontsize=7.6)
    note = r"All 63 non-vacuum P levels; $\ell\leq4$, $\Delta\leq6.25$; both parities"
    if args.dynkin:
        note += r"; $B_2$: $\mathbf{5}=[1,0]$"
    fig.text(.53, .920, note, ha="center", fontsize=7.3)
    for ext in ["pdf", "svg"]:
        fig.savefig(HERE / (STEM + "." + ext), bbox_inches=None, facecolor="white")
    fig.savefig(HERE / (STEM + ".png"), dpi=400, bbox_inches=None, facecolor="white")
    # All figure artists are inside the declared output page.
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    bbox = fig.bbox
    assert all(t.get_window_extent(renderer).x0 >= -1 and t.get_window_extent(renderer).x1 <= bbox.width+1
               for t in fig.findobj(matplotlib.text.Text) if t.get_visible() and t.get_text())
    plt.close(fig)

points = pd.DataFrame(ledger)
fs_ledger = points[points.method == "FS_N11"]
assert set(fs_ledger.source_id) == set(fs.phys_level_key)
assert len(fs_ledger) == len(fs) == 63
if args.dynkin:
    previous_points = pd.read_csv(HERE / "figure3_points.csv")
    comparison_points = points.copy()
    comparison_points["parity"] = pd.to_numeric(comparison_points.parity, errors="coerce")
    pd.testing.assert_frame_equal(comparison_points, previous_points, check_dtype=False)
else:
    points.to_csv(HERE / "figure3_points.csv", index=False, encoding="utf-8-sig")
fs.to_csv(HERE / "all_63_primary_levels.csv", index=False, encoding="utf-8-sig")
old = pd.read_csv(ROOT / "fuzzy_figures_update/project/paper_data_main_spectrum.csv")
old_fs = old[old.method == "FS_N11"]
assert all(np.min(abs(fs[(fs.rep == row.rep.replace("'", "p")) & (fs.L == row.spin)].Delta-row.Delta)) < 1e-10
           for row in old_fs.itertuples())
qa = {"N": 11, "g": float(tuning.g), "classification_version": "0.3.4", "primary_weight_gate": .90,
      "verified_frozen_outputs": len(manifest["outputs"]), "classification_manifest_sha256": sha(RUN / "MANIFEST.json"),
      "ell_max": 4, "Delta_max": 6.25, "all_nonvacuum_primary_levels": len(fs),
      "unique_irrep_levels": int((~fs.rep.str.startswith("C2=")).sum()),
      "irrep_unresolved_but_primary_classified": int(fs.rep.str.startswith("C2=").sum()),
      "by_rep": fs.rep.value_counts().to_dict(), "vacuum_excluded": len(vacuum),
      "OPE_filter_used": False, "all_old_24_FS_points_retained": True,
      "FS_points_added": len(fs)-len(old_fs), "EFM_nonboundary_roots": len(bs), "external_coordinates": 3,
      "all_primary_copies_classification_consistent": bool(fs.copy_class_consistent.all()),
      "guarded_all": bool(fs.guarded.all()), "min_primary_weight": float(fs.w_primary.min()),
      "no_manuscript_files_modified": True,
      "source_sha256": {p.name: sha(p) for p in DATA.iterdir() if p.is_file()}}
if args.dynkin:
    qa.update({"channel_labels": "B2 Dynkin labels", "all_point_coordinates_identical_to_dimension_labelled_figure": True,
               "only_titles_convention_note_and_caption_changed": True})
(HERE / ("figure3_QA_dynkin.json" if args.dynkin else "figure3_QA.json")).write_text(json.dumps(qa, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
print(json.dumps(qa, indent=2, ensure_ascii=False))
