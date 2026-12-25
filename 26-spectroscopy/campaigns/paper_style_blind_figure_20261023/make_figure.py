"""Draw a spectrum-only figure from a frozen blind run; Python 3 + numpy + matplotlib.

Run: python make_figure.py --freeze-from <frozen-result-directory>
Then: python make_figure.py  (uses only the included snapshots)
No paper spectrum table, paper state label, OPE value, or fitted intercept is read.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path
import shutil

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import AutoMinorLocator, MultipleLocator

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
OUT = ROOT / "output"
INPUTS = ("raw_levels_classified.csv", "primaries_per_N.csv", "primary_tracks.csv")
SIZES = tuple(range(5, 11))
COLORS = {5: "#3C5488", 6: "#42867A", 7: "#839B45", 8: "#B7A146", 9: "#D3834B", 10: "#B94F55"}
MARKERS = {5: "o", 6: "^", 7: "s", 8: "v", 9: "D", 10: "*"}
FAMILIES = (("phi", 2, 0, -1, r"$\phi:\ (0,-,\mathbf{5})$"),
            ("J", 3, 1, 1, r"$J_\mu:\ (1,+,\mathbf{10})$"),
            ("T", 5, 0, 1, r"$T:\ (0,+,\mathbf{14})$"))


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_csv(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def integer(row, key):
    return int(float(row[key]))


def number(row, key):
    return float(row[key])


def boolean(row, key):
    return row.get(key, "").lower() == "true"


def write_csv(path, rows):
    with Path(path).open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def freeze(source):
    """Verify every original output before copying the three figure inputs."""
    manifest_path = source / "MANIFEST.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert manifest["blind"] is True
    for name, expected in manifest["outputs"].items():
        assert sha(source / Path(name).name) == expected, f"Hash mismatch: {name}"
    DATA.mkdir(exist_ok=True)
    for name in INPUTS:
        target = DATA / name
        if target.exists():
            assert sha(target) == sha(source / name), "Existing snapshot differs; use a new figure directory"
        else:
            shutil.copy2(source / name, target)
    receipt = {
        "source_run": source.name,
        "pipeline_version": manifest["pipeline_version"],
        "blind": manifest["blind"],
        "source_manifest_sha256": sha(manifest_path),
        "source_output_hashes_verified": len(manifest["outputs"]),
        "source_run_note": manifest["note"],
        "config_sha256": manifest["config_sha256"],
        "config": {k: manifest["config"][k] for k in ["sizes", "Delta_max", "L_max", "raw_class_weight"]},
        "snapshot_sha256": {name: sha(DATA / name) for name in INPUTS},
    }
    (DATA / "SOURCE_RECEIPT.json").write_text(json.dumps(receipt, ensure_ascii=False, indent=2), encoding="utf-8")


def collect():
    receipt = json.loads((DATA / "SOURCE_RECEIPT.json").read_text(encoding="utf-8"))
    for name, expected in receipt["snapshot_sha256"].items():
        assert sha(DATA / name) == expected, f"Snapshot changed: {name}"
    raw = load_csv(DATA / INPUTS[0])
    prim = load_csv(DATA / INPUTS[1])
    tracks = load_csv(DATA / INPUTS[2])
    pmap = {r["phys_id"]: r for r in prim}
    points, selected = [], {}
    gate = receipt["config"]["raw_class_weight"]
    for family, c2, lp, parity, _ in FAMILIES:
        candidates = [r for r in tracks if integer(r, "C2") == c2 and integer(r, "L") == lp
                      and integer(r, "P") == parity and integer(r, "nN") == len(SIZES)
                      and not boolean(r, "any_ambiguous") and boolean(r, "all_kappa_stable")]
        assert candidates
        parent_track = min(candidates, key=lambda r: np.median([number(r, f"Delta_N{n}") for n in SIZES]))
        tid = parent_track["track_id"]
        selected[family] = {"track_id": tid, "blind_name": parent_track["blind_name"],
                            "C2": c2, "L": lp, "P": parity}
        parents = {integer(r, "N"): r for r in prim if r["track_id"] == tid}
        assert set(parents) == set(SIZES)
        for n, r in sorted(parents.items()):
            # These parents are effectively single eigenstates, not broad modes.
            assert number(r, "dominant_weight") > 0.999999
            assert abs(number(r, "sigma_Delta")) < 1e-10
            points.append(dict(family=family, track_id=tid, N=n, kind="primary", L=lp, P=parity,
                               level=0, Delta=number(r, "Delta"), Delta_parent=number(r, "Delta"),
                               gap=0., epsilon=0., parent_weight=1., w_descendant=0.,
                               copy_class_consistent=True, strong_family=True,
                               source_key=r["phys_id"], parent_phys_id=r["phys_id"]))
        for r in raw:
            if r["cls"] != "descendant" or r["parent_track"] != tid:
                continue
            level = integer(r, "parent_level")
            if not (1 <= level <= 3 and integer(r, "L") <= 3):
                continue
            n = integer(r, "N")
            actual_parent = pmap[r["parent_phys_id"]]
            assert actual_parent["track_id"] == tid
            assert integer(actual_parent, "N") == n
            pd = number(actual_parent, "Delta")
            assert abs(pd - number(parents[n], "Delta")) < 1e-8
            gap = number(r, "Delta") - pd
            strong = number(r, "parent_weight") >= gate and boolean(r, "copy_class_consistent")
            points.append(dict(family=family, track_id=tid, N=n, kind="descendant", L=integer(r, "L"),
                               P=integer(r, "P"), level=level, Delta=number(r, "Delta"),
                               Delta_parent=pd, gap=gap, epsilon=gap-level,
                               parent_weight=number(r, "parent_weight"), w_descendant=number(r, "w_descendant"),
                               copy_class_consistent=boolean(r, "copy_class_consistent"), strong_family=strong,
                               source_key=r["phys_level_key"], parent_phys_id=r["parent_phys_id"]))
    assert len({(r["family"], r["source_key"]) for r in points}) == len(points)
    return points, selected, receipt


def draw(points, selected, receipt, *, font_serif=None, output_dir=None):
    destination = Path(output_dir) if output_dir is not None else OUT
    destination.mkdir(exist_ok=True)
    plt.rcParams.update({
        "font.family": "serif", "font.serif": font_serif or ["STIX Two Text", "Times New Roman", "DejaVu Serif"],
        "mathtext.fontset": "stix", "font.size": 7.3, "axes.titlesize": 8.4,
        "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
        "axes.linewidth": .65, "xtick.direction": "in", "ytick.direction": "in",
        "xtick.top": True, "ytick.right": True, "xtick.major.size": 3, "ytick.major.size": 3,
        "xtick.minor.size": 1.6, "ytick.minor.size": 1.6,
        "legend.frameon": False, "svg.fonttype": "none", "pdf.fonttype": 42,
        "savefig.facecolor": "white", "figure.facecolor": "white",
    })
    fig = plt.figure(figsize=(183/25.4, 126/25.4))
    grid = fig.add_gridspec(2, 3, height_ratios=[1.45, 1], left=.080, right=.985,
                           bottom=.145, top=.855, hspace=.39, wspace=.23)
    axes = [[fig.add_subplot(grid[i, j]) for j in range(3)] for i in range(2)]
    fig.text(.5, .981, "Conformal families from the frozen blind analysis", ha="center", va="top", fontsize=10)
    handles = [Line2D([], [], linestyle="none", marker=MARKERS[n], color=COLORS[n],
                      markersize=4.5 if n != 10 else 6, label=str(n)) for n in SIZES]
    shared_legend = fig.legend(handles=handles, title=None, ncol=6, loc="upper center", bbox_to_anchor=(.54, .943),
               columnspacing=1.65, handletextpad=.35, borderaxespad=0)
    fig.text(.241, .923, r"$N_{\rm orb}$", ha="right", va="center", fontsize=7)
    diagnostics = []
    for j, (family, _, lp, parity, title) in enumerate(FAMILIES):
        ax = axes[0][j]
        rows = [r for r in points if r["family"] == family]
        parent10 = next(r["Delta"] for r in rows if r["kind"] == "primary" and r["N"] == 10)
        for ell, level in sorted({(r["L"], r["level"]) for r in rows}):
            ax.hlines(parent10 + level, ell-.35, ell+.35, color=".75", lw=1.1, zorder=0)
        for r in sorted(rows, key=lambda x: (x["N"], x["Delta"])):
            n = r["N"]
            xpos = r["L"] + .115*(7.5-n)
            if not r["strong_family"]:
                ax.plot(xpos, r["Delta"], "x", color=COLORS[n], ms=4.2, mew=.75, zorder=3)
            else:
                hollow = family == "J" and r["P"] < 0
                ax.plot(xpos, r["Delta"], linestyle="none", marker=MARKERS[n],
                        markerfacecolor="white" if hollow else COLORS[n], markeredgecolor=COLORS[n],
                        markersize=4 if n != 10 else 6, markeredgewidth=.75, zorder=4)
        ax.set_title(title, pad=8)
        ax.text(-.19, 1.04, "abc"[j], transform=ax.transAxes, fontweight="bold", fontsize=9)
        ax.set_xlim(-.4, 3.4); ax.set_ylim(0, 5.7)
        ax.set_xticks([0, 1, 2, 3]); ax.set_xlabel(r"Spin $\ell$", labelpad=3)
        ax.yaxis.set_major_locator(MultipleLocator(1)); ax.yaxis.set_minor_locator(AutoMinorLocator(2))
        if j == 0:
            ax.set_ylabel(r"Scaling dimension $\Delta$")
        else:
            ax.set_yticklabels([])
        if family == "J":
            ax.text(.97, .045, r"filled: $\mathcal{P}+$"+"\n"+r"open: $\mathcal{P}-$",
                    transform=ax.transAxes, ha="right", va="bottom", fontsize=6.5)

        lower = axes[1][j]
        lower.text(-.19, 1.04, "def"[j], transform=lower.transAxes, fontweight="bold", fontsize=9)
        lower.set_title("First descendants", fontsize=8, pad=6)
        lower.axhline(0, color=".58", lw=.85, zorder=0)
        first = [r for r in rows if r["kind"] == "descendant" and r["level"] == 1 and r["strong_family"]]
        groups = defaultdict(list)
        for r in first:
            groups[(r["L"], r["P"])].append(r)
        expected_branches = 2 if family == "J" else 1
        assert len(groups) == expected_branches
        for (ell, p), series in sorted(groups.items()):
            series.sort(key=lambda r: r["N"], reverse=True)
            assert sorted(r["N"] for r in series) == list(SIZES), "Incomplete first-descendant sequence"
            lower.plot([1/r["N"] for r in series], [r["epsilon"] for r in series],
                       color=".67", lw=.65, zorder=1)
            for r in series:
                n = r["N"]
                hollow = family == "J" and p < 0
                lower.plot(1/n, r["epsilon"], linestyle="none", marker=MARKERS[n],
                           markerfacecolor="white" if hollow else COLORS[n], markeredgecolor=COLORS[n],
                           markersize=4 if n != 10 else 6, markeredgewidth=.75, zorder=4)
            r5 = next(r for r in series if r["N"] == 5)
            lower.annotate(fr"$\ell={ell},\ {p:+d}$", xy=(.2, r5["epsilon"]), xytext=(-3, 5),
                           textcoords="offset points", ha="right", fontsize=6.8)
            diagnostics.append({"family": family, "L": ell, "P": p, "n_points": len(series),
                                "epsilon_N5": r5["epsilon"],
                                "epsilon_N10": next(r["epsilon"] for r in series if r["N"] == 10),
                                "min_parent_weight": min(r["parent_weight"] for r in series)})
        lower.set_xlim(.093, .208); lower.set_ylim(-.24, .14)
        lower.set_xticks([.10, .15, .20]); lower.set_xticklabels(["0.10", "0.15", "0.20"])
        lower.set_yticks([-.20, -.10, 0, .10]); lower.yaxis.set_minor_locator(AutoMinorLocator(2))
        lower.xaxis.set_minor_locator(AutoMinorLocator(2)); lower.set_xlabel(r"$1/N_{\rm orb}$", labelpad=4)
        if j == 0:
            lower.set_ylabel(r"$\varepsilon=\Delta_{\rm desc}-\Delta_{\rm parent}-1$")
        else:
            lower.set_yticklabels([])
        # A tight visual crop must never hide a raw point.
        assert all(ax.get_ylim()[0] <= r["Delta"] <= ax.get_ylim()[1] for r in rows)
        assert all(lower.get_ylim()[0] <= r["epsilon"] <= lower.get_ylim()[1] for r in first)
    fig.text(.080, .076, r"Grey bars: $\Delta_{\rm parent}(10)+n$;  $\times$: family weight $<0.9$ or copy conflict.",
             fontsize=6.8, va="center")
    fig.text(.080, .039, "Lower panels use same-size parents; grey connecting lines are guides to the eye. No extrapolation.",
             fontsize=6.8, va="center")
    # Geometry QA before save: all labels must stay within the fixed-size figure.
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    outside = []
    for t in fig.findobj(matplotlib.text.Text):
        if not t.get_visible() or not t.get_text():
            continue
        bb = t.get_window_extent(renderer)
        if bb.x0 < -1 or bb.y0 < -1 or bb.x1 > fig.bbox.width+1 or bb.y1 > fig.bbox.height+1:
            outside.append(t.get_text())
    assert not outside, f"Text outside figure: {outside}"
    assert all(not shared_legend.get_window_extent(renderer).overlaps(ax.title.get_window_extent(renderer))
               for ax in axes[0]), "Shared legend overlaps panel title"
    stem = destination / "blind_conformal_families"
    for suffix in ["svg", "pdf"]:
        fig.savefig(stem.with_suffix("."+suffix))
    fig.savefig(stem.with_suffix(".png"), dpi=300)
    fig.savefig(stem.with_suffix(".tiff"), dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    write_csv(destination / "source_data.csv", points)
    write_csv(destination / "first_descendant_diagnostics.csv", diagnostics)
    counts = {family: {"descendant_candidates": sum(r["family"]==family and r["kind"]=="descendant" for r in points),
                       "weak_family_crosses": sum(r["family"]==family and not r["strong_family"] for r in points)}
              for family, *_ in FAMILIES}
    qa = {"pipeline_version": receipt["pipeline_version"], "original_outputs_verified": receipt["source_output_hashes_verified"],
          "plot_backend": "Python / matplotlib", "matplotlib_version": matplotlib.__version__,
          "paper_data_used_for_selection": False, "selected_parents": selected,
          "selection": "frozen descendant class, parent track, n<=3, L<=3; no energy-gap proximity cut",
          "parent_confidence_display_gate": receipt["config"]["raw_class_weight"],
          "counts": counts, "source_points": len(points), "diagnostics": diagnostics,
          "primary_modes_energy_spread_lt": 1e-10, "figure_size_mm": [183, 126],
          "text_outside_canvas": outside, "statistical_errorbars": False,
          "fit_or_extrapolation": False, "visual_review": "pending",
          "font_serif": list(plt.rcParams["font.serif"]),
          "output_sha256": {p.name:sha(p) for p in destination.iterdir() if p.suffix in [".csv", ".svg", ".pdf", ".png", ".tiff"]}}
    (destination / "QA.json").write_text(json.dumps(qa, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({"points":len(points), "counts":counts, "diagnostics":diagnostics}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--freeze-from", type=Path)
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--font-serif", help="Optional font-only override; all original figure settings stay unchanged")
    args = parser.parse_args()
    if args.freeze_from:
        freeze(args.freeze_from)
    draw(*collect(), output_dir=args.output_dir, font_serif=[args.font_serif] if args.font_serif else None)
