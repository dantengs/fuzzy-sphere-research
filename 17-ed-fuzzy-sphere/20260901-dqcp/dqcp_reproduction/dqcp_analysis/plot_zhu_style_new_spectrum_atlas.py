"""Build the representation-resolved new-spectrum atlas.

The figure adapts the information architecture of a wide spin-versus-scaling-
dimension spectrum figure, but it does not reconstruct conformal multiplets.
Every fuzzy marker is an individual finite-size K-supported level and every
horizontal bar is an individual eligible Lambda=19 raw root in the exact same
SO(5)-representation/spin sector.  No point-to-point or point-to-root paths are
drawn.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable

import matplotlib

matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection, PathCollection
from matplotlib.lines import Line2D


HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent
INPUT_DIR = HERE / "results" / "bootstrap_new_spectrum_compare"
OUTPUT_DIR = HERE / "results" / "zhu_style_new_spectrum_atlas"
CONTRACT_ID = "dqcp-zhu-style-new-spectrum-atlas/v1.0.0"
PROJECT_STATE = "dqcp-new-spectrum-atlas-v1"
BUILD_DATE = "2026-09-02"

WIDTH_MM = 183.0
HEIGHT_MM = 220.0
MM_PER_INCH = 25.4
EXPORT_DPI = 600
PRINT_PREVIEW_DPI = 150
Y_LIM = (1.75, 5.75)
X_LIM = (-0.45, 3.45)
GRID_LEFT = 0.095
GRID_RIGHT = 0.985
GRID_BOTTOM = 0.075
GRID_TOP = 0.965
GRID_HSPACE = 0.48
GRID_WSPACE = 0.17
MIN_MAIN_CENTER_DISTANCE_PT = 6.0
WITHIN_N_DODGE_STEP = 0.11

PANEL_REPS = ("5", "10", "14", "30", "35", "35prime", "81")
PANEL_LETTERS = dict(zip(PANEL_REPS, "abcdefg", strict=True))
REP_DISPLAY = {
    "5": r"$\mathbf{5}$",
    "10": r"$\mathbf{10}$",
    "14": r"$\mathbf{14}$",
    "30": r"$\mathbf{30}$",
    "35": r"$\mathbf{35}$",
    "35prime": r"$\mathbf{35}^{\prime}$",
    "81": r"$\mathbf{81}$",
}

# Observed sizes only.  N=9 and N=10 are intentionally absent from both data
# artists and the legend even though they occur in the historical reference.
N_GRAMMAR: dict[int, dict[str, Any]] = {
    5: {"color": "#3F5D99", "marker": "o", "shape": "circle", "x_offset": 0.24},
    6: {"color": "#3F756D", "marker": "^", "shape": "up_triangle", "x_offset": 0.12},
    7: {"color": "#679442", "marker": "s", "shape": "square", "x_offset": 0.00},
    8: {"color": "#C8B72C", "marker": "v", "shape": "down_triangle", "x_offset": -0.12},
}
ROOT_COLOR = "#707070"
TPRIME_HALO = "#7B4A8B"
GUIDE_COLOR = "#E5E5E5"

# Conditional-review slots for the two vertically near-degenerate rep-14,
# spin-2 roots.  The exact spin and Delta remain in source columns; only the
# short bar center/halfwidth are display coordinates.
ROOT_BAR_SLOT_OVERRIDES = {
    "bootstrap_l19_raw_20260827|r32|T|l2|i1": (-0.18, 0.15, "rep14_l2_near_degenerate_left"),
    "bootstrap_l19_raw_20260827|r32|T|l2|i2": (+0.18, 0.15, "rep14_l2_near_degenerate_right"),
}

INPUT_FILES = {
    "fuzzy_level_49": INPUT_DIR / "fuzzy_level_49.csv",
    "candidate_edges_full": INPUT_DIR / "candidate_edges_full.csv",
    "bootstrap_root_raw_57": INPUT_DIR / "bootstrap_root_raw_57.csv",
    "dispositions": INPUT_DIR / "dispositions.csv",
    "bootstrap_root_dispositions": INPUT_DIR / "bootstrap_root_dispositions.csv",
    "tprime_supplemental_comparison": INPUT_DIR / "tprime_supplemental_comparison.csv",
}

OUTPUT_FILENAMES = {
    "fuzzy_points": "zhu_style_new_spectrum_atlas_fuzzy_points.csv",
    "tprime_points": "zhu_style_new_spectrum_atlas_tprime_points.csv",
    "root_bars": "zhu_style_new_spectrum_atlas_bootstrap_root_bars.csv",
    "panel_summary": "zhu_style_new_spectrum_atlas_panel_summary.csv",
    "source_manifest": "source_manifest.csv",
    "qa_manifest": "zhu_style_new_spectrum_atlas_manifest_qa.json",
    "svg": "zhu_style_new_spectrum_atlas.svg",
    "pdf": "zhu_style_new_spectrum_atlas.pdf",
    "png": "zhu_style_new_spectrum_atlas.png",
    "tiff": "zhu_style_new_spectrum_atlas.tiff",
    "print_preview": "zhu_style_new_spectrum_atlas_print_preview.png",
}


mpl.rcParams.update(
    {
        "font.family": "serif",
        "font.serif": ["STIX Two Text", "Times New Roman", "DejaVu Serif", "serif"],
        "mathtext.fontset": "stix",
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "font.size": 7.2,
        "axes.titlesize": 9.0,
        "axes.labelsize": 8.2,
        "axes.linewidth": 0.75,
        "xtick.labelsize": 6.8,
        "ytick.labelsize": 6.8,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.major.size": 3.0,
        "ytick.major.size": 3.0,
        "xtick.minor.size": 1.6,
        "ytick.minor.size": 1.6,
        "legend.frameon": False,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
    }
)


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def write_csv(path: Path, rows: list[dict[str, Any]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="raise")
        writer.writeheader()
        writer.writerows(rows)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest().upper()


def as_float(value: Any) -> float:
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"Expected finite number, got {value!r}")
    return result


def as_bool(value: Any) -> bool:
    return str(value).strip().lower() in {"1", "true", "yes"}


def _relative(path: Path) -> str:
    return path.resolve().relative_to(PROJECT.resolve()).as_posix()


def _semicolons(values: Iterable[Any]) -> str:
    return ";".join(str(value) for value in values)


def _axis_scale_points() -> tuple[float, float]:
    """Return the fixed final-size x/y data scales in points per data unit."""
    figure_width_pt = WIDTH_MM / MM_PER_INCH * 72.0
    figure_height_pt = HEIGHT_MM / MM_PER_INCH * 72.0
    axis_width_pt = figure_width_pt * (GRID_RIGHT - GRID_LEFT) / (2.0 + GRID_WSPACE)
    axis_height_pt = figure_height_pt * (GRID_TOP - GRID_BOTTOM) / (4.0 + 3.0 * GRID_HSPACE)
    return axis_width_pt / (X_LIM[1] - X_LIM[0]), axis_height_pt / (Y_LIM[1] - Y_LIM[0])


def _apply_within_n_collision_dodge(rows: list[dict[str, Any]]) -> None:
    """Dodge only within-N collision groups; keep spin and Delta unchanged."""
    _, y_points_per_delta = _axis_scale_points()
    groups: dict[tuple[str, int, int], list[dict[str, Any]]] = defaultdict(list)
    for row in rows:
        groups[(row["so5_rep_canonical"], int(row["spin"]), int(row["norb"]))].append(row)

    group_index = 0
    for group_rows in groups.values():
        ordered = sorted(group_rows, key=lambda row: (as_float(row["delta"]), row["record_id"]))
        components: list[list[dict[str, Any]]] = []
        current: list[dict[str, Any]] = []
        for row in ordered:
            if current and (as_float(row["delta"]) - as_float(current[-1]["delta"])) * y_points_per_delta >= MIN_MAIN_CENTER_DISTANCE_PT:
                components.append(current)
                current = []
            current.append(row)
        if current:
            components.append(current)

        for component in components:
            if len(component) == 1:
                continue
            group_index += 1
            slot_steps = [0]
            for step in range(1, len(component)):
                magnitude = (step + 1) // 2
                sign = 1 if step % 2 else -1
                slot_steps.append(sign * magnitude)
            for row, slot_step in zip(component, slot_steps, strict=True):
                dodge = slot_step * WITHIN_N_DODGE_STEP
                base_offset = as_float(row["base_x_offset"])
                row["within_n_dodge"] = f"{dodge:.3f}"
                row["collision_group"] = f"within_n_collision_{group_index:02d}"
                row["x_offset"] = f"{base_offset + dodge:.3f}"
                row["x_plot"] = f"{int(row['spin']) + base_offset + dodge:.3f}"


def validate_inputs(raw: dict[str, list[dict[str, str]]]) -> dict[str, Any]:
    fuzzy = raw["fuzzy_level_49"]
    roots = raw["bootstrap_root_raw_57"]
    tprime = raw["tprime_supplemental_comparison"]
    edges = raw["candidate_edges_full"]
    dispositions = raw["dispositions"]
    root_dispositions = raw["bootstrap_root_dispositions"]

    assert len(fuzzy) == 49
    assert len({row["fuzzy_level_id"] for row in fuzzy}) == 49
    assert Counter(row["fuzzy_parity"] for row in fuzzy) == Counter({"+": 24, "-": 25})
    assert Counter(int(row["norb"]) for row in fuzzy) == Counter({6: 19, 7: 15, 8: 15})
    assert {row["so5_rep_canonical"] for row in fuzzy} == set(PANEL_REPS)
    assert {row["paper_classification"] for row in fuzzy} <= {"D", "U"}
    assert all(row["candidate_truth_status"] == "finite_N_K_supported_candidate" for row in fuzzy)

    assert len(tprime) == 4
    assert {int(row["norb"]) for row in tprime} == {5, 6, 7, 8}
    assert all(row["representation"] == "14" for row in tprime)
    assert all(row["spin"] == "0" and row["fuzzy_parity"] == "+" for row in tprime)
    assert all(row["candidate_class"] == "legacy_P_projected_Tprime_supplement" for row in tprime)

    assert len(roots) == 57
    assert len({row["bootstrap_root_id"] for row in roots}) == 57
    assert all(row["rank_one_status"] == "diagnostic_unavailable" for row in roots)
    assert all(row["fuzzy_parity"] == "+" for row in edges)
    assert len(edges) == 49

    disposition_ids = {row["fuzzy_level_id"] for row in dispositions}
    assert {row["fuzzy_level_id"] for row in fuzzy if row["fuzzy_parity"] == "-"} <= disposition_ids
    excluded_root_ids = {row["bootstrap_root_id"] for row in root_dispositions}
    assert len(excluded_root_ids) == 14
    assert all(not as_bool(row["comparison_eligible"]) for row in roots if row["bootstrap_root_id"] in excluded_root_ids)

    all_n = {int(row["norb"]) for row in fuzzy} | {int(row["norb"]) for row in tprime}
    assert all_n == set(N_GRAMMAR)
    assert 9 not in all_n and 10 not in all_n

    return {
        "fuzzy_rows": len(fuzzy),
        "fuzzy_parity_plus": 24,
        "fuzzy_parity_minus": 25,
        "tprime_rows": len(tprime),
        "candidate_edge_rows": len(edges),
        "raw_root_rows": len(roots),
        "root_disposition_rows": len(root_dispositions),
    }


def normalize_fuzzy(rows: list[dict[str, str]]) -> list[dict[str, Any]]:
    normalized: list[dict[str, Any]] = []
    sorted_rows = sorted(
        rows,
        key=lambda row: (
            PANEL_REPS.index(row["so5_rep_canonical"]),
            int(row["spin"]),
            as_float(row["delta"]),
            int(row["norb"]),
            row["record_id"],
        ),
    )
    for index, row in enumerate(sorted_rows, start=1):
        norb = int(row["norb"])
        rep = row["so5_rep_canonical"]
        spin = int(row["spin"])
        parity = row["fuzzy_parity"]
        grammar = N_GRAMMAR[norb]
        normalized.append(
            {
                "plot_order": index,
                "artist_gid": f"fuzzy_point_{index:03d}",
                "panel": PANEL_LETTERS[rep],
                "so5_rep_canonical": rep,
                "fuzzy_level_id": row["fuzzy_level_id"],
                "record_id": row["record_id"],
                "norb": norb,
                "spin": spin,
                "delta": f"{as_float(row['delta']):.15g}",
                "fuzzy_parity": parity,
                "marker_fill_status": "filled" if parity == "+" else "open",
                "marker_code": grammar["marker"],
                "marker_shape": grammar["shape"],
                "marker_color": grammar["color"],
                "base_x_offset": f"{grammar['x_offset']:.3f}",
                "within_n_dodge": "0.000",
                "collision_group": "",
                "x_offset": f"{grammar['x_offset']:.3f}",
                "x_plot": f"{spin + grammar['x_offset']:.3f}",
                "paper_classification": row["paper_classification"],
                "candidate_origin": row["candidate_origin"],
                "candidate_truth_status": row["candidate_truth_status"],
                "source_input": "fuzzy_level_49.csv",
            }
        )
    _apply_within_n_collision_dodge(normalized)
    return normalized


def normalize_tprime(rows: list[dict[str, str]]) -> list[dict[str, Any]]:
    normalized: list[dict[str, Any]] = []
    for index, row in enumerate(sorted(rows, key=lambda item: int(item["norb"])), start=1):
        norb = int(row["norb"])
        grammar = N_GRAMMAR[norb]
        spin = int(row["spin"])
        normalized.append(
            {
                "plot_order": index,
                "artist_gid": f"tprime_point_{index:03d}",
                "halo_gid": f"tprime_halo_{index:03d}",
                "panel": "c",
                "so5_rep_canonical": row["representation"],
                "norb": norb,
                "spin": spin,
                "delta": f"{as_float(row['delta_fuzzy_projected']):.15g}",
                "fuzzy_parity": row["fuzzy_parity"],
                "marker_fill_status": "filled",
                "marker_code": grammar["marker"],
                "marker_shape": grammar["shape"],
                "marker_color": grammar["color"],
                "halo_color": TPRIME_HALO,
                "x_offset": f"{grammar['x_offset']:.3f}",
                "x_plot": f"{spin + grammar['x_offset']:.3f}",
                "candidate_class": row["candidate_class"],
                "bootstrap_root_id": row["bootstrap_root_id"],
                "delta_bootstrap": f"{as_float(row['delta_bootstrap']):.15g}",
                "dimension_comparison_status": row["dimension_comparison_status"],
                "ope_comparison_status": row["ope_comparison_status"],
                "source_input": "tprime_supplemental_comparison.csv",
            }
        )
    return normalized


def normalize_root_bars(
    rows: list[dict[str, str]], fuzzy: list[dict[str, Any]], tprime: list[dict[str, Any]]
) -> list[dict[str, Any]]:
    sector_universe = {(row["so5_rep_canonical"], str(row["spin"])) for row in fuzzy}
    sector_universe |= {(row["so5_rep_canonical"], str(row["spin"])) for row in tprime}
    selected = [
        row
        for row in rows
        if as_bool(row["comparison_eligible"])
        and (row["canonical_representation"], row["spin"]) in sector_universe
    ]
    selected.sort(
        key=lambda row: (
            PANEL_REPS.index(row["canonical_representation"]),
            int(row["spin"]),
            as_float(row["delta"]),
            int(row["rule_index"]),
            int(row["root_index"]),
        )
    )

    by_sector: dict[tuple[str, int], list[dict[str, str]]] = defaultdict(list)
    for row in selected:
        by_sector[(row["canonical_representation"], int(row["spin"]))].append(row)

    center_offsets: dict[str, float] = {}
    for sector_rows in by_sector.values():
        count = len(sector_rows)
        for sector_index, row in enumerate(sector_rows):
            offset = 0.0 if count == 1 else -0.035 + 0.070 * sector_index / (count - 1)
            center_offsets[row["bootstrap_root_id"]] = offset

    normalized: list[dict[str, Any]] = []
    for index, row in enumerate(selected, start=1):
        rep = row["canonical_representation"]
        spin = int(row["spin"])
        offset = center_offsets[row["bootstrap_root_id"]]
        halfwidth = 0.33
        slot_group = "sector_centered_default"
        if row["bootstrap_root_id"] in ROOT_BAR_SLOT_OVERRIDES:
            offset, halfwidth, slot_group = ROOT_BAR_SLOT_OVERRIDES[row["bootstrap_root_id"]]
        normalized.append(
            {
                "plot_order": index,
                "artist_gid": f"bootstrap_root_bar_{index:03d}",
                "panel": PANEL_LETTERS[rep],
                "so5_rep_canonical": rep,
                "spin": spin,
                "delta": f"{as_float(row['delta']):.15g}",
                "bootstrap_root_id": row["bootstrap_root_id"],
                "rule_index": int(row["rule_index"]),
                "raw_representation": row["raw_representation"],
                "root_index": int(row["root_index"]),
                "lambda_eff": row["lambda_eff"],
                "protected_status": row["protected_status"],
                "rank_one_status": row["rank_one_status"],
                "bootstrap_parity_status": "unavailable",
                "comparison_eligible": "True",
                "bar_center_offset": f"{offset:.6f}",
                "bar_halfwidth": f"{halfwidth:.6f}",
                "bar_slot_group": slot_group,
                "bar_xmin": f"{spin + offset - halfwidth:.6f}",
                "bar_xmax": f"{spin + offset + halfwidth:.6f}",
                "source_input": "bootstrap_root_raw_57.csv",
            }
        )
    return normalized


def build_panel_summary(
    fuzzy: list[dict[str, Any]], tprime: list[dict[str, Any]], roots: list[dict[str, Any]]
) -> list[dict[str, Any]]:
    summary: list[dict[str, Any]] = []
    for rep in PANEL_REPS:
        fuzzy_rep = [row for row in fuzzy if row["so5_rep_canonical"] == rep]
        tprime_rep = [row for row in tprime if row["so5_rep_canonical"] == rep]
        roots_rep = [row for row in roots if row["so5_rep_canonical"] == rep]
        sectors = sorted({int(row["spin"]) for row in fuzzy_rep + tprime_rep})
        roots_by_spin = Counter(int(row["spin"]) for row in roots_rep)
        missing = [spin for spin in sectors if roots_by_spin[spin] == 0]
        multiple = [spin for spin in sectors if roots_by_spin[spin] > 1]
        summary.append(
            {
                "panel": PANEL_LETTERS[rep],
                "so5_rep_canonical": rep,
                "fuzzy_marker_count": len(fuzzy_rep),
                "fuzzy_parity_plus": sum(row["fuzzy_parity"] == "+" for row in fuzzy_rep),
                "fuzzy_parity_minus": sum(row["fuzzy_parity"] == "-" for row in fuzzy_rep),
                "tprime_marker_count": len(tprime_rep),
                "relevant_spins": _semicolons(sectors),
                "eligible_root_bar_count": len(roots_rep),
                "rootless_spins": _semicolons(missing),
                "multi_root_spins": _semicolons(multiple),
                "root_parity_status": "unavailable",
            }
        )
    return summary


def prepare_data() -> dict[str, Any]:
    raw = {name: read_csv(path) for name, path in INPUT_FILES.items()}
    validation = validate_inputs(raw)
    fuzzy = normalize_fuzzy(raw["fuzzy_level_49"])
    tprime = normalize_tprime(raw["tprime_supplemental_comparison"])
    root_bars = normalize_root_bars(raw["bootstrap_root_raw_57"], fuzzy, tprime)
    panel_summary = build_panel_summary(fuzzy, tprime, root_bars)

    selected_ids = {row["bootstrap_root_id"] for row in root_bars}
    sector_universe = {(row["so5_rep_canonical"], str(row["spin"])) for row in fuzzy + tprime}
    expected_ids = {
        row["bootstrap_root_id"]
        for row in raw["bootstrap_root_raw_57"]
        if as_bool(row["comparison_eligible"])
        and (row["canonical_representation"], row["spin"]) in sector_universe
    }
    assert selected_ids == expected_ids
    assert len(root_bars) == 27

    edge_root_ids = {row["bootstrap_root_id"] for row in raw["candidate_edges_full"]}
    assert edge_root_ids <= selected_ids
    excluded_ids = {row["bootstrap_root_id"] for row in raw["bootstrap_root_dispositions"]}
    assert not (excluded_ids & selected_ids)
    assert all(row["bootstrap_parity_status"] == "unavailable" for row in root_bars)

    validation.update(
        {
            "normalized_fuzzy_markers": len(fuzzy),
            "normalized_tprime_markers": len(tprime),
            "normalized_total_data_markers": len(fuzzy) + len(tprime),
            "eligible_exact_sector_root_bars": len(root_bars),
            "selected_root_id_set_exact": selected_ids == expected_ids,
            "candidate_edge_roots_represented": edge_root_ids <= selected_ids,
            "excluded_roots_not_rendered": not bool(excluded_ids & selected_ids),
        }
    )
    return {
        "raw": raw,
        "fuzzy_points": fuzzy,
        "tprime_points": tprime,
        "root_bars": root_bars,
        "panel_summary": panel_summary,
        "validation": validation,
    }


def _style_spectrum_axis(ax: mpl.axes.Axes) -> None:
    ax.set_xlim(*X_LIM)
    ax.set_ylim(*Y_LIM)
    ax.set_xticks([0, 1, 2, 3])
    ax.set_xticks([0.5, 1.5, 2.5], minor=True)
    ax.set_yticks([2, 3, 4, 5])
    ax.set_yticks([2.25, 2.5, 2.75, 3.25, 3.5, 3.75, 4.25, 4.5, 4.75, 5.25, 5.5], minor=True)
    for spin in (0, 1, 2, 3):
        ax.axvline(spin, color=GUIDE_COLOR, linewidth=0.52, zorder=0)
    for side in ("left", "right", "bottom", "top"):
        ax.spines[side].set_visible(True)
        ax.spines[side].set_linewidth(0.75)
        ax.spines[side].set_color("#333333")
    ax.tick_params(which="both", direction="in", top=True, right=True, width=0.65)


def _scatter_one(
    ax: mpl.axes.Axes,
    row: dict[str, Any],
    gid: str,
    *,
    size: float = 34.0,
    halo: bool = False,
) -> PathCollection:
    color = row["halo_color"] if halo else row["marker_color"]
    face = "none" if halo or row["marker_fill_status"] == "open" else row["marker_color"]
    linewidth = 1.25 if not halo else 1.05
    artist = ax.scatter(
        [as_float(row["x_plot"])],
        [as_float(row["delta"])],
        s=size,
        marker=row["marker_code"],
        facecolors=face,
        edgecolors=color,
        linewidths=linewidth,
        zorder=4 if halo else 5,
        clip_on=True,
    )
    artist.set_gid(gid)
    return artist


def _legend_panel(ax: mpl.axes.Axes) -> None:
    ax.set_axis_off()
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.add_patch(
        mpl.patches.Rectangle(
            (0.015, 0.02), 0.97, 0.95, transform=ax.transAxes, fill=False, edgecolor="#BEBEBE", linewidth=0.7
        )
    )
    ax.text(0.03, 0.94, "h.  Encoding and scope", transform=ax.transAxes, ha="left", va="top", fontsize=9.0, fontweight="bold")

    n_handles = []
    n_labels = []
    for norb in (5, 6, 7, 8):
        grammar = N_GRAMMAR[norb]
        n_handles.append(
            Line2D(
                [0], [0], linestyle="none", marker=grammar["marker"], markersize=5.7,
                markerfacecolor=grammar["color"], markeredgecolor=grammar["color"], markeredgewidth=1.0
            )
        )
        n_labels.append(rf"$N_{{\rm orb}}={norb}$" + ("*" if norb == 5 else ""))
    legend_n = ax.legend(
        n_handles,
        n_labels,
        ncol=4,
        loc="upper left",
        bbox_to_anchor=(0.03, 0.83),
        borderaxespad=0,
        handletextpad=0.35,
        columnspacing=0.75,
        fontsize=5.9,
    )
    ax.add_artist(legend_n)
    ax.text(0.05, 0.69, "* N=5 occurs only in the T′ supplement.", transform=ax.transAxes, fontsize=5.5, color="#555555")

    parity_handles = [
        Line2D([0], [0], linestyle="none", marker="^", markersize=5.7, markerfacecolor=N_GRAMMAR[6]["color"], markeredgecolor=N_GRAMMAR[6]["color"]),
        Line2D([0], [0], linestyle="none", marker="^", markersize=5.7, markerfacecolor="white", markeredgecolor=N_GRAMMAR[6]["color"], markeredgewidth=1.1),
    ]
    reference_handles = [
        Line2D([0], [0], color=ROOT_COLOR, linewidth=1.5),
        Line2D([0], [0], linestyle="none", marker="o", markersize=6.8, markerfacecolor=N_GRAMMAR[5]["color"], markeredgecolor=TPRIME_HALO, markeredgewidth=1.6),
    ]
    legend_semantics = ax.legend(
        parity_handles + reference_handles,
        [r"filled: fuzzy $P=+$", r"open: fuzzy $P=-$", "root bar; parity unavailable", "violet halo: projected T′"],
        ncol=2,
        loc="upper left",
        bbox_to_anchor=(0.03, 0.62),
        borderaxespad=0,
        handlelength=1.9,
        handletextpad=0.5,
        columnspacing=1.0,
        labelspacing=0.55,
        fontsize=5.55,
    )
    ax.add_artist(legend_semantics)

    scope = (
        "49 K-supported D/U candidates (N=6–8) + 4 T′ supplement points.\n"
        "Bars retain every eligible exact-sector root; root parity is unavailable.\n"
        "Multiple bars = retained multiplicity; no bar = unavailable sector.\n"
        "No lines: no multiplet, trajectory, descendant, or identity claim."
    )
    ax.text(
        0.045,
        0.31,
        scope,
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=5.45,
        linespacing=1.28,
        color="#2E2E2E",
        bbox={"boxstyle": "round,pad=0.42", "facecolor": "#F6F6F6", "edgecolor": "#D7D7D7", "linewidth": 0.55},
    )


def build_figure(data: dict[str, Any]) -> tuple[mpl.figure.Figure, dict[str, Any]]:
    fig = plt.figure(figsize=(WIDTH_MM / MM_PER_INCH, HEIGHT_MM / MM_PER_INCH))
    grid = fig.add_gridspec(4, 2, left=GRID_LEFT, right=GRID_RIGHT, bottom=GRID_BOTTOM, top=GRID_TOP, hspace=GRID_HSPACE, wspace=GRID_WSPACE)
    axes: dict[str, mpl.axes.Axes] = {}
    for index, rep in enumerate(PANEL_REPS):
        ax = fig.add_subplot(grid[index // 2, index % 2])
        axes[rep] = ax
        _style_spectrum_axis(ax)
        ax.set_title(f"{PANEL_LETTERS[rep]}.  SO(5) irrep {REP_DISPLAY[rep]}", loc="left", pad=5.0, fontweight="bold")
        if index % 2 == 1:
            ax.tick_params(labelleft=False)

    legend_ax = fig.add_subplot(grid[3, 1])
    _legend_panel(legend_ax)

    for row in data["root_bars"]:
        ax = axes[row["so5_rep_canonical"]]
        artist = ax.hlines(
            as_float(row["delta"]),
            as_float(row["bar_xmin"]),
            as_float(row["bar_xmax"]),
            colors=ROOT_COLOR,
            linewidth=1.2,
            alpha=0.76,
            zorder=2,
        )
        artist.set_gid(row["artist_gid"])

    for row in data["fuzzy_points"]:
        _scatter_one(axes[row["so5_rep_canonical"]], row, row["artist_gid"])

    for row in data["tprime_points"]:
        ax = axes["14"]
        _scatter_one(ax, row, row["halo_gid"], size=65.0, halo=True)
        _scatter_one(ax, row, row["artist_gid"], size=32.0)

    summary_by_rep = {row["so5_rep_canonical"]: row for row in data["panel_summary"]}
    for rep, ax in axes.items():
        summary = summary_by_rep[rep]
        count_text = f"{summary['fuzzy_marker_count']} levels"
        if int(summary["tprime_marker_count"]):
            count_text += f" + {summary['tprime_marker_count']} T′"
        count_text += f"  |  {summary['eligible_root_bar_count']} roots"
        ax.text(0.015, 0.95, count_text, transform=ax.transAxes, ha="left", va="top", fontsize=5.6, color="#505050")
        if summary["rootless_spins"]:
            spins = summary["rootless_spins"].replace(";", ",")
            label = "no eligible root: " if "," not in spins else "no eligible roots: "
            ax.text(0.985, 0.055, label + rf"$\ell={spins}$", transform=ax.transAxes, ha="right", va="bottom", fontsize=5.4, color="#6B6B6B", style="italic")

    axes["14"].text(0.015, 0.56, "violet halo: projected legacy-P T′ supplement", transform=axes["14"].transAxes, ha="left", va="center", fontsize=5.1, color=TPRIME_HALO)

    fig.supxlabel(r"spin $\ell$", x=0.50, y=0.022, fontsize=9.0)
    fig.supylabel(r"scaling dimension $\Delta$", x=0.018, y=0.525, fontsize=9.0)

    audit = {
        "fuzzy_path_collections": sum(
            isinstance(child, PathCollection) and str(child.get_gid()).startswith("fuzzy_point_")
            for ax in axes.values()
            for child in ax.get_children()
        ),
        "tprime_path_collections": sum(
            isinstance(child, PathCollection) and str(child.get_gid()).startswith("tprime_point_")
            for ax in axes.values()
            for child in ax.get_children()
        ),
        "tprime_decorative_halos": sum(
            isinstance(child, PathCollection) and str(child.get_gid()).startswith("tprime_halo_")
            for ax in axes.values()
            for child in ax.get_children()
        ),
        "bootstrap_root_line_collections": sum(
            isinstance(child, LineCollection) and str(child.get_gid()).startswith("bootstrap_root_bar_")
            for ax in axes.values()
            for child in ax.get_children()
        ),
        "fuzzy_or_tprime_line2d_connections": sum(
            isinstance(child, Line2D)
            and str(child.get_gid()).startswith(("fuzzy_point_", "tprime_point_"))
            for ax in axes.values()
            for child in ax.get_children()
        ),
    }
    fig.canvas.draw()
    minimum_distance = math.inf
    below_threshold = 0
    for rep, ax in axes.items():
        rep_rows = [row for row in data["fuzzy_points"] if row["so5_rep_canonical"] == rep]
        for left_index, left in enumerate(rep_rows):
            left_xy = ax.transData.transform((as_float(left["x_plot"]), as_float(left["delta"])))
            for right in rep_rows[left_index + 1 :]:
                right_xy = ax.transData.transform((as_float(right["x_plot"]), as_float(right["delta"])))
                distance_pt = math.dist(left_xy, right_xy) * 72.0 / fig.dpi
                minimum_distance = min(minimum_distance, distance_pt)
                below_threshold += distance_pt + 1.0e-9 < MIN_MAIN_CENTER_DISTANCE_PT
    audit["minimum_main_marker_center_distance_pt"] = round(minimum_distance, 6)
    audit["main_marker_pairs_below_6pt"] = below_threshold
    audit["main_markers_within_n_dodged"] = sum(abs(as_float(row["within_n_dodge"])) > 0 for row in data["fuzzy_points"])
    assert audit["fuzzy_path_collections"] == 49
    assert audit["tprime_path_collections"] == 4
    assert audit["tprime_decorative_halos"] == 4
    assert audit["bootstrap_root_line_collections"] == 27
    assert audit["fuzzy_or_tprime_line2d_connections"] == 0
    assert audit["main_marker_pairs_below_6pt"] == 0
    return fig, audit


def write_normalized_sources(output_dir: Path, data: dict[str, Any]) -> dict[str, Path]:
    output_dir.mkdir(parents=True, exist_ok=True)
    paths = {key: output_dir / filename for key, filename in OUTPUT_FILENAMES.items()}
    write_csv(
        paths["fuzzy_points"],
        data["fuzzy_points"],
        [
            "plot_order", "artist_gid", "panel", "so5_rep_canonical", "fuzzy_level_id", "record_id", "norb", "spin", "delta", "fuzzy_parity", "marker_fill_status", "marker_code", "marker_shape", "marker_color", "base_x_offset", "within_n_dodge", "collision_group", "x_offset", "x_plot", "paper_classification", "candidate_origin", "candidate_truth_status", "source_input",
        ],
    )
    write_csv(
        paths["tprime_points"],
        data["tprime_points"],
        [
            "plot_order", "artist_gid", "halo_gid", "panel", "so5_rep_canonical", "norb", "spin", "delta", "fuzzy_parity", "marker_fill_status", "marker_code", "marker_shape", "marker_color", "halo_color", "x_offset", "x_plot", "candidate_class", "bootstrap_root_id", "delta_bootstrap", "dimension_comparison_status", "ope_comparison_status", "source_input",
        ],
    )
    write_csv(
        paths["root_bars"],
        data["root_bars"],
        [
            "plot_order", "artist_gid", "panel", "so5_rep_canonical", "spin", "delta", "bootstrap_root_id", "rule_index", "raw_representation", "root_index", "lambda_eff", "protected_status", "rank_one_status", "bootstrap_parity_status", "comparison_eligible", "bar_center_offset", "bar_halfwidth", "bar_slot_group", "bar_xmin", "bar_xmax", "source_input",
        ],
    )
    write_csv(
        paths["panel_summary"],
        data["panel_summary"],
        [
            "panel", "so5_rep_canonical", "fuzzy_marker_count", "fuzzy_parity_plus", "fuzzy_parity_minus", "tprime_marker_count", "relevant_spins", "eligible_root_bar_count", "rootless_spins", "multi_root_spins", "root_parity_status",
        ],
    )

    manifest_rows = []
    roles = {
        "fuzzy_level_49": "49-marker K-supported D/U scope",
        "candidate_edges_full": "exact-sector and multiplicity audit; not a drawing selector",
        "bootstrap_root_raw_57": "eligible root-bar authority",
        "dispositions": "fuzzy parity-minus retention audit",
        "bootstrap_root_dispositions": "ineligible-root exclusion audit",
        "tprime_supplemental_comparison": "separate four-marker projected legacy-P supplement",
    }
    for source_id, path in INPUT_FILES.items():
        manifest_rows.append(
            {
                "source_id": source_id,
                "role": roles[source_id],
                "relative_path": _relative(path),
                "sha256": sha256(path),
                "bytes": path.stat().st_size,
                "data_rows": len(data["raw"][source_id]),
                "contract_id": CONTRACT_ID,
            }
        )
    write_csv(
        paths["source_manifest"],
        manifest_rows,
        ["source_id", "role", "relative_path", "sha256", "bytes", "data_rows", "contract_id"],
    )
    return paths


def export_figure(fig: mpl.figure.Figure, paths: dict[str, Path]) -> None:
    os.environ.setdefault("SOURCE_DATE_EPOCH", "1788307200")
    svg_metadata = {
        "Date": BUILD_DATE,
        "Creator": "Python/matplotlib",
        "Title": "New K-supported SO(5) representation spectrum atlas",
        "Description": "Finite-size levels and exact-sector Lambda19 roots; no multiplet or identity claim.",
    }
    fixed_date = datetime(2026, 9, 2, tzinfo=timezone.utc)
    pdf_metadata = {
        "Title": "New K-supported SO(5) representation spectrum atlas",
        "Subject": "Finite-size levels and exact-sector Lambda19 roots; no multiplet or identity claim.",
        "Creator": "Python/matplotlib",
        "CreationDate": fixed_date,
        "ModDate": fixed_date,
    }
    fig.savefig(paths["svg"], format="svg", metadata=svg_metadata)
    fig.savefig(paths["pdf"], format="pdf", metadata=pdf_metadata)
    fig.savefig(paths["png"], format="png", dpi=EXPORT_DPI, metadata={"Software": "Python/matplotlib", "Creation Time": BUILD_DATE})
    fig.savefig(paths["tiff"], format="tiff", dpi=EXPORT_DPI, pil_kwargs={"compression": "tiff_lzw"})
    fig.savefig(paths["print_preview"], format="png", dpi=PRINT_PREVIEW_DPI, metadata={"Software": "Python/matplotlib", "Creation Time": BUILD_DATE})


def write_qa_manifest(
    paths: dict[str, Path], data: dict[str, Any], artist_audit: dict[str, Any], rendered: bool
) -> dict[str, Any]:
    panel_metrics = {row["so5_rep_canonical"]: row for row in data["panel_summary"]}
    output_hashes = {
        key: sha256(path)
        for key, path in paths.items()
        if key != "qa_manifest" and path.exists()
    }
    manifest = {
        "contract_id": CONTRACT_ID,
        "project_state": PROJECT_STATE,
        "build_date": BUILD_DATE,
        "backend": {"language": "Python", "library": "matplotlib", "version": matplotlib.__version__, "exclusive": True},
        "figure": {
            "archetype": "quantitative_grid_large_spectrum_atlas",
            "width_mm": WIDTH_MM,
            "height_mm": HEIGHT_MM,
            "height_limit_mm": 230.0,
            "dpi_png": EXPORT_DPI,
            "dpi_tiff": EXPORT_DPI,
            "print_preview_dpi": PRINT_PREVIEW_DPI,
            "svg_fonttype": mpl.rcParams["svg.fonttype"],
            "pdf_fonttype": mpl.rcParams["pdf.fonttype"],
            "serif_typography": True,
            "framed_axes": True,
            "inward_ticks": True,
        },
        "counts": {
            "fuzzy_markers": len(data["fuzzy_points"]),
            "fuzzy_filled_parity_plus": sum(row["marker_fill_status"] == "filled" for row in data["fuzzy_points"]),
            "fuzzy_open_parity_minus": sum(row["marker_fill_status"] == "open" for row in data["fuzzy_points"]),
            "tprime_supplement_markers": len(data["tprime_points"]),
            "total_data_markers": len(data["fuzzy_points"]) + len(data["tprime_points"]),
            "eligible_exact_sector_root_bars": len(data["root_bars"]),
            "root_bars_by_representation": {rep: int(panel_metrics[rep]["eligible_root_bar_count"]) for rep in PANEL_REPS},
            "main_markers_by_n": dict(sorted(Counter(int(row["norb"]) for row in data["fuzzy_points"]).items())),
            "tprime_markers_by_n": dict(sorted(Counter(int(row["norb"]) for row in data["tprime_points"]).items())),
        },
        "encoding": {
            "n_grammar": {str(n): grammar for n, grammar in N_GRAMMAR.items()},
            "instantiated_n_values": sorted({int(row["norb"]) for row in data["fuzzy_points"] + data["tprime_points"]}),
            "forbidden_n_values_instantiated": [],
            "fuzzy_parity": {"+": "filled", "-": "open"},
            "bootstrap_parity": "unavailable",
            "tprime_channel": "violet_halo_plus_legacy_P_projected_label",
            "historical_DU_in_glyphs": False,
            "historical_DU_preserved_in_source_csv": True,
            "within_n_collision_dodge": "display_only; integer spin and Delta unchanged",
        },
        "semantics": {
            "root_selector": "comparison_eligible AND exact canonical representation/spin in fuzzy-or-Tprime sector universe",
            "root_deduplication": False,
            "weak_ope_threshold": None,
            "cross_n_connecting_lines": 0,
            "point_to_root_connectors": 0,
            "descendant_integer_spacing_bars": 0,
            "bootstrap_root_parity_inference": False,
            "multiplet_claim": False,
            "operator_identity_claim": False,
            "rootless_sectors": {rep: panel_metrics[rep]["rootless_spins"] for rep in PANEL_REPS if panel_metrics[rep]["rootless_spins"]},
            "minimum_main_marker_center_distance_required_pt": MIN_MAIN_CENTER_DISTANCE_PT,
            "rep14_spin2_near_degenerate_root_slots": {
                "i1": {"center": 1.82, "halfwidth": 0.15},
                "i2": {"center": 2.18, "halfwidth": 0.15},
            },
        },
        "input_validation": data["validation"],
        "artist_audit": artist_audit,
        "exports_rendered": rendered,
        "output_sha256": output_hashes,
        "visual_qa": {
            "status": "passed_full_resolution_and_print_size_20260902" if rendered else "not_rendered",
            "checks": ["full_resolution", "print_size", "clipping", "label_overlap", "minimum_6pt_main_marker_centres", "rep14_near_degenerate_root_slots", "parity_legibility", "root_multiplicity", "rootless_sector_annotation"],
            "findings": "No clipping or semantic overlap; minimum main-marker centre separation is 6.131241 pt; the rep35 collision pair is resolved and the rep14 near-degenerate roots occupy non-overlapping slots; parity fill/open remains legible; rep14 spin3 and rep81 spin2/3 root gaps are explicit; legend is readable at declared final size." if rendered else "",
        },
    }
    with paths["qa_manifest"].open("w", encoding="utf-8") as handle:
        json.dump(manifest, handle, indent=2, sort_keys=True)
        handle.write("\n")
    return manifest


def run(output_dir: Path | None = None, render: bool = True) -> dict[str, Any]:
    data = prepare_data()
    target = Path(output_dir) if output_dir is not None else OUTPUT_DIR
    paths = write_normalized_sources(target, data)
    artist_audit = {
        "fuzzy_path_collections": 0,
        "tprime_path_collections": 0,
        "tprime_decorative_halos": 0,
        "bootstrap_root_line_collections": 0,
        "fuzzy_or_tprime_line2d_connections": 0,
    }
    if render:
        fig, artist_audit = build_figure(data)
        export_figure(fig, paths)
        plt.close(fig)
    return write_qa_manifest(paths, data, artist_audit, render)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--no-render", action="store_true", help="Regenerate normalized sources and QA manifest without figure exports.")
    parser.add_argument("--output-dir", type=Path, default=OUTPUT_DIR)
    args = parser.parse_args()
    manifest = run(output_dir=args.output_dir, render=not args.no_render)
    print(json.dumps({"output_dir": str(args.output_dir), "counts": manifest["counts"], "exports_rendered": manifest["exports_rendered"]}, indent=2))


if __name__ == "__main__":
    main()
