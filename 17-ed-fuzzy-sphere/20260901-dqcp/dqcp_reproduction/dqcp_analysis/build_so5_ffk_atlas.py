#!/usr/bin/env python3
"""Build a Fardelli--Fitzpatrick--Katz-informed SO(5) DQCP atlas.

This is deliberately a *classification* pass over existing data.  It does not
reuse the fitted generator coefficients from the separate six-flavour O(5)
vector model.  Exact SO(5), spin, and parity labels are retained; Table-VI
P/D/U labels are transferred across size only by a channel ordinal; and every
transferred descendant is checked against the appropriate conformal-tower
kinematics.  Levels needing a model-specific DQCP K^dagger K calculation are
placed in a review queue rather than silently promoted to primaries.
"""

from __future__ import annotations

import argparse
import csv
import math
from collections import Counter, defaultdict
from pathlib import Path
from typing import Iterable, Mapping


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
RESULTS = HERE / "results"
REFERENCE = HERE / "reference"

C2_TO_REP = {
    0: "1",
    2: "5",
    3: "10",
    5: "14",
    6: "35",
    8: "35prime",
    9: "30",
    10: "81",
    14: "55",
    20: "91",
}

# (representation, spin, parity, zero-based channel occurrence) -> name.
# These are the twelve explicitly named Table-II tracks.
NAMED_TRACKS = {
    ("1", 0, "+", 0): "I",
    ("5", 0, "-", 0): "phi",
    ("14", 0, "+", 0): "T",
    ("10", 1, "+", 0): "J",
    ("30", 0, "-", 0): "M_6pi",
    ("1", 0, "+", 1): "S",
    ("1", 2, "+", 0): "stress",
    ("35", 1, "-", 0): "X_35",
    ("10", 1, "+", 1): "X_10",
    ("14", 2, "+", 0): "X_14",
    ("55", 0, "+", 0): "M_8pi",
    ("1", 0, "-", 0): "S_minus",
}

PROTECTED_NAMES = {"I", "J", "stress"}

SPECTRUM_COLUMNS = [
    "norb", "dataset_scope", "record_id", "source_file", "source_row",
    "delta", "energy", "spin", "parity", "so5_rep", "c2",
    "exact_symmetry_sector", "channel_ordinal", "cross_n_track_id",
    "table_vi_row", "paper_classification", "operator_name", "family_id",
    "parent_track_id", "parent_operator", "descendant_level",
    "descendant_gap", "conformal_residual", "nearest_same_sector_gap",
    "cross_n_max_step", "classification_layer", "classification_confidence",
    "dqcp_k_status", "k_retest_priority", "k_retest_score",
    "k_retest_reason", "normalization", "note",
]

FAMILY_COLUMNS = [
    "family_id", "operator_name", "primary_track_id", "so5_rep", "spin",
    "parity", "protected", "paper_primary_delta_n10", "delta_n6",
    "delta_n7", "delta_n8", "delta_n10", "descendant_count_table_vi",
    "max_abs_residual_n6", "max_abs_residual_n7", "max_abs_residual_n8",
    "max_abs_residual_n10", "family_k_priority", "ope_channels", "note",
]

OPE_COLUMNS = [
    "record_type", "quantity", "channel", "external_operator",
    "exchange_operator", "exchange_rep", "exchange_spin", "exchange_parity",
    "family_id", "protection", "norb", "dataset_scope", "value", "error",
    "normalization", "fit_sizes", "fit_model", "paper_value",
    "convention_matched_paper_value", "difference_from_comparison_value",
    "dqcp_k_status", "fitzpatrick_interpretation", "source_file", "note",
]

MATRIX_COLUMNS = [
    "edge_id", "norb", "source_operator_id", "target_operator_id",
    "microscopic_operator", "L", "M", "forward_abs_value",
    "backward_abs_value", "hermitian_error_abs", "source_spin", "source_c2",
    "source_so5_rep", "target_spin", "target_c2", "target_so5_rep",
    "normalization", "value_status", "dqcp_k_status", "primary_inference",
    "note",
]

QUEUE_COLUMNS = [
    "norb", "record_id", "delta", "so5_rep", "spin", "parity",
    "paper_classification", "operator_name", "family_id",
    "conformal_residual", "nearest_same_sector_gap", "cross_n_max_step",
    "k_retest_priority", "k_retest_score", "k_retest_reason",
    "recommended_dqcp_k_window", "note",
]

SUMMARY_COLUMNS = [
    "norb", "dataset_scope", "total_levels", "identity", "primary",
    "descendant", "unclassified", "protected_anchors", "transferred_high",
    "transferred_medium", "transferred_low", "k_priority_high",
    "k_priority_medium", "reference_window_levels", "note",
]


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def write_csv(path: Path, columns: list[str], rows: Iterable[Mapping[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        for source in rows:
            writer.writerow({key: source.get(key, "") for key in columns})


def number(value: object) -> float | None:
    if value is None or str(value).strip() == "":
        return None
    try:
        result = float(value)
    except (TypeError, ValueError):
        return None
    return result if math.isfinite(result) else None


def canonical_rep(value: object, c2: object = "") -> str:
    text = str(value or "").strip().replace("35'", "35prime").replace("35-prime", "35prime")
    if text:
        # Some computed tables preserve an unresolved Casimir placeholder in
        # the representation column (for example ``C2=10.0``).  Treat that as
        # a Casimir value rather than as an already-canonical SO(5) label.
        # Otherwise the non-empty placeholder short-circuits the C2 mapping
        # and corrupts cross-size channel ordinals and Table-VI transfers.
        if not text.startswith("C2="):
            return text
        c2 = text.removeprefix("C2=")
    casimir = number(c2)
    if casimir is None:
        return ""
    rounded = round(casimir)
    return C2_TO_REP.get(rounded, f"C2={casimir:.6g}") if abs(casimir - rounded) < 8e-4 else f"C2={casimir:.6g}"


def parity_symbol(value: object) -> str:
    text = str(value or "").strip()
    if text in {"+", "1", "+1", "1.0"}:
        return "+"
    if text in {"-", "-1", "-1.0"}:
        return "-"
    return text


def track_id(rep: str, spin: int, parity: str, ordinal: int) -> str:
    return f"rep={rep}|l={spin}|p={parity}|n={ordinal}"


def family_name(operator_name: str, primary_track: str) -> str:
    return f"family:{operator_name}" if operator_name else f"family:{primary_track}"


def assign_channel_ordinals(rows: list[dict[str, object]]) -> None:
    groups: dict[tuple[str, int, str], list[dict[str, object]]] = defaultdict(list)
    for row in rows:
        groups[(str(row["so5_rep"]), int(row["spin"]), str(row["parity"]))].append(row)
    for (rep, spin, parity), group in groups.items():
        for ordinal, row in enumerate(sorted(group, key=lambda item: float(item["delta"])), start=1):
            row["channel_ordinal"] = ordinal
            row["cross_n_track_id"] = track_id(rep, spin, parity, ordinal)
            row["operator_name"] = NAMED_TRACKS.get((rep, spin, parity, ordinal - 1), "")


def descendant_candidates(
    primary_spin: int,
    primary_parity: str,
    child_spin: int,
    child_parity: str,
    *,
    conserved: bool,
    max_level: int = 8,
) -> list[int]:
    """Return allowed integer descendant levels using the paper's formulas."""
    levels: set[int] = set()
    if primary_spin == 0:
        if child_parity != primary_parity:
            return []
        for n in range(max_level // 2 + 1):
            j = child_spin
            level = 2 * n + j
            if 0 < level <= max_level:
                levels.add(level)
        return sorted(levels)

    # Ordinary descendants: same parity.  Conservation removes divergences,
    # so only i=0 survives for current/stress anchors.
    ordinary_i = [0] if conserved else range(primary_spin + 1)
    if child_parity == primary_parity:
        for i in ordinary_i:
            for n in range(max_level // 2 + 1):
                for j in range(max_level + 1):
                    if primary_spin - i + j != child_spin:
                        continue
                    level = 2 * n + i + j
                    if 0 < level <= max_level:
                        levels.add(level)

    # Epsilon/curl descendants have opposite parity.  The first curl remains
    # for conserved tensors even though divergences are null.
    curl_i = [1] if conserved else range(1, primary_spin + 1)
    if child_parity != primary_parity:
        for i in curl_i:
            for n in range(max_level // 2 + 1):
                for j in range(max_level + 1):
                    if primary_spin - i + j + 1 != child_spin:
                        continue
                    level = 2 * n + i + j
                    if 0 < level <= max_level:
                        levels.add(level)
    return sorted(levels)


def choose_descendant_level(parent: Mapping[str, object], child: Mapping[str, object]) -> tuple[int | None, float | None]:
    parent_delta = float(parent["delta"])
    child_delta = float(child["delta"])
    gap = child_delta - parent_delta
    allowed = descendant_candidates(
        int(parent["spin"]), str(parent["parity"]),
        int(child["spin"]), str(child["parity"]),
        conserved=str(parent.get("operator_name", "")) in {"J", "stress"},
    )
    if not allowed:
        return None, None
    level = min(allowed, key=lambda value: abs(gap - value))
    return level, gap - level


def load_table_vi(path: Path) -> tuple[list[dict[str, object]], dict[str, dict[str, object]]]:
    rows: list[dict[str, object]] = []
    for source in read_csv(path):
        rows.append({
            "norb": 10,
            "dataset_scope": "published_n10_reference",
            "record_id": f"table_vi_{int(source['row_index']):03d}",
            "source_file": path.name,
            "source_row": int(source["row_index"]),
            "delta": float(source["delta"]),
            "energy": "",
            "spin": int(source["spin"]),
            "parity": parity_symbol(source["parity"]),
            "so5_rep": canonical_rep(source["representation"]),
            "c2": "",
            "table_vi_row": int(source["row_index"]),
            "paper_classification": source["classification"],
            "normalization": "published_current_normalized_dimension",
            "note": "Published Table VI assignment; not a DQCP K^dagger K result.",
        })
    assign_channel_ordinals(rows)

    current_primary: dict[str, dict[str, object]] = {}
    by_track = {str(row["cross_n_track_id"]): row for row in rows}
    for row in sorted(rows, key=lambda item: int(item["source_row"])):
        classification = str(row["paper_classification"])
        rep = str(row["so5_rep"])
        if classification == "I":
            row["family_id"] = "family:I"
            row["classification_layer"] = "published_identity"
            row["classification_confidence"] = "protected_anchor"
            row["dqcp_k_status"] = "identity_exact; DQCP_K_not_required"
            continue
        if classification == "P":
            current_primary[rep] = row
            row["family_id"] = family_name(str(row["operator_name"]), str(row["cross_n_track_id"]))
            row["classification_layer"] = "published_primary_assignment"
            row["classification_confidence"] = "published_assignment"
            row["dqcp_k_status"] = "published_primary; DQCP_K_not_evaluated"
            continue
        if classification == "D" and rep in current_primary:
            parent = current_primary[rep]
            row["family_id"] = parent["family_id"]
            row["parent_track_id"] = parent["cross_n_track_id"]
            row["parent_operator"] = parent["operator_name"]
            level, residual = choose_descendant_level(parent, row)
            row["descendant_level"] = "" if level is None else level
            row["descendant_gap"] = float(row["delta"]) - float(parent["delta"])
            row["conformal_residual"] = "" if residual is None else residual
            row["classification_layer"] = "published_conformal_tower_assignment"
            row["classification_confidence"] = "published_assignment"
            row["dqcp_k_status"] = "published_descendant; DQCP_K_not_evaluated"
        else:
            row["family_id"] = ""
            row["classification_layer"] = "published_unclassified"
            row["classification_confidence"] = "unclassified"
            row["dqcp_k_status"] = "high_priority_DQCP_K_candidate"
    return rows, by_track


def load_computed_spectrum(path: Path, norb: int) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for index, source in enumerate(read_csv(path), start=1):
        rep = canonical_rep(source.get("so5_rep", ""), source.get("c2", ""))
        spin = int(float(source.get("ell", source.get("spin", "-1"))))
        parity = parity_symbol(source.get("particle_hole", source.get("parity", "")))
        rows.append({
            "norb": norb,
            "dataset_scope": "computed_nle8",
            "record_id": f"n{norb}_level_{index:04d}",
            "source_file": path.name,
            "source_row": index,
            "delta": float(source["delta"]),
            "energy": source.get("energy", ""),
            "spin": spin,
            "parity": parity,
            "so5_rep": rep,
            "c2": source.get("c2", ""),
            "table_vi_row": "",
            "paper_classification": "",
            "normalization": "Delta_J=2_current_calibration",
            "note": "Existing N<=8 computed level; Table-VI label transfer is ordinal and provisional.",
        })
    assign_channel_ordinals(rows)
    return rows


def nearest_sector_gaps(rows: list[dict[str, object]]) -> None:
    groups: dict[tuple[int, str, int, str], list[dict[str, object]]] = defaultdict(list)
    for row in rows:
        groups[(int(row["norb"]), str(row["so5_rep"]), int(row["spin"]), str(row["parity"]))].append(row)
    for group in groups.values():
        ordered = sorted(group, key=lambda item: float(item["delta"]))
        for index, row in enumerate(ordered):
            gaps = []
            if index:
                gaps.append(float(row["delta"]) - float(ordered[index - 1]["delta"]))
            if index + 1 < len(ordered):
                gaps.append(float(ordered[index + 1]["delta"]) - float(row["delta"]))
            row["nearest_same_sector_gap"] = min(gaps) if gaps else ""


def transfer_table_labels(
    rows: list[dict[str, object]],
    reference_by_track: Mapping[str, Mapping[str, object]],
) -> None:
    local_by_track = {str(row["cross_n_track_id"]): row for row in rows}
    for row in rows:
        reference = reference_by_track.get(str(row["cross_n_track_id"]))
        if reference is None:
            row["paper_classification"] = "U"
            row["classification_layer"] = "exact_symmetry_only_outside_table_vi_map"
            row["classification_confidence"] = "unclassified"
            row["dqcp_k_status"] = "DQCP_K_not_evaluated"
            continue
        for key in (
            "table_vi_row", "paper_classification", "family_id",
            "parent_track_id", "parent_operator", "descendant_level",
        ):
            row[key] = reference.get(key, "")
        if not row.get("operator_name"):
            row["operator_name"] = reference.get("operator_name", "")
        classification = str(row["paper_classification"])
        if classification == "D" and row.get("parent_track_id"):
            parent = local_by_track.get(str(row["parent_track_id"]))
            if parent is not None and row.get("descendant_level") != "":
                gap = float(row["delta"]) - float(parent["delta"])
                residual = gap - int(row["descendant_level"])
                row["descendant_gap"] = gap
                row["conformal_residual"] = residual
            row["classification_layer"] = "table_vi_ordinal_transfer_plus_tower_check"
            row["dqcp_k_status"] = "transferred_descendant_candidate; DQCP_K_not_evaluated"
        elif classification in {"P", "I"}:
            row["classification_layer"] = "table_vi_ordinal_primary_transfer"
            row["dqcp_k_status"] = "transferred_primary_candidate; DQCP_K_not_evaluated"
        else:
            row["classification_layer"] = "table_vi_ordinal_unclassified_transfer"
            row["dqcp_k_status"] = "high_priority_DQCP_K_candidate"


def add_cross_n_stability(all_rows: list[dict[str, object]]) -> None:
    groups: dict[str, list[dict[str, object]]] = defaultdict(list)
    for row in all_rows:
        groups[str(row["cross_n_track_id"])].append(row)
    for group in groups.values():
        ordered = sorted(group, key=lambda item: int(item["norb"]))
        max_step = max(
            (abs(float(right["delta"]) - float(left["delta"])) for left, right in zip(ordered, ordered[1:])),
            default=0.0,
        )
        for row in group:
            row["cross_n_max_step"] = max_step


def classify_confidence_and_priority(rows: list[dict[str, object]]) -> None:
    for row in rows:
        classification = str(row.get("paper_classification", "U"))
        name = str(row.get("operator_name", ""))
        residual = number(row.get("conformal_residual"))
        nearest = number(row.get("nearest_same_sector_gap"))
        max_step = number(row.get("cross_n_max_step"))
        norb = int(row["norb"])
        score = 0
        reasons: list[str] = []

        if name in PROTECTED_NAMES:
            row["classification_confidence"] = "protected_anchor"
            row["dqcp_k_status"] = "protected_or_identity_anchor; DQCP_K_holdout_only"
        elif norb == 10:
            row["classification_confidence"] = (
                "published_assignment" if classification in {"P", "D"} else "unclassified"
            )
        elif classification == "D":
            absolute = abs(residual) if residual is not None else math.inf
            if absolute <= 0.10 and (max_step is None or max_step <= 0.30):
                row["classification_confidence"] = "transferred_high"
            elif absolute <= 0.20 and (max_step is None or max_step <= 0.50):
                row["classification_confidence"] = "transferred_medium"
            else:
                row["classification_confidence"] = "transferred_low"
        elif classification == "P":
            row["classification_confidence"] = (
                "transferred_medium" if nearest is not None and nearest < 0.15 else "transferred_high"
            )
        else:
            row["classification_confidence"] = "unclassified"

        if classification == "U":
            score += 3
            reasons.append("paper_or_transfer_unclassified")
        if residual is not None:
            absolute = abs(residual)
            if absolute >= 0.20:
                score += 3
                reasons.append("tower_residual_ge_0.20")
            elif absolute >= 0.10:
                score += 2
                reasons.append("tower_residual_ge_0.10")
            elif absolute >= 0.05:
                score += 1
                reasons.append("tower_residual_ge_0.05")
        if nearest is not None and nearest < 0.15:
            score += 2
            reasons.append("same_sector_near_degeneracy_lt_0.15")
        elif nearest is not None and nearest < 0.30:
            score += 1
            reasons.append("same_sector_spacing_lt_0.30")
        if max_step is not None and max_step >= 0.50:
            score += 2
            reasons.append("cross_n_step_ge_0.50")
        elif max_step is not None and max_step >= 0.30:
            score += 1
            reasons.append("cross_n_step_ge_0.30")
        if float(row["delta"]) >= 4.0:
            score += 1
            reasons.append("dense_high_dimension_window")
        if name in PROTECTED_NAMES:
            score = 0
            reasons = ["protected_anchor_holdout"]

        priority = "high" if score >= 5 else "medium" if score >= 3 else "low"
        if name in PROTECTED_NAMES:
            priority = "anchor"
        row["k_retest_score"] = score
        row["k_retest_priority"] = priority
        row["k_retest_reason"] = ";".join(reasons) if reasons else "stable_energy_based_assignment"


def build_spectrum_atlas(
    reference_path: Path,
    computed_paths: Mapping[int, Path],
) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    reference_rows, reference_by_track = load_table_vi(reference_path)
    local_rows: list[dict[str, object]] = []
    for norb, path in sorted(computed_paths.items()):
        size_rows = load_computed_spectrum(path, norb)
        transfer_table_labels(size_rows, reference_by_track)
        local_rows.extend(size_rows)
    all_rows = local_rows + reference_rows
    nearest_sector_gaps(all_rows)
    add_cross_n_stability(all_rows)
    classify_confidence_and_priority(all_rows)
    for row in all_rows:
        row["exact_symmetry_sector"] = f"SO5[{row['so5_rep']}]|l={row['spin']}|P={row['parity']}"
    return all_rows, reference_rows


def max_abs(values: Iterable[object]) -> str:
    parsed = [abs(value) for item in values if (value := number(item)) is not None]
    return "" if not parsed else max(parsed)


def build_family_table(spectrum: list[dict[str, object]]) -> list[dict[str, object]]:
    primary_rows = [
        row for row in spectrum
        if int(row["norb"]) == 10 and row.get("paper_classification") in {"P", "I"}
    ]
    track_lookup = {
        (int(row["norb"]), str(row["cross_n_track_id"])): row for row in spectrum
    }
    family_members: dict[str, list[dict[str, object]]] = defaultdict(list)
    for row in spectrum:
        if row.get("family_id"):
            family_members[str(row["family_id"])].append(row)
    ope_by_name = {
        "S": "f_phi_phi_s",
        "J": "f_phi_phi_j",
        "T": "f_phi_phi_t",
        "stress": "f_phi_phi_stress",
    }
    output = []
    for primary in primary_rows:
        family = str(primary["family_id"])
        primary_track = str(primary["cross_n_track_id"])
        members = family_members[family]
        row: dict[str, object] = {
            "family_id": family,
            "operator_name": primary.get("operator_name", ""),
            "primary_track_id": primary_track,
            "so5_rep": primary["so5_rep"],
            "spin": primary["spin"],
            "parity": primary["parity"],
            "protected": str(primary.get("operator_name", "")) in PROTECTED_NAMES,
            "paper_primary_delta_n10": primary["delta"],
            "descendant_count_table_vi": sum(
                int(item["norb"]) == 10 and item.get("paper_classification") == "D"
                for item in members
            ),
            "ope_channels": ope_by_name.get(str(primary.get("operator_name", "")), ""),
            "note": "Family membership follows Table-VI ordering; N<=8 membership is channel-ordinal transfer pending DQCP K^dagger K.",
        }
        for norb in (6, 7, 8, 10):
            local_primary = track_lookup.get((norb, primary_track))
            row[f"delta_n{norb}"] = "" if local_primary is None else local_primary["delta"]
            row[f"max_abs_residual_n{norb}"] = max_abs(
                item.get("conformal_residual") for item in members if int(item["norb"]) == norb
            )
        priorities = [str(item.get("k_retest_priority", "low")) for item in members]
        row["family_k_priority"] = "high" if "high" in priorities else "medium" if "medium" in priorities else "low"
        output.append(row)
    return output


OPE_META = {
    "f_phi_phi_s": ("phi x phi -> S", "phi", "S", "1", 0, "+", "unprotected_scalar"),
    "f_phi_phi_j": ("phi x phi -> J", "phi", "J", "10", 1, "+", "conserved_current"),
    "f_phi_phi_t": ("phi x phi -> T", "phi", "T", "14", 0, "+", "relevant_tensor_scalar"),
    "f_phi_phi_stress": ("phi x phi -> stress", "phi", "stress", "1", 2, "+", "stress_tensor"),
    "f_phi_phi_s_over_f_phi_phi_t": ("(phi x phi -> S)/(phi x phi -> T)", "phi", "S/T", "1/14", 0, "+", "ratio"),
}


def build_ope_table(ope_paths: Iterable[Path], fit_path: Path) -> list[dict[str, object]]:
    output: list[dict[str, object]] = []
    for path in sorted(ope_paths):
        source = read_csv(path)[0]
        norb = int(source["nm"])
        for quantity, meta in OPE_META.items():
            if quantity not in source or not source[quantity]:
                continue
            channel, external, exchange, rep, spin, parity, protection = meta
            family = f"family:{exchange}" if exchange in {"S", "J", "T", "stress"} else ""
            output.append({
                "record_type": "finite_size_ope",
                "quantity": quantity,
                "channel": channel,
                "external_operator": external,
                "exchange_operator": exchange,
                "exchange_rep": rep,
                "exchange_spin": spin,
                "exchange_parity": parity,
                "family_id": family,
                "protection": protection,
                "norb": norb,
                "dataset_scope": (
                    "n4_exploratory_smoke_no_registered_tuning"
                    if norb == 4 else
                    "computed_nle8"
                    if norb <= 8 else
                    "existing_remote_n9_reference"
                ),
                "value": source[quantity],
                "normalization": source.get("normalization", "paper_unit_2pt"),
                "dqcp_k_status": "leading_or_protected_exchange; DQCP_K_not_evaluated",
                "fitzpatrick_interpretation": (
                    "Lowest/protected exchange is not expected to gain from an energy-subspace K projection; use K as a holdout test."
                ),
                "source_file": path.name,
                "note": "Forward/backward conjugacy was checked in the source calculation.",
            })
    for source in read_csv(fit_path):
        quantity = source["quantity"]
        meta = OPE_META[quantity]
        channel, external, exchange, rep, spin, parity, protection = meta
        comparison = source.get("convention_matched_paper_value") or source.get("paper_value", "")
        difference = source.get("linear_minus_convention_matched_paper") or source.get("linear_minus_paper", "")
        output.append({
            "record_type": "finite_size_linear_fit",
            "quantity": quantity,
            "channel": channel,
            "external_operator": external,
            "exchange_operator": exchange,
            "exchange_rep": rep,
            "exchange_spin": spin,
            "exchange_parity": parity,
            "family_id": f"family:{exchange}" if exchange in {"S", "J", "T", "stress"} else "",
            "protection": protection,
            "dataset_scope": "existing_N5_N9_paper_window_fit",
            "value": source["linear_intercept"],
            "error": f"LOO:[{source['loo_linear_intercept_min']},{source['loo_linear_intercept_max']}]",
            "normalization": "paper_unit_2pt",
            "fit_sizes": source["sizes"],
            "fit_model": "a+b/N",
            "paper_value": source.get("paper_value", ""),
            "convention_matched_paper_value": comparison,
            "difference_from_comparison_value": difference,
            "dqcp_k_status": "fit_of_unprojected_leading_or_protected_states",
            "fitzpatrick_interpretation": "No DQCP-specific K projection entered this fit.",
            "source_file": fit_path.name,
            "note": source.get("convention_note", "") + "; " + source.get("note", ""),
        })
    return output


def build_matrix_element_table(operator_path: Path, edge_path: Path) -> list[dict[str, object]]:
    operators = {row["atlas_operator_id"]: row for row in read_csv(operator_path)}
    output = []
    for edge in read_csv(edge_path):
        source = operators[edge["source_atlas_operator_id"]]
        target = operators[edge["target_atlas_operator_id"]]
        source_rep = canonical_rep(source.get("so5_rep", ""), source.get("c2", ""))
        target_rep = canonical_rep(target.get("so5_rep", ""), target.get("c2", ""))
        output.append({
            "edge_id": edge["edge_id"],
            "norb": edge["nm"],
            "source_operator_id": edge["source_operator_id"],
            "target_operator_id": edge["target_operator_id"],
            "microscopic_operator": edge["microscopic_operator"],
            "L": edge["L"],
            "M": edge["M"],
            "forward_abs_value": edge["forward_abs_value"],
            "backward_abs_value": edge["backward_abs_value"],
            "hermitian_error_abs": edge["hermitian_error_abs"],
            "source_spin": source["ell"],
            "source_c2": source["c2"],
            "source_so5_rep": source_rep,
            "target_spin": target["ell"],
            "target_c2": target["c2"],
            "target_so5_rep": target_rep,
            "normalization": edge["normalization"],
            "value_status": "normalized_raw_matrix_element_not_bootstrap_OPE",
            "dqcp_k_status": "raw_energy_eigenstates; DQCP_K_not_evaluated",
            "primary_inference": "none",
            "note": "CFT prefactor was not applied in the source atlas; do not quote this row as an OPE coefficient.",
        })
    return output


def build_queue(spectrum: list[dict[str, object]]) -> list[dict[str, object]]:
    output = []
    for row in spectrum:
        # The paper's classification window is l<=3 and Delta<5.5.  Higher
        # computed states remain in the complete atlas but are not mixed into
        # this actionable K-review queue until a larger target window is built.
        if (
            int(row["norb"]) > 8
            or int(row["spin"]) > 3
            or float(row["delta"]) >= 5.5
            or row.get("k_retest_priority") not in {"high", "medium"}
        ):
            continue
        same_family = str(row.get("family_id", "")) or "same SO(5), spin, parity channel"
        output.append({
            **row,
            "recommended_dqcp_k_window": f"{same_family}; include lower l=1 targets above source ceiling",
            "note": "Priority is an energy/quantum-number diagnostic, not a K^dagger K eigenvalue.",
        })
    return sorted(output, key=lambda row: (-int(row["k_retest_score"]), int(row["norb"]), float(row["delta"])))


def build_summary(spectrum: list[dict[str, object]]) -> list[dict[str, object]]:
    output = []
    for norb in sorted({int(row["norb"]) for row in spectrum}):
        rows = [row for row in spectrum if int(row["norb"]) == norb]
        classes = Counter(str(row.get("paper_classification", "U")) for row in rows)
        confidence = Counter(str(row.get("classification_confidence", "")) for row in rows)
        priorities = Counter(str(row.get("k_retest_priority", "")) for row in rows)
        output.append({
            "norb": norb,
            "dataset_scope": rows[0]["dataset_scope"],
            "total_levels": len(rows),
            "identity": classes["I"],
            "primary": classes["P"],
            "descendant": classes["D"],
            "unclassified": classes["U"],
            "protected_anchors": confidence["protected_anchor"],
            "transferred_high": confidence["transferred_high"],
            "transferred_medium": confidence["transferred_medium"],
            "transferred_low": confidence["transferred_low"],
            "k_priority_high": priorities["high"],
            "k_priority_medium": priorities["medium"],
            "reference_window_levels": sum(
                int(row["spin"]) <= 3 and float(row["delta"]) < 5.5 for row in rows
            ),
            "note": (
                "N<=8 classifications are Table-VI channel-ordinal transfers, not DQCP K^dagger K labels."
                if norb <= 8 else
                "Published Table-VI reference labels."
            ),
        })
    return output


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, default=RESULTS / "so5_ffk_atlas")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    computed = {
        6: RESULTS / "so5_nm6_spectrum_local.csv",
        7: ROOT / "results" / "so5_nm7_spectrum.csv",
        8: RESULTS / "so5_nm8_spectrum_local.csv",
    }
    required = [
        REFERENCE / "fuzzy_norb10_full_spectrum.csv",
        *computed.values(),
        RESULTS / "dqcp_ope_finite_size_fits.csv",
        RESULTS / "atlas_smoke_final" / "operators.csv",
        RESULTS / "atlas_smoke_final" / "ope_edges.csv",
    ]
    missing = [path for path in required if not path.exists()]
    if missing:
        raise SystemExit("Missing inputs: " + ", ".join(str(path) for path in missing))

    spectrum, reference = build_spectrum_atlas(
        REFERENCE / "fuzzy_norb10_full_spectrum.csv", computed,
    )
    families = build_family_table(spectrum)
    ope_paths = [RESULTS / f"so5_dqcp_ope_nm{n}.csv" for n in range(4, 10)]
    opes = build_ope_table(ope_paths, RESULTS / "dqcp_ope_finite_size_fits.csv")
    matrix_elements = build_matrix_element_table(
        RESULTS / "atlas_smoke_final" / "operators.csv",
        RESULTS / "atlas_smoke_final" / "ope_edges.csv",
    )
    queue = build_queue(spectrum)
    summary = build_summary(spectrum)

    write_csv(args.outdir / "spectrum_levels.csv", SPECTRUM_COLUMNS, spectrum)
    write_csv(args.outdir / "conformal_families.csv", FAMILY_COLUMNS, families)
    write_csv(args.outdir / "ope_coefficients.csv", OPE_COLUMNS, opes)
    write_csv(args.outdir / "raw_matrix_elements.csv", MATRIX_COLUMNS, matrix_elements)
    write_csv(args.outdir / "dqcp_k_retest_queue.csv", QUEUE_COLUMNS, queue)
    write_csv(args.outdir / "classification_summary.csv", SUMMARY_COLUMNS, summary)

    counts = Counter(str(row.get("paper_classification", "")) for row in reference)
    print(f"spectrum levels: {len(spectrum)}")
    print(f"Table VI: I={counts['I']} P={counts['P']} D={counts['D']} U={counts['U']}")
    print(f"families: {len(families)}")
    print(f"OPE records: {len(opes)}")
    print(f"raw matrix-element edges: {len(matrix_elements)}")
    print(f"DQCP K retest queue: {len(queue)}")
    print(f"output: {args.outdir.resolve()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
