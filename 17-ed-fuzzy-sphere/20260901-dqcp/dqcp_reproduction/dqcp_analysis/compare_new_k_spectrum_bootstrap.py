"""Non-lossy Lambda=19 comparison for the new K-supported finite-N levels.

Implements ``dqcp-bootstrap-new-spectrum-compare/v1.0.0``.  This is a
comparison/audit, not an operator-identification program: sector membership
creates edges and nearest Delta is used only as a deterministic diagnostic.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any


HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent
CONTRACT_VERSION = "dqcp-bootstrap-new-spectrum-compare/v1.0.0"
FUZZY_SNAPSHOT = "fuzzy_k_new_view_20260902"
BOOTSTRAP_SNAPSHOT = "bootstrap_l19_raw_20260827"
REP_ORDER = {rep: index for index, rep in enumerate(("1", "5", "10", "14", "30", "35", "35prime", "55", "81", "91"))}
REPRESENTATION = {"S": "1", "V": "5", "A": "10", "T": "14", "50": "30", "64": "35", "S84": "35prime", "S105": "55", "175": "81"}
BOUNDARY_ROOTS = {
    ("V", 0): (3.0,), ("S", 0): (4.0,), ("T", 0): (4.0,), ("T", 2): (3.000001,),
    ("S", 4): (5.000001,), ("T", 4): (5.000001,), ("64", 0): (3.0,),
    ("S84", 0): (3.0,), ("S84", 4): (5.000001,), ("S105", 2): (3.000001,),
    ("S105", 4): (5.000001,), ("A", 1): (2.0,), ("A", 3): (4.000001,),
    ("175", 1): (2.000001,), ("175", 3): (4.000001,),
}
NUMBER_PREFIX = re.compile(r"^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?")

FUZZY_VIEW = HERE / "results" / "new_k_primary_candidates_n6_n8.csv"
K_FULL = PROJECT / "dqcp_k_projection" / "results" / "dqcp_k_retest_queue_classified_n6_n8.csv"
ATLAS = HERE / "results" / "so5_ffk_atlas" / "spectrum_levels.csv"
MIRROR = HERE / "reference" / "bootstrap_lambda19_roots.csv"
SO5 = Path(r"C:\Users\researcher\Documents\SO5DQCP\figure_work")
RAW19 = SO5 / "dqcp_vst_lambda19_spectrum_raw.csv"
FILTERED19 = SO5 / "dqcp_lambda19_ope_weights.csv"
PAIRS = SO5 / "dqcp_lambda15_lambda19_spectrum_pairs.csv"
UNMATCHED = SO5 / "dqcp_lambda15_lambda19_unmatched_roots.csv"
PARAMETERS = HERE / "reference" / "bootstrap_lambda19_parameters.csv"
PREPARE = SO5 / "prepare_lambda19_comparison.py"
PROJECTED_OPE = PROJECT / "dqcp_k_projection" / "results" / "projected_ope_n5_n8.csv"


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="raise")
        writer.writeheader()
        writer.writerows(rows)


def num(text: str) -> float:
    match = NUMBER_PREFIX.match(str(text).strip())
    if not match:
        raise ValueError(f"Not a finite decimal: {text!r}")
    value = float(match.group(0))
    if not math.isfinite(value):
        raise ValueError(f"Not finite: {text!r}")
    return value


def vector_norm(text: str) -> float:
    values = [num(part) for part in text.split(";") if part.strip()]
    return math.sqrt(sum(value * value for value in values))


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def is_boundary(rep: str, spin: int, delta: float) -> bool:
    return any(abs(delta - target) < 5.0e-6 for target in BOUNDARY_ROOTS.get((rep, spin), ()))


def rkey(row: dict[str, Any]) -> tuple[int, str, int, int]:
    return (int(row["rule_index"]), str(row["raw_representation"]), int(row["spin"]), int(row["root_index"]))


def sort_fuzzy(row: dict[str, Any]) -> tuple[Any, ...]:
    return (int(row["norb"]), REP_ORDER.get(row["so5_rep_canonical"], 99), int(row["spin"]), {"+": 0, "-": 1}.get(row["fuzzy_parity"], 2), float(row["delta"]), row["record_id"])


def source_manifest() -> list[dict[str, Any]]:
    sources = [
        (FUZZY_SNAPSHOT, "scope_input", FUZZY_VIEW, 3), ("fuzzy_k_full_20260902", "K_evidence", K_FULL, 1),
        ("fuzzy_atlas_20260901", "atlas_provenance", ATLAS, 2), (BOOTSTRAP_SNAPSHOT, "raw_root", RAW19, 1),
        ("bootstrap_l19_filtered_20260827", "filtered_root", FILTERED19, 1),
        ("bootstrap_l19_project_mirror", "mirror_audit", MIRROR, 3), ("bootstrap_declared_l15_l19_pairs", "lambda_evolution", PAIRS, 2),
        ("bootstrap_l15_l19_unmatched", "lambda_evolution_unmatched", UNMATCHED, 2),
        ("bootstrap_l19_parameters", "parameters", PARAMETERS, 3), ("bootstrap_prepare_20260827", "producer_filter", PREPARE, 2),
        ("fuzzy_projected_ope_n5_n8", "tprime_supplement", PROJECTED_OPE, 1),
    ]
    result = []
    for source_id, role, path, rank in sources:
        rows = len(read_csv(path)) if path.suffix == ".csv" else ""
        result.append({"source_snapshot_id": source_id, "source_role": role, "absolute_path": str(path.resolve()), "sha256": sha256(path), "bytes": path.stat().st_size, "data_rows": rows, "schema_header": "" if path.suffix != ".csv" else ",".join(read_csv(path)[0].keys()) if rows else "", "last_write_time": datetime.fromtimestamp(path.stat().st_mtime, timezone.utc).isoformat(), "producer_path": str(path), "upstream_run_id": "unresolved_local_export" if source_id == BOOTSTRAP_SNAPSHOT else "", "authority_rank": rank, "contract_version": CONTRACT_VERSION, "note": "Lambda23 not used"})
    return result


def load_fuzzy() -> list[dict[str, Any]]:
    view = read_csv(FUZZY_VIEW)
    k_rows = {(row["norb"], row["record_id"]): row for row in read_csv(K_FULL)}
    atlas_rows = {(row["norb"], row["record_id"]): row for row in read_csv(ATLAS)}
    if len(view) != 49 or len({(r["norb"], r["record_id"]) for r in view}) != 49:
        raise ValueError("Scope view is not 49 unique rows")
    result: list[dict[str, Any]] = []
    for row in view:
        key = (row["norb"], row["record_id"])
        if key not in k_rows or key not in atlas_rows:
            raise ValueError(f"Missing exact enrichment for {key}")
        k, atlas = k_rows[key], atlas_rows[key]
        for column in ("so5_rep", "spin", "parity"):
            if row[column] != k[column] or row[column] != atlas[column]:
                raise ValueError(f"Exact-ID {column} disagreement for {key}")
        if any(abs(num(row["delta"]) - num(candidate["delta"])) > 5e-12 for candidate in (k, atlas)):
            raise ValueError(f"Exact-ID Delta disagreement for {key}")
        parity = row["parity"]
        result.append({
            "fuzzy_level_id": f"{FUZZY_SNAPSHOT}|N{row['norb']}|{row['record_id']}", "fuzzy_source_snapshot_id": FUZZY_SNAPSHOT,
            "norb": int(row["norb"]), "record_id": row["record_id"], "source_file": atlas["source_file"], "source_row": int(atlas["source_row"]),
            "exact_symmetry_sector": atlas["exact_symmetry_sector"], "normalization": atlas["normalization"], "so5_rep_raw": row["so5_rep"], "so5_rep_canonical": row["so5_rep"],
            "spin": int(row["spin"]), "fuzzy_parity": parity, "delta_text": row["delta"], "delta": num(row["delta"]), "paper_classification": row["paper_classification"],
            "candidate_origin": f"K_supported_from_{row['paper_classification']}", "operator_name": k["operator_name"], "family_id": k["family_id"], "classification_layer": atlas["classification_layer"], "table_vi_row": atlas["table_vi_row"],
            "dqcp_k_channel_id": k["dqcp_k_channel_id"], "dqcp_k_evidence_classification": k["dqcp_k_evidence_classification"], "dqcp_k_confidence": k["dqcp_k_confidence"], "dqcp_k_evidence_reason": k["dqcp_k_evidence_reason"],
            "raw_k2_expectation": k["raw_k2_expectation"], "primary_weight_t0p10": k["primary_weight_t0p10"], "primary_weight_t0p25": k["primary_weight_t0p25"], "primary_weight_t0p50": k["primary_weight_t0p50"], "nearest_mode_k2": k["nearest_mode_k2"], "nearest_mode_weight": k["nearest_mode_weight"], "threshold_gap_t0p25": k["threshold_gap_t0p25"], "source_queue_closure_margin": k["source_queue_closure_margin"], "target_queue_closure_margin": k["target_queue_closure_margin"], "cutoff_sensitivity_status": k["cutoff_sensitivity_status"], "cutoff_primary_weight_difference": k["cutoff_primary_weight_difference"], "cutoff_raw_k2_relative_difference": k["cutoff_raw_k2_relative_difference"], "k2_convention": k["k2_convention"],
            "channel_ordinal": atlas["channel_ordinal"], "cross_n_track_id": atlas["cross_n_track_id"], "cross_n_max_step": atlas["cross_n_max_step"], "trajectory_hint_status": "atlas_ordinal_hint", "parity_scope_status": "in_scope" if parity == "+" else "out_of_scope_odd_fuzzy_exchange", "sector_availability": "pending", "candidate_truth_status": "finite_N_K_supported_candidate", "exclusion_reason": "" if parity == "+" else "fuzzy_parity_minus"})
    return sorted(result, key=sort_fuzzy)


def load_roots() -> tuple[list[dict[str, Any]], list[dict[str, Any]], dict[str, dict[str, str]]]:
    raw = read_csv(RAW19)
    filtered = read_csv(FILTERED19)
    if len(raw) != 57 or len(filtered) != 43:
        raise ValueError("Unexpected raw/filtered Lambda19 row count")
    raw_index: dict[tuple[str, int, str], list[dict[str, str]]] = defaultdict(list)
    roots: list[dict[str, Any]] = []
    for row in raw:
        rep, spin, delta = row["representation"], int(row["spin"]), num(row["delta"])
        if rep == "V$theta":
            status, boundary, eligible, reason = "objective_auxiliary", "not_applicable", False, "objective_auxiliary"
        elif is_boundary(rep, spin, delta):
            status, boundary, eligible, reason = "raw_root", "producer_boundary_or_imposed_gap", False, "producer_boundary_or_imposed_gap"
        else:
            status, boundary, eligible, reason = "raw_root", "not_boundary", True, ""
        if rep == "A" and spin == 1 and abs(delta - 2.0) < 5e-6:
            eligible, reason = True, "declared_protected_current"
        if rep == "S" and spin == 2 and abs(delta - 3.0) < 5e-6:
            eligible, reason = True, "declared_protected_stress"
        canonical = REPRESENTATION.get(rep, "")
        selection = re.search(r'op\[op,\s*"[^"]+",\s*1,\s*(-?1)\]', row["channel"])
        entry = {"bootstrap_root_id": f"{BOOTSTRAP_SNAPSHOT}|r{row['rule_index']}|{rep}|l{spin}|i{row['root_index']}", "bootstrap_source_snapshot_id": BOOTSTRAP_SNAPSHOT, "rule_index": int(row["rule_index"]), "raw_representation": rep, "canonical_representation": canonical, "spin": spin, "root_index": int(row["root_index"]), "delta_text": row["delta"], "delta": delta, "ope_dim": int(row["ope_dim"]), "ope_vector_text": row["ope"], "lambda_eff": vector_norm(row["ope"]), "channel_text": row["channel"], "spin_selection": selection.group(1) if selection else "unavailable", "raw_row_status": status, "boundary_status": boundary, "boundary_rule_source": "prepare_lambda19_comparison.py" if boundary != "not_applicable" else "", "protected_status": "current" if reason == "declared_protected_current" else "stress_tensor" if reason == "declared_protected_stress" else "none", "rank_one_status": "diagnostic_unavailable", "filtered_export_row": "", "filtered_export_status": "not_in_filtered_export", "comparison_eligible": eligible and bool(canonical), "exclusion_reason": reason, "lambda_evolution_status": "unavailable", "lambda_evolution_producer_status": "unavailable", "lambda15": "", "lambda19_shift_pct": ""}
        roots.append(entry)
        raw_index[(rep, spin, f"{delta:.12f}")].append(row)
    if len({rkey(root) for root in roots}) != 57:
        raise ValueError("Duplicate raw root key")
    linked: set[str] = set()
    for index, row in enumerate(filtered, start=1):
        internal, spin, delta = row["internal_representation"], int(row["spin"]), num(row["delta"])
        raw_rep = "A" if internal == "A_protected_current" else internal
        candidates = [candidate for candidate in raw if candidate["representation"] == raw_rep and int(candidate["spin"]) == spin and abs(num(candidate["delta"]) - delta) <= 5e-12]
        if len(candidates) != 1:
            raise ValueError(f"Filtered root link not unique: {internal}, {spin}, {delta}")
        candidate = candidates[0]
        root = next(item for item in roots if rkey(item) == (int(candidate["rule_index"]), raw_rep, spin, int(candidate["root_index"])))
        root["filtered_export_row"], root["filtered_export_status"], root["comparison_eligible"] = index, "linked_exact", True
        root["lambda_eff"] = num(row["lambda_eff"])
        root["ope_vector_text"] = row["ope_vector"]
        linked.add(root["bootstrap_root_id"])
    if len(linked) != 43:
        raise ValueError("Filtered export did not link all 43 roots")
    pair_lookup = {(row["internal_representation"], int(row["spin"]), f"{num(row['lambda19']):.12f}"): row for row in read_csv(PAIRS)}
    unmatched19 = {(row["internal_representation"], int(row["spin"]), f"{num(row['delta']):.12f}") for row in read_csv(UNMATCHED) if row["side"] == "lambda19_only"}
    for root in roots:
        key = (root["raw_representation"], root["spin"], f"{root['delta']:.12f}")
        pair = pair_lookup.get(key)
        if pair:
            producer_status = pair["status"]
            normalized_status = producer_status if producer_status in {"protected", "external"} else "paired"
            root["lambda_evolution_status"], root["lambda15"], root["lambda19_shift_pct"] = normalized_status, pair["lambda15"], pair["shift_pct"]
            root["lambda_evolution_producer_status"] = producer_status
        elif key in unmatched19:
            root["lambda_evolution_status"] = "lambda19_only"
            root["lambda_evolution_producer_status"] = "lambda19_only"
        elif root["protected_status"] != "none":
            root["lambda_evolution_status"] = "protected"
            root["lambda_evolution_producer_status"] = "protected"
    return sorted(roots, key=lambda r: (REP_ORDER.get(r["canonical_representation"], 99), r["spin"], r["delta"], *rkey(r))), [root for root in roots if root["comparison_eligible"]], {"filtered_count": {"value": str(len(filtered))}}


def audit_mirror() -> None:
    mirror = read_csv(MIRROR)
    filtered = read_csv(FILTERED19)
    if len(mirror) != 43:
        raise ValueError("Mirror does not have 43 rows")
    fields = ("representation", "internal_representation", "spin", "delta", "lambda_eff")
    for left, right in zip(mirror, filtered):
        if any(left[field] != right[field] for field in fields):
            raise ValueError("Workspace mirror differs from filtered export")


def add_edges(fuzzy: list[dict[str, Any]], eligible: list[dict[str, Any]]) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    by_sector: dict[tuple[str, int], list[dict[str, Any]]] = defaultdict(list)
    for root in eligible:
        by_sector[(root["canonical_representation"], root["spin"])].append(root)
    for roots in by_sector.values():
        roots.sort(key=lambda item: (item["delta"], rkey(item)))
    edges: list[dict[str, Any]] = []
    dispositions: list[dict[str, Any]] = []
    for level in fuzzy:
        if level["fuzzy_parity"] != "+":
            level["sector_availability"] = "out_of_scope"
            dispositions.append({"fuzzy_level_id": level["fuzzy_level_id"], "norb": level["norb"], "record_id": level["record_id"], "so5_rep_canonical": level["so5_rep_canonical"], "spin": level["spin"], "fuzzy_parity": "-", "disposition": "out_of_scope_odd_fuzzy_exchange", "note": "Retained in 49-row base; no edge generated."})
            continue
        roots = by_sector[(level["so5_rep_canonical"], level["spin"])]
        if not roots:
            level["sector_availability"] = "no_lambda19_root"
            dispositions.append({"fuzzy_level_id": level["fuzzy_level_id"], "norb": level["norb"], "record_id": level["record_id"], "so5_rep_canonical": level["so5_rep_canonical"], "spin": level["spin"], "fuzzy_parity": "+", "disposition": "no_lambda19_root", "note": "No eligible Lambda19 root in exactly matching representation and spin."})
            continue
        level["sector_availability"] = "eligible_lambda19_root_present"
        tier = "unique_eligible_root_in_sector" if len(roots) == 1 else "multi_root_unassigned"
        residuals = [100.0 * (root["delta"] / level["delta"] - 1.0) for root in roots]
        minimum = min(abs(item) for item in residuals)
        tied = [i for i, item in enumerate(residuals) if abs(abs(item) - minimum) <= 1e-12]
        diagnostic_index = min(tied, key=lambda item: rkey(roots[item]))
        ambiguity = f"{level['fuzzy_level_id']}|multi_root" if len(roots) > 1 else ""
        for index, (root, residual) in enumerate(zip(roots, residuals), start=1):
            closest_for_root = sum(1 for other in fuzzy if other["fuzzy_parity"] == "+" and other["so5_rep_canonical"] == level["so5_rep_canonical"] and other["spin"] == level["spin"] and abs(100 * (root["delta"] / other["delta"] - 1)) < abs(residual) - 1e-12) + 1
            edges.append({"edge_id": f"edge_{len(edges)+1:04d}", "fuzzy_level_id": level["fuzzy_level_id"], "bootstrap_root_id": root["bootstrap_root_id"], "canonical_representation": level["so5_rep_canonical"], "spin": level["spin"], "fuzzy_parity": "+", "bootstrap_parity_status": "unavailable", "delta_fuzzy": f"{level['delta']:.15g}", "delta_bootstrap": f"{root['delta']:.15g}", "delta_difference": f"{root['delta'] - level['delta']:.15g}", "residual_pct": f"{residual:.9f}", "symmetric_residual_pct": f"{200*(root['delta']-level['delta'])/(abs(root['delta'])+abs(level['delta'])):.9f}", "abs_residual_rank_for_fuzzy": index if False else "", "closest_fuzzy_rank_for_root": closest_for_root, "within_inherited_5pct_band": abs(residual) <= 5.0, "declared_pair_id": "", "declared_pair_basis": "none; N10 declaration not transferred", "assignment_tier": tier, "assignment_status": "sector_level_candidate" if tier.startswith("unique") else "unassigned_multi_root_sector", "diagnostic_nearest": index - 1 == diagnostic_index, "ambiguity_group_id": ambiguity, "comparison_eligible": True, "lambda_eff": f"{root['lambda_eff']:.12f}", "rank_one_status": root["rank_one_status"], "lambda_evolution_status": root["lambda_evolution_status"], "note": "Diagnostic nearest is presentation-only; not an operator identity."})
    for level in fuzzy:
        related = [edge for edge in edges if edge["fuzzy_level_id"] == level["fuzzy_level_id"]]
        for rank, edge in enumerate(sorted(related, key=lambda edge: (abs(float(edge["residual_pct"])), edge["bootstrap_root_id"])), start=1):
            edge["abs_residual_rank_for_fuzzy"] = rank
    return sorted(edges, key=lambda edge: (edge["fuzzy_level_id"], 0 if edge["assignment_tier"] == "unique_eligible_root_in_sector" else 1, abs(float(edge["residual_pct"])), edge["bootstrap_root_id"])), dispositions


def trajectories(fuzzy: list[dict[str, Any]]) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    grouped: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in fuzzy:
        grouped[row["cross_n_track_id"]].append(row)
    hypotheses, members = [], []
    for track_id, rows in sorted(grouped.items()):
        rows = sorted(rows, key=lambda row: row["norb"])
        sector = {(row["so5_rep_canonical"], row["spin"], row["fuzzy_parity"]) for row in rows}
        duplicates = len({row["norb"] for row in rows}) != len(rows)
        status = "singleton" if len(rows) == 1 else "ambiguous" if duplicates or len(sector) != 1 else "provisional_not_state_fingerprint"
        hypotheses.append({"trajectory_id": track_id, "sector_rep": rows[0]["so5_rep_canonical"], "sector_spin": rows[0]["spin"], "sector_parity": rows[0]["fuzzy_parity"], "method": "atlas_ordinal_hint", "status": status, "sizes_present": ";".join(str(row["norb"]) for row in rows), "ambiguity_reason": "duplicate_size_or_sector_mismatch" if status == "ambiguous" else "no_state_fingerprint" if status != "singleton" else "", "note": "Ordinal grouping only; no continuum extrapolation or identity claim."})
        for rank, row in enumerate(rows, start=1):
            members.append({"trajectory_id": track_id, "fuzzy_level_id": row["fuzzy_level_id"], "norb": row["norb"], "membership_basis": "exact_atlas_cross_n_track_id", "membership_rank": rank, "membership_status": status})
    return hypotheses, members


def tprime_supplement(eligible: list[dict[str, Any]]) -> tuple[list[dict[str, Any]], dict[str, float]]:
    """Compare the separately reported projected T' sequence without merging it into the 49-row K-new scope."""
    roots = [root for root in eligible if root["canonical_representation"] == "14" and root["spin"] == 0]
    if len(roots) != 1:
        raise ValueError(f"Expected one eligible Lambda19 (14,0) root, found {len(roots)}")
    root = roots[0]
    source = read_csv(PROJECTED_OPE)
    if len(source) != 4 or any(row["status"] != "dqcp_projected_ope_validated" for row in source):
        raise ValueError("Unexpected projected Tprime source")
    rows: list[dict[str, Any]] = []
    x_values, y_values = [], []
    for row in source:
        norb = int(row["nm"])
        delta = num(row["delta_tprime_projected"])
        x_values.append(1.0 / norb)
        y_values.append(delta)
        rows.append({
            "norb": norb,
            "representation": "14",
            "spin": 0,
            "fuzzy_parity": "+",
            "candidate_class": "legacy_P_projected_Tprime_supplement",
            "delta_fuzzy_projected": f"{delta:.15g}",
            "f_phi_phi_tprime_fuzzy": row["f_phi_phi_tprime_projected"],
            "energy_variance_tprime": row["energy_variance_tprime_projected"],
            "dominant_raw_weight": row["tprime_dominant_raw_weight"],
            "bootstrap_root_id": root["bootstrap_root_id"],
            "delta_bootstrap": f"{root['delta']:.15g}",
            "residual_pct": f"{100.0 * (root['delta'] / delta - 1.0):.9f}",
            "bootstrap_lambda_eff": f"{root['lambda_eff']:.12f}",
            "dimension_comparison_status": "diagnostic_family_context_not_operator_identity",
            "ope_comparison_status": "not_comparable_without_mixed_vector_component_normalization",
            "note": "Separate supplement: Tprime is not one of the 49 newly K-supported D/U rows.",
        })
    mean_x = sum(x_values) / len(x_values)
    mean_y = sum(y_values) / len(y_values)
    slope = sum((x - mean_x) * (y - mean_y) for x, y in zip(x_values, y_values)) / sum((x - mean_x) ** 2 for x in x_values)
    intercept = mean_y - slope * mean_x
    diagnostics = {
        "delta_inf_linear_1_over_n": intercept,
        "bootstrap_residual_vs_delta_inf_pct": 100.0 * (root["delta"] / intercept - 1.0),
        "n8_residual_pct": float(rows[-1]["residual_pct"]),
    }
    return rows, diagnostics


def make_figure(outdir: Path, fuzzy: list[dict[str, Any]], edges: list[dict[str, Any]], dispositions: list[dict[str, Any]]) -> None:
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "font.size": 7.2,
        "axes.titlesize": 8.2,
        "axes.labelsize": 8.0,
        "xtick.labelsize": 6.8,
        "ytick.labelsize": 6.8,
    })
    fig, axes = plt.subplots(1, 3, figsize=(7.205, 3.0), constrained_layout=True, gridspec_kw={"width_ratios": [1.2, 1.25, 0.85]})
    # a: only exact atlas ordinal groups with 2+ members and a diagnostic root.
    ax = axes[0]
    levels = {row["fuzzy_level_id"]: row for row in fuzzy}
    nearest = {edge["fuzzy_level_id"]: edge for edge in edges if edge["diagnostic_nearest"]}
    track: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in fuzzy:
        if row["fuzzy_level_id"] in nearest:
            track[row["cross_n_track_id"]].append(row)
    colors = {"D": "#2166ac", "U": "#b2182b"}
    for tid, rows in track.items():
        if len(rows) < 2 or len({(row["so5_rep_canonical"], row["spin"], row["fuzzy_parity"]) for row in rows}) != 1:
            continue
        rows = sorted(rows, key=lambda row: row["norb"])
        ax.plot([row["norb"] for row in rows], [row["delta"] for row in rows], color="0.6", lw=.65, zorder=1)
        for row in rows:
            edge = nearest[row["fuzzy_level_id"]]
            ax.scatter(row["norb"], row["delta"], s=16, color=colors[row["paper_classification"]], zorder=3)
            ax.hlines(float(edge["delta_bootstrap"]), row["norb"]-.13, row["norb"]+.13, color="black", lw=.8, zorder=2)
    ax.set(xlabel=r"$N_{orb}$", ylabel=r"$\Delta$", title="a  provisional finite-size sequences", xticks=[6, 7, 8])
    ax.text(.02, .03, "lines: ordinal hints; ticks: diagnostic roots", transform=ax.transAxes,
            fontsize=5.6, va="bottom", zorder=10,
            bbox={"facecolor": "white", "edgecolor": "none", "alpha": .92, "pad": .8})
    # b: every N=8 in-scope level that has a diagnostic root.
    ax = axes[1]
    n8 = [(levels[key], edge) for key, edge in nearest.items() if levels[key]["norb"] == 8]
    n8.sort(key=lambda pair: (REP_ORDER.get(pair[0]["so5_rep_canonical"], 99), pair[0]["spin"], pair[0]["delta"]))
    labels = [f"({row['so5_rep_canonical']},{row['spin']})" for row, _ in n8]
    values = [float(edge["residual_pct"]) for _, edge in n8]
    c = [colors[row["paper_classification"]] for row, _ in n8]
    ax.axvspan(-5, 5, color="#d9f0d3", zorder=0, label="inherited 5% display band")
    ax.axvline(0, color="0.25", lw=.7)
    ax.scatter(values, range(len(values)), c=c, s=18, zorder=2)
    ax.set(yticks=range(len(values)), yticklabels=labels, xlabel=r"$100(\Delta_{19}/\Delta_{fuzzy}-1)$ [%]", title="b  N=8 diagnostic residuals")
    ax.invert_yaxis(); ax.tick_params(axis="y", labelsize=6.7)
    # c: statuses.
    ax = axes[2]
    status_counts = Counter({"P− out\nscope": sum(row["fuzzy_parity"] == "-" for row in fuzzy), "no root\nsector": sum(item["disposition"] == "no_lambda19_root" for item in dispositions), "unique\nroot": sum(edge["assignment_tier"] == "unique_eligible_root_in_sector" and edge["diagnostic_nearest"] for edge in edges), "multi\nroot": sum(edge["assignment_tier"] == "multi_root_unassigned" and edge["diagnostic_nearest"] for edge in edges)})
    ax.bar(range(4), list(status_counts.values()), color=["#999999", "#fdae61", "#66c2a5", "#8da0cb"])
    ax.set(xticks=range(4), xticklabels=list(status_counts), ylim=(0, max(status_counts.values()) + 4), title="c  coverage/status", ylabel="finite-N rows")
    ax.tick_params(axis="x", labelsize=5.5)
    for i, value in enumerate(status_counts.values()): ax.text(i, value+.4, str(value), ha="center", fontsize=7)
    fig.legend(handles=[Line2D([0],[0], marker="o", color="w", markerfacecolor=colors["D"], label="K-supported D candidate", markersize=4), Line2D([0],[0], marker="o", color="w", markerfacecolor=colors["U"], label="K-supported U candidate", markersize=4)], loc="lower center", ncol=2, fontsize=6.2, frameon=False, bbox_to_anchor=(.5, -.055))
    for suffix, dpi in (("svg", None), ("pdf", None), ("png", 600), ("tiff", 600)):
        kwargs = {"bbox_inches": "tight"}
        if dpi: kwargs["dpi"] = dpi
        fig.savefig(outdir / f"new_k_lambda19_comparison.{suffix}", **kwargs)
    plt.close(fig)


def run(output_dir: Path | None = None, make_plot: bool = True) -> dict[str, Any]:
    outdir = output_dir or HERE / "results" / "bootstrap_new_spectrum_compare"
    outdir.mkdir(parents=True, exist_ok=True)
    audit_mirror()
    fuzzy = load_fuzzy()
    roots, eligible, _ = load_roots()
    edges, dispositions = add_edges(fuzzy, eligible)
    hypotheses, memberships = trajectories(fuzzy)
    tprime_rows, tprime_diagnostics = tprime_supplement(eligible)
    root_dispositions = [
        {
            "bootstrap_root_id": root["bootstrap_root_id"],
            "rule_index": root["rule_index"],
            "raw_representation": root["raw_representation"],
            "canonical_representation": root["canonical_representation"],
            "spin": root["spin"],
            "root_index": root["root_index"],
            "delta": f"{root['delta']:.15g}",
            "disposition": root["exclusion_reason"] or "not_comparison_eligible",
            "boundary_status": root["boundary_status"],
            "note": "Retained in the 57-row raw-root table; no comparison edge generated.",
        }
        for root in roots if not root["comparison_eligible"]
    ]
    # All-level summary holds one finite-size row and its diagnostic-only edge metadata.
    nearest = {edge["fuzzy_level_id"]: edge for edge in edges if edge["diagnostic_nearest"]}
    summary = []
    for row in fuzzy:
        selected = nearest.get(row["fuzzy_level_id"], {})
        summary.append({**row, "diagnostic_bootstrap_root_id": selected.get("bootstrap_root_id", ""), "diagnostic_delta_bootstrap": selected.get("delta_bootstrap", ""), "diagnostic_residual_pct": selected.get("residual_pct", ""), "diagnostic_assignment_tier": selected.get("assignment_tier", ""), "diagnostic_root_lambda_eff": selected.get("lambda_eff", ""), "diagnostic_rank_one_status": selected.get("rank_one_status", "diagnostic_unavailable"), "diagnostic_lambda_evolution_status": selected.get("lambda_evolution_status", "")})
    summary.sort(key=sort_fuzzy)
    n8 = [row for row in summary if row["norb"] == 8 and row["fuzzy_parity"] == "+"]
    n8_compact = [{"norb": row["norb"], "record_id": row["record_id"], "representation": row["so5_rep_canonical"], "spin": row["spin"], "paper_classification": row["paper_classification"], "delta_fuzzy": f"{row['delta']:.15g}", "sector_availability": row["sector_availability"], "diagnostic_delta_bootstrap": row["diagnostic_delta_bootstrap"], "r_delta_pct": row["diagnostic_residual_pct"], "within_inherited_5pct_band": "" if not row["diagnostic_residual_pct"] else abs(float(row["diagnostic_residual_pct"])) <= 5, "assignment_tier": row["diagnostic_assignment_tier"], "note": "Diagnostic proximity only; not an operator identification."} for row in n8]
    manifest_rows = source_manifest()
    write_csv(outdir / "source_manifest.csv", list(manifest_rows[0]), manifest_rows)
    write_csv(outdir / "fuzzy_level_49.csv", list(fuzzy[0]), fuzzy)
    write_csv(outdir / "bootstrap_root_raw_57.csv", list(roots[0]), roots)
    write_csv(outdir / "all_level_summary.csv", list(summary[0]), summary)
    write_csv(outdir / "candidate_edges_full.csv", list(edges[0]), edges)
    write_csv(outdir / "dispositions.csv", list(dispositions[0]), dispositions)
    write_csv(outdir / "bootstrap_root_dispositions.csv", list(root_dispositions[0]), root_dispositions)
    write_csv(outdir / "n8_compact_comparison.csv", list(n8_compact[0]), n8_compact)
    write_csv(outdir / "trajectory_hypotheses.csv", list(hypotheses[0]), hypotheses)
    write_csv(outdir / "trajectory_memberships.csv", list(memberships[0]), memberships)
    write_csv(outdir / "tprime_supplemental_comparison.csv", list(tprime_rows[0]), tprime_rows)
    fixture = {("10", 1): -1.275476, ("35", 1): -0.465969, ("35prime", 0): -4.789913, ("35", 3): -3.657581, ("5", 3): -14.718341}
    observed = {(r["representation"], int(r["spin"])): float(r["r_delta_pct"]) for r in n8_compact if r["r_delta_pct"]}
    for key, expected in fixture.items():
        if abs(observed[key] - expected) > 5e-6: raise ValueError(f"N8 residual regression failed {key}: {observed[key]} vs {expected}")
    forbidden_manifest_tokens = ("lambda23", "review_skydive_20260831", "wilson-fermi", "vector_model")
    manifest_scope_text = "\n".join(f"{row['source_snapshot_id']} {row['absolute_path']}" for row in manifest_rows).lower()
    checks = {"scope_rows_49": len(summary) == 49, "parity_plus_24": sum(r["fuzzy_parity"] == "+" for r in fuzzy) == 24, "parity_minus_25": sum(r["fuzzy_parity"] == "-" for r in fuzzy) == 25, "D_plus_7_U_plus_17": (sum(r["fuzzy_parity"] == "+" and r["paper_classification"] == "D" for r in fuzzy) == 7 and sum(r["fuzzy_parity"] == "+" and r["paper_classification"] == "U" for r in fuzzy) == 17), "raw_roots_57": len(roots) == 57, "filtered_roots_43": sum(r["filtered_export_status"] == "linked_exact" for r in roots) == 43, "excluded_root_dispositions_14": len(root_dispositions) == 14, "no_parity_minus_edges": all(e["fuzzy_parity"] == "+" for e in edges), "all_edges_exact_sector": all(e["canonical_representation"] == next(r for r in fuzzy if r["fuzzy_level_id"] == e["fuzzy_level_id"])["so5_rep_canonical"] for e in edges), "rank_one_unavailable": all(r["rank_one_status"] == "diagnostic_unavailable" for r in roots), "lambda_evolution_vocabulary": all(r["lambda_evolution_status"] in {"paired", "lambda19_only", "protected", "external", "unavailable"} for r in roots), "n8_fixture_residuals": True, "tprime_supplement_4_rows": len(tprime_rows) == 4, "tprime_n8_residual_fixture": abs(tprime_diagnostics["n8_residual_pct"] - 13.609127) < 5e-6, "lambda23_excluded": not any(token in manifest_scope_text for token in forbidden_manifest_tokens)}
    if not all(checks.values()): raise ValueError(f"Validation failed: {[key for key, ok in checks.items() if not ok]}")
    metrics = {"fuzzy_rows": 49, "in_scope_rows": 24, "out_of_scope_rows": 25, "candidate_edges": len(edges), "diagnostic_edges": len(nearest), "unavailable_in_scope": sum(row["sector_availability"] == "no_lambda19_root" for row in fuzzy), "unique_root_diagnostics": sum(edge["diagnostic_nearest"] and edge["assignment_tier"] == "unique_eligible_root_in_sector" for edge in edges), "multi_root_diagnostics": sum(edge["diagnostic_nearest"] and edge["assignment_tier"] == "multi_root_unassigned" for edge in edges), "within_inherited_5pct_diagnostics": sum(abs(float(edge["residual_pct"])) <= 5 for edge in nearest.values())}
    report = {"contract_version": CONTRACT_VERSION, "generated_utc": datetime.now(timezone.utc).isoformat(), "metrics": metrics, "tprime_supplement": tprime_diagnostics, "validation": checks, "nonclaims": ["Nearest residual is diagnostic-only and does not assign operator identity.", "K-supported D/U rows remain finite-N candidates.", "5 percent is an inherited display band, not an uncertainty interval.", "The separate projected Tprime sequence is a legacy-P family supplement, not one of the 49 newly K-supported D/U rows.", "Lambda19 root parity and rank-one diagnostics are unavailable."], "unresolved": ["81 spin2/spin3 sectors lack Lambda19 roots.", "Cross-N tracks are ordinal hints rather than state fingerprints.", "No common finite-size/bootstrap uncertainty model is supplied.", "The fuzzy Tprime OPE coefficient is not directly comparable to the mixed-correlator bootstrap lambda_eff norm.", "Lambda23 O(5) vector/Wilson-Fisher data are excluded."]}
    (outdir / "summary.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    (outdir / "validation_report.json").write_text(json.dumps({"checks": checks, "metrics": metrics}, indent=2) + "\n", encoding="utf-8")
    if make_plot: make_figure(outdir, fuzzy, edges, dispositions)
    return report


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--no-figure", action="store_true")
    args = parser.parse_args(argv)
    report = run(args.output_dir, make_plot=not args.no_figure)
    print(json.dumps(report["metrics"], sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
