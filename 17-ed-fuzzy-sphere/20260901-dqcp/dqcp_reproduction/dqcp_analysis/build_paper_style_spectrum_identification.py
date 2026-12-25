"""Build a provenance-preserving, Appendix-Table-VI-style N=8 spectrum table.

This is deliberately a *finite-size identification* table.  It keeps the
published ordinal labels separate from the new K-projection evidence, and it
never creates a tower, an operator identity, or a bootstrap assignment from
nearby scaling dimensions.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent
ATLAS = HERE / "results" / "so5_ffk_atlas" / "spectrum_levels.csv"
K_TABLE = PROJECT / "dqcp_k_projection" / "results" / "dqcp_k_retest_queue_classified_n6_n8.csv"
NOVELTY = PROJECT / "dqcp_k_projection" / "results" / "primary_novelty_audit.csv"
BOOTSTRAP = HERE / "results" / "bootstrap_new_spectrum_compare" / "all_level_summary.csv"
BOOTSTRAP_EDGES = HERE / "results" / "bootstrap_new_spectrum_compare" / "candidate_edges_full.csv"
OUT = HERE / "results" / "paper_style_spectrum_identification"

CONTRACT_ID = "dqcp-paper-style-spectrum-identification/v1.0.0"
BUILD_DATE = "2026-09-02"
EXPORT_DPI = 600
MM_PER_INCH = 25.4
REP_ORDER = ("1", "5", "10", "14", "35", "35prime", "30", "81", "55", "91")
REP_RANK = {value: index for index, value in enumerate(REP_ORDER)}
LABELS = {"I": "I", "P": "P", "P_K": "P*", "D": "D", "?": "?", "P_old": "P_old", "D_old": "D_old", "U": "U"}
INPUT_HASHES = {
    "atlas": "809435FEAD6533F72248E98CE9A5C0B482D4B5FB48D9F9A232EFD115F2339F24",
    "k": "1C74557B9A2C7F126F154B26517ECB4BDD6D2AEEA5586D928BBB92876AE78903",
    "novelty": "C2317DF72F3315F13CBD1EA02FF752F9C1C9108E4749AE090C082ECE30707E15",
    "bootstrap": "F7F3666DE5CD6507306D032F82024818D2C6720ABE718EC3270246CE0EBCACE5",
    "bootstrap_edges": "B33D0F3C3678180E440B510DCF3617757EFF19B0BE91837C797AB8F4A0B41610",
}


class ContractError(RuntimeError):
    """A hard data-contract violation; fail closed before rendering."""


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest().upper()


def read_csv(path: Path) -> tuple[list[dict[str, str]], list[str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        return list(reader), list(reader.fieldnames or [])


def write_csv(path: Path, rows: list[dict[str, Any]], fieldnames: list[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: "" if row.get(key) is None else row.get(key) for key in fieldnames})


def nonblank(value: Any) -> bool:
    return value is not None and str(value).strip() != ""


def as_int(value: Any) -> int:
    return int(float(str(value)))


def as_float(value: Any) -> float:
    return float(str(value))


def canonical_rep(value: Any) -> str:
    text = str(value).strip()
    if text.endswith(".0"):
        return text[:-2]
    return text


def parity_rank(value: str) -> int:
    return 0 if value == "+" else 1


def ordered_rep_key(rep: str) -> tuple[int, str]:
    return (REP_RANK.get(rep, len(REP_ORDER)), rep)


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ContractError(message)


def unique_map(rows: list[dict[str, str]], key_fields: tuple[str, ...], name: str) -> dict[tuple[str, ...], dict[str, str]]:
    answer: dict[tuple[str, ...], dict[str, str]] = {}
    for row in rows:
        key = tuple(row[field] for field in key_fields)
        require(key not in answer, f"duplicate {name} key {key}")
        answer[key] = row
    return answer


def add_prefixed(target: dict[str, Any], prefix: str, source: dict[str, str], fields: list[str]) -> None:
    for field in fields:
        target[f"{prefix}{field}"] = source.get(field, "")


def is_anchor(row: dict[str, Any]) -> bool:
    return (
        row["classification_confidence"] == "protected_anchor"
        and "protected_or_identity_anchor" in row["dqcp_k_status"]
        and row["paper_classification"] in {"I", "P"}
    )


def attach_bootstrap(row: dict[str, Any], summary: dict[tuple[str, str], dict[str, str]] | None) -> None:
    defaults = {
        "bootstrap_diagnostic_applicable": "false",
        "parity_scope_status": "not_in_bootstrap_summary",
        "bootstrap_parity_status": "unavailable",
        "sector_availability": "not_in_bootstrap_summary",
        "bootstrap_edge_count": "0",
        "bootstrap_assignment_tier": "",
        "bootstrap_assignment_status": "",
        "diagnostic_nearest_only": "false",
        "diagnostic_bootstrap_root_id": "",
        "diagnostic_delta_bootstrap": "",
        "diagnostic_residual_pct": "",
        "diagnostic_rank_one_status": "",
        "diagnostic_lambda_evolution_status": "",
        "bootstrap_identity_status": "not_identified",
        "fuzzy_level_id": "",
    }
    row.update(defaults)
    if summary is None:
        return
    row["bootstrap_diagnostic_applicable"] = "true"
    row["fuzzy_level_id"] = summary.get("fuzzy_level_id", "")
    row["parity_scope_status"] = summary.get("parity_scope_status", "")
    row["sector_availability"] = summary.get("sector_availability", "")
    row["bootstrap_assignment_tier"] = summary.get("diagnostic_assignment_tier", "")
    row["diagnostic_nearest_only"] = "true" if summary.get("diagnostic_assignment_tier") == "multi_root_unassigned" else "false"
    row["diagnostic_bootstrap_root_id"] = summary.get("diagnostic_bootstrap_root_id", "")
    row["diagnostic_delta_bootstrap"] = summary.get("diagnostic_delta_bootstrap", "")
    row["diagnostic_residual_pct"] = summary.get("diagnostic_residual_pct", "")
    row["diagnostic_rank_one_status"] = summary.get("diagnostic_rank_one_status", "")
    row["diagnostic_lambda_evolution_status"] = summary.get("diagnostic_lambda_evolution_status", "")
    # Bootstrap spacetime parity is not supplied by the crossing-channel suffix.
    row["bootstrap_parity_status"] = "unavailable"


def classify(row: dict[str, Any], novelty: dict[str, str] | None) -> None:
    historical = row["paper_classification"]
    k_state = row.get("k_raw_dqcp_k_evidence_classification", "")
    row["evidence_conflict_status"] = "none"
    row["finite_n_caveat"] = "finite_N_identification_not_continuum_CFT_identity"
    if is_anchor(row):
        require(not k_state, f"anchor has K row {row['record_id']}")
        row["identification_code"] = historical
        row["identification_basis"] = "protected_identity_anchor" if historical == "I" else "protected_current_anchor"
        row["classification_rule_id"] = "6.1"
    elif k_state:
        if historical == "I":
            raise ContractError(f"non-anchor historical I with K row {row['record_id']}")
        if k_state == "K_primary_subspace_supported":
            if historical == "P":
                code = "P"
                basis = "K_confirmed_legacy_P"
            elif historical in {"D", "U"}:
                code = "P_K"
                basis = "K_primary_subspace_supported"
            else:
                raise ContractError(f"unexpected historical class {historical} for K-primary {row['record_id']}")
        elif k_state == "K_descendant_dominated":
            code, basis = "D", "K_descendant_dominated"
            if historical == "P":
                row["evidence_conflict_status"] = "historical_P_vs_K_descendant_dominated"
        elif k_state in {"K_mixed_or_threshold_indeterminate", "K_cutoff_sensitive_indeterminate"}:
            code, basis = "?", k_state
        else:
            raise ContractError(f"unknown K evidence state {k_state!r} for {row['record_id']}")
        row["identification_code"] = code
        row["identification_basis"] = basis
        row["classification_rule_id"] = "6.2"
    elif novelty is not None:
        compatible = (
            novelty.get("novelty_status") == "legacy_primary_confirmed_not_new"
            and novelty.get("legacy_label") == "P"
            and novelty.get("so5_rep") == row["so5_rep_raw"]
            and novelty.get("spin") == row["spin"]
            and novelty.get("parity") == row["parity"]
        )
        require(compatible, f"incompatible novelty join {row['record_id']}")
        require(historical == "P", f"novelty illegally promotes non-P {row['record_id']}")
        row["identification_code"] = "P"
        row["identification_basis"] = "novelty_confirmed_legacy_P"
        row["classification_rule_id"] = "6.3"
    else:
        fallback = {"P": "P_old", "D": "D_old", "U": "U"}
        require(historical in fallback, f"unresolved historical label {historical} on {row['record_id']}")
        row["identification_code"] = fallback[historical]
        row["identification_basis"] = "historical_ordinal_transfer_untested"
        row["classification_rule_id"] = "6.4"
    row["render_label"] = LABELS[row["identification_code"]]
    row["changed_from_paper_label"] = "true" if row["identification_code"] not in {historical, "P_old", "D_old", "U"} else "false"


def build_groups(rows: list[dict[str, Any]]) -> None:
    """Assign only explicitly evidenced family bands; every other row is singleton."""
    by_family_rep: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)
    for row in rows:
        if nonblank(row["family_id"]):
            by_family_rep[(row["family_id"], row["so5_rep_canonical"])].append(row)
    group_index = 0
    used: set[str] = set()
    for (family, rep), members in by_family_rep.items():
        roots = [r for r in members if r["identification_code"] in {"I", "P", "P_old"}]
        candidates = [r for r in members if r["identification_code"] in {"D", "D_old"}]
        if len(roots) != 1 or not candidates:
            continue
        root = roots[0]
        valid_members = [
            r
            for r in candidates
            if r["parent_track_id"] == root["cross_n_track_id"]
            and nonblank(r["parent_operator"])
            and nonblank(r["descendant_level"])
        ]
        # A band only exists when every possible D/D_old member in this exact
        # family/representation has the explicit parent mapping.
        if len(valid_members) != len(candidates):
            continue
        group_index += 1
        group_id = f"family_band_{group_index:03d}"
        status = "current_parent_explicit" if root["identification_code"] in {"I", "P"} else "legacy_parent_provisional"
        for position, member in enumerate([root] + sorted(valid_members, key=lambda r: (as_int(r["descendant_level"]), as_int(r["spin"]), parity_rank(r["parity"]), as_float(r["delta"]), r["record_id"]))):
            member["display_group_id"] = group_id
            member["display_group_status"] = status
            member["tower_root_record_id"] = root["record_id"]
            member["tower_assignment_status"] = status
            member["tower_unresolved"] = "false"
            member["display_group_anchor_delta"] = root["delta"]
            member["display_member_order"] = str(position)
            used.add(member["record_id"])
    for row in rows:
        if row["record_id"] not in used:
            group_index += 1
            row["display_group_id"] = f"singleton_{group_index:03d}"
            row["display_group_status"] = "singleton_unresolved"
            row["tower_root_record_id"] = ""
            row["tower_assignment_status"] = "unresolved"
            row["tower_unresolved"] = "true"
            row["display_group_anchor_delta"] = row["delta"]
            row["display_member_order"] = "0"


def sort_and_separate(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    groups: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in rows:
        groups[row["display_group_id"]].append(row)
    ordered_groups = sorted(
        groups.values(),
        key=lambda g: (
            ordered_rep_key(g[0]["so5_rep_canonical"]),
            as_float(g[0]["display_group_anchor_delta"]),
            g[0]["tower_root_record_id"] or min(r["record_id"] for r in g),
        ),
    )
    ordered: list[dict[str, Any]] = []
    for group in ordered_groups:
        group.sort(key=lambda r: (as_int(r["display_member_order"]), as_float(r["delta"]), r["record_id"]))
        ordered.extend(group)
    for row in ordered:
        row["display_rep_order"] = str(ordered_rep_key(row["so5_rep_canonical"])[0])
        row["separator_after"] = "none"
    for idx, row in enumerate(ordered):
        is_end = idx == len(ordered) - 1 or ordered[idx + 1]["so5_rep_canonical"] != row["so5_rep_canonical"]
        group_end = idx == len(ordered) - 1 or ordered[idx + 1]["display_group_id"] != row["display_group_id"]
        if is_end:
            row["separator_after"] = "representation_rule"
        elif group_end and row["display_group_status"] == "current_parent_explicit":
            row["separator_after"] = "current_family_rule"
        elif group_end and row["display_group_status"] == "legacy_parent_provisional":
            row["separator_after"] = "provisional_family_rule"
    return ordered


def styled_rep(rep: str) -> str:
    return r"$\mathbf{35}^{\prime}$" if rep == "35prime" else rf"$\mathbf{{{rep}}}$"


def draw_table(rows: list[dict[str, Any]], out: Path) -> None:
    """A single four-column poster, inspired by the paper's compact appendix table."""
    columns = 4
    per_column = math.ceil(len(rows) / columns)
    width_mm, height_mm = 208.0, 330.0
    mpl.rcParams.update({
        "font.family": "STIXGeneral", "mathtext.fontset": "stix",
        "svg.fonttype": "none", "svg.hashsalt": CONTRACT_ID,
        "pdf.fonttype": 42, "ps.fonttype": 42,
    })
    fig = plt.figure(figsize=(width_mm / MM_PER_INCH, height_mm / MM_PER_INCH), constrained_layout=False)
    fig.patch.set_facecolor("white")
    top, bottom, left, right = 0.94, 0.085, 0.028, 0.028
    col_gap = 0.014
    # Available width is 1-left-right.
    col_width = ((1 - left - right) - (columns - 1) * col_gap) / columns
    label_x = (0.035, 0.20, 0.37, 0.57, 0.81)
    heads = ("ID", r"$\ell$", "parity", "SO(5)", r"$\Delta$")
    for col in range(columns):
        subset = rows[col * per_column : (col + 1) * per_column]
        ax = fig.add_axes([left + col * (col_width + col_gap), bottom, col_width, top - bottom])
        ax.set_axis_off()
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.text(0.01, 1.012, "class", ha="left", va="bottom", fontsize=8.1, fontweight="bold")
        for x, head in zip(label_x[1:], heads[1:], strict=True):
            ax.text(x, 1.012, head, ha="center", va="bottom", fontsize=8.1, fontweight="bold")
        ax.plot([0, 1], [1.005, 1.005], color="black", linewidth=0.62, clip_on=False)
        # Keep a common baseline grid across all four newspaper columns.  The
        # final column is shorter, but its rows must not be vertically stretched
        # relative to the other three columns.
        step = 0.965 / per_column
        for row_index, row in enumerate(subset):
            y = 0.985 - (row_index + 0.5) * step
            label = row["render_label"]
            weight = "bold" if label in {"I", "P", "P*"} else "normal"
            color = "#7D2E2E" if label == "?" else "black"
            ax.text(label_x[0], y, label, ha="left", va="center", fontsize=7.2, fontweight=weight, color=color)
            ax.text(label_x[1], y, row["spin"], ha="center", va="center", fontsize=7.2)
            ax.text(label_x[2], y, row["parity"], ha="center", va="center", fontsize=7.2, fontweight="bold")
            ax.text(label_x[3], y, styled_rep(row["so5_rep_canonical"]), ha="center", va="center", fontsize=7.2)
            ax.text(label_x[4], y, f"{as_float(row['delta']):.3f}", ha="center", va="center", fontsize=7.2)
            if row["separator_after"] == "representation_rule":
                ax.plot([0, 1], [y - step / 2, y - step / 2], color="black", linewidth=0.62)
            elif row["separator_after"] == "current_family_rule":
                ax.plot([0.20, 0.98], [y - step / 2, y - step / 2], color="black", linewidth=0.38)
            elif row["separator_after"] == "provisional_family_rule":
                ax.plot([0.20, 0.98], [y - step / 2, y - step / 2], color="#6A6A6A", linewidth=0.34, linestyle=(0, (2, 1.5)))
    fig.text(left, 0.973, r"Finite-size SO(5) spectrum at $N_{\rm orb}=8$: paper-style identification table", fontsize=11.0, fontweight="bold", ha="left")
    legend = [
        Line2D([], [], color="none", label=r"I identity; P protected/explicitly confirmed; P* finite-$N$ K-primary-subspace candidate"),
        Line2D([], [], color="none", label=r"D K-descendant-dominated; ? indeterminate; P_old/D_old historical transferred labels"),
        Line2D([], [], color="none", label=r"solid short rule: explicit current family; dashed: legacy provisional family; full: representation boundary"),
    ]
    fig.legend(handles=legend, loc="lower left", bbox_to_anchor=(left, 0.014), frameon=False, fontsize=7.0, handlelength=0, handletextpad=0, borderaxespad=0)
    fixed_date = datetime(2026, 9, 2, tzinfo=timezone.utc)
    fig.savefig(out.with_suffix(".svg"), bbox_inches="tight", metadata={"Date": BUILD_DATE})
    fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight", metadata={"CreationDate": fixed_date, "ModDate": fixed_date})
    fig.savefig(out.with_suffix(".png"), dpi=EXPORT_DPI, bbox_inches="tight")
    fig.savefig(out.with_suffix(".tiff"), dpi=EXPORT_DPI, bbox_inches="tight")
    plt.close(fig)


def build() -> dict[str, Any]:
    OUT.mkdir(parents=True, exist_ok=True)
    files = {"atlas": ATLAS, "k": K_TABLE, "novelty": NOVELTY, "bootstrap": BOOTSTRAP, "bootstrap_edges": BOOTSTRAP_EDGES}
    hashes = {name: sha256(path) for name, path in files.items()}
    for name, expected in INPUT_HASHES.items():
        require(hashes[name] == expected, f"source hash mismatch for {name}: {hashes[name]}")
    atlas_rows, atlas_fields = read_csv(ATLAS)
    k_rows, k_fields = read_csv(K_TABLE)
    novelty_rows, novelty_fields = read_csv(NOVELTY)
    bootstrap_rows, bootstrap_fields = read_csv(BOOTSTRAP)
    edge_rows, edge_fields = read_csv(BOOTSTRAP_EDGES)
    require(len(atlas_rows) == 641, f"atlas rows {len(atlas_rows)} != 641")
    atlas_map = unique_map(atlas_rows, ("norb", "record_id"), "atlas")
    n8_atlas = [row for row in atlas_rows if row["norb"] == "8"]
    require(len(n8_atlas) == 180, f"N8 atlas rows {len(n8_atlas)} != 180")
    require(Counter(r["paper_classification"] for r in n8_atlas) == Counter({"I": 1, "P": 22, "D": 55, "U": 102}), "N8 historical census mismatch")
    k_map = unique_map(k_rows, ("norb", "record_id"), "K")
    n8_k = [row for row in k_rows if row["norb"] == "8"]
    require(len(k_rows) == 171 and len(n8_k) == 52, "K inventory census mismatch")
    novelty_n8 = [row for row in novelty_rows if row["norb"] == "8"]
    novelty_map = unique_map([r for r in novelty_rows if nonblank(r.get("legacy_atlas_record"))], ("norb", "legacy_atlas_record"), "novelty")
    require({r["legacy_atlas_record"] for r in novelty_n8} == {"n8_level_0056", "n8_level_0057"}, "N8 novelty keys mismatch")
    bootstrap_map = unique_map(bootstrap_rows, ("norb", "record_id"), "bootstrap")
    levels: list[dict[str, Any]] = []
    for atlas in n8_atlas:
        row: dict[str, Any] = dict(atlas)
        row["contract_id"] = CONTRACT_ID
        row["contract_version"] = "1.0.0"
        row["atlas_snapshot_id"] = "809435FEAD6533F72248E98CE9A5C0B482D4B5FB48D9F9A232EFD115F2339F24"
        row["k_snapshot_id"] = INPUT_HASHES["k"]
        row["novelty_snapshot_id"] = INPUT_HASHES["novelty"]
        row["bootstrap_snapshot_id"] = INPUT_HASHES["bootstrap"]
        row["level_id"] = f"N8::{atlas['record_id']}"
        row["delta_text"] = atlas["delta"]
        row["energy_text"] = atlas["energy"]
        row["so5_rep_raw"] = atlas["so5_rep"]
        row["so5_rep_canonical"] = canonical_rep(atlas["so5_rep"])
        row["atlas_note"] = atlas["note"]
        row["machine_inventory_included"] = "true"
        included = as_int(atlas["spin"]) <= 3 and as_float(atlas["delta"]) < 5.5
        row["paper_view_included"] = "true" if included else "false"
        if included:
            row["paper_view_exclusion_reason"] = ""
        elif as_int(atlas["spin"]) > 3 and as_float(atlas["delta"]) >= 5.5:
            row["paper_view_exclusion_reason"] = "spin_above_3_and_delta_not_below_5p5"
        elif as_int(atlas["spin"]) > 3:
            row["paper_view_exclusion_reason"] = "spin_above_3"
        else:
            row["paper_view_exclusion_reason"] = "delta_not_below_5p5"
        k = k_map.get(("8", atlas["record_id"]))
        row["k_join_status"] = "joined_exact" if k else "not_evaluated"
        if k:
            for field, expected_value in (("so5_rep", atlas["so5_rep"]), ("spin", atlas["spin"]), ("parity", atlas["parity"]), ("paper_classification", atlas["paper_classification"])):
                require(k[field] == expected_value, f"K {field} mismatch {atlas['record_id']}")
            require(abs(as_float(k["delta"]) - as_float(atlas["delta"])) <= 5e-12, f"K delta mismatch {atlas['record_id']}")
            add_prefixed(row, "k_raw_", k, k_fields)
        else:
            for field in k_fields:
                row[f"k_raw_{field}"] = ""
        nov = novelty_map.get(("8", atlas["record_id"]))
        row["novelty_join_status"] = "joined_exact" if nov else "not_evaluated"
        if nov:
            add_prefixed(row, "novelty_", nov, novelty_fields)
        else:
            for field in novelty_fields:
                row[f"novelty_{field}"] = ""
        classify(row, nov)
        attach_bootstrap(row, bootstrap_map.get(("8", atlas["record_id"])))
        row["validation_status"] = "passed"
        levels.append(row)
    # Join/output only exact N8 edges.  Retain each root edge, without an energy rematch.
    n8_fuzzy_ids = {r["fuzzy_level_id"] for r in levels if r["fuzzy_level_id"]}
    n8_edges = [r for r in edge_rows if r["fuzzy_level_id"] in n8_fuzzy_ids]
    edge_counts = Counter(r["fuzzy_level_id"] for r in n8_edges)
    for row in levels:
        if row["fuzzy_level_id"]:
            row["bootstrap_edge_count"] = str(edge_counts[row["fuzzy_level_id"]])
    build_groups(levels)
    levels = sort_and_separate(levels)
    # The paper view is a filtered rendering scope.  Use independent row
    # dictionaries and recompute separator tokens after filtering so that the
    # final displayed row of every representation receives the mandatory heavy
    # rule.  Reusing the all-180 tokens would leave most representation changes
    # unmarked whenever the true inventory endpoint is outside the paper window.
    paper = [dict(row) for row in levels if row["paper_view_included"] == "true" and row["identification_code"] != "!"]
    paper = sort_and_separate(paper)
    require(len(paper) == 97, f"paper view count {len(paper)} != 97")
    require(Counter(r["paper_classification"] for r in paper) == Counter({"I": 1, "P": 22, "D": 55, "U": 19}), "paper historical census mismatch")
    expected = Counter({"I": 1, "P": 4, "P_K": 15, "D": 30, "?": 7, "P_old": 17, "D_old": 23, "U": 83})
    require(Counter(r["identification_code"] for r in levels) == expected, "all-inventory identification census mismatch")
    require(Counter(r["identification_code"] for r in paper) == Counter({k: v for k, v in expected.items() if k != "U"}), "paper identification census mismatch")
    require(Counter(r["paper_view_exclusion_reason"] for r in levels if r["paper_view_included"] == "false") == Counter({"spin_above_3": 44, "delta_not_below_5p5": 22, "spin_above_3_and_delta_not_below_5p5": 17}), "exclusion census mismatch")
    anchors = [r["record_id"] for r in levels if is_anchor(r)]
    require(set(anchors) == {"n8_level_0001", "n8_level_0005", "n8_level_0012"}, f"anchors mismatch {anchors}")
    pks = [r for r in levels if r["identification_code"] == "P_K"]
    require(len(pks) == 15 and all(r["k_raw_dqcp_k_evidence_classification"] == "K_primary_subspace_supported" and r["fuzzy_level_id"] for r in pks), "P_K bootstrap/K gate failed")
    require(len([r for r in bootstrap_rows if r["norb"] == "8"]) == 15, "N8 bootstrap summary count mismatch")
    require(len(n8_edges) == 12, f"N8 edge count {len(n8_edges)} != 12")
    # Stable schema puts contract and required fields first, then raw source/K/novelty columns.
    leading = [
        "contract_id", "contract_version", "atlas_snapshot_id", "k_snapshot_id", "novelty_snapshot_id", "bootstrap_snapshot_id", "validation_status",
        "level_id", "norb", "record_id", "dataset_scope", "source_file", "source_row", "exact_symmetry_sector", "normalization",
        "delta_text", "delta", "energy_text", "energy", "spin", "parity", "so5_rep_raw", "so5_rep_canonical", "c2",
        "paper_classification", "operator_name", "family_id", "parent_track_id", "parent_operator", "descendant_level", "descendant_gap", "conformal_residual", "table_vi_row", "classification_layer", "classification_confidence", "dqcp_k_status", "channel_ordinal", "cross_n_track_id", "cross_n_max_step", "atlas_note", "note",
        "machine_inventory_included", "paper_view_included", "paper_view_exclusion_reason", "k_join_status", "novelty_join_status",
        "identification_code", "render_label", "identification_basis", "evidence_conflict_status", "changed_from_paper_label", "finite_n_caveat", "classification_rule_id",
        "display_rep_order", "display_group_id", "display_group_status", "tower_root_record_id", "tower_assignment_status", "tower_unresolved", "display_group_anchor_delta", "display_member_order", "separator_after",
        "bootstrap_diagnostic_applicable", "parity_scope_status", "bootstrap_parity_status", "sector_availability", "bootstrap_edge_count", "bootstrap_assignment_tier", "bootstrap_assignment_status", "diagnostic_nearest_only", "diagnostic_bootstrap_root_id", "diagnostic_delta_bootstrap", "diagnostic_residual_pct", "diagnostic_rank_one_status", "diagnostic_lambda_evolution_status", "bootstrap_identity_status", "fuzzy_level_id",
    ]
    remaining = [key for key in levels[0] if key not in leading]
    fieldnames = leading + remaining
    write_csv(OUT / "paper_style_spectrum_levels_n8.csv", levels, fieldnames)
    write_csv(OUT / "paper_style_spectrum_paper_view_n8.csv", paper, fieldnames)
    write_csv(OUT / "paper_style_spectrum_bootstrap_edges_n8.csv", n8_edges, edge_fields)
    draw_table(paper, OUT / "paper_style_spectrum_identification_n8")
    markdown = [
        "# N=8 finite-size SO(5) spectrum identification (paper view)", "",
        "`P*` = finite-size K-primary-subspace-supported candidate (not a confirmed continuum CFT primary); `P_old`/`D_old` = untested historical transfer; `?` = indeterminate. `D` is K-descendant-dominated and does not by itself identify a parent tower.", "",
        "| class | spin | parity | SO(5) | Delta | record | grouping |", "|---|---:|:---:|---:|---:|---|---|",
    ]
    for row in paper:
        markdown.append(f"| {row['render_label']} | {row['spin']} | {row['parity']} | {row['so5_rep_canonical']} | {as_float(row['delta']):.6f} | {row['record_id']} | {row['display_group_status']} |")
    (OUT / "paper_style_spectrum_identification_n8.md").write_text("\n".join(markdown) + "\n", encoding="utf-8")
    caption = """# Caption / 图注

中文：N_orb=8 的有限尺寸 SO(5) 能谱识别表，选取 spin <= 3 且 Delta < 5.5 的 97 个能级。P* 表示 K-primary 子空间支持的有限尺寸 primary 候选，而非已确认的无限体积极限 CFT primary；P_old/D_old 为未重新测试的历史序号转移标签；? 为混合或阈值不确定。D 表示 K-descendant-dominated，不能单独确定其母塔。短实线仅来自显式的当前 family/parent 映射，短虚线仅来自历史 provisional family，整行线为表示边界；没有任何分组、分隔线或标签由能量接近或 bootstrap 邻近性产生。

English: Finite-size SO(5) spectrum-identification table at N_orb=8, restricted to the 97 levels with spin <= 3 and Delta < 5.5. P* denotes a finite-N K-primary-subspace-supported candidate, not a confirmed infinite-volume CFT primary. P_old/D_old are untested historical ordinal-transfer labels and ? is indeterminate. D is K-descendant-dominated and does not by itself identify a parent tower. Solid short rules use only explicit current family/parent mappings; dashed short rules are legacy provisional families; full rules are representation boundaries. Neither energy proximity nor bootstrap proximity creates a label, group, or separator.
"""
    (OUT / "paper_style_spectrum_identification_caption.md").write_text(caption, encoding="utf-8")
    qa = """# Render QA

- Scope: exactly 97 N=8 rows, with spin <= 3 and full-precision Delta < 5.5.
- Layout: a single four-column appendix poster; no page-driven separator is inserted.
- Semantic QA: full rules are representation boundaries; solid/dashed short rules are generated only from explicit current/legacy parent-family fields. No Delta gap, nearest root, or bootstrap residual is used for an identification, family, or rule.
- Type QA: SVG is emitted with `svg.fonttype=none` so ordinary text remains editable; PDF uses TrueType font type 42; PNG and TIFF are exported at 600 dpi.
- Count QA: all inventory=180; paper view=97; K-supported candidates P*=15; K-descendant-dominated D=30; indeterminate ?=7; exact retained bootstrap edges=12.
"""
    (OUT / "paper_style_spectrum_identification_qa.md").write_text(qa, encoding="utf-8")
    validation = {
        "contract_id": CONTRACT_ID, "status": "passed", "source_hashes": hashes,
        "counts": {"inventory": len(levels), "paper_view": len(paper), "bootstrap_edges": len(n8_edges), "anchors": anchors,
                   "identification_all": dict(Counter(r["identification_code"] for r in levels)), "identification_paper": dict(Counter(r["identification_code"] for r in paper))},
        "rendering": {"engine": "Python/matplotlib", "dpi": EXPORT_DPI, "svg_text": "editable", "pdf_fonttype": 42},
    }
    (OUT / "validation_report.json").write_text(json.dumps(validation, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    manifest = {"contract_id": CONTRACT_ID, "build_date": BUILD_DATE, "inputs": {name: str(path) for name, path in files.items()}, "source_hashes": hashes,
                "outputs": sorted({p.name for p in OUT.iterdir() if p.is_file()} | {"source_manifest.json"})}
    (OUT / "source_manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return validation


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--no-render", action="store_true", help="reserved for API compatibility; rendering remains a contract deliverable")
    parser.parse_args()
    report = build()
    print(json.dumps(report["counts"], sort_keys=True))


if __name__ == "__main__":
    main()
