#!/usr/bin/env python3
"""Build a bootstrap-blind DQCP generalized-KK plan from spectrum tables.

"Full comparable spectrum" means every distinct saved level with Delta <= 5.5,
exact SO(5) representation, either particle-hole parity, and source spin 0..4.
Spin-4 sources require spin-3 and spin-5 targets.  Spin>4 saved rows remain in
the disposition ledger but are not production work.  Bootstrap comparison is
a later, independent P=+ filter and never drives this production plan.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
from collections import defaultdict
from pathlib import Path

MODEL_ID = "so5_dqcp_sp4_half_filled"
SCHEMA = "dqcp-full-spectrum-kk-plan/v1"
DISCRETE = ("particle_hole", "cartan_x1", "cartan_x2", "exchange_x", "rotation_y")
CASIMIR_REP = {0: "1", 2: "5", 3: "10", 5: "14", 6: "35", 8: "35prime",
               9: "30", 10: "81", 14: "55", 20: "91"}
ZERO_MIDDLES = ((1, 1, 1), (1, 1, -1), (1, -1, 0), (-1, -1, 1), (-1, -1, -1))


def canonical_sector_pairs() -> list[tuple[tuple[int, int, int, int], int, int]]:
    result = []
    index = 1
    for particle_hole in (1, -1):
        for middle in ZERO_MIDDLES:
            result.append(((particle_hole, *middle), index, index + 1))
            index += 2
    return result


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        raise ValueError(f"empty CSV: {path}")
    return rows


def write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows or path.exists():
        raise ValueError(f"empty rows or existing output: {path}")
    with path.open("x", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def pick(row: dict[str, str], *names: str) -> str:
    for name in names:
        if name in row and row[name] != "":
            return row[name]
    raise ValueError(f"missing required alternative columns {names}")


def normalized(row: dict[str, str], expected_nm: int, *, require_exact_rep: bool = True) -> dict[str, object]:
    nm = int(row.get("nm", row.get("norb", expected_nm)))
    if nm != expected_nm:
        raise ValueError(f"mixed N input: {nm} versus {expected_nm}")
    model = row.get("model_id", MODEL_ID)
    if model != MODEL_ID:
        raise ValueError(f"forbidden non-DQCP model: {model}")
    spin = int(pick(row, "ell", "spin"))
    delta = float(pick(row, "delta"))
    energy = float(row.get("energy", "nan"))
    rep = pick(row, "so5_rep")
    c2 = float(pick(row, "c2"))
    exact_rep = not rep.startswith("C2=") and rep.lower() not in {"nan", "unknown"}
    if rep.startswith("C2="):
        rounded = round(c2)
        if rounded in CASIMIR_REP and abs(c2 - rounded) < 8e-4:
            rep = CASIMIR_REP[rounded]
            exact_rep = True
        elif require_exact_rep:
            raise ValueError(f"unresolved SO(5) Casimir label: {rep}")
    if (not rep or rep.lower() in {"nan", "unknown"}) and require_exact_rep:
        raise ValueError("every scheduled row requires an exact SO(5) representation")
    labels = tuple(int(pick(row, name)) for name in DISCRETE)
    parity = row.get("parity", "+" if labels[0] == 1 else "-")
    if parity not in {"+", "-"} or labels[0] != (1 if parity == "+" else -1):
        raise ValueError("particle-hole/parity mismatch")
    prior = row.get("paper_classification", row.get("classification", row.get("kk_status", "unlabeled")))
    raw_id = row.get("raw_key", row.get("record_id", row.get("rank", row.get("state_index", ""))))
    return {
        "nm": nm, "model_id": model, "delta": delta, "energy": energy,
        "spin": spin, "so5_rep": rep, "parity": parity, "c2": c2,
        "l2": float(pick(row, "l2")),
        "labels": labels, "basis_dimension": int(pick(row, "basis_dimension")),
        "prior_label": prior or "unlabeled", "raw_id": raw_id,
        "exact_rep": exact_rep,
    }


def cluster_levels(rows: list[dict[str, object]], energy_tolerance: float,
                   quantum_tolerance: float) -> list[list[dict[str, object]]]:
    """Collapse symmetry copies with the validated lossless-spectrum rule."""
    clusters: list[list[dict[str, object]]] = []
    for row in sorted(rows, key=lambda value: (float(value["energy"]), str(value["raw_id"]))):
        match = next((cluster for cluster in reversed(clusters)
                      if str(cluster[0]["parity"]) == str(row["parity"])
                      and abs(float(cluster[0]["energy"]) - float(row["energy"])) < energy_tolerance
                      and abs(float(cluster[0]["l2"]) - float(row["l2"])) < quantum_tolerance
                      and abs(float(cluster[0]["c2"]) - float(row["c2"])) < quantum_tolerance), None)
        if match is None:
            clusters.append([row])
        else:
            first = match[0]
            if first["so5_rep"] != row["so5_rep"] or first["spin"] != row["spin"]:
                raise ValueError("deduplication quantum labels disagree")
            match.append(row)
    return clusters


def cache_labels(path: Path | None) -> set[tuple[int, int, int, int, int]]:
    if path is None:
        return set()
    result: set[tuple[int, int, int, int, int]] = set()
    for row in read_csv(path):
        if row.get("schema_version") != "1" or row.get("model_id") != MODEL_ID:
            raise ValueError("cache index identity mismatch")
        if row.get("validated") and row["validated"].lower() != "true":
            raise ValueError("cache index contains an unvalidated record")
        if int(row.get("state_count", 0)) >= 72:
            result.add(tuple(int(row[name]) for name in DISCRETE))
    return result


def sector_raw_key(row: dict[str, str], nm: int) -> str:
    for name in ("raw_key", "record_id"):
        if row.get(name):
            return row[name]
    if row.get("sector_index") and row.get("state_index"):
        return f"nm{nm}_s{int(row['sector_index']):02d}_k{int(row['state_index']):04d}"
    if row.get("rank"):
        rank = str(row["rank"])
        if not rank.replace("_", "").replace("-", "").replace(".", "").isalnum():
            raise ValueError("sector-state rank is not a stable simple identifier")
        return f"nm{nm}_sector_rank_{rank}"
    raise ValueError("sector-state row lacks a stable raw membership key")


def make_plan(nm: int, normalized_path: Path, sector_path: Path, output: Path,
              cache_index: Path | None, delta_max: float, match_tolerance: float,
              quantum_tolerance: float, existing_classified: Path | None = None) -> dict[str, int]:
    if output.exists():
        raise ValueError(f"refuse existing output directory: {output}")
    all_rows = []
    for row in read_csv(normalized_path):
        delta = float(pick(row, "delta"))
        all_rows.append(normalized(row, nm, require_exact_rep=delta <= delta_max))
    raw_ids = [str(row["raw_id"]) for row in all_rows]
    if not all(raw_ids) or len(set(raw_ids)) != len(raw_ids):
        raise ValueError("raw_key/rank membership identifiers must be nonempty and unique")
    sector_rows = []
    for raw in read_csv(sector_path):
        item = normalized(raw, nm, require_exact_rep=False)
        item["raw_id"] = sector_raw_key(raw, nm)
        sector_rows.append(item)
    sector_raw_ids = [str(row["raw_id"]) for row in sector_rows]
    if len(sector_raw_ids) != len(set(sector_raw_ids)):
        raise ValueError("sector-state raw membership keys are not unique")
    saved = [row for row in all_rows if float(row["delta"]) <= delta_max]
    outside = [row for row in all_rows if float(row["delta"]) > delta_max]
    clusters = cluster_levels(saved, match_tolerance, quantum_tolerance)
    outside_clusters = cluster_levels(outside, match_tolerance, quantum_tolerance)
    available: dict[tuple[int, int, int, int, int], int] = {}
    for row in sector_rows:
        labels = tuple(row["labels"])
        available[labels] = max(available.get(labels, 0), int(row["basis_dimension"]))
    cached = cache_labels(cache_index)
    existing: dict[tuple[str, int, str], str] = {}
    if existing_classified is not None:
        for row in read_csv(existing_classified):
            if int(pick(row, "norb", "nm")) != nm:
                continue
            key = (pick(row, "so5_rep"), int(pick(row, "spin", "ell")), pick(row, "parity"))
            channel = pick(row, "dqcp_k_channel_id", "channel_id")
            if "channel_id" in row:
                if row.get("model_id") != MODEL_ID or row.get("nm") != str(nm):
                    raise ValueError("existing channel diagnostics model/N mismatch")
                if row.get("status") != "dqcp_k_queue_channel_computed":
                    raise ValueError("existing channel diagnostics status is not accepted")
                if row.get("cutoff_closed", "").lower() != "true":
                    raise ValueError("existing channel diagnostics cutoff is open")
            elif (not row.get("dqcp_k_evidence_classification", "").startswith("K_")
                  or float(row.get("source_queue_closure_margin", "nan")) <= 0
                  or float(row.get("target_queue_closure_margin", "nan")) <= 0):
                raise ValueError("existing classified row lacks validated closed-channel evidence")
            if key in existing and existing[key] != channel:
                raise ValueError(f"existing classified channel collision: {key}")
            existing[key] = channel

    planned: list[dict[str, object]] = []
    ledger: list[dict[str, object]] = []
    membership: list[dict[str, object]] = []
    copies_by_target: dict[str, list[dict[str, object]]] = {}
    assigned_sector_raw_keys: set[str] = set()
    def record_membership(cluster: list[dict[str, object]], multiplet_id: str, disposition: str) -> None:
        anchor = cluster[0]
        copies = [row for row in sector_rows
                  if row["parity"] == anchor["parity"] and row["so5_rep"] == anchor["so5_rep"]
                  and row["spin"] == anchor["spin"]
                  and abs(float(row["energy"]) - float(anchor["energy"])) < match_tolerance
                  and abs(float(row["l2"]) - float(anchor["l2"])) < quantum_tolerance
                  and abs(float(row["c2"]) - float(anchor["c2"])) < quantum_tolerance]
        if float(anchor["delta"]) <= delta_max and int(anchor["spin"]) <= 4 and not copies:
            raise ValueError(f"saved physical multiplet {multiplet_id} has no raw sector membership")
        copies = copies or cluster
        copies_by_target[multiplet_id] = copies
        energy_spread = max(float(row["energy"]) for row in copies) - min(float(row["energy"]) for row in copies)
        l2_spread = max(float(row["l2"]) for row in copies) - min(float(row["l2"]) for row in copies)
        c2_spread = max(float(row["c2"]) for row in copies) - min(float(row["c2"]) for row in copies)
        if not (energy_spread < match_tolerance + 1e-18
                and l2_spread < quantum_tolerance + 1e-18
                and c2_spread < quantum_tolerance + 1e-18):
            raise ValueError("physical multiplet spread gate failed")
        for row in copies:
            raw_key = str(row["raw_id"])
            if raw_key in assigned_sector_raw_keys:
                raise ValueError(f"raw sector member assigned to multiple physical multiplets: {raw_key}")
            assigned_sector_raw_keys.add(raw_key)
            membership.append({
                "schema_version": SCHEMA, "model_id": MODEL_ID, "nm": nm,
                "raw_key": raw_key, "physical_multiplet_id": multiplet_id,
                "energy": f"{float(row['energy']):.17g}", "delta": f"{float(row['delta']):.17g}",
                "l2": f"{float(row['l2']):.17g}", "c2": f"{float(row['c2']):.17g}",
                "so5_rep": row["so5_rep"], "spin": row["spin"], "parity": row["parity"],
                **{name: row["labels"][i] for i, name in enumerate(DISCRETE)},
                "basis_dimension": row["basis_dimension"],
                "energy_spread": f"{energy_spread:.17g}", "l2_spread": f"{l2_spread:.17g}",
                "c2_spread": f"{c2_spread:.17g}", "disposition": disposition,
            })
    for ordinal, cluster in enumerate(outside_clusters, 1):
        first = cluster[0]
        outside_id = f"n{nm}_outside_{ordinal:04d}"
        record_membership(cluster, outside_id, "out_of_saved_window_Delta_gt_5p5")
        ledger.append({
            "schema_version": SCHEMA, "model_id": MODEL_ID, "nm": nm,
            "target_id": outside_id,
            "delta": f"{sum(float(row['delta']) for row in cluster) / len(cluster):.17g}",
            "so5_rep": first["so5_rep"], "spin": first["spin"], "parity": first["parity"],
            "prior_labels": ";".join(sorted({str(row["prior_label"]) for row in cluster})),
            "kk_action": "retain_no_KK", "kk_status": "out_of_saved_window_Delta_gt_5p5",
            "channel_id": "", "shard_id": "", "raw_ids": ";".join(
                sorted(str(row["raw_id"]) for row in copies_by_target[outside_id])),
        })
    assignments: list[tuple[list[dict[str, object]], tuple[int, ...] | None, str]] = []
    in_scope: dict[tuple[str, int, str], list[tuple[list[dict[str, object]], str]]] = defaultdict(list)
    for ordinal, cluster in enumerate(clusters, 1):
        first = cluster[0]
        spin = int(first["spin"])
        target_id = f"n{nm}_saved_{ordinal:04d}"
        record_membership(cluster, target_id, "saved_window_pending_KK_disposition")
        delta = sum(float(row["delta"]) for row in cluster) / len(cluster)
        if spin > 4:
            assignments.append((cluster, None, target_id))
            ledger.append({
                "schema_version": SCHEMA, "model_id": MODEL_ID, "nm": nm,
                "target_id": target_id, "delta": f"{delta:.17g}", "so5_rep": first["so5_rep"],
                "spin": spin, "parity": first["parity"], "prior_labels": ";".join(
                    sorted({str(row["prior_label"]) for row in cluster})),
                "kk_action": "retain_no_KK", "kk_status": "no_lambda19_root_spin_gt4",
                "channel_id": "", "shard_id": "", "raw_ids": ";".join(
                    sorted(str(row["raw_id"]) for row in copies_by_target[target_id])),
            })
            continue
        in_scope[(str(first["so5_rep"]), spin, str(first["parity"]))].append((cluster, target_id))

    # A channel is an exact (rep, spin, parity) block.  Every physical multiplet
    # in it must have an explicit copy in the same source sector.  Taking the
    # strict intersection avoids silently analysing only the low-energy subset
    # of a channel when a finite input table lacks a higher member.
    for channel_key, members in sorted(in_scope.items()):
        spin = channel_key[1]
        required_ry = -1 if spin % 2 else 1
        common_copies: set[tuple[int, ...]] | None = None
        for cluster, target_id in members:
            copies = set()
            for row in copies_by_target[target_id]:
                labels = tuple(row["labels"])
                partner = (*labels[:4], -labels[4])
                if labels[4] == required_ry and labels in available and partner in available:
                    copies.add(labels)
            common_copies = copies if common_copies is None else common_copies & copies
        if not common_copies:
            raise ValueError(f"channel {channel_key} has no common complete physical-multiplet sector copy")
        candidates = []
        for labels in common_copies:
            if any(sum(tuple(row["labels"]) == labels for row in copies_by_target[target_id]) != 1
                   for _, target_id in members):
                continue
            partner = (*labels[:4], -labels[4])
            cached_score = int(labels in cached) + int(partner in cached)
            candidates.append((-cached_score, available[labels] + available[partner], labels))
        if not candidates:
            raise ValueError(f"channel {channel_key} has no one-to-one common source-sector copy")
        chosen = min(candidates)[2]
        assignments.extend((cluster, chosen, target_id) for cluster, target_id in members)

    channel_targets: dict[tuple[str, int, str, tuple[int, ...]], list[tuple[list[dict[str, object]], str]]] = defaultdict(list)
    for cluster, labels, target_id in assignments:
        if labels is not None:
            first = cluster[0]
            channel_targets[(str(first["so5_rep"]), int(first["spin"]), str(first["parity"]), labels)].append((cluster, target_id))

    canonical = [(pair, plus_index, minus_index) for pair, plus_index, minus_index
                 in canonical_sector_pairs() if (*pair, 1) in available and (*pair, -1) in available]
    pair_keys = [item[0] for item in canonical]
    indices_for = {item[0]: item[1:] for item in canonical}
    shard_for = {pair: f"n{nm}_pair_{plus_index:02d}_{minus_index:02d}"
                 for pair, plus_index, minus_index in canonical}
    for index, key in enumerate(sorted(channel_targets, key=lambda item: (item[3], item[:3])), 1):
        rep, spin, parity, labels = key
        partner = (*labels[:4], -labels[4])
        members = channel_targets[key]
        explicitly_observed = sum(any(tuple(row["labels"]) == labels for row in copies_by_target[target_id])
                                  for _, target_id in members)
        c2 = sum(float(row["c2"]) for cluster, _ in members for row in cluster) / sum(
            len(cluster) for cluster, _ in members)
        channel_id = f"n{nm}_ch_{index:04d}"
        reuse_channel = existing.get((rep, spin, parity))
        execution_mode = "reuse_existing_classified" if reuse_channel else "compute_gap"
        shard_id = "" if reuse_channel else shard_for[labels[:4]]
        priors = [str(row["prior_label"]) for cluster, _ in members for row in cluster]
        planned.append({
            "schema_version": SCHEMA, "model_id": MODEL_ID, "nm": nm,
            "window_definition": "complete_saved_spectrum_Delta_le_5p5_spin0_4_both_particle_hole_parities",
            "delta_max": f"{delta_max:.17g}", "channel_id": channel_id, "shard_id": shard_id,
            "execution_mode": execution_mode, "existing_channel_id": reuse_channel or "",
            "so5_rep": rep, "spin": spin, "parity": parity, "c2": f"{c2:.17g}",
            **{name: labels[i] for i, name in enumerate(DISCRETE)},
            "target_rotation_y": partner[4], "source_basis_dimension": available[labels],
            "target_basis_dimension": available[partner], "target_level_count": len(members),
            "explicit_source_copy_count": explicitly_observed,
            "explicit_source_copy_fraction": f"{explicitly_observed / len(members):.17g}",
            "prior_P_count": sum(value == "P" for value in priors),
            "prior_D_count": sum(value == "D" for value in priors),
            "unresolved_count": sum(value not in {"P", "D"} for value in priors),
            "source_cache_available": str(labels in cached).lower(),
            "target_cache_available": str(partner in cached).lower(),
            "plan_status": "reachable", "obstruction": "none",
            "selection_basis": "input_exact_rep_spin_parity_and_discrete_sector_only_no_bootstrap_or_fit",
        })
        for cluster, target_id in members:
            first = cluster[0]
            delta = sum(float(row["delta"]) for row in cluster) / len(cluster)
            ledger.append({
                "schema_version": SCHEMA, "model_id": MODEL_ID, "nm": nm,
                "target_id": target_id, "delta": f"{delta:.17g}", "so5_rep": first["so5_rep"],
                "spin": first["spin"], "parity": first["parity"], "prior_labels": ";".join(
                    sorted({str(row["prior_label"]) for row in cluster})),
                "kk_action": "retain_prior_and_evaluate_KK",
                "kk_status": "reuse_existing_classified" if reuse_channel else "scheduled_comparable_spin0_4",
                "channel_id": channel_id,
                "shard_id": shard_id, "raw_ids": ";".join(
                    sorted(str(row["raw_id"]) for row in copies_by_target[target_id])),
            })

    unreachable = [item for item in assignments if item[1] is None
                   and int(item[0][0]["spin"]) <= 4]
    for cluster, _, target_id in unreachable:
        first = cluster[0]
        delta = sum(float(row["delta"]) for row in cluster) / len(cluster)
        ledger.append({
            "schema_version": SCHEMA, "model_id": MODEL_ID, "nm": nm,
            "target_id": target_id, "delta": f"{delta:.17g}", "so5_rep": first["so5_rep"],
            "spin": first["spin"], "parity": first["parity"], "prior_labels": ";".join(
                sorted({str(row["prior_label"]) for row in cluster})),
            "kk_action": "blocked", "kk_status": "missing_opposite_Ry_sector_pair",
            "channel_id": "", "shard_id": "", "raw_ids": ";".join(
                sorted(str(row["raw_id"]) for row in copies_by_target[target_id])),
        })
    ledger.sort(key=lambda row: (float(row["delta"]), int(row["spin"]), str(row["so5_rep"]), str(row["target_id"])))
    shards: list[dict[str, object]] = []
    for pair in pair_keys:
        shard_id = shard_for[pair]
        plus_index, minus_index = indices_for[pair]
        channels = [row for row in planned if row["shard_id"] == shard_id]
        if nm not in (9, 10) and not channels:
            continue
        plus = (*pair, 1)
        minus = (*pair, -1)
        shards.append({
            "schema_version": SCHEMA, "model_id": MODEL_ID, "nm": nm,
            "shard_index": len(shards) + 1, "shard_id": shard_id,
            **{name: pair[i] for i, name in enumerate(DISCRETE[:4])},
            "sector_index_plus": plus_index, "sector_index_minus": minus_index,
            "rotation_y_directions": "1;-1", "direction_count": 2,
            "channel_count": len(channels),
            "target_level_count": sum(int(row["target_level_count"]) for row in channels),
            "minus_basis_dimension": available[minus], "plus_basis_dimension": available[plus],
            "pair_basis_dimension_sum": available[minus] + available[plus],
            "resource_class": (
                "N10_intel_450G" if nm == 10 and plus_index in (5, 15)
                else "N10_amd_360G" if nm == 10
                else "N9_amd_320G" if nm == 9
                else {5: "N5_not_in_allowlist", 6: "N6_amd_16G", 7: "N7_amd_48G",
                      8: "N8_amd_192G"}[nm]
            ),
        })
    if not planned:
        raise ValueError("no reachable comparable channels")
    output.mkdir(parents=True)
    write_csv(output / "channel_plan.csv", planned)
    write_csv(output / "level_ledger.csv", ledger)
    write_csv(output / "physical_multiplet_membership.csv", membership)
    write_csv(output / "shard_plan.csv", shards)
    provenance = [
        {"schema_version": SCHEMA, "role": "normalized", "path": str(normalized_path.resolve()), "sha256": sha256(normalized_path)},
        {"schema_version": SCHEMA, "role": "sector_states", "path": str(sector_path.resolve()), "sha256": sha256(sector_path)},
        {"schema_version": SCHEMA, "role": "cache_index", "path": str(cache_index.resolve()) if cache_index else "none", "sha256": sha256(cache_index) if cache_index else "none"},
    ]
    if existing_classified is not None:
        provenance.append({"schema_version": SCHEMA, "role": "existing_classified",
                           "path": str(existing_classified.resolve()), "sha256": sha256(existing_classified)})
    write_csv(output / "input_provenance.csv", provenance)
    write_csv(output / "plan_summary.csv", [{
        "schema_version": SCHEMA, "model_id": MODEL_ID, "nm": nm,
        "delta_max": delta_max, "source_spin_max": 4, "target_spin_max": 5,
        "production_particle_hole": "plus_and_minus",
        "saved_level_count": len(clusters), "scheduled_level_count": sum(
            row["kk_status"] == "scheduled_comparable_spin0_4" for row in ledger),
        "reused_level_count": sum(row["kk_status"] == "reuse_existing_classified" for row in ledger),
        "no_lambda19_root_count": sum(row["kk_status"] == "no_lambda19_root_spin_gt4" for row in ledger),
        "out_of_saved_window_count": len(outside_clusters),
        "blocked_level_count": len(unreachable), "channel_count": len(planned),
        "computed_channel_count": sum(row["execution_mode"] == "compute_gap" for row in planned),
        "reused_channel_count": sum(row["execution_mode"] == "reuse_existing_classified" for row in planned),
        "shard_count": len(shards), "status": "FAIL" if unreachable else "READY",
    }])
    return {"levels": len(clusters), "scheduled": sum(row["kk_status"] == "scheduled_comparable_spin0_4" for row in ledger),
            "blocked": len(unreachable), "channels": len(planned), "shards": len(shards)}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--nm", type=int, required=True)
    parser.add_argument("--normalized", type=Path, required=True)
    parser.add_argument("--sector-states", type=Path, required=True)
    parser.add_argument("--cache-index", type=Path)
    parser.add_argument("--existing-classified", type=Path)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--delta-max", type=float, default=5.5)
    parser.add_argument("--match-tolerance", type=float, default=2e-7)
    parser.add_argument("--quantum-tolerance", type=float, default=8e-4)
    args = parser.parse_args()
    summary = make_plan(args.nm, args.normalized, args.sector_states, args.outdir,
                        args.cache_index, args.delta_max, args.match_tolerance,
                        args.quantum_tolerance, args.existing_classified)
    print(" ".join(f"{key}={value}" for key, value in summary.items()))


if __name__ == "__main__":
    main()
