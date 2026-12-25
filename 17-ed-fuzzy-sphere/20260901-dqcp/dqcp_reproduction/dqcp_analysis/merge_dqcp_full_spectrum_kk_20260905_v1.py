#!/usr/bin/env python3
"""Merge every planned DQCP saved-window KK shard into a coverage ledger."""

from __future__ import annotations
import argparse, csv, math
from collections import defaultdict
from pathlib import Path
from validate_dqcp_full_spectrum_kk_20260905_v1 import rows, sha, validate_plan, validate_shard


def write(path: Path, data: list[dict[str, object]]) -> None:
    if not data or path.exists():
        raise ValueError(f"empty or existing merge output: {path}")
    fieldnames = list(data[0])
    for row in data[1:]:
        fieldnames.extend(name for name in row if name not in fieldnames)
    with path.open("x", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader(); writer.writerows(data)


def existing_evidence(raw: dict[str, str], diag: dict[str, str]) -> tuple[str, str, bool]:
    if diag["cutoff_closed"].lower() != "true" or float(diag["hermiticity_error"]) > 1e-10:
        raise ValueError("existing reused channel fails closure/Hermiticity")
    weights = [float(raw[f"primary_weight_t0p{x}"]) for x in ("10", "25", "50")]
    counts = [int(diag[f"threshold_count_t0p{x}"]) for x in ("10", "25", "50")]
    stable = counts[0] == counts[1] == counts[2] and max(weights) - min(weights) <= 0.1
    if not stable:
        return "K_threshold_sensitive_or_mixed", "low", True
    if weights[1] >= 0.8:
        return "K_primary_subspace_supported", "high", False
    if weights[1] <= 0.2 and float(raw["raw_k2_expectation"]) > 0.25:
        return "K_descendant_dominated", "high", False
    return "K_mixed", "low", False


def parse_existing(values: list[str]) -> dict[int, Path]:
    result = {}
    for value in values:
        left, right = value.split("=", 1)
        nm = int(left)
        if nm in result:
            raise ValueError("duplicate existing run N")
        result[nm] = Path(right).resolve()
    return result


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--plan-dir", action="append", type=Path, required=True)
    parser.add_argument("--run-index", type=Path, required=True)
    parser.add_argument("--existing-run", action="append", default=[])
    parser.add_argument("--existing-classified", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()
    if args.outdir.exists():
        raise ValueError("refuse existing merge root")
    plans: dict[int, Path] = {}
    for path in args.plan_dir:
        result = validate_plan(path)
        if result["nm"] in plans:
            raise ValueError("duplicate N plan")
        plans[result["nm"]] = path.resolve()
    existing = parse_existing(args.existing_run)
    run_rows = rows(args.run_index)
    run_map: dict[tuple[int, str], Path] = {}
    for row in run_rows:
        key = (int(row["nm"]), row["shard_id"])
        if key in run_map:
            raise ValueError("duplicate run-index key")
        run_map[key] = Path(row["run_dir"]).resolve()

    raw_map: dict[tuple[int, str], list[dict[str, str]]] = defaultdict(list)
    diag_map: dict[tuple[int, str], dict[str, str]] = {}
    mode_rows: list[dict[str, object]] = []
    diag_rows: list[dict[str, object]] = []
    expected_runs = set()
    merge_provenance: list[dict[str, object]] = [{
        "schema_version": "dqcp-full-spectrum-kk-merge-provenance/v1", "role": "run_index",
        "nm": "", "shard_id": "", "path": str(args.run_index.resolve()), "sha256": sha(args.run_index)}]
    for nm, plan_dir in sorted(plans.items()):
        for name in ("channel_plan.csv", "level_ledger.csv", "physical_multiplet_membership.csv",
                     "shard_plan.csv", "input_provenance.csv", "plan_summary.csv"):
            path = plan_dir / name
            merge_provenance.append({"schema_version": "dqcp-full-spectrum-kk-merge-provenance/v1",
                "role": "plan_artifact", "nm": nm, "shard_id": "", "path": str(path), "sha256": sha(path)})
    for nm, plan_dir in plans.items():
        for shard in rows(plan_dir / "shard_plan.csv"):
            key = (nm, shard["shard_id"]); expected_runs.add(key)
            if key not in run_map:
                raise ValueError(f"missing shard run {key}")
            validate_shard(plan_dir, key[1], run_map[key])
            for name, role in (("sha256.txt", "shard_manifest"), ("SUCCESS", "shard_success")):
                path = run_map[key] / name
                merge_provenance.append({"schema_version": "dqcp-full-spectrum-kk-merge-provenance/v1",
                    "role": role, "nm": nm, "shard_id": key[1], "path": str(path), "sha256": sha(path)})
            if int(shard["channel_count"]) == 0:
                continue
            for item in rows(run_map[key] / "raw_level_metrics.csv"):
                raw_map[(nm, item["channel_id"])].append(item)
            for item in rows(run_map[key] / "channel_diagnostics.csv"):
                dkey = (nm, item["channel_id"])
                if dkey in diag_map:
                    raise ValueError("duplicate computed channel")
                diag_map[dkey] = item; diag_rows.append(dict(item, evidence_source="new_gap_run"))
            mode_rows.extend(dict(item, evidence_source="new_gap_run")
                             for item in rows(run_map[key] / "k2_modes.csv"))
    if set(run_map) != expected_runs:
        raise ValueError("run index has missing or extra shards")

    for nm, directory in existing.items():
        if nm not in plans:
            raise ValueError("existing run has no plan")
        for item in rows(directory / "raw_level_metrics.csv"):
            raw_map[(nm, item["channel_id"])].append(item)
        for item in rows(directory / "channel_diagnostics.csv"):
            if item["model_id"] != "so5_dqcp_sp4_half_filled" or int(item["nm"]) != nm or \
                    item["status"] != "dqcp_k_queue_channel_computed" or item["cutoff_closed"].lower() != "true":
                raise ValueError("existing diagnostics identity/status/closure failure")
            key = (nm, item["channel_id"])
            if key in diag_map:
                raise ValueError("existing/new channel collision")
            diag_map[key] = item; diag_rows.append(dict(item, evidence_source="validated_existing_channel"))
        mode_rows.extend(dict(item, evidence_source="validated_existing_channel")
                         for item in rows(directory / "k2_modes.csv"))
        for name in ("raw_level_metrics.csv", "channel_diagnostics.csv", "k2_modes.csv"):
            path = directory / name
            merge_provenance.append({"schema_version": "dqcp-full-spectrum-kk-merge-provenance/v1",
                "role": "existing_validated_artifact", "nm": nm, "shard_id": "", "path": str(path),
                "sha256": sha(path)})

    classified = rows(args.existing_classified)
    if len(classified) != 171:
        raise ValueError("canonical N6-8 classified snapshot must contain 171 rows")
    classified_ids = [row["record_id"] for row in classified]
    if len(classified_ids) != len(set(classified_ids)) or {int(row["norb"]) for row in classified} != {6,7,8}:
        raise ValueError("canonical classified record identity mismatch")
    classified_used: set[str] = set()
    merge_provenance.append({"schema_version": "dqcp-full-spectrum-kk-merge-provenance/v1",
        "role": "existing_171_classified", "nm": "", "shard_id": "",
        "path": str(args.existing_classified.resolve()), "sha256": sha(args.existing_classified)})
    args.outdir.mkdir(parents=True)
    coverage: list[dict[str, object]] = []
    used_raw_evidence: set[tuple[int, str, str]] = set()
    for nm, plan_dir in sorted(plans.items()):
        channels = {row["channel_id"]: row for row in rows(plan_dir / "channel_plan.csv")}
        membership = rows(plan_dir / "physical_multiplet_membership.csv")
        by_member: dict[str, list[dict[str, str]]] = defaultdict(list)
        for row in membership:
            by_member[row["physical_multiplet_id"]].append(row)
        for level in rows(plan_dir / "level_ledger.csv"):
            status = level["kk_status"]
            official_matches = [row for row in classified if int(row["norb"]) == nm and
                row["so5_rep"] == level["so5_rep"] and int(row["spin"]) == int(level["spin"]) and
                row["parity"] == level["parity"] and abs(float(row["delta"]) - float(level["delta"])) <= 2e-6]
            if len(official_matches) > 1:
                raise ValueError(f"ambiguous canonical record mapping: {level['target_id']}")
            official = official_matches[0] if official_matches else None
            if official is not None:
                if official["record_id"] in classified_used:
                    raise ValueError("canonical classified record mapped more than once")
                classified_used.add(official["record_id"])
            base = {"schema_version": "dqcp-full-spectrum-kk-merged/v1", "model_id": "so5_dqcp_sp4_half_filled",
                    "nm": nm, "target_id": level["target_id"], "delta": level["delta"],
                    "so5_rep": level["so5_rep"], "spin": level["spin"], "parity": level["parity"],
                    "record_id": official["record_id"] if official is not None else "",
                    "bootstrap_comparable": str(
                        float(level["delta"]) <= 5.5
                        and level["parity"] == "+"
                        and int(level["spin"]) <= 4
                    ).lower(),
                    "production_disposition": status, "channel_id": level["channel_id"],
                    "evidence_channel_id": "",
                    "evidence_source": "none", "raw_k2_expectation": "", "primary_weight_t0p10": "",
                    "primary_weight_t0p25": "", "primary_weight_t0p50": "", "classification": status,
                    "confidence": "none", "threshold_sensitive": "", "eigensolver_cutoff_sensitive": "",
                    "cutoff_sensitive": "", "energy_match_error": ""}
            if status in {"scheduled_comparable_spin0_4", "reuse_existing_classified"}:
                channel = channels[level["channel_id"]]
                evidence_channel = channel["existing_channel_id"] if status == "reuse_existing_classified" else level["channel_id"]
                key = (nm, evidence_channel)
                if key not in diag_map or key not in raw_map:
                    raise ValueError(f"missing evidence channel {key}")
                energy = sum(float(row["energy"]) for row in by_member[level["target_id"]]) / len(by_member[level["target_id"]])
                if status == "scheduled_comparable_spin0_4":
                    labels = tuple(int(channel[name]) for name in
                        ("particle_hole","cartan_x1","cartan_x2","exchange_x","rotation_y"))
                    source_members = [row for row in by_member[level["target_id"]] if tuple(
                        int(row[name]) for name in ("particle_hole","cartan_x1","cartan_x2","exchange_x","rotation_y")) == labels]
                    if len(source_members) != 1 or "_k" not in source_members[0]["raw_key"]:
                        raise ValueError(f"source-sector membership is not one-to-one: {level['target_id']}")
                    source_state_index = int(source_members[0]["raw_key"].rsplit("_k",1)[1])
                    matching_raw = [row for row in raw_map[key] if int(row["raw_state_index"]) == source_state_index]
                else:
                    matching_raw = [row for row in raw_map[key] if abs(float(row["energy"]) - energy) <= 2e-6]
                if len(matching_raw) != 1:
                    raise ValueError(f"level/raw evidence mapping is not one-to-one: {level['target_id']}")
                raw = matching_raw[0]
                error = abs(float(raw["energy"]) - energy)
                raw_identity = (nm, evidence_channel, raw["raw_index"])
                if raw_identity in used_raw_evidence:
                    raise ValueError(f"raw evidence reused by multiple physical levels: {raw_identity}")
                used_raw_evidence.add(raw_identity)
                if status == "reuse_existing_classified":
                    if official is not None:
                        if official["dqcp_k_channel_id"] != evidence_channel:
                            raise ValueError("canonical record/channel binding mismatch")
                        classification=official["dqcp_k_evidence_classification"]
                        confidence=official["dqcp_k_confidence"]
                        threshold_sensitive="threshold" in classification.lower()
                        eigensolver_sensitive=official["cutoff_sensitivity_status"]=="sensitive"
                        sensitive=threshold_sensitive or eigensolver_sensitive
                        evidence_values=official
                        source="validated_existing_N6_N8_KK_s48_s72_record"
                    else:
                        classification, confidence, threshold_sensitive = existing_evidence(raw, diag_map[key])
                        eigensolver_sensitive=False;sensitive=threshold_sensitive;evidence_values=raw
                        source = "validated_existing_N6_N8_KK"
                else:
                    classification, confidence = raw["classification"], raw["confidence"]
                    threshold_sensitive=raw["threshold_sensitive"].lower()=="true"
                    eigensolver_sensitive=raw["eigensolver_cutoff_sensitive"].lower()=="true"
                    sensitive=threshold_sensitive or eigensolver_sensitive;evidence_values=raw
                    source = "new_full_spectrum_KK"
                base.update(evidence_source=source, raw_k2_expectation=evidence_values["raw_k2_expectation"],
                    evidence_channel_id=evidence_channel,
                    primary_weight_t0p10=evidence_values["primary_weight_t0p10"],
                    primary_weight_t0p25=evidence_values["primary_weight_t0p25"],
                    primary_weight_t0p50=evidence_values["primary_weight_t0p50"], classification=classification,
                    confidence=confidence,threshold_sensitive=str(threshold_sensitive).lower(),
                    eigensolver_cutoff_sensitive=str(eigensolver_sensitive).lower(),
                    cutoff_sensitive=str(sensitive).lower(), energy_match_error=f"{error:.17g}")
            coverage.append(base)
    if classified_used != set(classified_ids):
        missing = sorted(set(classified_ids) - classified_used)
        raise ValueError(f"canonical 171-row records not mapped exactly once: {missing[:5]}")
    if len({(row["nm"], row["target_id"]) for row in coverage}) != len(coverage):
        raise ValueError("duplicate merged target")
    write(args.outdir / "coverage_disposition.csv", coverage)
    write(args.outdir / "channel_diagnostics.csv", diag_rows)
    write(args.outdir / "k2_modes.csv", mode_rows)
    write(args.outdir / "existing_171_classified_snapshot.csv", classified)
    comparison=[]
    coverage_by_record={row["record_id"]:row for row in coverage if row["record_id"]}
    for old in classified:
        new=coverage_by_record[old["record_id"]]
        differences={name:abs(float(new[name])-float(old[name])) for name in
            ("raw_k2_expectation","primary_weight_t0p10","primary_weight_t0p25","primary_weight_t0p50")}
        comparison.append({"schema_version":"dqcp-full-spectrum-kk-old-new-comparison/v1",
            "record_id":old["record_id"],"nm":old["norb"],"delta_old":old["delta"],"delta_new":new["delta"],
            "so5_rep":old["so5_rep"],"spin":old["spin"],"parity":old["parity"],
            "old_channel_id":old["dqcp_k_channel_id"],"new_channel_id":new["evidence_channel_id"],
            "old_classification":old["dqcp_k_evidence_classification"],"new_classification":new["classification"],
            "classification_changed":str(old["dqcp_k_evidence_classification"]!=new["classification"]).lower(),
            "old_raw_k2":old["raw_k2_expectation"],"new_raw_k2":new["raw_k2_expectation"],
            "raw_k2_abs_difference":f"{differences['raw_k2_expectation']:.17g}",
            "old_weight_t0p10":old["primary_weight_t0p10"],"new_weight_t0p10":new["primary_weight_t0p10"],
            "weight_t0p10_abs_difference":f"{differences['primary_weight_t0p10']:.17g}",
            "old_weight_t0p25":old["primary_weight_t0p25"],"new_weight_t0p25":new["primary_weight_t0p25"],
            "weight_t0p25_abs_difference":f"{differences['primary_weight_t0p25']:.17g}",
            "old_weight_t0p50":old["primary_weight_t0p50"],"new_weight_t0p50":new["primary_weight_t0p50"],
            "weight_t0p50_abs_difference":f"{differences['primary_weight_t0p50']:.17g}"})
    write(args.outdir / "old_vs_new_kk_comparison.csv",comparison)
    summary=[]
    for nm in sorted(plans):
        selected=[row for row in coverage if row["nm"]==nm]
        summary.append({"schema_version":"dqcp-full-spectrum-kk-merged/v1","nm":nm,
            "all_disposition_count":len(selected),"saved_spin0_4_count":sum(
                float(row["delta"])<=5.5 and int(row["spin"])<=4 for row in selected),
            "kk_evidence_count":sum(row["evidence_source"]!="none" for row in selected),
            "bootstrap_comparable_count":sum(row["bootstrap_comparable"]=="true" for row in selected),
            "status":"PASS"})
    write(args.outdir / "merge_summary.csv", summary)
    write(args.outdir / "merge_provenance.csv", merge_provenance)
    print(f"status=PASS rows={len(coverage)} channels={len(diag_rows)}")


if __name__ == "__main__":
    main()
