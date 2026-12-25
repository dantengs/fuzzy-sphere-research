#!/usr/bin/env python3
"""Join DQCP K2 diagnostics to every registered retest-queue level.

Labels are intentionally evidentiary (supported/dominated/indeterminate), not
exact CFT declarations.  Energy is used only to match the already registered
eigenlevel to its computed K2 row.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
ATLAS = ROOT / "dqcp_analysis" / "results" / "so5_ffk_atlas"


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def as_bool(value: str) -> bool:
    return value.lower() == "true"


def evidence_label(raw: dict[str, str], channel: dict[str, str]) -> tuple[str, str, str]:
    if not as_bool(channel["cutoff_closed"]):
        return "K_inconclusive_cutoff_open", "low", "source_or_target_ceiling_below_Delta_max"
    herm = float(channel["hermiticity_error"])
    if herm > 1e-10:
        return "K_inconclusive_hermiticity", "low", "K2_hermiticity_gate_failed"
    weights = [float(raw[name]) for name in (
        "primary_weight_t0p10", "primary_weight_t0p25", "primary_weight_t0p50"
    )]
    counts = [int(channel[name]) for name in (
        "threshold_count_t0p10", "threshold_count_t0p25", "threshold_count_t0p50"
    )]
    w = weights[1]
    raw_k2 = float(raw["raw_k2_expectation"])
    stable = counts[0] == counts[1] == counts[2] and max(weights) - min(weights) <= 0.1
    if counts[1] == int(channel["source_state_count"]):
        return "K_low_subspace_unresolved", "low", "all_truncated_channel_modes_below_threshold"
    if w >= 0.8:
        return (
            "K_primary_subspace_supported",
            "high" if stable and float(channel["threshold_gap_t0p25"]) >= 0.25 else "medium",
            "large_overlap_with_low_K2_subspace",
        )
    if w <= 0.2 and raw_k2 > 0.25:
        return (
            "K_descendant_dominated",
            "high" if stable and float(channel["threshold_gap_t0p25"]) >= 0.25 else "medium",
            "small_low_K2_overlap_and_large_raw_K2",
        )
    return "K_mixed_or_threshold_indeterminate", "low", "intermediate_low_K2_overlap_or_threshold_sensitivity"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--queue", type=Path, default=ATLAS / "dqcp_k_retest_queue.csv")
    parser.add_argument("--levels", type=Path, default=ATLAS / "spectrum_levels.csv")
    parser.add_argument("--run-dir", action="append", type=Path, default=[])
    parser.add_argument("--sensitivity-run-dir", action="append", type=Path, default=[])
    parser.add_argument("--plan", action="append", type=Path, default=[])
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    levels = {row["record_id"]: row for row in read_csv(args.levels)}
    channel_data: dict[tuple[int, str], dict[str, str]] = {}
    raw_data: dict[tuple[int, str], list[dict[str, str]]] = {}
    sensitivity_channels: dict[tuple[int, str], dict[str, str]] = {}
    sensitivity_raw: dict[tuple[int, str], list[dict[str, str]]] = {}
    plans: dict[tuple[int, str, int, str], dict[str, str]] = {}
    for path in args.plan:
        for row in read_csv(path):
            plans[(int(row["nm"]), row["so5_rep"], int(row["spin"]), row["parity"])] = row
    for directory in args.run_dir:
        for row in read_csv(directory / "channel_diagnostics.csv"):
            channel_data[(int(row["nm"]), row["channel_id"])] = row
        for row in read_csv(directory / "raw_level_metrics.csv"):
            raw_data.setdefault((int(row["nm"]), row["channel_id"]), []).append(row)
    for directory in args.sensitivity_run_dir:
        for row in read_csv(directory / "channel_diagnostics.csv"):
            sensitivity_channels[(int(row["nm"]), row["channel_id"])] = row
        for row in read_csv(directory / "raw_level_metrics.csv"):
            sensitivity_raw.setdefault((int(row["nm"]), row["channel_id"]), []).append(row)

    output: list[dict[str, object]] = []
    for queued in read_csv(args.queue):
        nm = int(queued["norb"])
        key = (nm, queued["so5_rep"], int(queued["spin"]), queued["parity"])
        plan = plans.get(key)
        atlas = levels.get(queued["record_id"])
        base = dict(queued)
        result: dict[str, object] = {
            **base,
            "dqcp_k_channel_id": plan["channel_id"] if plan else "",
            "dqcp_k_evidence_classification": "K_not_evaluated_no_channel_plan",
            "dqcp_k_confidence": "none",
            "dqcp_k_evidence_reason": "no_same_N_channel_plan_or_run",
            "raw_k2_expectation": "",
            "primary_weight_t0p10": "",
            "primary_weight_t0p25": "",
            "primary_weight_t0p50": "",
            "nearest_mode_k2": "",
            "nearest_mode_weight": "",
            "source_queue_closure_margin": "",
            "target_queue_closure_margin": "",
            "threshold_gap_t0p25": "",
            "cutoff_sensitivity_status": "not_run",
            "cutoff_primary_weight_difference": "",
            "cutoff_raw_k2_relative_difference": "",
            "k2_convention": "sum_lprime_WE_weight_times_Kz_dagger_Kz",
        }
        if plan and plan["plan_status"] != "reachable":
            result.update(
                dqcp_k_evidence_classification="K_not_evaluated_sector_obstruction",
                dqcp_k_confidence="none",
                dqcp_k_evidence_reason=plan["obstruction"],
            )
        elif plan and atlas:
            channel = channel_data.get((nm, plan["channel_id"]))
            if channel:
                candidates = raw_data.get((nm, plan["channel_id"]), [])
                energy = float(atlas["energy"])
                raw = min(candidates, key=lambda row: abs(float(row["energy"]) - energy), default=None)
                if raw and abs(float(raw["energy"]) - energy) <= 2e-6:
                    label, confidence, reason = evidence_label(raw, channel)
                    result.update(
                        dqcp_k_evidence_classification=label,
                        dqcp_k_confidence=confidence,
                        dqcp_k_evidence_reason=reason,
                        raw_k2_expectation=raw["raw_k2_expectation"],
                        primary_weight_t0p10=raw["primary_weight_t0p10"],
                        primary_weight_t0p25=raw["primary_weight_t0p25"],
                        primary_weight_t0p50=raw["primary_weight_t0p50"],
                        nearest_mode_k2=raw["nearest_mode_k2"],
                        nearest_mode_weight=raw["nearest_mode_weight"],
                        source_queue_closure_margin=channel["source_queue_closure_margin"],
                        target_queue_closure_margin=channel["target_queue_closure_margin"],
                        threshold_gap_t0p25=channel["threshold_gap_t0p25"],
                    )
                    alternate_channel = sensitivity_channels.get((nm, plan["channel_id"]))
                    alternate_rows = sensitivity_raw.get((nm, plan["channel_id"]), [])
                    alternate = min(
                        alternate_rows,
                        key=lambda item: abs(float(item["energy"]) - energy),
                        default=None,
                    )
                    if (alternate_channel and alternate
                            and abs(float(alternate["energy"]) - energy) <= 2e-6):
                        alt_label, _, _ = evidence_label(alternate, alternate_channel)
                        weight_difference = abs(
                            float(raw["primary_weight_t0p25"])
                            - float(alternate["primary_weight_t0p25"])
                        )
                        raw_k2 = float(raw["raw_k2_expectation"])
                        alt_k2 = float(alternate["raw_k2_expectation"])
                        k2_absolute = abs(raw_k2 - alt_k2)
                        k2_relative = k2_absolute / max(abs(raw_k2), abs(alt_k2), 1e-12)
                        stable = (
                            alt_label == label
                            and weight_difference <= 0.1
                            and (k2_absolute <= 1e-8 or k2_relative <= 1e-6)
                            and as_bool(alternate_channel["cutoff_closed"])
                        )
                        result.update(
                            cutoff_sensitivity_status="stable" if stable else "sensitive",
                            cutoff_primary_weight_difference=weight_difference,
                            cutoff_raw_k2_relative_difference=k2_relative,
                        )
                        if not stable:
                            result.update(
                                dqcp_k_evidence_classification="K_cutoff_sensitive_indeterminate",
                                dqcp_k_confidence="low",
                                dqcp_k_evidence_reason="classification_or_projector_weight_changed_under_48_to_72_state_cutoff",
                            )
                else:
                    result.update(
                        dqcp_k_evidence_classification="K_inconclusive_raw_level_not_in_cutoff",
                        dqcp_k_confidence="none",
                        dqcp_k_evidence_reason="registered_energy_not_found_in_computed_channel_subspace",
                    )
        output.append(result)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(output[0]))
        writer.writeheader()
        writer.writerows(output)
    counts: dict[str, int] = {}
    for row in output:
        key = str(row["dqcp_k_evidence_classification"])
        counts[key] = counts.get(key, 0) + 1
    print(f"wrote {len(output)} queue rows to {args.out}")
    for key, count in sorted(counts.items()):
        print(f"  {key}: {count}")


if __name__ == "__main__":
    main()
