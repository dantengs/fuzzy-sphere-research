#!/usr/bin/env python3
"""Create a deterministic, read-only coupling decision from an N=10 bundle."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path


OBSERVABLES = (
    "delta_phi",
    "delta_s",
    "delta_t",
    "delta_j",
    "delta_stress",
    "delta_tprime_projected",
    "f_phi_phi_s_projected",
    "f_phi_phi_j_projected",
    "f_phi_phi_t_projected",
    "f_phi_phi_stress_projected",
    "f_phi_phi_tprime_projected",
    "f_s_over_f_t_projected",
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        raise ValueError(f"empty output table: {path.name}")
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def verify_package(bundle: Path) -> None:
    for line in (bundle / "PACKAGE.sha256").read_text(encoding="utf-8").splitlines():
        expected, name = line.split("  ", 1)
        actual = sha256(bundle / name)
        if actual != expected:
            raise ValueError(f"PACKAGE mismatch: {name}")


def linear_predict(x: list[float], y: list[float], target: float) -> float:
    n = len(x)
    sx, sy = sum(x), sum(y)
    sxx = sum(v * v for v in x)
    sxy = sum(a * b for a, b in zip(x, y))
    denominator = n * sxx - sx * sx
    if n < 2 or denominator == 0:
        raise ValueError("singular linear fit")
    slope = (n * sxy - sx * sy) / denominator
    intercept = (sy - slope * sx) / n
    return intercept + slope * target


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--bundle", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    bundle = args.bundle.resolve()
    output = args.output.resolve()
    if output.exists():
        raise ValueError(f"create-only output exists: {output}")
    verify_package(bundle)
    output.mkdir(parents=True)

    finite = sorted(read_csv(bundle / "finite_size_inputs.csv"), key=lambda row: int(row["nm"]))
    if [int(row["nm"]) for row in finite] != [6, 7, 8, 9, 10]:
        raise ValueError("finite-size coverage is not exactly N=6..10")
    train, observed = finite[:4], finite[4]
    x = [1.0 / int(row["nm"]) for row in train]
    loo_rows: list[dict[str, object]] = []
    for observable in OBSERVABLES:
        prediction = linear_predict(x, [float(row[observable]) for row in train], 0.1)
        actual = float(observed[observable])
        relative = abs(prediction - actual) / max(abs(actual), 1.0e-15)
        loo_rows.append(
            {
                "observable": observable,
                "fit_input": "N6_N9_linear_in_1_over_N",
                "n10_prediction": f"{prediction:.17g}",
                "n10_observed": f"{actual:.17g}",
                "absolute_error": f"{abs(prediction - actual):.17g}",
                "relative_error": f"{relative:.17g}",
                "gate": "PASS" if relative <= 0.02 else "WARN",
                "claim_class": "retrospective_prediction_style_diagnostic",
            }
        )
    write_csv(output / "n6_n9_predict_n10_loo.csv", loo_rows)

    threshold_scan = read_csv(bundle / "n10_threshold_scan.csv")
    threshold_rows: list[dict[str, object]] = []
    for channel in sorted({row["channel_id"] for row in threshold_scan}):
        values = {round(float(row["threshold"]), 12): int(row["primary_mode_count"])
                  for row in threshold_scan if row["channel_id"] == channel}
        selected = [values[round(value, 12)] for value in (0.2, 0.25, 0.3)]
        threshold_rows.append(
            {
                "channel_id": channel,
                "count_t0p20": selected[0],
                "count_t0p25": selected[1],
                "count_t0p30": selected[2],
                "stable_across_local_window": str(len(set(selected)) == 1).lower(),
                "claim_class": "classification_policy_diagnostic",
            }
        )
    write_csv(output / "threshold_t0p20_t0p25_t0p30.csv", threshold_rows)

    generator = read_csv(bundle / "n10_generator_fit_gates.csv")
    kk = read_csv(bundle / "n10_kk_channel_diagnostics.csv")
    threshold_summary = read_csv(bundle / "n10_threshold_summary.csv")
    headline = {row["observable"]: row for row in read_csv(bundle / "n10_headline_observables.csv")}
    if len(generator) != 1 or len(kk) != 61 or len(threshold_summary) != 9:
        raise ValueError("bundle gate table cardinality changed")
    gate = generator[0]
    max_loo = max(float(row["relative_error"]) for row in loo_rows)
    stress_error = abs(float(gate["delta_stress"]) - 3.0)
    variance = float(headline["delta_tprime_projected"]["energy_variance_tprime_projected"])
    tprime_width = float(gate["alpha_current"]) * math.sqrt(variance)
    tprime_relative_width = tprime_width / float(headline["delta_tprime_projected"]["value"])
    warning_ids = sorted(row["channel_id"] for row in threshold_summary
                         if row["threshold_robustness_status"] == "WARN")
    hard_gates = {
        "stress_training_error_le_1e_minus_3": stress_error <= 1.0e-3,
        "generator_rank_is_2": int(gate["generator_fit_rank"]) == 2,
        "generator_condition_lt_1e5": float(gate["generator_fit_condition"]) < 1.0e5,
        "generator_calibration_residual_lt_1e_minus_12": float(gate["generator_fit_calibration_residual"]) < 1.0e-12,
        "generator_all_boolean_gates_pass": all(gate[name].lower() == "true" for name in (
            "generator_fit_accepted", "generator_holdout_gate",
            "generator_nonregression_gate", "generator_condition_gate")),
        "all_61_kk_channels_pass": all(row["status"] == "PASS" for row in kk),
        "n6_n9_to_n10_max_relative_error_le_2_percent": max_loo <= 0.02,
        "threshold_has_no_fail": all(row["threshold_robustness_status"] != "FAIL"
                                     for row in threshold_summary),
        "threshold_requests_no_heavy_ed": all(row["heavy_ed_required"].lower() == "false"
                                               for row in threshold_summary),
    }
    decision = {
        "schema": "dqcp-n10-coupling-decision/v1",
        "bundle": str(bundle),
        "bundle_package_manifest_sha256": sha256(bundle / "PACKAGE.sha256"),
        "builder_git_revision": json.loads((bundle / "artifact_manifest.json").read_text(encoding="utf-8"))["builder_git_revision"],
        "parameter_semantics": {
            "u0": float(gate["u0"]),
            "v0_package_sign": float(gate["v0"]),
            "physical_v_over_u": -float(gate["v0"]) / float(gate["u0"]),
            "alpha_current": float(gate["alpha_current"]),
            "delta_j_role": "calibration_exactly_2",
            "delta_stress_role": "coupling_training_condition_not_independent_holdout",
        },
        "metrics": {
            "stress_training_absolute_error": stress_error,
            "max_n6_n9_to_n10_loo_relative_error": max_loo,
            "generator_fit_rank": int(gate["generator_fit_rank"]),
            "generator_fit_condition": float(gate["generator_fit_condition"]),
            "generator_fit_calibration_residual": float(gate["generator_fit_calibration_residual"]),
            "threshold_pass_count": sum(row["threshold_robustness_status"] == "PASS" for row in threshold_summary),
            "threshold_warn_count": len(warning_ids),
            "threshold_fail_count": sum(row["threshold_robustness_status"] == "FAIL" for row in threshold_summary),
            "threshold_warn_channel_ids": warning_ids,
            "tprime_energy_variance": variance,
            "tprime_dimension_width_alpha_sqrt_variance": tprime_width,
            "tprime_relative_width": tprime_relative_width,
        },
        "hard_gates": hard_gates,
        "decision": "NO_TUNE",
        "low_cost_reanalysis": "COMPLETE",
        "new_ed_required_now": False,
        "ed_trigger": "Only if a key paper claim is affected, a reproducible numerical/coverage failure remains after reanalysis, and a preregistered local coupling pilot predicts >=5% independent-holdout improvement without breaking the stress training condition.",
        "resource_plan_if_triggered": {
            "pilot": "one representative parameter/sector with CPU, RSS, cgroup peak, swap and OOM telemetry",
            "parallelism": "after pilot, Slurm array over independent parameter-point x channel/sector tasks across idle small nodes",
            "sizing": "per-task CPUs and memory from measured scaling; do not reserve idle capacity without useful work",
            "merge": "one CPU, create-only output, exact-set validation and SHA receipts",
        },
        "claim_limits": [
            "Continuum envelopes are non-statistical model/window/LOO diagnostics, not confidence intervals.",
            "Three threshold WARN channels remain disclosed and must not be upgraded to PASS.",
            "Projected Tprime has nonzero energy variance and is not an exact Hamiltonian eigenstate.",
            "Delta_J and Delta_stress are calibration/training evidence, not independent predictions.",
        ],
    }
    if not all(hard_gates.values()):
        decision["decision"] = "REVIEW_REQUIRED"
    (output / "coupling_decision.json").write_text(
        json.dumps(decision, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    scientific = [output / "n6_n9_predict_n10_loo.csv", output / "threshold_t0p20_t0p25_t0p30.csv", output / "coupling_decision.json"]
    (output / "ASSESSMENT.sha256").write_text(
        "\n".join(f"{sha256(path)}  {path.name}" for path in scientific) + "\n",
        encoding="utf-8",
    )
    print(json.dumps({"decision": decision["decision"], "max_loo_relative_error": max_loo,
                      "threshold_warn_ids": warning_ids, "new_ed_required_now": False}, sort_keys=True))


if __name__ == "__main__":
    main()
