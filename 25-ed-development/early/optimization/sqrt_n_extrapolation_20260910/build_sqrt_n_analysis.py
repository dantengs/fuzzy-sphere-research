from __future__ import annotations

import csv
import hashlib
import json
import math
from pathlib import Path
from typing import Iterable


ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
SNAPSHOT = ROOT / "optimization/n10_publication_bundle_inputs_20260909/v4/ope/input_snapshot.csv"
CONTINUUM = ROOT / "optimization/stage_c_v4/results/ope/continuum_summary.csv"
MEMBERSHIP = ROOT / "optimization/blind_vst_20260909/preunblind_full_spectrum_n6_n10_v3/trajectory_membership.csv"
HEADLINES = ROOT / "optimization/blind_vst_20260909/preunblind_full_spectrum_n6_n10_v3/headline_continuum_summary.csv"
BOOTSTRAP = ROOT / "optimization/stage_c_v4/results/ope/bootstrap_comparison.csv"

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


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def fit_linear(ns: list[int], ys: list[float], power: float) -> dict[str, float | list[float]]:
    if len(ns) != len(ys) or len(ns) < 2:
        raise ValueError("linear fit requires matching arrays with at least two points")
    xs = [float(n) ** (-power) for n in ns]
    xbar = sum(xs) / len(xs)
    ybar = sum(ys) / len(ys)
    sxx = sum((x - xbar) ** 2 for x in xs)
    if sxx == 0:
        raise ValueError("singular design")
    slope = sum((x - xbar) * (y - ybar) for x, y in zip(xs, ys)) / sxx
    intercept = ybar - slope * xbar
    predictions = [intercept + slope * x for x in xs]
    residuals = [y - pred for y, pred in zip(ys, predictions)]
    rss = sum(value * value for value in residuals)
    return {
        "intercept": intercept,
        "slope": slope,
        "rss": rss,
        "rmse": math.sqrt(rss / len(ys)),
        "max_abs_residual": max(abs(value) for value in residuals),
        "predictions": predictions,
    }


def loo_diagnostics(ns: list[int], ys: list[float], power: float) -> dict[str, float]:
    predictions: list[float] = []
    intercepts: list[float] = []
    for omitted in range(len(ns)):
        keep = [index for index in range(len(ns)) if index != omitted]
        fit = fit_linear([ns[index] for index in keep], [ys[index] for index in keep], power)
        intercept = float(fit["intercept"])
        predictions.append(intercept + float(fit["slope"]) * ns[omitted] ** (-power))
        intercepts.append(intercept)
    errors = [observed - predicted for observed, predicted in zip(ys, predictions)]
    return {
        "loo_prediction_rmse": math.sqrt(sum(value * value for value in errors) / len(errors)),
        "loo_intercept_min": min(intercepts),
        "loo_intercept_max": max(intercepts),
    }


def model_metrics(ns: list[int], ys: list[float], power: float) -> dict[str, float]:
    full = fit_linear(ns, ys, power)
    late = fit_linear(ns[1:], ys[1:], power)
    loo = loo_diagnostics(ns, ys, power)
    return {
        "intercept": float(full["intercept"]),
        "slope": float(full["slope"]),
        "rss": float(full["rss"]),
        "rmse": float(full["rmse"]),
        "max_abs_residual": float(full["max_abs_residual"]),
        "late_window_intercept": float(late["intercept"]),
        "window_shift": float(late["intercept"]) - float(full["intercept"]),
        **loo,
    }


def finite_ratio(numerator: float, denominator: float) -> float | str:
    if abs(denominator) <= 1e-30:
        return ""
    return numerator / denominator


def compare_models(ns: list[int], ys: list[float]) -> dict[str, float | str | bool]:
    inv_n = model_metrics(ns, ys, 1.0)
    inv_sqrt_n = model_metrics(ns, ys, 0.5)
    scale = max(abs(value) for value in ys)
    tolerance = max(1e-13, 1e-12 * scale)
    if inv_n["loo_prediction_rmse"] <= tolerance and inv_sqrt_n["loo_prediction_rmse"] <= tolerance:
        loo_preference = "TIE_CONSTANT_OR_NUMERICALLY_EXACT"
    elif inv_sqrt_n["loo_prediction_rmse"] < inv_n["loo_prediction_rmse"]:
        loo_preference = "INV_SQRT_N_LOWER_LOO_RMSE"
    else:
        loo_preference = "INV_N_LOWER_LOO_RMSE"
    return {
        "inv_n_intercept": inv_n["intercept"],
        "inv_n_slope": inv_n["slope"],
        "inv_n_rss": inv_n["rss"],
        "inv_n_rmse": inv_n["rmse"],
        "inv_n_max_abs_residual": inv_n["max_abs_residual"],
        "inv_n_late_window_intercept": inv_n["late_window_intercept"],
        "inv_n_window_shift": inv_n["window_shift"],
        "inv_n_loo_prediction_rmse": inv_n["loo_prediction_rmse"],
        "inv_n_loo_intercept_min": inv_n["loo_intercept_min"],
        "inv_n_loo_intercept_max": inv_n["loo_intercept_max"],
        "inv_sqrt_n_intercept": inv_sqrt_n["intercept"],
        "inv_sqrt_n_slope": inv_sqrt_n["slope"],
        "inv_sqrt_n_rss": inv_sqrt_n["rss"],
        "inv_sqrt_n_rmse": inv_sqrt_n["rmse"],
        "inv_sqrt_n_max_abs_residual": inv_sqrt_n["max_abs_residual"],
        "inv_sqrt_n_late_window_intercept": inv_sqrt_n["late_window_intercept"],
        "inv_sqrt_n_window_shift": inv_sqrt_n["window_shift"],
        "inv_sqrt_n_loo_prediction_rmse": inv_sqrt_n["loo_prediction_rmse"],
        "inv_sqrt_n_loo_intercept_min": inv_sqrt_n["loo_intercept_min"],
        "inv_sqrt_n_loo_intercept_max": inv_sqrt_n["loo_intercept_max"],
        "sqrt_to_inv_n_rss_ratio": finite_ratio(inv_sqrt_n["rss"], inv_n["rss"]),
        "sqrt_to_inv_n_loo_rmse_ratio": finite_ratio(
            inv_sqrt_n["loo_prediction_rmse"], inv_n["loo_prediction_rmse"]
        ),
        "sqrt_minus_inv_n_intercept": inv_sqrt_n["intercept"] - inv_n["intercept"],
        "sqrt_minus_inv_n_intercept_pct": 100.0
        * finite_ratio(inv_sqrt_n["intercept"] - inv_n["intercept"], abs(inv_n["intercept"]))
        if finite_ratio(inv_sqrt_n["intercept"] - inv_n["intercept"], abs(inv_n["intercept"])) != ""
        else "",
        "loo_preference": loo_preference,
    }


def write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        raise ValueError(f"refusing to write empty table: {path}")
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def preference_counts(rows: Iterable[dict[str, object]]) -> dict[str, int]:
    counts: dict[str, int] = {}
    for row in rows:
        key = str(row["loo_preference"])
        counts[key] = counts.get(key, 0) + 1
    return dict(sorted(counts.items()))


def build() -> None:
    inputs = [SNAPSHOT, CONTINUUM, MEMBERSHIP, HEADLINES, BOOTSTRAP]
    for path in inputs:
        if not path.is_file():
            raise FileNotFoundError(path)

    snapshot = sorted(read_csv(SNAPSHOT), key=lambda row: int(row["nm"]))
    ns = [int(row["nm"]) for row in snapshot]
    if ns != [6, 7, 8, 9, 10]:
        raise ValueError(f"expected N=6..10 snapshot, got {ns}")
    original_summary = {row["observable"]: row for row in read_csv(CONTINUUM)}

    observable_rows: list[dict[str, object]] = []
    for observable in OBSERVABLES:
        ys = [float(row[observable]) for row in snapshot]
        comparison = compare_models(ns, ys)
        old = original_summary[observable]
        existing_lower = float(old["nonstatistical_envelope_lower"])
        existing_upper = float(old["nonstatistical_envelope_upper"])
        sqrt_candidates = [
            float(comparison["inv_sqrt_n_intercept"]),
            float(comparison["inv_sqrt_n_late_window_intercept"]),
            float(comparison["inv_sqrt_n_loo_intercept_min"]),
            float(comparison["inv_sqrt_n_loo_intercept_max"]),
        ]
        expanded_lower = min(existing_lower, *sqrt_candidates)
        expanded_upper = max(existing_upper, *sqrt_candidates)
        observable_rows.append(
            {
                "observable": observable,
                "quantity_kind": "dimension" if observable.startswith("delta_") else "projected_ope",
                "sizes": ";".join(map(str, ns)),
                **comparison,
                "existing_envelope_lower": existing_lower,
                "existing_envelope_upper": existing_upper,
                "sqrt_intercept_inside_existing_envelope": existing_lower
                <= float(comparison["inv_sqrt_n_intercept"])
                <= existing_upper,
                "expanded_envelope_lower": expanded_lower,
                "expanded_envelope_upper": expanded_upper,
                "expanded_envelope_width_ratio": finite_ratio(
                    expanded_upper - expanded_lower, existing_upper - existing_lower
                ),
                "interpretation_status": "sensitivity_model_not_primary",
            }
        )

    memberships: dict[str, list[dict[str, str]]] = {}
    for row in read_csv(MEMBERSHIP):
        memberships.setdefault(row["track_id"], []).append(row)
    full_rows: list[dict[str, object]] = []
    for headline in read_csv(HEADLINES):
        track_id = headline["track_id"]
        members = sorted(memberships.get(track_id, []), key=lambda row: int(row["nm"]))
        track_ns = [int(row["nm"]) for row in members]
        if track_ns != [6, 7, 8, 9, 10]:
            raise ValueError(f"headline track {track_id} does not have exact N=6..10 membership: {track_ns}")
        comparison = compare_models(track_ns, [float(row["delta"]) for row in members])
        full_rows.append(
            {
                "track_id": track_id,
                "so5_rep": headline["so5_rep"],
                "spin": headline["spin"],
                "parity": headline["parity"],
                "ordinal_in_exact_sector": headline["ordinal_in_exact_sector"],
                "original_stability_label": headline["stability_label"],
                "sizes": ";".join(map(str, track_ns)),
                **comparison,
                "interpretation_status": "ordinal_identity_provisional_sensitivity_model_not_primary",
            }
        )

    write_csv(OUT / "headline_observable_comparison.csv", observable_rows)
    write_csv(OUT / "full_spectrum_headline_comparison.csv", full_rows)

    comparison_by_observable = {str(row["observable"]): row for row in observable_rows}
    bootstrap_rows: list[dict[str, object]] = []
    for source in read_csv(BOOTSTRAP):
        if source["fit_id"] != "M1_N6_10":
            continue
        observable = source["observable"]
        fitted = comparison_by_observable[observable]
        sqrt_value = float(fitted["inv_sqrt_n_intercept"])
        bootstrap_value = float(source["bootstrap_lambda19_value"])
        lower = float(fitted["expanded_envelope_lower"])
        upper = float(fitted["expanded_envelope_upper"])
        bootstrap_rows.append(
            {
                "observable": observable,
                "inv_n_value": float(fitted["inv_n_intercept"]),
                "inv_sqrt_n_value": sqrt_value,
                "bootstrap_target": source["bootstrap_target"],
                "bootstrap_value": bootstrap_value,
                "sqrt_minus_bootstrap": sqrt_value - bootstrap_value,
                "sqrt_relative_difference": finite_ratio(
                    sqrt_value - bootstrap_value, abs(bootstrap_value)
                ),
                "expanded_sensitivity_lower": lower,
                "expanded_sensitivity_upper": upper,
                "bootstrap_inside_expanded_sensitivity": lower <= bootstrap_value <= upper,
                "comparison_mode": source["comparison_mode"],
                "identity_status": source["identity_status"],
                "comparison_claim": source["comparison_claim"],
            }
        )
    write_csv(OUT / "bootstrap_comparison_sqrt_n.csv", bootstrap_rows)

    nonconstant_observables = [
        row for row in observable_rows if row["loo_preference"] != "TIE_CONSTANT_OR_NUMERICALLY_EXACT"
    ]
    summary = {
        "schema_version": "dqcp-inverse-sqrt-n-sensitivity/v1",
        "model": "X_N = X_infinity + a/sqrt(N)",
        "baseline_model": "X_N = X_infinity + a/N",
        "fit_sizes": ns,
        "fit_weighting": "unweighted_deterministic",
        "claim_status": "sensitivity_model_not_primary_not_statistical_confidence_interval",
        "inputs": {str(path.relative_to(ROOT)).replace("\\", "/"): sha256(path) for path in inputs},
        "headline_observable_count": len(observable_rows),
        "headline_nonconstant_count": len(nonconstant_observables),
        "headline_loo_preference_counts": preference_counts(observable_rows),
        "full_spectrum_headline_count": len(full_rows),
        "full_spectrum_loo_preference_counts": preference_counts(full_rows),
        "bootstrap_comparison_count": len(bootstrap_rows),
        "sqrt_headline_intercepts_outside_existing_envelope": [
            row["observable"] for row in observable_rows if not row["sqrt_intercept_inside_existing_envelope"]
        ],
        "validation": {
            "input_sizes_exact": ns == [6, 7, 8, 9, 10],
            "observable_rows_exact": len(observable_rows) == len(OBSERVABLES),
            "full_spectrum_rows_exact": len(full_rows) == 35,
            "bootstrap_rows_exact": len(bootstrap_rows) == 7,
            "all_outputs_finite_except_declared_ratios": all(
                math.isfinite(float(value))
                for rows in (observable_rows, full_rows)
                for row in rows
                for key, value in row.items()
                if key.endswith(("intercept", "slope", "rss", "rmse", "residual", "shift"))
                and value != ""
            ),
        },
    }
    if not all(summary["validation"].values()):
        raise AssertionError(summary["validation"])
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    readme = """# Inverse-square-root finite-size sensitivity analysis

This directory compares the existing unweighted linear model

`X_N = X_infinity + a/N`

with the user-requested sensitivity model

`X_N = X_infinity + a/sqrt(N)`.

Both fits use the same N=6--10 points. Diagnostics include residuals, leave-one-out
prediction RMSE, the N=7--10 window shift, and leave-one-out intercept ranges. The
square-root model is not promoted to the preferred continuum extrapolation and the
resulting ranges are not statistical confidence intervals. The full-spectrum table is
limited to the 35 pre-unblinding headline tracks and retains their provisional ordinal
identity status.
"""
    (OUT / "README.md").write_text(readme, encoding="utf-8")


if __name__ == "__main__":
    build()
