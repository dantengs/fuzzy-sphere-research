#!/usr/bin/env python3
"""Finite-size diagnostics for the fixed-coupling O(5) N_orb=4..9 data."""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

import numpy as np


OBSERVABLES = {
    "delta_phi": ("Delta_phi", 0.516985, 0.000045, "Hasenbusch 2022 MC"),
    "delta_s": ("Delta_S", 3.0 - 1.0 / 0.7802, 0.0006 / 0.7802**2, "Hasenbusch 2022 MC"),
    "delta_t2": ("Delta_T2", 3.0 - 1.838, 0.010, "Bonati--Soler Calero 2025 MC"),
    "delta_j": ("Delta_J", 2.0, 0.0, "conservation exact"),
    "delta_stress": ("Delta_stress", 3.0, 0.0, "conservation exact"),
    "delta_t4": ("Delta_T4", 3.0 - 0.23, 0.02, "Hasenbusch--Pelissetto--Vicari 2005 MC"),
}


def fit(n: np.ndarray, y: np.ndarray, model: str) -> tuple[np.ndarray, float]:
    if model == "linear_1_over_N":
        matrix = np.column_stack((np.ones_like(n), 1.0 / n))
    elif model == "linear_1_over_Nminus1":
        matrix = np.column_stack((np.ones_like(n), 1.0 / (n - 1.0)))
    elif model == "quadratic_1_over_N":
        matrix = np.column_stack((np.ones_like(n), 1.0 / n, 1.0 / n**2))
    else:
        raise ValueError(f"unknown model: {model}")
    coeff, *_ = np.linalg.lstsq(matrix, y, rcond=None)
    rms = math.sqrt(float(np.mean((matrix @ coeff - y) ** 2)))
    return coeff, rms


def load_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    if [int(row["nm"]) for row in rows] != list(range(4, 10)):
        raise ValueError("input must contain exactly N_orb=4..9 in ascending order")
    for row in rows:
        if not math.isclose(float(row["u1"]), 0.197) or not math.isclose(float(row["h1"]), -0.0985):
            raise ValueError("all rows must use the common fixed coupling (0.197,-0.0985)")
    return rows


def main() -> None:
    here = Path(__file__).resolve().parent
    default_dir = here / "results_extrapolation_nm4_nm9"
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, default=default_dir / "fixed_point_nm4_nm9.csv")
    parser.add_argument("--outdir", type=Path, default=default_dir)
    args = parser.parse_args()

    rows = load_rows(args.input)
    args.outdir.mkdir(parents=True, exist_ok=True)
    n_all = np.array([float(row["nm"]) for row in rows])

    model_rows: list[dict[str, object]] = []
    summaries: dict[str, dict[str, float]] = {}
    for column, (label, reference, reference_sigma, reference_source) in OBSERVABLES.items():
        y_all = np.array([float(row[column]) for row in rows])
        intercepts: dict[str, float] = {}
        for nmin in range(4, 8):
            keep = n_all >= nmin
            coeff, rms = fit(n_all[keep], y_all[keep], "linear_1_over_N")
            key = f"linear_1_over_N_Nmin{nmin}"
            intercepts[key] = float(coeff[0])
            model_rows.append({
                "observable": label,
                "calibration": "global_alpha",
                "model": "linear_1_over_N",
                "nmin": nmin,
                "nmax": 9,
                "intercept": coeff[0],
                "coefficient_1": coeff[1],
                "coefficient_2": "",
                "rms": rms,
            })

        for model in ("linear_1_over_Nminus1", "quadratic_1_over_N"):
            coeff, rms = fit(n_all, y_all, model)
            intercepts[model] = float(coeff[0])
            model_rows.append({
                "observable": label,
                "calibration": "global_alpha",
                "model": model,
                "nmin": 4,
                "nmax": 9,
                "intercept": coeff[0],
                "coefficient_1": coeff[1],
                "coefficient_2": coeff[2] if len(coeff) == 3 else "",
                "rms": rms,
            })

        primary = intercepts["linear_1_over_N_Nmin4"]
        window_shift = max(
            abs(intercepts[f"linear_1_over_N_Nmin{nmin}"] - primary)
            for nmin in range(5, 8)
        )
        coordinate_shift = abs(intercepts["linear_1_over_Nminus1"] - primary)
        curvature_shift = abs(intercepts["quadratic_1_over_N"] - primary)
        calibration_shift = 0.0
        if column in {"delta_phi", "delta_s", "delta_t2", "delta_t4"}:
            for calibration, suffix in (("stress", "stress"), ("current", "current")):
                y = np.array([float(row[f"{column}_{suffix}"]) for row in rows])
                coeff, rms = fit(n_all, y, "linear_1_over_N")
                calibration_shift = max(calibration_shift, abs(float(coeff[0]) - primary))
                model_rows.append({
                    "observable": label,
                    "calibration": calibration,
                    "model": "linear_1_over_N",
                    "nmin": 4,
                    "nmax": 9,
                    "intercept": coeff[0],
                    "coefficient_1": coeff[1],
                    "coefficient_2": "",
                    "rms": rms,
                })

        conservative = max(window_shift, coordinate_shift, curvature_shift, calibration_shift)
        summaries[column] = {
            "primary": primary,
            "window_shift": window_shift,
            "coordinate_shift": coordinate_shift,
            "curvature_shift": curvature_shift,
            "calibration_shift": calibration_shift,
            "conservative": conservative,
            "reference": reference,
            "reference_sigma": reference_sigma,
        }

    model_path = args.outdir / "extrapolation_models.csv"
    with model_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(model_rows[0]))
        writer.writeheader()
        writer.writerows(model_rows)

    comparison_path = args.outdir / "mc_comparison.csv"
    with comparison_path.open("w", newline="", encoding="utf-8") as handle:
        fields = [
            "observable", "extrapolated", "diagnostic_model_spread", "window_shift",
            "coordinate_shift", "curvature_shift", "calibration_shift", "reference",
            "reference_sigma", "difference", "relative_difference_percent", "reference_source",
        ]
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for column, (label, reference, reference_sigma, reference_source) in OBSERVABLES.items():
            item = summaries[column]
            difference = item["primary"] - reference
            writer.writerow({
                "observable": label,
                "extrapolated": item["primary"],
                "diagnostic_model_spread": item["conservative"],
                "window_shift": item["window_shift"],
                "coordinate_shift": item["coordinate_shift"],
                "curvature_shift": item["curvature_shift"],
                "calibration_shift": item["calibration_shift"],
                "reference": reference,
                "reference_sigma": reference_sigma,
                "difference": difference,
                "relative_difference_percent": 100.0 * difference / reference,
                "reference_source": reference_source,
            })

    print(f"wrote {model_path}")
    print(f"wrote {comparison_path}")


if __name__ == "__main__":
    main()
