#!/usr/bin/env python3
"""Paper-window 1/N fits of the computed SO(5) DQCP OPE coefficients.

The published fit used N_orb=5..9.  The paper does not tabulate its N_orb=5
coupling, so that point uses the locally reconstructed stress-tuned value
V/U=0.86429.  The output labels this provenance and reports window sensitivity.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path


HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
SIZES = (5, 6, 7, 8, 9)
BASE_TARGETS = {
    "f_phi_phi_s": (0.235, 0.008),
    "f_phi_phi_j": (0.771, 0.003),
    "f_phi_phi_t": (1.242, 0.007),
    "f_phi_phi_stress": (0.121, 0.008),
}
TARGETS = {
    **BASE_TARGETS,
    "f_phi_phi_s_over_f_phi_phi_t": (0.189210950081, 0.006528903959),
}


def read_point(norb: int) -> dict[str, float]:
    path = RESULTS / f"so5_dqcp_ope_nm{norb}.csv"
    with path.open(newline="", encoding="utf-8-sig") as handle:
        row = next(csv.DictReader(handle))
    values = {name: float(row[name]) for name in BASE_TARGETS}
    values["f_phi_phi_s_over_f_phi_phi_t"] = (
        values["f_phi_phi_s"] / values["f_phi_phi_t"]
    )
    return values


def solve(matrix: list[list[float]], vector: list[float]) -> list[float]:
    augmented = [row[:] + [value] for row, value in zip(matrix, vector)]
    size = len(vector)
    for column in range(size):
        pivot = max(range(column, size), key=lambda row: abs(augmented[row][column]))
        augmented[column], augmented[pivot] = augmented[pivot], augmented[column]
        scale = augmented[column][column]
        if abs(scale) < 1e-14:
            raise ValueError("singular least-squares normal matrix")
        augmented[column] = [value / scale for value in augmented[column]]
        for row in range(size):
            if row == column:
                continue
            factor = augmented[row][column]
            augmented[row] = [
                value - factor * pivot_value
                for value, pivot_value in zip(augmented[row], augmented[column])
            ]
    return [augmented[row][-1] for row in range(size)]


def polynomial_fit(xs: list[float], ys: list[float], degree: int) -> tuple[list[float], float]:
    columns = degree + 1
    normal = [
        [sum(x ** (row + column) for x in xs) for column in range(columns)]
        for row in range(columns)
    ]
    rhs = [sum(y * x**power for x, y in zip(xs, ys)) for power in range(columns)]
    coefficients = solve(normal, rhs)
    residuals = [
        y - sum(coefficient * x**power for power, coefficient in enumerate(coefficients))
        for x, y in zip(xs, ys)
    ]
    rmse = math.sqrt(sum(residual * residual for residual in residuals) / len(residuals))
    return coefficients, rmse


def build_rows() -> list[dict[str, str]]:
    points = {norb: read_point(norb) for norb in SIZES}
    xs = [1.0 / norb for norb in SIZES]
    rows: list[dict[str, str]] = []
    for quantity, (paper_value, paper_error) in TARGETS.items():
        ys = [points[norb][quantity] for norb in SIZES]
        linear, linear_rmse = polynomial_fit(xs, ys, 1)
        quadratic, quadratic_rmse = polynomial_fit(xs, ys, 2)
        loo_intercepts = []
        for omitted in range(len(SIZES)):
            loo_x = [x for index, x in enumerate(xs) if index != omitted]
            loo_y = [y for index, y in enumerate(ys) if index != omitted]
            coefficients, _ = polynomial_fit(loo_x, loo_y, 1)
            loo_intercepts.append(coefficients[0])
        linear_difference = linear[0] - paper_value
        convention_matched_paper = (
            math.sqrt(2.0) * paper_value
            if quantity == "f_phi_phi_stress"
            else paper_value
        )
        convention_matched_error = (
            math.sqrt(2.0) * paper_error
            if quantity == "f_phi_phi_stress"
            else paper_error
        )
        matched_difference = linear[0] - convention_matched_paper
        bootstrap_value = (
            0.293607856610
            if quantity == "f_phi_phi_s_over_f_phi_phi_t"
            else None
        )
        rows.append({
            "quantity": quantity,
            "sizes": ";".join(map(str, SIZES)),
            "status": "paper_window_reconstructed_n5_tuning",
            "linear_intercept": f"{linear[0]:.12g}",
            "linear_slope_1_over_n": f"{linear[1]:.12g}",
            "linear_rmse": f"{linear_rmse:.6g}",
            "quadratic_intercept": f"{quadratic[0]:.12g}",
            "quadratic_slope_1_over_n": f"{quadratic[1]:.12g}",
            "quadratic_slope_1_over_n2": f"{quadratic[2]:.12g}",
            "quadratic_rmse": f"{quadratic_rmse:.6g}",
            "loo_linear_intercept_min": f"{min(loo_intercepts):.12g}",
            "loo_linear_intercept_max": f"{max(loo_intercepts):.12g}",
            "paper_value": f"{paper_value:.12g}",
            "paper_error": f"{paper_error:.12g}",
            "linear_minus_paper": f"{linear_difference:.12g}",
            "difference_in_paper_error_units": f"{linear_difference / paper_error:.6g}",
            "convention_matched_paper_value": f"{convention_matched_paper:.12g}",
            "linear_minus_convention_matched_paper": f"{matched_difference:.12g}",
            "difference_in_convention_matched_error_units": f"{matched_difference / convention_matched_error:.6g}",
            "convention_note": (
                "Table-III stress value multiplied by sqrt(2) to match the paper's quoted Ward-identity C_T convention"
                if quantity == "f_phi_phi_stress"
                else "same convention as the tabulated paper target"
            ),
            "bootstrap_lambda19": "" if bootstrap_value is None else f"{bootstrap_value:.12g}",
            "linear_minus_bootstrap": "" if bootstrap_value is None else f"{linear[0] - bootstrap_value:.12g}",
            "note": "N=5 uses locally reconstructed stress-tuned V/U=0.86429; fit uncertainty and convention systematics are not included here",
        })
    return rows


def main() -> None:
    rows = build_rows()
    path = RESULTS / "dqcp_ope_finite_size_fits.csv"
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {len(rows)} fits to {path}")
    for row in rows:
        print(
            f"{row['quantity']}: linear={row['linear_intercept']} "
            f"quadratic={row['quadratic_intercept']} paper={row['paper_value']} "
            f"LOO=[{row['loo_linear_intercept_min']}, {row['loo_linear_intercept_max']}]"
        )


if __name__ == "__main__":
    main()
