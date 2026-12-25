#!/usr/bin/env python3
"""Build a paper-ordered audit table for all 13 Hu-He-Zhu Ising OPEs.

The available local sizes (N=4,6,8) are deliberately reported as raw
finite-size matrix-element estimates.  The linear 1/N intercept is a diagnostic
only: the paper fitted its largest six sizes, N=13..18 (or up to N=48 when DMRG
was available), so these low-N intercepts are not paper reproductions.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path


HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"

TARGETS = (
    ("f_sigma_sigma_epsilon", "S25", "f_sigma_sigma_epsilon_density", "n_z(l=0)", "raw_estimator_evaluated_N4_N8"),
    ("f_epsilon_epsilon_epsilon", "S28", "f_epsilon_epsilon_epsilon_composite_corrected", "O_epsilon(l=0), corrected numerator", "raw_estimator_evaluated_N4_N8_legacy_mixed_operator_retained_do_not_fit"),
    ("f_sigma_sigma_epsilon_prime", "S29", "f_sigma_sigma_epsilon_prime", "n_z(l=0)", "raw_estimator_evaluated_N4_N8"),
    ("f_epsilon_epsilon_epsilon_prime", "S29-S31", "f_epsilon_epsilon_epsilon_prime_composite", "O_epsilon(l=0)", "raw_estimator_evaluated_N4_N8"),
    ("f_sigma_prime_sigma_epsilon", "S29", "f_sigma_prime_sigma_epsilon_density", "n_z(l=0)", "raw_estimator_evaluated_N6_N8_N4_state_unavailable"),
    ("f_sigma_prime_sigma_epsilon_prime", "S32", "f_sigma_prime_sigma_epsilon_prime", "n_z(l=0)", "raw_estimator_evaluated_N6_N8_N4_state_unavailable"),
    ("f_sigma_prime_epsilon_sigma_prime", "S32", "f_sigma_prime_epsilon_sigma_prime_composite", "O_epsilon(l=0)", "raw_estimator_evaluated_N6_N8_N4_state_unavailable"),
    ("f_sigma_sigma_stress", "S33", "f_sigma_sigma_stress", "n_z(l=2)", "raw_estimator_evaluated_N4_N8"),
    ("f_sigma_prime_sigma_stress", "S34", "signed_f_sigma_prime_sigma_stress", "n_z(l=2), Table-I phase convention", "signed_estimator_evaluated_N6_N8_not_paper_extrapolation"),
    ("f_epsilon_epsilon_stress", "S37", "f_epsilon_epsilon_stress_composite", "O_epsilon(l=2)", "paper_selected_Oepsilon_l2_estimator_implemented_and_evaluated_N4_N8_improvement_ambiguity"),
    ("f_stress_epsilon_stress", "S38", "f_stress_stress_epsilon_composite", "O_epsilon(l=0)", "raw_estimator_evaluated_N4_N8"),
    ("f_sigma_epsilon_sigma_spin2", "S35", "f_sigma_spin2_epsilon", "n_z(l=2)", "raw_estimator_evaluated_N4_N8"),
    ("f_sigma_epsilon_prime_sigma_spin2", "S36", "f_sigma_spin2_epsilon_prime", "n_z(l=2)", "raw_estimator_evaluated_N4_N8"),
)


def read_rows(path: Path) -> dict[int, dict[str, str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return {int(row["nm"]): row for row in csv.DictReader(handle)}


def read_reference(path: Path) -> dict[str, tuple[float, float]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return {
            row["quantity"]: (float(row["value"]), float(row["error"]))
            for row in csv.DictReader(handle)
        }


def finite(value: str) -> float | None:
    number = float(value)
    return number if math.isfinite(number) else None


def linear_intercept(points: list[tuple[float, float]]) -> float | None:
    if len(points) < 2:
        return None
    sx = sum(x for x, _ in points)
    sy = sum(y for _, y in points)
    sxx = sum(x * x for x, _ in points)
    sxy = sum(x * y for x, y in points)
    count = len(points)
    denominator = count * sxx - sx * sx
    if abs(denominator) < 1e-14:
        return None
    slope = (count * sxy - sx * sy) / denominator
    return (sy - slope * sx) / count


def main() -> None:
    raw = read_rows(RESULTS / "ising_table1_ope_n4_n8.csv")
    reference = read_reference(HERE / "reference" / "ising_published_ope.csv")
    sizes = (4, 6, 8)
    output = []
    for index, (quantity, equation, column, estimator, status) in enumerate(TARGETS, 1):
        paper_value, paper_error = reference[quantity]
        values = {size: finite(raw[size][column]) for size in sizes}
        points = [(1.0 / size, value) for size, value in values.items() if value is not None]
        intercept = linear_intercept(points)
        output.append({
            "paper_index": index,
            "quantity": quantity,
            "paper_equation": equation,
            "selected_estimator_column": column,
            "microscopic_operator": estimator,
            "n4": "" if values[4] is None else f"{values[4]:.12g}",
            "n6": "" if values[6] is None else f"{values[6]:.12g}",
            "n8": "" if values[8] is None else f"{values[8]:.12g}",
            "low_n_linear_1_over_n_intercept": "" if intercept is None else f"{intercept:.12g}",
            "paper_value": f"{paper_value:.12g}",
            "paper_error": f"{paper_error:.12g}",
            "coverage_status": status,
            "interpretation": "raw_Nle8_diagnostic_not_paper_fit",
            "paper_fit_window": "largest_six_N13_to_N18_or_DMRG_to_N48",
        })

    path = RESULTS / "ising_table1_reproduction_nle8.csv"
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(output[0]))
        writer.writeheader()
        writer.writerows(output)
    print(f"wrote {len(output)}/13 paper-ordered OPE rows to {path}")


if __name__ == "__main__":
    main()
