#!/usr/bin/env python3
"""Create hard low-N regression checks and finite-size OPE context rows."""

from __future__ import annotations

import csv
import math
from pathlib import Path


HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"
COLUMNS = [
    "model",
    "norb",
    "quantity",
    "computed",
    "reference",
    "abs_error",
    "tolerance",
    "status",
    "note",
]


def read_one(path: Path) -> dict[str, str]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return next(csv.DictReader(handle))


def read_all(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def check_row(model: str, norb: int, quantity: str, value: float, reference: float,
              tolerance: float, note: str) -> dict[str, str]:
    error = abs(value - reference)
    return {
        "model": model,
        "norb": str(norb),
        "quantity": quantity,
        "computed": f"{value:.12g}",
        "reference": f"{reference:.12g}",
        "abs_error": f"{error:.6g}",
        "tolerance": f"{tolerance:.6g}",
        "status": "pass" if error <= tolerance else "fail",
        "note": note,
    }


def context_row(model: str, norb: int, quantity: str, value: float, reference: float,
                note: str) -> dict[str, str]:
    row = check_row(model, norb, quantity, value, reference, float("inf"), note)
    row["tolerance"] = ""
    row["status"] = "finite_size_context"
    return row


def build() -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []

    complete_ising = RESULTS / "ising_table1_ope_n4_n8.csv"
    ising = read_all(complete_ising if complete_ising.exists() else RESULTS / "ising_low_n_ope.csv")
    ising_n4 = next(row for row in ising if row["nm"] == "4")
    rows.extend([
        check_row("ising_3d", 4, "delta_sigma", float(ising_n4["delta_sigma"]),
                  0.530, 5e-4, "Zhu et al. Table XI; stress sets Delta=3"),
        check_row("ising_3d", 4, "delta_epsilon", float(ising_n4["delta_epsilon"]),
                  1.382, 5e-4, "Zhu et al. Table XI; stress sets Delta=3"),
        check_row("ising_3d", 4, "max_h_residual", float(ising_n4["max_h_residual"]),
                  0.0, 1e-7, "Numerical eigensystem residual"),
        check_row("ising_3d", 4, "conjugacy_error", float(ising_n4["conjugacy_error"]),
                  0.0, 1e-10, "Forward/reverse density matrix elements"),
    ])

    ising_ope_reference = {
        "f_sigma_sigma_epsilon_density": 1.0539,
        "f_epsilon_epsilon_epsilon_composite_corrected": 1.5441,
        "f_sigma_sigma_epsilon_prime": 0.0529,
        "f_epsilon_epsilon_epsilon_prime_composite": 1.566,
        "f_sigma_prime_sigma_epsilon_density": 0.0515,
        "f_sigma_prime_sigma_epsilon_prime": 1.294,
        "f_sigma_prime_epsilon_sigma_prime_composite": 2.98,
        "f_sigma_sigma_stress": 0.3248,
        "f_sigma_prime_sigma_stress": -0.00007,
        "f_epsilon_epsilon_stress_composite": 0.8951,
        "f_stress_stress_epsilon_composite": 0.8658,
        "f_sigma_spin2_epsilon": 0.400,
        "f_sigma_spin2_epsilon_prime": 0.18256,
    }
    for source in ising:
        nm = int(source["nm"])
        for quantity, reference in ising_ope_reference.items():
            if quantity not in source or not math.isfinite(float(source[quantity])):
                continue
            rows.append(context_row(
                "ising_3d", nm, quantity, float(source[quantity]), reference,
                "Raw N<=8 value; the paper fit used its largest six N>=13 sizes",
            ))

    dqcp_dimensions = {
        6: {
            "delta_phi": 0.586,
            "delta_t": 1.463,
            "delta_j": 2.000,
            "delta_s": 2.937,
            "delta_stress": 3.000,
        },
        7: {
            "delta_phi": 0.583,
            "delta_t": 1.455,
            "delta_j": 2.000,
            "delta_s": 2.894,
            "delta_stress": 3.000,
        },
        8: {
            "delta_phi": 0.583,
            "delta_t": 1.452,
            "delta_j": 2.000,
            "delta_s": 2.865,
            "delta_stress": 3.000,
        },
        9: {
            "delta_phi": 0.584,
            "delta_t": 1.454,
            "delta_j": 2.000,
            "delta_s": 2.845,
            "delta_stress": 3.000,
        },
    }
    for nm, references in dqcp_dimensions.items():
        source = read_one(RESULTS / f"so5_dqcp_ope_nm{nm}.csv")
        for quantity, reference in references.items():
            rows.append(check_row(
                "so5_dqcp", nm, quantity, float(source[quantity]), reference, 6e-4,
                "Zhou et al. Table II; current/stress are calibration constraints",
            ))
        rows.extend([
            check_row("so5_dqcp", nm, "max_h_residual", float(source["max_h_residual"]),
                      0.0, 5e-7, "Numerical eigensystem residual"),
            check_row("so5_dqcp", nm, "conjugacy_error", float(source["conjugacy_error"]),
                      0.0, 1e-10, "Forward/reverse density matrix elements"),
        ])

    dqcp_ope_reference = {
        "f_phi_phi_s": 0.235,
        "f_phi_phi_j": 0.771,
        "f_phi_phi_t": 1.242,
        "f_phi_phi_stress": 0.121,
    }
    for nm in (4, 5, 6, 7, 8, 9):
        source = read_one(RESULTS / f"so5_dqcp_ope_nm{nm}.csv")
        for quantity, reference in dqcp_ope_reference.items():
            rows.append(context_row(
                "so5_dqcp", nm, quantity, float(source[quantity]), reference,
                "Single-size value versus the paper's N=5..9 linear extrapolation",
            ))
    return rows


def main() -> None:
    rows = build()
    path = RESULTS / "low_n_validation.csv"
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS)
        writer.writeheader()
        writer.writerows(rows)
    failures = [row for row in rows if row["status"] == "fail"]
    print(f"wrote {len(rows)} validation rows to {path}")
    print(f"hard checks: {sum(row['status'] == 'pass' for row in rows)} pass, {len(failures)} fail")
    if failures:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
