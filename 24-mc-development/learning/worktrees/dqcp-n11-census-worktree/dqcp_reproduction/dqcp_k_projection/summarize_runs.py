#!/usr/bin/env python3

"""Build the compact low-N DQCP K-projection comparison tables."""

from __future__ import annotations

import csv
from pathlib import Path


ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
RUNS = (
    ("N4 explicit-V smoke", "smoke", RESULTS / "nm4_default" / "summary.csv"),
    ("N5 default", "default", RESULTS / "nm5_default" / "summary.csv"),
    (
        "N5 gradient sensitivity",
        "sensitivity",
        RESULTS / "nm5_gradient_sensitivity" / "summary.csv",
    ),
    ("N6 default", "default", RESULTS / "nm6_default" / "summary.csv"),
    ("N7 default", "default", RESULTS / "nm7_default" / "summary.csv"),
    ("N8 default", "default", RESULTS / "nm8_default" / "summary.csv"),
)


def read_one(path: Path) -> dict[str, str]:
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    if len(rows) != 1:
        raise ValueError(f"Expected one row in {path}, found {len(rows)}")
    row = rows[0]
    if row["model_id"] != "so5_dqcp_sp4_half_filled":
        raise ValueError(f"Model contamination in {path}: {row['model_id']}")
    if row["nf"] != "4" or float(row["filling"]) != 2.0:
        raise ValueError(f"DQCP model contract failed in {path}")
    return row


def build_comparison() -> list[dict[str, object]]:
    output: list[dict[str, object]] = []
    for run_name, role, path in RUNS:
        row = read_one(path)
        raw_leakage = float(row["vacuum_leakage_raw"])
        fitted_leakage = float(row["vacuum_leakage_improved"])
        output.append(
            {
                "run": run_name,
                "role": role,
                "model_id": row["model_id"],
                "nm": int(row["nm"]),
                "v_over_u": -float(row["v0"]) / float(row["u0"]),
                "candidate_count": int(row["generator_candidate_count"]),
                "fit_rank": int(row["generator_fit_rank"]),
                "fit_condition": float(row["generator_fit_condition"]),
                "condition_gate": row.get("generator_condition_gate", ""),
                "vacuum_leakage_raw": raw_leakage,
                "vacuum_leakage_fitted": fitted_leakage,
                "leakage_improvement_factor": raw_leakage / fitted_leakage,
                "phi_fidelity_raw": float(row["fidelity_phi_raw"]),
                "phi_fidelity_fitted": float(row["fidelity_phi_improved"]),
                "t_fidelity_raw": float(row["fidelity_t_raw"]),
                "t_fidelity_fitted": float(row["fidelity_t_improved"]),
                "delta_phi": float(row["delta_phi"]),
                "delta_s": float(row["delta_s"]),
                "delta_t": float(row["delta_t"]),
                "delta_stress": float(row["delta_stress"]),
                "k2_small_singlet": int(row["k2_singlet_threshold_count"]),
                "k2_small_vector": int(row["k2_vector_threshold_count"]),
                "k2_small_tensor": int(row["k2_tensor_threshold_count"]),
                "selected_generator": row["selected_generator"],
                "status": row["status"],
                "compute_seconds": float(row["compute_seconds"]),
            }
        )
    return output


def write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        raise ValueError("Cannot write an empty comparison")
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


def main() -> None:
    comparison = build_comparison()
    defaults = [row for row in comparison if row["role"] == "default"]
    if [row["nm"] for row in defaults] != [5, 6, 7, 8]:
        raise ValueError("Canonical default runs must be N=5 through N=8")
    if any(row["selected_generator"] != "fitted_dqcp_generator" for row in defaults):
        raise ValueError("A canonical DQCP fit unexpectedly failed its gate")
    sensitivity = next(row for row in comparison if row["role"] == "sensitivity")
    if sensitivity["selected_generator"] != "raw_dqcp_energy_density":
        raise ValueError("Ill-conditioned gradient sensitivity fit was not rejected")

    write_csv(RESULTS / "run_comparison.csv", comparison)
    write_csv(
        RESULTS / "model_boundary.csv",
        [
            {
                "property": "model_id",
                "so5_dqcp": "so5_dqcp_sp4_half_filled",
                "o5_vector_model": "o5_vector_six_flavour_nu1",
            },
            {"property": "fermion_flavours", "so5_dqcp": 4, "o5_vector_model": 6},
            {"property": "filling_nu", "so5_dqcp": 2, "o5_vector_model": 1},
            {
                "property": "particle_number",
                "so5_dqcp": "Ne=2*N_orb",
                "o5_vector_model": "Ne=N_orb",
            },
            {
                "property": "hamiltonian",
                "so5_dqcp": "GetDenIntTerms+GetPairIntTerms",
                "o5_vector_model": "density-gradient-field",
            },
            {
                "property": "generator_coefficients",
                "so5_dqcp": "fit only on DQCP states",
                "o5_vector_model": "fit only on O5-vector states",
            },
        ],
    )
    print(f"wrote {RESULTS / 'run_comparison.csv'}")
    print(f"wrote {RESULTS / 'model_boundary.csv'}")


if __name__ == "__main__":
    main()
