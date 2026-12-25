#!/usr/bin/env python3
"""Audit the two stress-OPE conventions against the paper's Ward C_T value."""

from __future__ import annotations

import csv
import math
from pathlib import Path


HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"


def main() -> None:
    with (RESULTS / "dqcp_ope_finite_size_fits.csv").open(
        newline="", encoding="utf-8-sig"
    ) as handle:
        fit = next(
            row for row in csv.DictReader(handle)
            if row["quantity"] == "f_phi_phi_stress"
        )

    delta_phi = 0.584
    table_value = 0.121
    fitted_component_value = float(fit["linear_intercept"])
    cases = (
        ("table_iii_literal", table_value, "Literal Table-III number in the printed Ward formula"),
        ("table_iii_times_sqrt2", math.sqrt(2.0) * table_value, "Unprinted sqrt(2) component conversion"),
        ("computed_n5_n9_component_fit", fitted_component_value, "Computed paper-window component convention"),
    )
    rows = []
    for label, coefficient, note in cases:
        ct = (3.0 * delta_phi / (4.0 * coefficient)) ** 2
        rows.append({
            "case": label,
            "delta_phi": f"{delta_phi:.12g}",
            "stress_ope": f"{coefficient:.12g}",
            "ct_from_printed_formula": f"{ct:.12g}",
            "ct_over_5_free_scalars": f"{ct / (5.0 * 1.5):.12g}",
            "paper_reported_ct": "6.561",
            "absolute_ct_difference": f"{abs(ct - 6.561):.12g}",
            "note": note,
        })

    path = RESULTS / "dqcp_ward_ct_audit.csv"
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {len(rows)} convention cases to {path}")


if __name__ == "__main__":
    main()
