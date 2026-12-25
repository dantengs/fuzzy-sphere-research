#!/usr/bin/env python3
"""Summarize low-N SO(5) DQCP OPE sensitivity around the paper couplings."""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path
from typing import Mapping, Sequence


PAPER_V_OVER_U = {6: 0.8617, 7: 0.8717, 8: 0.8904}
QUANTITIES = (
    "delta_phi", "delta_s", "delta_t", "delta_stress",
    "f_phi_phi_s", "f_phi_phi_j", "f_phi_phi_t", "f_phi_phi_stress",
)


def read_point(path: Path) -> dict[str, object]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.DictReader(handle))
    if len(rows) != 1:
        raise ValueError(f"expected one OPE row in {path}, found {len(rows)}")
    row = rows[0]
    nm = int(row["nm"])
    vu = abs(float(row["v0"]))
    if nm not in PAPER_V_OVER_U:
        raise ValueError(f"no paper coupling for N={nm}")
    return {
        "path": str(path), "nm": nm, "v_over_u": vu,
        "offset_from_paper": vu - PAPER_V_OVER_U[nm],
        "is_paper_point": math.isclose(vu, PAPER_V_OVER_U[nm], abs_tol=5e-8),
        **{name: float(row[name]) for name in QUANTITIES},
    }


def comparison_rows(points: Sequence[Mapping[str, object]]) -> list[dict[str, str]]:
    output: list[dict[str, str]] = []
    for nm in sorted({int(point["nm"]) for point in points}):
        group = [point for point in points if int(point["nm"]) == nm]
        paper = next((point for point in group if bool(point["is_paper_point"])), None)
        if paper is None:
            raise ValueError(f"missing paper point for N={nm}")
        for point in sorted(group, key=lambda value: float(value["v_over_u"])):
            for name in QUANTITIES:
                value = float(point[name])
                paper_value = float(paper[name])
                difference = value - paper_value
                relative = difference / paper_value if not math.isclose(paper_value, 0.0) else math.nan
                output.append({
                    "nm": str(nm), "v_over_u": format(float(point["v_over_u"]), ".15g"),
                    "offset_from_paper": format(float(point["offset_from_paper"]), ".15g"),
                    "is_paper_point": str(bool(point["is_paper_point"])).lower(),
                    "quantity": name, "value": format(value, ".15g"),
                    "paper_value": format(paper_value, ".15g"),
                    "difference": format(difference, ".15g"),
                    "relative_difference": format(relative, ".15g"),
                })
    return output


def derivative_rows(points: Sequence[Mapping[str, object]]) -> list[dict[str, str]]:
    output: list[dict[str, str]] = []
    for nm in sorted({int(point["nm"]) for point in points}):
        group = [point for point in points if int(point["nm"]) == nm]
        lower = min(group, key=lambda point: abs(float(point["offset_from_paper"]) + 0.015))
        upper = min(group, key=lambda point: abs(float(point["offset_from_paper"]) - 0.015))
        span = float(upper["v_over_u"]) - float(lower["v_over_u"])
        if span <= 0:
            raise ValueError(f"invalid central-difference span for N={nm}")
        for name in QUANTITIES:
            derivative = (float(upper[name]) - float(lower[name])) / span
            paper = next(point for point in group if bool(point["is_paper_point"]))
            logarithmic = derivative / float(paper[name])
            output.append({
                "nm": str(nm), "quantity": name,
                "lower_v_over_u": format(float(lower["v_over_u"]), ".15g"),
                "upper_v_over_u": format(float(upper["v_over_u"]), ".15g"),
                "derivative": format(derivative, ".15g"),
                "logarithmic_derivative": format(logarithmic, ".15g"),
            })
    return output


def write(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args(argv)
    paths = sorted(args.root.glob("**/ope.csv"))
    if not paths:
        raise SystemExit("no ope.csv files found")
    points = [read_point(path) for path in paths]
    comparisons = comparison_rows(points)
    derivatives = derivative_rows(points)
    write(args.outdir / "vu_ope_sensitivity.csv", comparisons)
    write(args.outdir / "vu_ope_derivatives.csv", derivatives)
    print(f"points={len(points)} comparisons={len(comparisons)} derivatives={len(derivatives)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
