#!/usr/bin/env python3
"""Merge independently computed SO(5) DQCP zero-weight symmetry sectors."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


OUTPUT_COLUMNS = [
    "rank", "delta", "energy", "energy_gap", "l2", "ell", "c2", "so5_rep",
    "particle_hole", "cartan_x1", "cartan_x2", "exchange_x", "rotation_y",
    "basis_dimension", "zero_weight_multiplicity", "max_h_residual",
]


def read_rows(paths: list[Path]) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for path in paths:
        with path.open(newline="", encoding="utf-8-sig") as handle:
            rows.extend(csv.DictReader(handle))
    return rows


def close(row: dict[str, str], ell: int, c2: float, parity: int) -> bool:
    return (
        int(row["ell"]) == ell
        and abs(float(row["c2"]) - c2) < 8e-4
        and int(row["particle_hole"]) == parity
    )


def merge(rows: list[dict[str, str]], energy_tolerance: float = 2e-7) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    if not rows:
        raise ValueError("no sector rows")
    rows.sort(key=lambda row: float(row["energy"]))
    vacuum_energy = float(rows[0]["energy"])
    current = next(row for row in rows if close(row, 1, 3.0, 1))
    stress = next(row for row in rows if close(row, 2, 0.0, 1))
    scale = (float(current["energy"]) - vacuum_energy) / 2.0
    if scale <= 0:
        raise ValueError("non-positive current calibration scale")

    raw: list[dict[str, str]] = []
    for row in rows:
        enriched = dict(row)
        gap = float(row["energy"]) - vacuum_energy
        enriched["energy_gap"] = f"{gap:.17g}"
        enriched["delta"] = f"{gap / scale:.17g}"
        raw.append(enriched)

    unique: list[dict[str, str]] = []
    for row in raw:
        match = next((
            level for level in unique
            if abs(float(row["energy"]) - float(level["energy"])) < energy_tolerance
            and abs(float(row["l2"]) - float(level["l2"])) < 8e-4
            and abs(float(row["c2"]) - float(level["c2"])) < 8e-4
            and row["particle_hole"] == level["particle_hole"]
        ), None)
        if match is None:
            level = dict(row)
            level["zero_weight_multiplicity"] = "1"
            level["max_h_residual"] = row["h_residual"]
            unique.append(level)
        else:
            match["zero_weight_multiplicity"] = str(int(match["zero_weight_multiplicity"]) + 1)
            match["max_h_residual"] = f"{max(float(match['max_h_residual']), float(row['h_residual'])):.17g}"

    unique.sort(key=lambda row: float(row["energy"]))
    for rank, row in enumerate(unique, start=1):
        row["rank"] = str(rank)

    stress_delta = (float(stress["energy"]) - vacuum_energy) / scale
    print(f"vacuum_energy={vacuum_energy:.12g} current_scale={scale:.12g} stress_delta={stress_delta:.9f}")
    return unique, raw


def write(path: Path, rows: list[dict[str, str]], columns: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sector_dir", type=Path)
    parser.add_argument("--expected-sectors", type=int, default=20)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    paths = sorted(args.sector_dir.glob("sector_*.csv"))
    if len(paths) != args.expected_sectors:
        raise SystemExit(f"expected {args.expected_sectors} sectors, found {len(paths)}")
    rows = read_rows(paths)
    unique, raw = merge(rows)
    write(args.out, unique, OUTPUT_COLUMNS)
    raw_path = args.out.with_name(args.out.stem + "_sector_states.csv")
    raw_columns = list(raw[0])
    write(raw_path, raw, raw_columns)
    print(f"wrote {len(unique)} unique levels to {args.out}")
    print(f"wrote {len(raw)} sector states to {raw_path}")


if __name__ == "__main__":
    main()
