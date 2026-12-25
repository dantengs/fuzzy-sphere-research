#!/usr/bin/env python3
"""Rank common coupling points by adjacent-size protected-spectrum stability.

For each common ``(u1, h1)`` point, sort the scans by ``nm`` and compute

    r_sym(N -> N') = 2 * (Delta(N') - Delta(N))
                       / (abs(Delta(N)) + abs(Delta(N')))

for each adjacent pair of available sizes and each of the four protected-scale
dimensions.  The reported score is the equal-weight RMS of all such symmetric
relative changes.  No external target values enter this calculation.
"""

from __future__ import annotations

import argparse
import csv
import math
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
from pathlib import Path
from typing import Iterable, Sequence


OBSERVABLES = (
    "delta_phi_protected",
    "delta_s_protected",
    "delta_t2_protected",
    "delta_t4_protected",
)
REQUIRED_COLUMNS = ("nm", "u1", "h1", "protected_valid", *OBSERVABLES)


@dataclass(frozen=True)
class Scan:
    path: Path
    nm: int
    rows: dict[tuple[Decimal, Decimal], dict[str, float]]


@dataclass(frozen=True)
class StabilityResult:
    u1: Decimal
    h1: Decimal
    score: float
    pair_scores: tuple[float, ...]
    values: tuple[dict[str, float], ...]
    symmetric_relative_changes: tuple[dict[str, float], ...]


def _parse_decimal(value: str, *, field: str, path: Path, line: int) -> Decimal:
    try:
        parsed = Decimal(value)
    except InvalidOperation as exc:
        raise ValueError(f"{path}:{line}: invalid {field}={value!r}") from exc
    if not parsed.is_finite():
        raise ValueError(f"{path}:{line}: non-finite {field}={value!r}")
    return parsed.normalize()


def _parse_finite_float(value: str, *, field: str, path: Path, line: int) -> float:
    try:
        parsed = float(value)
    except ValueError as exc:
        raise ValueError(f"{path}:{line}: invalid {field}={value!r}") from exc
    if not math.isfinite(parsed):
        raise ValueError(f"{path}:{line}: non-finite {field}={value!r}")
    if parsed == 0.0:
        raise ValueError(f"{path}:{line}: {field} must be nonzero for relative changes")
    return parsed


def load_scan(path: Path) -> Scan:
    """Load one scan, retaining only rows with ``protected_valid=true``."""

    rows: dict[tuple[Decimal, Decimal], dict[str, float]] = {}
    sizes: set[int] = set()
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise ValueError(f"{path}: missing CSV header")
        missing = [column for column in REQUIRED_COLUMNS if column not in reader.fieldnames]
        if missing:
            raise ValueError(f"{path}: missing columns: {', '.join(missing)}")

        for line, row in enumerate(reader, start=2):
            try:
                nm = int(row["nm"])
            except ValueError as exc:
                raise ValueError(f"{path}:{line}: invalid nm={row['nm']!r}") from exc
            sizes.add(nm)

            valid = row["protected_valid"].strip().lower()
            if valid not in {"true", "false"}:
                raise ValueError(
                    f"{path}:{line}: protected_valid must be true or false, got {row['protected_valid']!r}"
                )
            if valid == "false":
                continue

            key = (
                _parse_decimal(row["u1"], field="u1", path=path, line=line),
                _parse_decimal(row["h1"], field="h1", path=path, line=line),
            )
            if key in rows:
                raise ValueError(f"{path}:{line}: duplicate coupling point {key}")
            rows[key] = {
                observable: _parse_finite_float(
                    row[observable], field=observable, path=path, line=line
                )
                for observable in OBSERVABLES
            }

    if len(sizes) != 1:
        raise ValueError(f"{path}: expected exactly one nm value, found {sorted(sizes)}")
    if not rows:
        raise ValueError(f"{path}: contains no protected-valid rows")
    return Scan(path=path, nm=next(iter(sizes)), rows=rows)


def load_scans(paths: Iterable[Path]) -> list[Scan]:
    scans = sorted((load_scan(path) for path in paths), key=lambda scan: scan.nm)
    if len(scans) < 2:
        raise ValueError("at least two scan CSV files are required")
    sizes = [scan.nm for scan in scans]
    if len(set(sizes)) != len(sizes):
        raise ValueError(f"each scan must have a distinct nm value, found {sizes}")
    return scans


def score_scans(scans: Sequence[Scan]) -> list[StabilityResult]:
    """Return common coupling points sorted by equal-weight stability RMS."""

    if len(scans) < 2:
        raise ValueError("at least two scans are required")
    common = set(scans[0].rows)
    for scan in scans[1:]:
        common.intersection_update(scan.rows)
    if not common:
        raise ValueError("the protected-valid scans have no common (u1,h1) points")

    results: list[StabilityResult] = []
    for u1, h1 in common:
        values = tuple(scan.rows[(u1, h1)] for scan in scans)
        symmetric_relative_changes: list[dict[str, float]] = []
        pair_scores: list[float] = []
        all_squared: list[float] = []
        for left, right in zip(values, values[1:]):
            changes = {
                observable: 2.0
                * (right[observable] - left[observable])
                / (abs(left[observable]) + abs(right[observable]))
                for observable in OBSERVABLES
            }
            squared = [value * value for value in changes.values()]
            symmetric_relative_changes.append(changes)
            pair_scores.append(math.sqrt(sum(squared) / len(squared)))
            all_squared.extend(squared)
        results.append(
            StabilityResult(
                u1=u1,
                h1=h1,
                score=math.sqrt(sum(all_squared) / len(all_squared)),
                pair_scores=tuple(pair_scores),
                values=values,
                symmetric_relative_changes=tuple(symmetric_relative_changes),
            )
        )

    return sorted(results, key=lambda result: (result.score, result.u1, result.h1))


def output_columns(scans: Sequence[Scan]) -> list[str]:
    columns = ["rank", "u1", "h1", "stability_symmetric_relative_rms"]
    for left, right in zip(scans, scans[1:]):
        columns.append(f"pair_nm{left.nm}_nm{right.nm}_symmetric_relative_rms")
    for scan in scans:
        columns.extend(f"nm{scan.nm}_{observable}" for observable in OBSERVABLES)
    for left, right in zip(scans, scans[1:]):
        columns.extend(
            f"symmetric_relative_nm{left.nm}_nm{right.nm}_{observable}"
            for observable in OBSERVABLES
        )
    return columns


def result_row(
    rank: int, result: StabilityResult, scans: Sequence[Scan]
) -> dict[str, object]:
    row: dict[str, object] = {
        "rank": rank,
        "u1": str(result.u1),
        "h1": str(result.h1),
        "stability_symmetric_relative_rms": f"{result.score:.17g}",
    }
    for pair_index, (left, right) in enumerate(zip(scans, scans[1:])):
        row[f"pair_nm{left.nm}_nm{right.nm}_symmetric_relative_rms"] = (
            f"{result.pair_scores[pair_index]:.17g}"
        )
    for scan, values in zip(scans, result.values):
        for observable in OBSERVABLES:
            row[f"nm{scan.nm}_{observable}"] = f"{values[observable]:.17g}"
    for pair_index, (left, right) in enumerate(zip(scans, scans[1:])):
        for observable in OBSERVABLES:
            row[f"symmetric_relative_nm{left.nm}_nm{right.nm}_{observable}"] = (
                f"{result.symmetric_relative_changes[pair_index][observable]:.17g}"
            )
    return row


def write_results(path: Path, scans: Sequence[Scan], results: Sequence[StabilityResult]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    columns = output_columns(scans)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, lineterminator="\n")
        writer.writeheader()
        for rank, result in enumerate(results, start=1):
            writer.writerow(result_row(rank, result, scans))


def print_summary(
    scans: Sequence[Scan], results: Sequence[StabilityResult], output: Path, top: int
) -> None:
    sizes = ",".join(str(scan.nm) for scan in scans)
    print(f"sizes: {sizes}")
    print(f"common protected-valid points: {len(results)}")
    print(f"sorted CSV: {output}")
    print("rank  u1           h1           symmetric_relative_rms  pair_rms")
    for rank, result in enumerate(results[:top], start=1):
        pair_text = ",".join(f"{value:.8g}" for value in result.pair_scores)
        print(
            f"{rank:>4}  {str(result.u1):<12} {str(result.h1):<12} "
            f"{result.score:.8g}  {pair_text}"
        )


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scans", nargs="+", type=Path, help="scan CSV files (two or more)")
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("protected_stability.csv"),
        help="sorted output CSV (default: protected_stability.csv)",
    )
    parser.add_argument("--top", type=int, default=10, help="rows shown in terminal summary")
    args = parser.parse_args(argv)
    if len(args.scans) < 2:
        parser.error("at least two scan CSV files are required")
    if args.top < 1:
        parser.error("--top must be at least 1")
    return args


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    scans = load_scans(args.scans)
    results = score_scans(scans)
    write_results(args.output, scans, results)
    print_summary(scans, results, args.output, args.top)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
