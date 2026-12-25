#!/usr/bin/env python3
"""Compare historical, cold-start, and warm-start Fitzpatrick O(5) runs.

The inputs may be individual ``generator_ope_comparison.csv`` files or
directories containing such files.  A file may contain one size or several
sizes.  For example::

    python compare_fitzpatrick_hotstart.py \
      --cold results_fitzpatrick_hotstart/cold \
      --warm results_fitzpatrick_hotstart/warm \
      --summary-csv results_fitzpatrick_hotstart/comparison_summary.csv

When ``--old`` is omitted, the historical N=6,7 files under
``results_fitzpatrick_final`` are used.  There is deliberately no fabricated
historical N=8 baseline: the report labels it ``no historical baseline``.
"""

from __future__ import annotations

import argparse
import csv
import math
import re
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Mapping, Sequence


CSV_NAME = "generator_ope_comparison.csv"
HERE = Path(__file__).resolve().parent

# Runtime and hot-start bookkeeping are expected to differ between cold and
# warm runs.  Everything else that can be parsed numerically is treated as a
# numerical result and checked for parity.
NON_PHYSICS_PREFIXES = (
    "eigensolve_seconds_",
    "seed_read_",
    "seed_write_",
    "warm_start_",
)
NON_PHYSICS_FIELDS = {
    "workspace_seconds",
    "eigensolve_seconds_total",
    "diagonalization_seconds_total",
    "compute_seconds",
    "max_h_residual",
    "resume_requested",
    "save_seed",
    "seed_noise",
}

# These depend on the single highest retained target state.  At a degenerate
# truncation boundary, cold and warm ARPACK runs may retain different members
# of the same high-energy multiplet even when every low-energy observable and
# K-projected subspace agrees.  Report them, but do not use them as a hard
# low-energy parity test.
CUTOFF_SENSITIVE_FIELDS = {
    "closure_margin_singlet",
    "closure_margin_vector",
    "closure_margin_t2",
}


@dataclass(frozen=True)
class Comparison:
    count: int
    max_abs: float
    max_rel: float
    worst_field: str
    failed_fields: tuple[str, ...]
    structural_mismatches: tuple[str, ...]

    @property
    def consistent(self) -> bool:
        return not self.failed_fields and not self.structural_mismatches


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--old",
        action="append",
        type=Path,
        metavar="PATH",
        help=(
            "Historical CSV or directory (repeatable). Defaults to "
            "results_fitzpatrick_final."
        ),
    )
    parser.add_argument(
        "--cold",
        action="append",
        type=Path,
        metavar="PATH",
        help="Cold-start CSV or directory (repeatable).",
    )
    parser.add_argument(
        "--warm",
        action="append",
        type=Path,
        metavar="PATH",
        help="Warm-start CSV or directory (repeatable).",
    )
    parser.add_argument(
        "--run-root",
        type=Path,
        default=HERE / "results_fitzpatrick_hotstart",
        help=(
            "Fallback discovery root when --cold or --warm is omitted. "
            "Paths containing 'cold' are cold runs; paths containing "
            "'warm', 'hot', or 'resume' are warm runs."
        ),
    )
    parser.add_argument(
        "--nms",
        default="6,7,8",
        help="Comma-separated orbital sizes to report (default: 6,7,8).",
    )
    parser.add_argument(
        "--atol",
        type=float,
        default=2e-8,
        help="Absolute numerical-parity tolerance (default: 2e-8).",
    )
    parser.add_argument(
        "--rtol",
        type=float,
        default=1e-10,
        help="Relative numerical-parity tolerance (default: 1e-10).",
    )
    parser.add_argument(
        "--summary-csv",
        type=Path,
        help="Optional destination for a one-row-per-N summary CSV.",
    )
    parser.add_argument(
        "--strict",
        action="store_true",
        help="Exit nonzero for missing cold/warm data or failed parity.",
    )
    args = parser.parse_args(argv)
    if args.atol < 0 or args.rtol < 0:
        parser.error("--atol and --rtol must be non-negative")
    try:
        args.nms = tuple(int(value.strip()) for value in args.nms.split(",") if value.strip())
    except ValueError as exc:
        parser.error(f"invalid --nms value: {exc}")
    if not args.nms:
        parser.error("--nms must contain at least one size")
    return args


def csv_files(path: Path) -> list[Path]:
    """Resolve one CLI input without guessing unrelated CSV file names."""
    path = path.expanduser().resolve()
    if path.is_file():
        if path.suffix.lower() != ".csv":
            raise ValueError(f"not a CSV file: {path}")
        return [path]
    if path.is_dir():
        direct = path / CSV_NAME
        if direct.is_file():
            return [direct]
        return sorted(path.rglob(CSV_NAME))
    raise FileNotFoundError(path)


def load_run(paths: Iterable[Path], label: str) -> dict[int, dict[str, str]]:
    rows: dict[int, dict[str, str]] = {}
    files: list[Path] = []
    for path in paths:
        files.extend(csv_files(path))
    for path in files:
        with path.open(newline="", encoding="utf-8-sig") as handle:
            reader = csv.DictReader(handle)
            if reader.fieldnames is None or "nm" not in reader.fieldnames:
                raise ValueError(f"{path} has no 'nm' column")
            for row in reader:
                if not row or not row.get("nm", "").strip():
                    continue
                nm = int(float(row["nm"]))
                if nm in rows:
                    raise ValueError(
                        f"duplicate N={nm} in {label} inputs; use one result per size"
                    )
                row["__source_path__"] = str(path)
                rows[nm] = row
    return rows


def discover_run_paths(root: Path, warm: bool) -> list[Path]:
    if not root.exists():
        return []
    wanted = ("warm", "hot", "resume") if warm else ("cold",)
    found = []
    for path in root.rglob(CSV_NAME):
        relative = str(path.relative_to(root)).lower()
        tokens = set(re.findall(r"[a-z0-9]+", relative))
        if any(word in tokens for word in wanted):
            found.append(path)
    return sorted(found)


def parse_numeric_vector(text: str) -> tuple[float, ...] | None:
    value = text.strip()
    if not value:
        return None
    parts = value.split(";")
    try:
        return tuple(float(part) for part in parts)
    except ValueError:
        return None


def is_physics_field(field: str) -> bool:
    return (
        field != "__source_path__"
        and field not in NON_PHYSICS_FIELDS
        and field not in CUTOFF_SENSITIVE_FIELDS
        and not field.startswith(NON_PHYSICS_PREFIXES)
    )


def scalar_difference(a: float, b: float) -> tuple[float, float]:
    if math.isnan(a) and math.isnan(b):
        return 0.0, 0.0
    if math.isinf(a) or math.isinf(b):
        return (0.0, 0.0) if a == b else (math.inf, math.inf)
    absolute = abs(a - b)
    scale = max(abs(a), abs(b), sys.float_info.min)
    return absolute, absolute / scale


def compare_rows(
    reference: Mapping[str, str],
    candidate: Mapping[str, str],
    *,
    atol: float,
    rtol: float,
) -> Comparison:
    common = sorted(set(reference) & set(candidate))
    max_abs = 0.0
    max_rel = 0.0
    worst_field = "-"
    failed: list[str] = []
    structural: list[str] = []
    count = 0
    for field in common:
        if not is_physics_field(field):
            continue
        left = parse_numeric_vector(reference[field])
        right = parse_numeric_vector(candidate[field])
        if left is None or right is None:
            # Non-numerical physics metadata (for example a Boolean acceptance
            # flag) should still agree, but hot-start bookkeeping was excluded.
            if reference[field].strip() != candidate[field].strip():
                structural.append(field)
            continue
        if len(left) != len(right):
            structural.append(f"{field}[length]")
            continue
        field_failed = False
        for index, (a, b) in enumerate(zip(left, right)):
            count += 1
            absolute, relative = scalar_difference(a, b)
            if absolute > max_abs:
                max_abs = absolute
                worst_field = field if len(left) == 1 else f"{field}[{index}]"
            max_rel = max(max_rel, relative)
            if absolute > atol + rtol * max(abs(a), abs(b)):
                field_failed = True
        if field_failed:
            failed.append(field)
    return Comparison(
        count=count,
        max_abs=max_abs,
        max_rel=max_rel,
        worst_field=worst_field,
        failed_fields=tuple(failed),
        structural_mismatches=tuple(structural),
    )


def number(row: Mapping[str, str] | None, field: str) -> float:
    if row is None:
        return math.nan
    values = parse_numeric_vector(row.get(field, ""))
    if values is None or len(values) != 1:
        return math.nan
    return values[0]


def text_value(row: Mapping[str, str] | None, field: str) -> str:
    if row is None:
        return "n/a"
    return row.get(field, "n/a").strip() or "n/a"


def safe_ratio(numerator: float, denominator: float) -> float:
    if not (math.isfinite(numerator) and math.isfinite(denominator)):
        return math.nan
    if denominator == 0:
        return math.inf if numerator > 0 else math.nan
    return numerator / denominator


def infidelity_reduction(raw: float, improved: float) -> float:
    return safe_ratio(abs(1.0 - raw), abs(1.0 - improved))


def fmt(value: float, precision: int = 6) -> str:
    if math.isnan(value):
        return "n/a"
    if math.isinf(value):
        return "inf" if value > 0 else "-inf"
    return f"{value:.{precision}g}"


def fmt_speedup(value: float) -> str:
    formatted = fmt(value)
    return formatted if formatted == "n/a" else formatted + "x"


def comparison_text(name: str, comparison: Comparison) -> str:
    verdict = "PASS" if comparison.consistent else "FAIL"
    details = (
        f"{name}: {verdict}; {comparison.count} numeric values, "
        f"max |diff|={fmt(comparison.max_abs)}, "
        f"max rel={fmt(comparison.max_rel)}, worst={comparison.worst_field}"
    )
    problems = comparison.failed_fields + comparison.structural_mismatches
    if problems:
        details += "; mismatches=" + ",".join(problems[:8])
        if len(problems) > 8:
            details += f" (+{len(problems) - 8} more)"
    return details


def build_summary_row(
    nm: int,
    old: Mapping[str, str] | None,
    cold: Mapping[str, str] | None,
    warm: Mapping[str, str] | None,
    cold_warm: Comparison | None,
    old_warm: Comparison | None,
) -> dict[str, object]:
    physical = warm or cold or old
    cold_solver = number(cold, "eigensolve_seconds_total")
    warm_solver = number(warm, "eigensolve_seconds_total")
    cold_total = number(cold, "compute_seconds")
    warm_total = number(warm, "compute_seconds")
    leak_raw = number(physical, "vacuum_leakage_raw")
    leak_improved = number(physical, "vacuum_leakage_improved")
    phi_raw = number(physical, "fidelity_phi_raw")
    phi_improved = number(physical, "fidelity_phi_improved")
    t2_raw = number(physical, "fidelity_t2_raw")
    t2_improved = number(physical, "fidelity_t2_improved")
    return {
        "nm": nm,
        "old_baseline_status": "available" if old is not None else "no historical baseline",
        "cold_status": "available" if cold is not None else "missing",
        "warm_status": "available" if warm is not None else "missing",
        "cold_warm_consistent": "" if cold_warm is None else cold_warm.consistent,
        "cold_warm_max_abs_diff": "" if cold_warm is None else cold_warm.max_abs,
        "cold_warm_max_rel_diff": "" if cold_warm is None else cold_warm.max_rel,
        "cold_warm_worst_field": "" if cold_warm is None else cold_warm.worst_field,
        "old_warm_consistent": "" if old_warm is None else old_warm.consistent,
        "old_warm_max_abs_diff": "" if old_warm is None else old_warm.max_abs,
        "old_warm_worst_field": "" if old_warm is None else old_warm.worst_field,
        "warm_start_sector_count": number(warm, "warm_start_sector_count"),
        "cold_eigensolve_seconds": cold_solver,
        "warm_eigensolve_seconds": warm_solver,
        "solver_speedup_cold_over_warm": safe_ratio(cold_solver, warm_solver),
        "cold_compute_seconds": cold_total,
        "warm_compute_seconds": warm_total,
        "total_speedup_cold_over_warm": safe_ratio(cold_total, warm_total),
        "cold_max_h_residual": number(cold, "max_h_residual"),
        "warm_max_h_residual": number(warm, "max_h_residual"),
        "generator_fit_accepted": text_value(physical, "generator_fit_accepted"),
        "d3singlet_bracketed": text_value(physical, "d3singlet_bracketed"),
        "cold_closure_margin_singlet": number(cold, "closure_margin_singlet"),
        "warm_closure_margin_singlet": number(warm, "closure_margin_singlet"),
        "cold_closure_margin_vector": number(cold, "closure_margin_vector"),
        "warm_closure_margin_vector": number(warm, "closure_margin_vector"),
        "cold_closure_margin_t2": number(cold, "closure_margin_t2"),
        "warm_closure_margin_t2": number(warm, "closure_margin_t2"),
        "vacuum_leakage_raw": leak_raw,
        "vacuum_leakage_improved": leak_improved,
        "vacuum_leakage_reduction": safe_ratio(abs(leak_raw), abs(leak_improved)),
        "fidelity_phi_raw": phi_raw,
        "fidelity_phi_improved": phi_improved,
        "phi_infidelity_reduction": infidelity_reduction(phi_raw, phi_improved),
        "fidelity_t2_raw": t2_raw,
        "fidelity_t2_improved": t2_improved,
        "t2_infidelity_reduction": infidelity_reduction(t2_raw, t2_improved),
        "lambda_s_raw": number(physical, "lambda_s_raw"),
        "lambda_s_k": number(physical, "lambda_s_k"),
        "lambda_t2_raw": number(physical, "lambda_t2_raw"),
        "lambda_t2_k": number(physical, "lambda_t2_k"),
    }


def write_summary(path: Path, rows: Sequence[Mapping[str, object]]) -> None:
    path = path.expanduser().resolve()
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    old_paths = args.old or [HERE / "results_fitzpatrick_final"]
    cold_paths = args.cold if args.cold is not None else discover_run_paths(args.run_root, False)
    warm_paths = args.warm if args.warm is not None else discover_run_paths(args.run_root, True)

    old_rows = load_run(old_paths, "old")
    cold_rows = load_run(cold_paths, "cold") if cold_paths else {}
    warm_rows = load_run(warm_paths, "warm") if warm_paths else {}

    summary: list[dict[str, object]] = []
    strict_failure = False
    print("Fitzpatrick O(5) cold/warm comparison")
    print(f"parity tolerance: atol={args.atol:g}, rtol={args.rtol:g}")
    for nm in args.nms:
        old = old_rows.get(nm)
        cold = cold_rows.get(nm)
        warm = warm_rows.get(nm)
        print(f"\nN={nm}")
        print("  historical baseline: " + ("available" if old else "no historical baseline"))
        print("  cold/warm data: " + ("available" if cold else "missing") + "/" + ("available" if warm else "missing"))

        cold_warm = None
        if cold is not None and warm is not None:
            cold_warm = compare_rows(cold, warm, atol=args.atol, rtol=args.rtol)
            print("  " + comparison_text("cold vs warm", cold_warm))
            strict_failure |= not cold_warm.consistent
        else:
            strict_failure = True

        old_warm = None
        newest = warm or cold
        if old is not None and newest is not None:
            old_warm = compare_rows(old, newest, atol=args.atol, rtol=args.rtol)
            print("  " + comparison_text("old vs newest", old_warm))
            strict_failure |= not old_warm.consistent

        row = build_summary_row(nm, old, cold, warm, cold_warm, old_warm)
        summary.append(row)
        print(
            "  speedup (cold/warm): solver="
            + fmt_speedup(float(row["solver_speedup_cold_over_warm"]))
            + ", total="
            + fmt_speedup(float(row["total_speedup_cold_over_warm"]))
        )
        print(
            "  generator acceptance: fit="
            + str(row["generator_fit_accepted"])
            + ", d3 bracket="
            + str(row["d3singlet_bracketed"])
        )
        print(
            "  raw -> improved: leakage "
            + fmt(float(row["vacuum_leakage_raw"]))
            + " -> "
            + fmt(float(row["vacuum_leakage_improved"]))
            + "; F_phi "
            + fmt(float(row["fidelity_phi_raw"]))
            + " -> "
            + fmt(float(row["fidelity_phi_improved"]))
            + "; F_T2 "
            + fmt(float(row["fidelity_t2_raw"]))
            + " -> "
            + fmt(float(row["fidelity_t2_improved"]))
        )
        print(
            "  OPE: lambda_S "
            + fmt(float(row["lambda_s_raw"]))
            + " -> "
            + fmt(float(row["lambda_s_k"]))
            + "; lambda_T2 "
            + fmt(float(row["lambda_t2_raw"]))
            + " -> "
            + fmt(float(row["lambda_t2_k"]))
        )
        print(
            "  cutoff closure cold -> warm: S "
            + fmt(float(row["cold_closure_margin_singlet"]))
            + " -> "
            + fmt(float(row["warm_closure_margin_singlet"]))
            + "; vector "
            + fmt(float(row["cold_closure_margin_vector"]))
            + " -> "
            + fmt(float(row["warm_closure_margin_vector"]))
            + "; T2 "
            + fmt(float(row["cold_closure_margin_t2"]))
            + " -> "
            + fmt(float(row["warm_closure_margin_t2"]))
        )

    if args.summary_csv:
        write_summary(args.summary_csv, summary)
        print(f"\nsummary CSV: {args.summary_csv.expanduser().resolve()}")
    return 2 if args.strict and strict_failure else 0


if __name__ == "__main__":
    raise SystemExit(main())
