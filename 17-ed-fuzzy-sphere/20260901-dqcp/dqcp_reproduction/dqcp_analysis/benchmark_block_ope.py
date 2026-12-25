"""Fail-closed correctness and resource benchmark for blocked SO(5) OPE runs.

The monolithic and blocked result CSVs are matched by ``nm``.  Every selected
row must contain the five scaling dimensions, four forward OPE coefficients,
and four backward OPE coefficients.  A comparison passes only when all values
are finite, all requested N values occur exactly once in both files, and every
configured numerical threshold is satisfied.

An optional resource CSV contains per-stage rows for both implementations.
Its required columns are ``variant`` (monolithic/blocked), ``stage``, ``nm``,
``wall_time_s``, ``peak_rss_bytes``, ``basis_dimension``, and ``nnz`` (common
aliases and explicit RSS units are accepted).  Wall times are summed; peak RSS,
basis dimension, and nnz are maximized.  Ratios therefore describe aggregate
stage work and peak per-stage size, not parallel critical-path time.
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


DIMENSIONS = (
    "delta_phi",
    "delta_s",
    "delta_t",
    "delta_j",
    "delta_stress",
)
OPE_COEFFICIENTS = (
    "f_phi_phi_s",
    "f_phi_phi_j",
    "f_phi_phi_t",
    "f_phi_phi_stress",
)
BACKWARD_FIELDS = {name: f"{name}_back" for name in OPE_COEFFICIENTS}
BASIS_FIELDS = (
    "basis_even_dim",
    "basis_phi00_dim",
    "basis_weight11_dim",
)

DEFAULT_DELTA_ATOL = 1e-8
DEFAULT_OPE_ATOL = 1e-8
DEFAULT_RTOL = 1e-8
DEFAULT_FORWARD_BACK_ATOL = 1e-8
DEFAULT_OUTPUT = Path("block_ope_benchmark.csv")

OUTPUT_COLUMNS = (
    "nm",
    "category",
    "quantity",
    "monolithic_value",
    "blocked_value",
    "signed_difference",
    "absolute_difference",
    "relative_difference",
    "tolerance",
    "monolithic_forward_back_error",
    "blocked_forward_back_error",
    "blocked_over_monolithic",
    "monolithic_over_blocked",
    "reduction_percent",
    "status",
    "note",
)

_VARIANT_ALIASES = {
    "monolithic": "monolithic",
    "mono": "monolithic",
    "original": "monolithic",
    "full": "monolithic",
    "whole": "monolithic",
    "blocked": "blocked",
    "block": "blocked",
    "sectorized": "blocked",
    "sectorised": "blocked",
    "sharded": "blocked",
}

_RESOURCE_ALIASES = {
    "wall_time_s": (
        "wall_time_s",
        "wall_seconds",
        "wall_time_seconds",
        "elapsed_s",
        "elapsed_seconds",
    ),
    "basis_dimension": ("basis_dimension", "basis_dim", "dimension"),
    "nnz": ("nnz", "nonzeros", "nonzero_count", "non_zero_count"),
}

_RSS_COLUMNS = {
    "peak_rss_bytes": 1.0,
    "max_rss_bytes": 1.0,
    "peak_rss_kib": 1024.0,
    "max_rss_kib": 1024.0,
    "peak_rss_mib": 1024.0**2,
    "max_rss_mib": 1024.0**2,
    "peak_rss_gib": 1024.0**3,
    "max_rss_gib": 1024.0**3,
    "peak_rss_tib": 1024.0**4,
    "max_rss_tib": 1024.0**4,
}


class BenchmarkInputError(ValueError):
    """Raised when an input cannot be compared without guessing."""


@dataclass(frozen=True)
class Thresholds:
    delta_atol: float = DEFAULT_DELTA_ATOL
    ope_atol: float = DEFAULT_OPE_ATOL
    rtol: float = DEFAULT_RTOL
    forward_back_atol: float = DEFAULT_FORWARD_BACK_ATOL

    def validate(self) -> None:
        for name, value in vars(self).items():
            if not math.isfinite(value) or value < 0:
                raise BenchmarkInputError(
                    f"Threshold {name} must be finite and non-negative, got {value!r}"
                )


@dataclass(frozen=True)
class BenchmarkResult:
    rows: list[dict[str, str]]
    passed: bool
    text: str


def _normalize_row(row: Mapping[str, object]) -> dict[str, str]:
    return {
        str(key).strip().lower(): "" if value is None else str(value).strip()
        for key, value in row.items()
        if key is not None
    }


def _read_csv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise BenchmarkInputError(f"CSV does not exist: {path}")
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise BenchmarkInputError(f"CSV has no header: {path}")
        rows = [_normalize_row(row) for row in reader]
    if not rows:
        raise BenchmarkInputError(f"CSV contains no data rows: {path}")
    return rows


def _finite_float(raw: object, *, field: str, context: str) -> float:
    text = "" if raw is None else str(raw).strip()
    if not text:
        raise BenchmarkInputError(f"Missing {field} in {context}")
    try:
        value = float(text)
    except ValueError as exc:
        raise BenchmarkInputError(f"Invalid {field}={text!r} in {context}") from exc
    if not math.isfinite(value):
        raise BenchmarkInputError(f"Non-finite {field}={text!r} in {context}")
    return value


def _nonnegative_float(raw: object, *, field: str, context: str) -> float:
    value = _finite_float(raw, field=field, context=context)
    if value < 0:
        raise BenchmarkInputError(f"Negative {field}={value!r} in {context}")
    return value


def _nm_value(raw: object, *, context: str) -> int:
    value = _finite_float(raw, field="nm", context=context)
    rounded = round(value)
    if not math.isclose(value, rounded, abs_tol=1e-12):
        raise BenchmarkInputError(f"nm must be integer-valued in {context}, got {raw!r}")
    return int(rounded)


def read_result_csv(path: Path, selected_nm: int | None = None) -> dict[int, dict[str, float]]:
    """Read one or more raw OPE result rows, indexed by N."""

    indexed: dict[int, dict[str, float]] = {}
    required = DIMENSIONS + OPE_COEFFICIENTS + tuple(BACKWARD_FIELDS.values())
    for row_number, row in enumerate(_read_csv(path), start=1):
        context = f"{path} data row {row_number}"
        nm = _nm_value(row.get("nm", ""), context=context)
        if selected_nm is not None and nm != selected_nm:
            continue
        if nm in indexed:
            raise BenchmarkInputError(f"Duplicate nm={nm} in {path}")
        values = {
            field: _finite_float(row.get(field, ""), field=field, context=context)
            for field in required
        }
        for field in BASIS_FIELDS:
            if row.get(field, ""):
                values[field] = _nonnegative_float(
                    row[field], field=field, context=context
                )
        indexed[nm] = values
    if selected_nm is not None and selected_nm not in indexed:
        raise BenchmarkInputError(f"nm={selected_nm} is absent from {path}")
    if not indexed:
        raise BenchmarkInputError(f"No selected result rows in {path}")
    return indexed


def _first_present(row: Mapping[str, str], names: Sequence[str]) -> tuple[str, str]:
    for name in names:
        value = row.get(name, "")
        if value:
            return name, value
    return "", ""


def _parse_duration(raw: str, *, field: str, context: str) -> float:
    text = raw.strip()
    if re.fullmatch(r"[+]?(?:\d+(?:\.\d*)?|\.\d+)", text):
        return _nonnegative_float(text, field=field, context=context)
    match = re.fullmatch(
        r"(?:(\d+)-)?(\d{1,2}):(\d{2}):(\d{2}(?:\.\d*)?)", text
    )
    if not match:
        raise BenchmarkInputError(
            f"Invalid {field}={text!r} in {context}; use seconds or [D-]HH:MM:SS"
        )
    days, hours, minutes, seconds = match.groups()
    if int(minutes) >= 60 or float(seconds) >= 60:
        raise BenchmarkInputError(f"Invalid duration {text!r} in {context}")
    return 86400 * int(days or 0) + 3600 * int(hours) + 60 * int(minutes) + float(seconds)


def _parse_human_rss(raw: str, *, context: str) -> float:
    match = re.fullmatch(
        r"\s*([+]?(?:\d+(?:\.\d*)?|\.\d+))\s*([kmgt](?:i?b)?|b|bytes?)\s*",
        raw,
        flags=re.IGNORECASE,
    )
    if not match:
        raise BenchmarkInputError(
            f"Ambiguous peak RSS {raw!r} in {context}; include K/M/G/T suffix or use an explicit unit column"
        )
    value = float(match.group(1))
    suffix = match.group(2).lower()
    factors = {
        "b": 1.0,
        "byte": 1.0,
        "bytes": 1.0,
        "k": 1024.0,
        "kb": 1024.0,
        "kib": 1024.0,
        "m": 1024.0**2,
        "mb": 1024.0**2,
        "mib": 1024.0**2,
        "g": 1024.0**3,
        "gb": 1024.0**3,
        "gib": 1024.0**3,
        "t": 1024.0**4,
        "tb": 1024.0**4,
        "tib": 1024.0**4,
    }
    return value * factors[suffix]


def _resource_value(row: Mapping[str, str], metric: str, *, context: str) -> float:
    if metric == "peak_rss_bytes":
        for column, factor in _RSS_COLUMNS.items():
            if row.get(column, ""):
                return _nonnegative_float(
                    row[column], field=column, context=context
                ) * factor
        _, raw = _first_present(row, ("peak_rss", "max_rss", "maxrss"))
        if raw:
            return _parse_human_rss(raw, context=context)
        raise BenchmarkInputError(f"Missing peak RSS in {context}")

    column, raw = _first_present(row, _RESOURCE_ALIASES[metric])
    if not raw:
        raise BenchmarkInputError(f"Missing {metric} in {context}")
    if metric == "wall_time_s":
        return _parse_duration(raw, field=column, context=context)
    return _nonnegative_float(raw, field=column, context=context)


def read_resource_csv(
    path: Path,
    compared_nm: Sequence[int],
    selected_nm: int | None = None,
) -> dict[int, dict[str, dict[str, float]]]:
    """Aggregate per-stage resources for both implementations and each N."""

    compared = set(compared_nm)
    aggregates: dict[int, dict[str, dict[str, float]]] = {}
    for row_number, row in enumerate(_read_csv(path), start=1):
        context = f"{path} data row {row_number}"
        variant_raw = row.get("variant") or row.get("method") or row.get("mode")
        variant = _VARIANT_ALIASES.get(str(variant_raw).strip().lower())
        if variant is None:
            raise BenchmarkInputError(
                f"Invalid or missing variant={variant_raw!r} in {context}"
            )
        stage = row.get("stage") or row.get("phase") or row.get("task")
        if not str(stage or "").strip():
            raise BenchmarkInputError(f"Missing stage in {context}")

        nm_raw = row.get("nm", "")
        if nm_raw:
            nm = _nm_value(nm_raw, context=context)
        elif len(compared) == 1:
            nm = next(iter(compared))
        else:
            raise BenchmarkInputError(f"Missing nm in multi-N resource row {context}")
        if selected_nm is not None and nm != selected_nm:
            continue
        if nm not in compared:
            raise BenchmarkInputError(
                f"Resource nm={nm} has no corresponding result comparison in {context}"
            )

        metrics = {
            metric: _resource_value(row, metric, context=context)
            for metric in ("wall_time_s", "peak_rss_bytes", "basis_dimension", "nnz")
        }
        variant_data = aggregates.setdefault(nm, {}).setdefault(
            variant,
            {
                "stage_count": 0.0,
                "wall_time_s": 0.0,
                "peak_rss_bytes": 0.0,
                "basis_dimension": 0.0,
                "nnz": 0.0,
            },
        )
        variant_data["stage_count"] += 1.0
        variant_data["wall_time_s"] += metrics["wall_time_s"]
        for metric in ("peak_rss_bytes", "basis_dimension", "nnz"):
            variant_data[metric] = max(variant_data[metric], metrics[metric])

    for nm in compared:
        variants = aggregates.get(nm, {})
        missing = {"monolithic", "blocked"} - set(variants)
        if missing:
            raise BenchmarkInputError(
                f"Resource CSV lacks {', '.join(sorted(missing))} rows for nm={nm}"
            )
    return aggregates


def _format(value: float | None) -> str:
    if value is None:
        return ""
    if math.isinf(value):
        return "inf" if value > 0 else "-inf"
    return format(value, ".15g")


def _ratio(numerator: float, denominator: float) -> float | None:
    if denominator == 0:
        return math.inf if numerator > 0 else None
    return numerator / denominator


def _base_row(
    nm: int,
    category: str,
    quantity: str,
    monolithic: float,
    blocked: float,
) -> dict[str, str]:
    difference = blocked - monolithic
    relative = _ratio(abs(difference), abs(monolithic))
    blocked_over = _ratio(blocked, monolithic)
    mono_over = _ratio(monolithic, blocked)
    reduction = None if blocked_over is None else 100.0 * (1.0 - blocked_over)
    return {
        "nm": str(nm),
        "category": category,
        "quantity": quantity,
        "monolithic_value": _format(monolithic),
        "blocked_value": _format(blocked),
        "signed_difference": _format(difference),
        "absolute_difference": _format(abs(difference)),
        "relative_difference": _format(relative),
        "tolerance": "",
        "monolithic_forward_back_error": "",
        "blocked_forward_back_error": "",
        "blocked_over_monolithic": _format(blocked_over),
        "monolithic_over_blocked": _format(mono_over),
        "reduction_percent": _format(reduction),
        "status": "info",
        "note": "",
    }


def compare_result_rows(
    nm: int,
    monolithic: Mapping[str, float],
    blocked: Mapping[str, float],
    thresholds: Thresholds,
) -> list[dict[str, str]]:
    """Build correctness and raw-basis rows for one N."""

    rows: list[dict[str, str]] = []
    for quantity in DIMENSIONS + OPE_COEFFICIENTS:
        mono_value = monolithic[quantity]
        blocked_value = blocked[quantity]
        row = _base_row(nm, "dimension" if quantity.startswith("delta_") else "ope", quantity, mono_value, blocked_value)
        atol = thresholds.delta_atol if quantity.startswith("delta_") else thresholds.ope_atol
        tolerance = atol + thresholds.rtol * abs(mono_value)
        passed = abs(blocked_value - mono_value) <= tolerance
        row["tolerance"] = _format(tolerance)
        row["status"] = "pass" if passed else "fail"
        row["note"] = "|blocked-monolithic| <= atol + rtol*|monolithic|"
        rows.append(row)

    for quantity in OPE_COEFFICIENTS:
        back_field = BACKWARD_FIELDS[quantity]
        mono_error = monolithic[quantity] - monolithic[back_field]
        blocked_error = blocked[quantity] - blocked[back_field]
        row = _base_row(
            nm,
            "forward_back",
            f"{quantity}_forward_back",
            mono_error,
            blocked_error,
        )
        passed = max(abs(mono_error), abs(blocked_error)) <= thresholds.forward_back_atol
        row["tolerance"] = _format(thresholds.forward_back_atol)
        row["monolithic_forward_back_error"] = _format(abs(mono_error))
        row["blocked_forward_back_error"] = _format(abs(blocked_error))
        row["status"] = "pass" if passed else "fail"
        row["note"] = "max absolute forward-backward closure error"
        rows.append(row)

    for field in BASIS_FIELDS:
        mono_present = field in monolithic
        blocked_present = field in blocked
        if mono_present != blocked_present:
            raise BenchmarkInputError(
                f"Raw basis field {field} is present in only one result for nm={nm}"
            )
        if mono_present:
            row = _base_row(
                nm, "result_basis", field, monolithic[field], blocked[field]
            )
            row["note"] = "reported by raw OPE result CSV"
            rows.append(row)
    return rows


def resource_rows(
    nm: int, resources: Mapping[str, Mapping[str, float]]
) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    labels = {
        "stage_count": "number of per-stage resource rows",
        "wall_time_s": "sum over stages; blocked/monolithic > 1 is slower",
        "peak_rss_bytes": "maximum over stages",
        "basis_dimension": "maximum over stages",
        "nnz": "maximum over stages",
    }
    for metric in ("stage_count", "wall_time_s", "peak_rss_bytes", "basis_dimension", "nnz"):
        row = _base_row(
            nm,
            "resource",
            metric,
            resources["monolithic"][metric],
            resources["blocked"][metric],
        )
        row["note"] = labels[metric]
        rows.append(row)
    return rows


def write_csv(path: Path, rows: Iterable[Mapping[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=OUTPUT_COLUMNS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def _human_bytes(value: float) -> str:
    units = ("B", "KiB", "MiB", "GiB", "TiB")
    unit = units[0]
    scaled = value
    for unit in units:
        if abs(scaled) < 1024 or unit == units[-1]:
            break
        scaled /= 1024
    return f"{scaled:.4g} {unit}"


def _resource_line(rows: Sequence[Mapping[str, str]], quantity: str) -> str | None:
    row = next(
        (r for r in rows if r["category"] == "resource" and r["quantity"] == quantity),
        None,
    )
    if row is None:
        return None
    mono = float(row["monolithic_value"])
    blocked = float(row["blocked_value"])
    blocked_over = row["blocked_over_monolithic"] or "n/a"
    mono_over = row["monolithic_over_blocked"] or "n/a"
    if quantity == "wall_time_s":
        return f"wall(sum): {mono:.6g}s -> {blocked:.6g}s; blocked/mono={blocked_over}x"
    if quantity == "peak_rss_bytes":
        return f"peak RSS: {_human_bytes(mono)} -> {_human_bytes(blocked)}; reduction={mono_over}x"
    label = "peak basis" if quantity == "basis_dimension" else "peak nnz"
    return f"{label}: {mono:.6g} -> {blocked:.6g}; reduction={mono_over}x"


def render_text(rows: Sequence[Mapping[str, str]]) -> str:
    lines: list[str] = []
    nms = sorted({int(row["nm"]) for row in rows})
    for nm in nms:
        selected = [row for row in rows if int(row["nm"]) == nm]
        checks = [row for row in selected if row["status"] in {"pass", "fail"}]
        failures = [row for row in checks if row["status"] == "fail"]
        max_abs = max((float(row["absolute_difference"]) for row in checks), default=0.0)
        status = "PASS" if not failures else "FAIL"
        lines.append(
            f"N={nm} {status}: checks={len(checks) - len(failures)}/{len(checks)}, "
            f"max_abs_difference={max_abs:.6g}"
        )
        if failures:
            lines.append("  failed: " + ", ".join(row["quantity"] for row in failures))
        for metric in ("wall_time_s", "peak_rss_bytes", "basis_dimension", "nnz"):
            resource = _resource_line(selected, metric)
            if resource:
                lines.append(f"  {resource}")
    overall_failures = sum(row["status"] == "fail" for row in rows)
    lines.append(f"overall={'PASS' if overall_failures == 0 else 'FAIL'}; failed_checks={overall_failures}")
    return "\n".join(lines)


def run_benchmark(
    monolithic_path: Path,
    blocked_path: Path,
    *,
    resource_path: Path | None = None,
    selected_nm: int | None = None,
    thresholds: Thresholds = Thresholds(),
) -> BenchmarkResult:
    thresholds.validate()
    monolithic = read_result_csv(monolithic_path, selected_nm)
    blocked = read_result_csv(blocked_path, selected_nm)
    mono_nms = set(monolithic)
    blocked_nms = set(blocked)
    if mono_nms != blocked_nms:
        raise BenchmarkInputError(
            f"N sets differ: monolithic={sorted(mono_nms)}, blocked={sorted(blocked_nms)}"
        )
    nms = sorted(mono_nms)
    resources = (
        read_resource_csv(resource_path, nms, selected_nm)
        if resource_path is not None
        else None
    )

    rows: list[dict[str, str]] = []
    for nm in nms:
        rows.extend(compare_result_rows(nm, monolithic[nm], blocked[nm], thresholds))
        if resources is not None:
            rows.extend(resource_rows(nm, resources[nm]))
    passed = all(row["status"] != "fail" for row in rows)
    return BenchmarkResult(rows=rows, passed=passed, text=render_text(rows))


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--monolithic", type=Path, required=True, help="raw whole-block OPE result CSV")
    parser.add_argument("--blocked", type=Path, required=True, help="blocked OPE result CSV")
    parser.add_argument("--resources", type=Path, help="optional per-stage resource CSV")
    parser.add_argument("--nm", type=int, help="compare only this N; default compares identical N sets")
    parser.add_argument("--output-csv", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--output-text", type=Path, help="also save the concise text report")
    parser.add_argument("--delta-atol", type=float, default=DEFAULT_DELTA_ATOL)
    parser.add_argument("--ope-atol", type=float, default=DEFAULT_OPE_ATOL)
    parser.add_argument("--rtol", type=float, default=DEFAULT_RTOL)
    parser.add_argument(
        "--forward-back-atol", type=float, default=DEFAULT_FORWARD_BACK_ATOL
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    thresholds = Thresholds(
        delta_atol=args.delta_atol,
        ope_atol=args.ope_atol,
        rtol=args.rtol,
        forward_back_atol=args.forward_back_atol,
    )
    try:
        result = run_benchmark(
            args.monolithic,
            args.blocked,
            resource_path=args.resources,
            selected_nm=args.nm,
            thresholds=thresholds,
        )
        write_csv(args.output_csv, result.rows)
        if args.output_text is not None:
            args.output_text.parent.mkdir(parents=True, exist_ok=True)
            args.output_text.write_text(result.text + "\n", encoding="utf-8")
    except (BenchmarkInputError, OSError) as exc:
        print(f"block OPE benchmark input failure: {exc}", file=sys.stderr)
        return 2

    print(result.text)
    print(f"CSV: {args.output_csv}")
    if args.output_text is not None:
        print(f"Text: {args.output_text}")
    return 0 if result.passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
