"""Compare the published and computed SO(5) DQCP N=10 full spectra.

Matching is deliberately fixed before looking at residuals: within each
``(representation, spin, parity)`` group, both spectra are sorted by energy and
the k-th reference level is paired with the k-th computed level.  This ordinal
rule prevents post-hoc nearest-neighbour cherry-picking.
"""

from __future__ import annotations

import argparse
import csv
import math
import re
from collections import defaultdict
from pathlib import Path
from typing import Iterable, Mapping, Sequence


HERE = Path(__file__).resolve().parent
DEFAULT_REFERENCE = HERE / "reference" / "fuzzy_norb10_full_spectrum.csv"
DEFAULT_COMPUTED = HERE / "results" / "so5_nm10_full_spectrum.csv"
DEFAULT_OUTPUT = HERE / "results" / "so5_nm10_full_spectrum_comparison.csv"
DEFAULT_SUMMARY = HERE / "results" / "so5_nm10_full_spectrum_summary.csv"

# Casimirs use the convention in the FuzzifiED SO(5) calculation.  In
# particular, the high representations requested for the N=10 comparison are
# 81 (C2=10) and 91 (C2=20).
C2_TO_REPRESENTATION = {
    0: "1",
    2: "5",
    3: "10",
    5: "14",
    6: "35",
    8: "35prime",
    9: "30",
    10: "81",
    14: "55",
    20: "91",
}

COMPARISON_COLUMNS = [
    "match_status",
    "match_rule",
    "representation",
    "spin",
    "parity",
    "energy_ordinal",
    "match_id",
    "reference_row_index",
    "reference_delta",
    "reference_classification",
    "reference_classification_label",
    "computed_row_index",
    "computed_delta",
    "computed_classification",
    "delta_residual",
    "abs_delta_residual",
    "residual_percent",
]

SUMMARY_COLUMNS = [
    "representation",
    "spin",
    "parity",
    "reference_count",
    "computed_count",
    "matched_count",
    "missing_count",
    "extra_count",
    "mean_delta_residual",
    "mean_abs_delta_residual",
    "rms_delta_residual",
    "max_abs_delta_residual",
    "mean_abs_residual_percent",
]

_REPRESENTATION_ALIASES = {
    "35'": "35prime",
    "35p": "35prime",
    "35prime": "35prime",
}


def _first_present(row: Mapping[str, str], names: Sequence[str]) -> str:
    for name in names:
        value = row.get(name, "")
        if value is not None and str(value).strip():
            return str(value).strip()
    return ""


def _integer_value(raw: str, field: str) -> int:
    try:
        value = float(raw)
    except ValueError as exc:
        raise ValueError(f"Invalid {field} value {raw!r}") from exc
    integer = round(value)
    if not math.isfinite(value) or not math.isclose(value, integer, abs_tol=1e-9):
        raise ValueError(f"Expected integer-valued {field}, got {raw!r}")
    return integer


def _representation_from_c2(raw: str) -> str:
    c2 = _integer_value(raw, "C2")
    try:
        return C2_TO_REPRESENTATION[c2]
    except KeyError as exc:
        known = ", ".join(str(value) for value in sorted(C2_TO_REPRESENTATION))
        raise ValueError(f"Unsupported SO(5) C2={c2}; supported values: {known}") from exc


def normalize_representation(raw: str = "", c2_raw: str = "") -> str:
    """Return the canonical representation dimension.

    Accepted high-representation forms include ``81``, ``81(C2=10)``,
    ``C2=10``, ``91``, ``91(C2=20)``, and a separate ``c2`` column.
    """

    text = str(raw or "").strip().replace("′", "'")
    compact = re.sub(r"\s+", "", text).lower()

    embedded_c2_match = re.search(r"c2=([+-]?(?:\d+(?:\.\d*)?|\.\d+))", compact)
    embedded_rep_match = re.match(r"^(\d+)(?:\.0+)?(?:\(|$)", compact)

    explicit_rep = ""
    if compact in _REPRESENTATION_ALIASES:
        explicit_rep = _REPRESENTATION_ALIASES[compact]
    elif embedded_rep_match:
        explicit_rep = str(int(embedded_rep_match.group(1)))
    elif compact and not compact.startswith("c2="):
        raise ValueError(f"Unsupported SO(5) representation {raw!r}")

    c2_rep = ""
    if c2_raw:
        c2_rep = _representation_from_c2(str(c2_raw).strip())
    if embedded_c2_match:
        embedded_c2_rep = _representation_from_c2(embedded_c2_match.group(1))
        if c2_rep and c2_rep != embedded_c2_rep:
            raise ValueError(
                f"Conflicting C2 values in representation={raw!r} and c2={c2_raw!r}"
            )
        c2_rep = embedded_c2_rep
    elif compact.startswith("c2="):
        c2_rep = _representation_from_c2(compact.split("=", 1)[1])

    if explicit_rep and c2_rep and explicit_rep != c2_rep:
        raise ValueError(
            f"Representation {explicit_rep} conflicts with its C2 representation {c2_rep}"
        )
    canonical = explicit_rep or c2_rep
    if not canonical:
        raise ValueError("Missing SO(5) representation (or C2)")
    return canonical


def normalize_spin(raw: str) -> str:
    return str(_integer_value(str(raw).strip(), "spin"))


def normalize_parity(raw: str) -> str:
    text = str(raw).strip().lower()
    if text in {"+", "+1", "1", "even", "plus"}:
        return "+"
    if text in {"-", "-1", "odd", "minus"}:
        return "-"
    raise ValueError(f"Unsupported parity {raw!r}; expected +/-, +/-1, or even/odd")


def _delta_value(raw: str) -> float:
    try:
        value = float(raw)
    except ValueError as exc:
        raise ValueError(f"Invalid delta value {raw!r}") from exc
    if not math.isfinite(value):
        raise ValueError(f"Delta must be finite, got {raw!r}")
    return value


def read_spectrum(path: Path, *, reference: bool) -> list[dict[str, object]]:
    """Read and normalize a reference or computed spectrum CSV."""

    if not path.is_file():
        raise FileNotFoundError(f"Spectrum CSV does not exist: {path}")

    rows: list[dict[str, object]] = []
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise ValueError(f"CSV has no header: {path}")
        for source_index, source in enumerate(reader, start=1):
            representation_raw = _first_present(
                source, ("representation", "so5_rep", "rep")
            )
            c2_raw = _first_present(source, ("c2", "C2", "casimir", "so5_c2"))
            spin_raw = _first_present(source, ("spin", "ell", "l"))
            parity_raw = _first_present(
                source, ("parity", "particle_hole", "particle_hole_parity")
            )
            delta_raw = _first_present(
                source, ("delta", "scaling_dimension", "energy", "dimension")
            )
            if not spin_raw or not parity_raw or not delta_raw:
                raise ValueError(
                    f"Missing spin/parity/delta in {path} data row {source_index}"
                )

            classification = _first_present(
                source, ("classification", "paper_classification", "state_class")
            )
            if reference and classification not in {"I", "P", "D", "U"}:
                raise ValueError(
                    f"Reference classification must be I/P/D/U in {path} data row "
                    f"{source_index}, got {classification!r}"
                )

            rows.append(
                {
                    "source_index": source_index,
                    "row_index": _first_present(
                        source, ("row_index", "level_index", "index", "id")
                    )
                    or str(source_index),
                    "representation": normalize_representation(
                        representation_raw, c2_raw
                    ),
                    "spin": normalize_spin(spin_raw),
                    "parity": normalize_parity(parity_raw),
                    "delta": _delta_value(delta_raw),
                    "classification": classification,
                    "classification_label": _first_present(
                        source, ("classification_label", "paper_label", "label")
                    ),
                }
            )
    return rows


def _group_spectrum(
    rows: Iterable[dict[str, object]],
) -> dict[tuple[str, str, str], list[dict[str, object]]]:
    grouped: dict[tuple[str, str, str], list[dict[str, object]]] = defaultdict(list)
    for row in rows:
        key = (str(row["representation"]), str(row["spin"]), str(row["parity"]))
        grouped[key].append(row)
    for group in grouped.values():
        group.sort(key=lambda row: (float(row["delta"]), int(row["source_index"])))
    return dict(grouped)


def _group_sort_key(key: tuple[str, str, str]) -> tuple[int, int, int, str]:
    representation, spin, parity = key
    rep_number_match = re.match(r"\d+", representation)
    rep_number = int(rep_number_match.group()) if rep_number_match else 10**9
    return (rep_number, int(spin), 0 if parity == "+" else 1, representation)


def _format_number(value: float | None) -> str:
    if value is None:
        return ""
    return format(value, ".15g")


def compare_spectra(
    reference_rows: Iterable[dict[str, object]],
    computed_rows: Iterable[dict[str, object]],
) -> list[dict[str, str]]:
    """Compare spectra using a fixed group-and-energy-ordinal assignment."""

    reference_groups = _group_spectrum(reference_rows)
    computed_groups = _group_spectrum(computed_rows)
    keys = sorted(set(reference_groups) | set(computed_groups), key=_group_sort_key)
    comparison: list[dict[str, str]] = []

    for key in keys:
        representation, spin, parity = key
        references = reference_groups.get(key, [])
        computations = computed_groups.get(key, [])
        count = max(len(references), len(computations))
        for offset in range(count):
            ordinal = offset + 1
            reference = references[offset] if offset < len(references) else None
            computed = computations[offset] if offset < len(computations) else None
            if reference is not None and computed is not None:
                status = "matched"
                residual = float(computed["delta"]) - float(reference["delta"])
                abs_residual = abs(residual)
                reference_delta = float(reference["delta"])
                residual_percent = (
                    100.0 * residual / reference_delta
                    if not math.isclose(reference_delta, 0.0, abs_tol=1e-15)
                    else None
                )
            elif reference is not None:
                status = "missing"
                residual = abs_residual = residual_percent = None
            else:
                status = "extra"
                residual = abs_residual = residual_percent = None

            comparison.append(
                {
                    "match_status": status,
                    "match_rule": "group_energy_ordinal",
                    "representation": representation,
                    "spin": spin,
                    "parity": parity,
                    "energy_ordinal": str(ordinal),
                    "match_id": f"rep={representation}|spin={spin}|parity={parity}|n={ordinal}",
                    "reference_row_index": str(reference["row_index"]) if reference else "",
                    "reference_delta": _format_number(
                        float(reference["delta"]) if reference else None
                    ),
                    "reference_classification": (
                        str(reference["classification"]) if reference else ""
                    ),
                    "reference_classification_label": (
                        str(reference["classification_label"]) if reference else ""
                    ),
                    "computed_row_index": str(computed["row_index"]) if computed else "",
                    "computed_delta": _format_number(
                        float(computed["delta"]) if computed else None
                    ),
                    "computed_classification": (
                        str(computed["classification"]) if computed else ""
                    ),
                    "delta_residual": _format_number(residual),
                    "abs_delta_residual": _format_number(abs_residual),
                    "residual_percent": _format_number(residual_percent),
                }
            )
    return comparison


def _summary_row(
    representation: str,
    spin: str,
    parity: str,
    rows: Sequence[Mapping[str, str]],
) -> dict[str, str]:
    residuals = [
        float(row["delta_residual"])
        for row in rows
        if row["match_status"] == "matched"
    ]
    percentages = [
        abs(float(row["residual_percent"]))
        for row in rows
        if row["match_status"] == "matched" and row["residual_percent"]
    ]
    matched = sum(row["match_status"] == "matched" for row in rows)
    missing = sum(row["match_status"] == "missing" for row in rows)
    extra = sum(row["match_status"] == "extra" for row in rows)

    def mean(values: Sequence[float]) -> float | None:
        return sum(values) / len(values) if values else None

    return {
        "representation": representation,
        "spin": spin,
        "parity": parity,
        "reference_count": str(matched + missing),
        "computed_count": str(matched + extra),
        "matched_count": str(matched),
        "missing_count": str(missing),
        "extra_count": str(extra),
        "mean_delta_residual": _format_number(mean(residuals)),
        "mean_abs_delta_residual": _format_number(mean([abs(x) for x in residuals])),
        "rms_delta_residual": _format_number(
            math.sqrt(sum(x * x for x in residuals) / len(residuals))
            if residuals
            else None
        ),
        "max_abs_delta_residual": _format_number(
            max((abs(x) for x in residuals), default=None)
        ),
        "mean_abs_residual_percent": _format_number(mean(percentages)),
    }


def summarize_comparison(
    comparison: Sequence[Mapping[str, str]],
) -> list[dict[str, str]]:
    grouped: dict[tuple[str, str, str], list[Mapping[str, str]]] = defaultdict(list)
    for row in comparison:
        grouped[(row["representation"], row["spin"], row["parity"])].append(row)

    summaries = [
        _summary_row(*key, grouped[key])
        for key in sorted(grouped, key=_group_sort_key)
    ]
    summaries.append(_summary_row("ALL", "ALL", "ALL", comparison))
    return summaries


def write_rows(path: Path, columns: Sequence[str], rows: Iterable[Mapping[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def run_comparison(
    reference_path: Path,
    computed_path: Path,
    output_path: Path,
    summary_path: Path,
) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    reference_rows = read_spectrum(reference_path, reference=True)
    computed_rows = read_spectrum(computed_path, reference=False)
    comparison = compare_spectra(reference_rows, computed_rows)
    summaries = summarize_comparison(comparison)
    write_rows(output_path, COMPARISON_COLUMNS, comparison)
    write_rows(summary_path, SUMMARY_COLUMNS, summaries)
    return comparison, summaries


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, default=DEFAULT_REFERENCE)
    parser.add_argument("--computed", type=Path, default=DEFAULT_COMPUTED)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--summary", type=Path, default=DEFAULT_SUMMARY)
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        comparison, summaries = run_comparison(
            args.reference, args.computed, args.output, args.summary
        )
    except (FileNotFoundError, ValueError) as exc:
        raise SystemExit(f"N=10 full-spectrum comparison failed: {exc}") from exc

    total = summaries[-1]
    print(
        "N=10 full-spectrum comparison: "
        f"matched={total['matched_count']}, missing={total['missing_count']}, "
        f"extra={total['extra_count']}, "
        f"mean_abs_delta_residual={total['mean_abs_delta_residual'] or 'n/a'}"
    )
    print(f"Row comparison: {args.output}")
    print(f"Summary: {args.summary}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
