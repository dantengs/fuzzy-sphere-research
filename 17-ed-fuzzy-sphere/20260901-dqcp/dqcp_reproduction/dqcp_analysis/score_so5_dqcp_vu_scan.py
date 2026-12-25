#!/usr/bin/env python3
"""Score SO(5) DQCP V/U scans with fixed, paper-defined holdouts.

The paper tunes the finite-size coupling by demanding Delta_T=3 after the
current calibration Delta_J=2.  This scorer keeps that condition as the sole
training diagnostic.  All scalar/vector/tensor/current descendant relations
are fixed in advance and used as holdouts; levels are selected by a fixed
energy ordinal within (representation, spin, parity), never by proximity to a
target value.
"""

from __future__ import annotations

import argparse
import csv
import math
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Mapping, Sequence


PAPER_V_OVER_U = {6: 0.8617, 7: 0.8717, 8: 0.8904, 9: 0.9150, 10: 0.9437}


@dataclass(frozen=True)
class LevelKey:
    representation: str
    spin: int
    parity: int
    ordinal: int


@dataclass(frozen=True)
class Diagnostic:
    name: str
    category: str
    target: float
    child: LevelKey
    parent: LevelKey | None = None
    note: str = ""


L = LevelKey
DIAGNOSTICS = (
    Diagnostic("stress_absolute", "training", 3.0, L("1", 2, 1, 1), note="paper tuning condition"),
    Diagnostic("current_absolute", "calibration", 2.0, L("10", 1, 1, 1), note="normalization condition"),
    Diagnostic("phi_d1_gap", "holdout", 1.0, L("5", 1, -1, 1), L("5", 0, -1, 1)),
    Diagnostic("phi_d2_gap", "holdout", 2.0, L("5", 2, -1, 1), L("5", 0, -1, 1)),
    Diagnostic("phi_laplacian_gap", "holdout", 2.0, L("5", 0, -1, 2), L("5", 0, -1, 1)),
    Diagnostic("current_spin2_absolute", "holdout", 3.0, L("10", 2, 1, 1)),
    Diagnostic("current_curl_absolute", "holdout", 3.0, L("10", 1, -1, 1)),
    Diagnostic("singlet_d1_gap", "holdout", 1.0, L("1", 1, 1, 1), L("1", 0, 1, 2)),
    Diagnostic("singlet_d2_gap", "holdout", 2.0, L("1", 2, 1, 2), L("1", 0, 1, 2)),
    Diagnostic("singlet_laplacian_gap", "holdout", 2.0, L("1", 0, 1, 3), L("1", 0, 1, 2)),
    Diagnostic("tensor_d1_gap", "holdout", 1.0, L("14", 1, 1, 1), L("14", 0, 1, 1)),
    Diagnostic(
        "tensor_d2_gap", "holdout", 2.0, L("14", 2, 1, 2), L("14", 0, 1, 1),
        note="ordinal 2 is fixed by Table VI because another spin-2 primary lies below it",
    ),
    Diagnostic("stress_spin3_gap", "holdout", 1.0, L("1", 3, 1, 1), L("1", 2, 1, 1)),
    Diagnostic("stress_curl_gap", "holdout", 1.0, L("1", 2, -1, 1), L("1", 2, 1, 1)),
)

PRIMARY_KEYS = {
    "delta_phi": L("5", 0, -1, 1),
    "delta_singlet": L("1", 0, 1, 2),
    "delta_tensor": L("14", 0, 1, 1),
}

POINT_COLUMNS = [
    "path", "nm", "v_over_u", "paper_v_over_u", "offset_from_paper",
    "is_paper_point", "diagnostic_count", "missing_count", "complete",
    "training_rms", "holdout_rms", "calibration_rms",
    "delta_phi", "delta_singlet", "delta_tensor",
]

OBSERVABLE_COLUMNS = [
    "path", "nm", "v_over_u", "name", "category", "target", "value",
    "residual", "absolute_residual", "status", "child_key", "parent_key", "note",
]

CROSS_N_COLUMNS = [
    "offset_from_paper", "nm_values", "complete", "mean_holdout_rms",
    "primary_adjacent_drift_rms", "point_count",
]


def _first(row: Mapping[str, str], *names: str) -> str:
    for name in names:
        value = row.get(name, "")
        if value is not None and str(value).strip():
            return str(value).strip()
    return ""


def _canonical_representation(raw: str) -> str:
    text = raw.strip().replace("′", "'").lower()
    aliases = {"35'": "35prime", "35p": "35prime", "35prime": "35prime"}
    if text in aliases:
        return aliases[text]
    if text.startswith("c2="):
        c2 = round(float(text.split("=", 1)[1]))
        mapping = {0: "1", 2: "5", 3: "10", 5: "14", 6: "35", 8: "35prime", 9: "30", 10: "81", 14: "55", 20: "91"}
        # Higher representations outside Table VI are retained for provenance
        # but are irrelevant to the fixed low-representation diagnostics.
        return mapping.get(c2, f"C2={c2}")
    return str(int(float(text))) if text.replace(".", "", 1).isdigit() else raw.strip()


def read_spectrum(path: Path) -> tuple[list[dict[str, object]], int, float]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        sources = list(csv.DictReader(handle))
    if not sources:
        raise ValueError(f"empty spectrum: {path}")

    rows: list[dict[str, object]] = []
    for index, source in enumerate(sources, start=1):
        rep = _first(source, "so5_rep", "representation", "rep")
        spin = _first(source, "ell", "spin", "l")
        parity = _first(source, "particle_hole", "parity")
        delta = _first(source, "delta", "scaling_dimension")
        if not rep or not spin or not parity or not delta:
            raise ValueError(f"missing rep/spin/parity/delta in {path} row {index}")
        parity_value = 1 if parity.lower() in {"+", "+1", "1", "even"} else -1
        rows.append({
            "representation": _canonical_representation(rep),
            "spin": int(round(float(spin))),
            "parity": parity_value,
            "delta": float(delta),
            "source_index": index,
        })

    nm_raw = _first(sources[0], "nm", "norb", "n_orb")
    v0_raw = _first(sources[0], "v0", "package_v0")
    if not nm_raw or not v0_raw:
        raise ValueError(f"spectrum lacks nm/v0 provenance columns: {path}")
    return rows, int(nm_raw), abs(float(v0_raw))


def group_levels(rows: Iterable[Mapping[str, object]]) -> dict[tuple[str, int, int], list[Mapping[str, object]]]:
    grouped: dict[tuple[str, int, int], list[Mapping[str, object]]] = defaultdict(list)
    for row in rows:
        grouped[(str(row["representation"]), int(row["spin"]), int(row["parity"]))].append(row)
    for values in grouped.values():
        values.sort(key=lambda row: (float(row["delta"]), int(row["source_index"])))
    return dict(grouped)


def select_level(grouped: Mapping[tuple[str, int, int], Sequence[Mapping[str, object]]], key: LevelKey) -> float | None:
    values = grouped.get((key.representation, key.spin, key.parity), ())
    if key.ordinal < 1 or key.ordinal > len(values):
        return None
    return float(values[key.ordinal - 1]["delta"])


def key_string(key: LevelKey | None) -> str:
    if key is None:
        return ""
    parity = "+" if key.parity == 1 else "-"
    return f"rep={key.representation}|spin={key.spin}|parity={parity}|n={key.ordinal}"


def _fmt(value: float | None) -> str:
    return "" if value is None else format(value, ".15g")


def _rms(values: Sequence[float]) -> float | None:
    return math.sqrt(sum(value * value for value in values) / len(values)) if values else None


def score_spectrum(path: Path) -> tuple[dict[str, str], list[dict[str, str]]]:
    rows, nm, v_over_u = read_spectrum(path)
    if nm not in PAPER_V_OVER_U:
        raise ValueError(f"no paper coupling registered for N={nm}")
    grouped = group_levels(rows)
    observables: list[dict[str, str]] = []
    residuals: dict[str, list[float]] = defaultdict(list)

    for diagnostic in DIAGNOSTICS:
        child = select_level(grouped, diagnostic.child)
        parent = select_level(grouped, diagnostic.parent) if diagnostic.parent else None
        missing = child is None or (diagnostic.parent is not None and parent is None)
        value = None if missing else child if diagnostic.parent is None else child - parent
        residual = None if value is None else value - diagnostic.target
        if residual is not None:
            residuals[diagnostic.category].append(residual)
        observables.append({
            "path": str(path), "nm": str(nm), "v_over_u": _fmt(v_over_u),
            "name": diagnostic.name, "category": diagnostic.category,
            "target": _fmt(diagnostic.target), "value": _fmt(value),
            "residual": _fmt(residual),
            "absolute_residual": _fmt(abs(residual) if residual is not None else None),
            "status": "missing" if missing else "computed",
            "child_key": key_string(diagnostic.child),
            "parent_key": key_string(diagnostic.parent), "note": diagnostic.note,
        })

    primary_values = {name: select_level(grouped, key) for name, key in PRIMARY_KEYS.items()}
    missing_count = sum(row["status"] == "missing" for row in observables)
    paper_value = PAPER_V_OVER_U[nm]
    point = {
        "path": str(path), "nm": str(nm), "v_over_u": _fmt(v_over_u),
        "paper_v_over_u": _fmt(paper_value),
        "offset_from_paper": _fmt(v_over_u - paper_value),
        "is_paper_point": str(math.isclose(v_over_u, paper_value, abs_tol=5e-8)).lower(),
        "diagnostic_count": str(len(DIAGNOSTICS)), "missing_count": str(missing_count),
        "complete": str(missing_count == 0).lower(),
        "training_rms": _fmt(_rms(residuals["training"])),
        "holdout_rms": _fmt(_rms(residuals["holdout"]) if missing_count == 0 else None),
        "calibration_rms": _fmt(_rms(residuals["calibration"])),
        **{name: _fmt(value) for name, value in primary_values.items()},
    }
    return point, observables


def cross_n_rows(points: Sequence[Mapping[str, str]]) -> list[dict[str, str]]:
    grouped: dict[float, list[Mapping[str, str]]] = defaultdict(list)
    for point in points:
        grouped[round(float(point["offset_from_paper"]), 6)].append(point)
    output: list[dict[str, str]] = []
    for offset, values in sorted(grouped.items()):
        values = sorted(values, key=lambda point: int(point["nm"]))
        complete = len(values) >= 2 and all(point["complete"] == "true" for point in values)
        holdouts = [float(point["holdout_rms"]) for point in values if point["holdout_rms"]]
        drifts: list[float] = []
        if complete:
            for name in PRIMARY_KEYS:
                series = [float(point[name]) for point in values]
                drifts.extend(right - left for left, right in zip(series, series[1:]))
        output.append({
            "offset_from_paper": _fmt(offset),
            "nm_values": ";".join(point["nm"] for point in values),
            "complete": str(complete).lower(),
            "mean_holdout_rms": _fmt(sum(holdouts) / len(holdouts) if holdouts else None),
            "primary_adjacent_drift_rms": _fmt(_rms(drifts) if complete else None),
            "point_count": str(len(values)),
        })
    return output


def write_rows(path: Path, columns: Sequence[str], rows: Iterable[Mapping[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("spectra", nargs="*", type=Path)
    parser.add_argument("--root", type=Path)
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args(argv)
    spectra = list(args.spectra)
    if args.root:
        spectra.extend(sorted(args.root.glob("**/spectrum.csv")))
    spectra = sorted(set(path.resolve() for path in spectra))
    if not spectra:
        raise SystemExit("no spectra supplied")

    points: list[dict[str, str]] = []
    observables: list[dict[str, str]] = []
    for path in spectra:
        point, rows = score_spectrum(path)
        points.append(point)
        observables.extend(rows)
    points.sort(key=lambda row: (int(row["nm"]), float(row["v_over_u"])))
    write_rows(args.outdir / "vu_scan_scores.csv", POINT_COLUMNS, points)
    write_rows(args.outdir / "vu_scan_observables.csv", OBSERVABLE_COLUMNS, observables)
    write_rows(args.outdir / "vu_scan_cross_n.csv", CROSS_N_COLUMNS, cross_n_rows(points))

    for nm in sorted({int(point["nm"]) for point in points}):
        candidates = [point for point in points if int(point["nm"]) == nm and point["holdout_rms"]]
        if candidates:
            best = min(candidates, key=lambda point: float(point["holdout_rms"]))
            print(f"N={nm} best_holdout V/U={best['v_over_u']} rms={best['holdout_rms']} paper={best['is_paper_point']}")
    print(f"wrote scan audit to {args.outdir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
