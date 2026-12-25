#!/usr/bin/env python3
"""Build normalized operator, OPE-edge, and coverage tables from CSV inputs.

The atlas is deliberately fail-closed.  Operator IDs are unique within each
``nm``; every edge endpoint must resolve; required metadata cannot be blank;
and every supplied number must be finite.  A missing matrix element is never
interpreted as zero: it must carry an explicit reason, or is emitted as the
special coverage state ``direction_not_provided`` when only its reverse was
declared.

Matrix-element inputs use long form.  ``source_id`` and ``target_id`` describe
the actual direction of the row, while ``direction`` is ``forward`` or
``backward``.  Consequently a backward row has reversed endpoints relative to
its forward partner.  Rows are paired by N, canonical forward endpoints,
microscopic operator, L, M, and normalization.  Complex values produce the
Hermitian residual ``|forward-conj(backward)|``.  If only magnitudes are
available, the explicitly labelled weaker check ``||forward|-|backward||`` is
reported instead.

Bootstrap comparison fields are copied verbatim when present.  In particular,
the builder never promotes an unclassified state to a primary or invents a
bootstrap match.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Mapping, Sequence


OPERATOR_COLUMNS = (
    "atlas_operator_id",
    "nm",
    "operator_id",
    "spectral_value",
    "spectral_value_kind",
    "delta",
    "energy",
    "ell",
    "c2",
    "so5_rep",
    "parity",
    "particle_hole",
    "z2",
    "sector",
    "discrete_labels_json",
    "classification",
    "classification_label",
    "bootstrap_label",
    "bootstrap_channel",
    "bootstrap_reference_id",
    "bootstrap_match_status",
    "bootstrap_match_method",
    "bootstrap_note",
    "source_file",
    "source_row",
)

EDGE_COLUMNS = (
    "edge_id",
    "nm",
    "source_atlas_operator_id",
    "target_atlas_operator_id",
    "source_operator_id",
    "target_operator_id",
    "microscopic_operator",
    "L",
    "M",
    "normalization",
    "forward_status",
    "forward_uncomputed_reason",
    "forward_value_kind",
    "forward_matrix_element_real",
    "forward_matrix_element_imag",
    "forward_abs_value",
    "backward_status",
    "backward_uncomputed_reason",
    "backward_value_kind",
    "backward_matrix_element_real",
    "backward_matrix_element_imag",
    "backward_abs_value",
    "hermitian_error_kind",
    "hermitian_error_abs",
    "hermitian_error_relative",
    "bootstrap_label",
    "bootstrap_channel",
    "bootstrap_reference_id",
    "bootstrap_match_status",
    "bootstrap_match_method",
    "bootstrap_note",
    "forward_source_file",
    "forward_source_row",
    "backward_source_file",
    "backward_source_row",
)

COVERAGE_COLUMNS = (
    "record_type",
    "nm",
    "edge_id",
    "direction",
    "source_atlas_operator_id",
    "target_atlas_operator_id",
    "microscopic_operator",
    "L",
    "M",
    "normalization",
    "status",
    "uncomputed_reason",
    "value_kind",
    "paired_direction_status",
    "hermitian_error_kind",
    "hermitian_error_abs",
    "hermitian_error_relative",
    "declared_edge_count",
    "expected_direction_count",
    "computed_direction_count",
    "not_computed_direction_count",
    "coverage_fraction",
    "uncomputed_reasons_json",
    "coverage_universe",
    "bootstrap_label",
    "bootstrap_channel",
    "bootstrap_reference_id",
    "bootstrap_match_status",
    "bootstrap_match_method",
    "bootstrap_note",
)

_ID_ALIASES = ("operator_id", "state_id", "state/operator_id", "id", "record_id")
_REP_ALIASES = ("so5_rep", "representation", "internal_representation")
_DIRECTION_ALIASES = (
    "direction",
    "forward_backward",
    "forward/backward",
    "orientation",
)
_MATRIX_ALIASES = ("matrix_element", "matrixelement", "amplitude", "value")
_ABS_ALIASES = (
    "abs_value",
    "absolute_value",
    "matrix_element_abs",
    "abs_matrix_element",
    "magnitude",
)
_REASON_ALIASES = (
    "uncomputed_reason",
    "not_computed_reason",
    "missing_reason",
    "failure_reason",
    "reason",
)
_STATUS_ALIASES = ("computed", "calculation_status", "availability", "status")

_BOOTSTRAP_ALIASES = {
    "bootstrap_label": ("bootstrap_label", "bootstrap_operator_label", "bootstrap_ope_label"),
    "bootstrap_channel": ("bootstrap_channel",),
    "bootstrap_reference_id": ("bootstrap_reference_id", "bootstrap_id"),
    "bootstrap_match_status": ("bootstrap_match_status",),
    "bootstrap_match_method": ("bootstrap_match_method",),
    "bootstrap_note": ("bootstrap_note",),
}

_DISCRETE_EXACT = {
    "parity",
    "particle_hole",
    "particle_hole_parity",
    "z2",
    "sector",
    "discrete_symmetry",
    "reflection",
    "inversion",
    "exchange_x",
    "rotation_y",
    "cartan_x1",
    "cartan_x2",
    "charge_conjugation",
    "momentum",
}

_TRUE_STATUS = {"1", "true", "yes", "computed", "available", "complete", "success"}
_FALSE_STATUS = {
    "0",
    "false",
    "no",
    "not_computed",
    "uncomputed",
    "missing",
    "unavailable",
    "failed",
    "skipped",
}

_MISSING_DIRECTION_REASON = "direction_not_provided_in_matrix_element_inputs"
_COVERAGE_UNIVERSE = "declared_edges_and_both_directions"


class AtlasInputError(ValueError):
    """Raised when constructing an atlas would require guessing."""


@dataclass(frozen=True)
class AtlasTables:
    operators: list[dict[str, str]]
    ope_edges: list[dict[str, str]]
    coverage: list[dict[str, str]]


@dataclass(frozen=True)
class MatrixObservation:
    nm: int
    conceptual_source_id: str
    conceptual_target_id: str
    actual_source_id: str
    actual_target_id: str
    microscopic_operator: str
    angular_l: float
    angular_m: float
    normalization: str
    direction: str
    status: str
    reason: str
    value: complex | None
    abs_value: float | None
    value_kind: str
    bootstrap: dict[str, str]
    source_file: str
    source_row: int


def _normalize_row(row: Mapping[str, object]) -> dict[str, str]:
    return {
        str(key).strip().lower(): "" if value is None else str(value).strip()
        for key, value in row.items()
        if key is not None
    }


def _read_csv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    if not path.is_file():
        raise AtlasInputError(f"CSV does not exist: {path}")
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise AtlasInputError(f"CSV has no header: {path}")
        headers = [str(name).strip().lower() for name in reader.fieldnames]
        if len(headers) != len(set(headers)):
            raise AtlasInputError(f"CSV has duplicate header names after normalization: {path}")
        rows = [_normalize_row(row) for row in reader]
    if not rows:
        raise AtlasInputError(f"CSV contains no data rows: {path}")
    return headers, rows


def _first_present(row: Mapping[str, str], aliases: Sequence[str]) -> tuple[str, str]:
    for name in aliases:
        value = row.get(name, "")
        if value:
            return name, value
    return "", ""


def _required_text(
    row: Mapping[str, str], aliases: Sequence[str], *, field: str, context: str
) -> str:
    _, value = _first_present(row, aliases)
    if not value:
        raise AtlasInputError(f"Missing {field} in {context}")
    return value


def _finite_float(raw: object, *, field: str, context: str) -> float:
    text = "" if raw is None else str(raw).strip()
    if not text:
        raise AtlasInputError(f"Missing {field} in {context}")
    try:
        value = float(text)
    except ValueError as exc:
        raise AtlasInputError(f"Invalid {field}={text!r} in {context}") from exc
    if not math.isfinite(value):
        raise AtlasInputError(f"Non-finite {field}={text!r} in {context}")
    return value


def _optional_finite_float(
    row: Mapping[str, str], aliases: Sequence[str], *, field: str, context: str
) -> float | None:
    _, raw = _first_present(row, aliases)
    return None if not raw else _finite_float(raw, field=field, context=context)


def _nm_value(raw: object, *, context: str) -> int:
    value = _finite_float(raw, field="nm", context=context)
    rounded = round(value)
    if not math.isclose(value, rounded, abs_tol=1e-12):
        raise AtlasInputError(f"nm must be integer-valued in {context}, got {raw!r}")
    if rounded < 0:
        raise AtlasInputError(f"nm must be non-negative in {context}, got {raw!r}")
    return int(rounded)


def _format_float(value: float | None) -> str:
    return "" if value is None else format(value, ".17g")


def _atlas_operator_id(nm: int, operator_id: str) -> str:
    return f"N{nm}::{operator_id}"


def _bootstrap_fields(row: Mapping[str, str]) -> dict[str, str]:
    return {
        output: _first_present(row, aliases)[1]
        for output, aliases in _BOOTSTRAP_ALIASES.items()
    }


def _is_discrete_column(name: str) -> bool:
    return (
        name in _DISCRETE_EXACT
        or name.startswith("discrete_")
        or name.startswith("symmetry_")
        or name.endswith("_parity")
    )


def _discrete_labels(
    row: Mapping[str, str], headers: Sequence[str], *, context: str
) -> dict[str, str]:
    labels = {
        name: row.get(name, "")
        for name in sorted(headers)
        if _is_discrete_column(name) and row.get(name, "")
    }
    if not labels:
        raise AtlasInputError(f"Missing discrete-symmetry label in {context}")
    return labels


def read_operators(paths: Sequence[Path]) -> tuple[list[dict[str, str]], dict[tuple[int, str], dict[str, str]]]:
    if not paths:
        raise AtlasInputError("At least one spectrum CSV is required")
    operators: list[dict[str, str]] = []
    index: dict[tuple[int, str], dict[str, str]] = {}

    for path in paths:
        headers, rows = _read_csv(path)
        for row_number, row in enumerate(rows, start=2):
            context = f"{path} row {row_number}"
            nm = _nm_value(row.get("nm", ""), context=context)
            operator_id = _required_text(row, _ID_ALIASES, field="operator_id/state_id", context=context)
            key = (nm, operator_id)
            if key in index:
                previous = index[key]
                raise AtlasInputError(
                    f"Duplicate operator ID {operator_id!r} for nm={nm}: "
                    f"{previous['source_file']} row {previous['source_row']} and {context}"
                )

            delta = _optional_finite_float(row, ("delta", "scaling_dimension"), field="delta", context=context)
            energy = _optional_finite_float(row, ("energy",), field="energy", context=context)
            if delta is None and energy is None:
                raise AtlasInputError(f"Missing delta/energy in {context}")
            ell = _finite_float(
                _required_text(row, ("ell", "spin"), field="ell/spin", context=context),
                field="ell",
                context=context,
            )
            c2 = _optional_finite_float(row, ("c2",), field="c2", context=context)
            _, so5_rep = _first_present(row, _REP_ALIASES)
            if c2 is None and not so5_rep:
                raise AtlasInputError(f"Missing c2/so5_rep in {context}")
            classification = _required_text(
                row, ("classification", "state_class"), field="classification", context=context
            )
            labels = _discrete_labels(row, headers, context=context)
            bootstrap = _bootstrap_fields(row)

            spectral_value = delta if delta is not None else energy
            spectral_kind = "delta" if delta is not None else "energy"
            normalized = {
                "atlas_operator_id": _atlas_operator_id(nm, operator_id),
                "nm": str(nm),
                "operator_id": operator_id,
                "spectral_value": _format_float(spectral_value),
                "spectral_value_kind": spectral_kind,
                "delta": _format_float(delta),
                "energy": _format_float(energy),
                "ell": _format_float(ell),
                "c2": _format_float(c2),
                "so5_rep": so5_rep,
                "parity": row.get("parity", ""),
                "particle_hole": row.get("particle_hole", "") or row.get("particle_hole_parity", ""),
                "z2": row.get("z2", ""),
                "sector": row.get("sector", ""),
                "discrete_labels_json": json.dumps(labels, ensure_ascii=False, sort_keys=True, separators=(",", ":")),
                "classification": classification,
                "classification_label": row.get("classification_label", ""),
                **bootstrap,
                "source_file": str(path),
                "source_row": str(row_number),
            }
            operators.append(normalized)
            index[key] = normalized

    operators.sort(key=lambda item: (int(item["nm"]), item["operator_id"]))
    return operators, index


def _parse_complex(raw: str, *, field: str, context: str) -> complex:
    text = raw.strip().replace(" ", "").replace("I", "j").replace("i", "j")
    try:
        value = complex(text)
    except ValueError as exc:
        raise AtlasInputError(f"Invalid {field}={raw!r} in {context}") from exc
    if not math.isfinite(value.real) or not math.isfinite(value.imag):
        raise AtlasInputError(f"Non-finite {field}={raw!r} in {context}")
    return value


def _direction(row: Mapping[str, str], *, context: str) -> str:
    raw = _required_text(row, _DIRECTION_ALIASES, field="forward/backward direction", context=context)
    normalized = raw.strip().lower().replace("-", "_").replace(" ", "_")
    if normalized in {"f", "fwd", "forward"}:
        return "forward"
    if normalized in {"b", "bwd", "back", "backward", "reverse"}:
        return "backward"
    raise AtlasInputError(f"Invalid direction={raw!r} in {context}")


def _declared_status(row: Mapping[str, str], *, context: str) -> bool | None:
    _, raw = _first_present(row, _STATUS_ALIASES)
    if not raw:
        return None
    normalized = raw.strip().lower().replace("-", "_").replace(" ", "_")
    if normalized in _TRUE_STATUS:
        return True
    if normalized in _FALSE_STATUS:
        return False
    raise AtlasInputError(f"Invalid computed/status={raw!r} in {context}")


def _matrix_value(
    row: Mapping[str, str], *, context: str
) -> tuple[str, str, complex | None, float | None, str]:
    _, matrix_raw = _first_present(row, _MATRIX_ALIASES)
    _, abs_raw = _first_present(row, _ABS_ALIASES)
    _, reason = _first_present(row, _REASON_ALIASES)
    declared = _declared_status(row, context=context)

    value = _parse_complex(matrix_raw, field="matrix_element", context=context) if matrix_raw else None
    abs_value = _finite_float(abs_raw, field="abs_value", context=context) if abs_raw else None
    if abs_value is not None and abs_value < 0:
        raise AtlasInputError(f"Negative abs_value={abs_value!r} in {context}")
    if value is not None and abs_value is not None and not math.isclose(
        abs(value), abs_value, rel_tol=1e-10, abs_tol=1e-12
    ):
        raise AtlasInputError(
            f"matrix_element and abs_value disagree in {context}: |value|={abs(value)!r}, abs_value={abs_value!r}"
        )

    has_value = value is not None or abs_value is not None
    if declared is True and not has_value:
        raise AtlasInputError(f"Row declares computed but has no matrix_element/abs_value in {context}")
    if declared is False and has_value:
        raise AtlasInputError(f"Row declares uncomputed but supplies a value in {context}")
    if has_value and reason:
        raise AtlasInputError(f"Computed row also supplies uncomputed_reason={reason!r} in {context}")
    if not has_value and not reason:
        raise AtlasInputError(f"Missing matrix_element/abs_value requires uncomputed_reason in {context}")

    if has_value:
        magnitude = abs(value) if value is not None else abs_value
        return "computed", "", value, magnitude, "complex" if value is not None else "magnitude_only"
    return "not_computed", reason, None, None, "missing"


def read_matrix_observations(
    paths: Sequence[Path], operator_index: Mapping[tuple[int, str], Mapping[str, str]]
) -> list[MatrixObservation]:
    if not paths:
        raise AtlasInputError("At least one matrix-element CSV is required")
    available_nms = sorted({nm for nm, _ in operator_index})
    observations: list[MatrixObservation] = []

    for path in paths:
        _, rows = _read_csv(path)
        for row_number, row in enumerate(rows, start=2):
            context = f"{path} row {row_number}"
            if row.get("nm", ""):
                nm = _nm_value(row["nm"], context=context)
            elif len(available_nms) == 1:
                nm = available_nms[0]
            else:
                raise AtlasInputError(f"Missing nm in multi-N matrix-element input {context}")

            actual_source = _required_text(row, ("source_id",), field="source_id", context=context)
            actual_target = _required_text(row, ("target_id",), field="target_id", context=context)
            for endpoint_name, endpoint in (("source_id", actual_source), ("target_id", actual_target)):
                if (nm, endpoint) not in operator_index:
                    raise AtlasInputError(
                        f"Dangling {endpoint_name}={endpoint!r} for nm={nm} in {context}"
                    )

            microscopic_operator = _required_text(
                row,
                ("microscopic_operator", "operator", "lattice_operator"),
                field="microscopic_operator",
                context=context,
            )
            angular_l = _finite_float(
                _required_text(row, ("l", "angular_l"), field="L", context=context),
                field="L",
                context=context,
            )
            angular_m = _finite_float(
                _required_text(row, ("m", "angular_m"), field="M", context=context),
                field="M",
                context=context,
            )
            normalization = _required_text(
                row, ("normalization",), field="normalization", context=context
            )
            direction = _direction(row, context=context)
            status, reason, value, abs_value, value_kind = _matrix_value(row, context=context)
            conceptual_source, conceptual_target = (
                (actual_source, actual_target)
                if direction == "forward"
                else (actual_target, actual_source)
            )
            observations.append(
                MatrixObservation(
                    nm=nm,
                    conceptual_source_id=conceptual_source,
                    conceptual_target_id=conceptual_target,
                    actual_source_id=actual_source,
                    actual_target_id=actual_target,
                    microscopic_operator=microscopic_operator,
                    angular_l=angular_l,
                    angular_m=angular_m,
                    normalization=normalization,
                    direction=direction,
                    status=status,
                    reason=reason,
                    value=value,
                    abs_value=abs_value,
                    value_kind=value_kind,
                    bootstrap=_bootstrap_fields(row),
                    source_file=str(path),
                    source_row=row_number,
                )
            )
    return observations


def _observation_key(observation: MatrixObservation) -> tuple[object, ...]:
    return (
        observation.nm,
        observation.conceptual_source_id,
        observation.conceptual_target_id,
        observation.microscopic_operator,
        observation.angular_l,
        observation.angular_m,
        observation.normalization,
    )


def _edge_id(key: tuple[object, ...]) -> str:
    payload = json.dumps(key, ensure_ascii=False, separators=(",", ":"))
    return "ope_" + hashlib.sha256(payload.encode("utf-8")).hexdigest()[:20]


def _merge_bootstrap(observations: Iterable[MatrixObservation], *, context: str) -> dict[str, str]:
    merged: dict[str, str] = {}
    items = list(observations)
    for field in _BOOTSTRAP_ALIASES:
        values = {item.bootstrap[field] for item in items if item.bootstrap[field]}
        if len(values) > 1:
            raise AtlasInputError(
                f"Conflicting {field} values for {context}: {sorted(values)!r}"
            )
        merged[field] = next(iter(values), "")
    return merged


def _hermitian_error(
    forward: MatrixObservation | None, backward: MatrixObservation | None
) -> tuple[str, float | None, float | None]:
    if (
        forward is None
        or backward is None
        or forward.status != "computed"
        or backward.status != "computed"
    ):
        return "not_available", None, None
    assert forward.abs_value is not None and backward.abs_value is not None
    if forward.value is not None and backward.value is not None:
        kind = "complex_conjugacy"
        error = abs(forward.value - backward.value.conjugate())
    else:
        kind = "magnitude_only"
        error = abs(forward.abs_value - backward.abs_value)
    scale = max(forward.abs_value, backward.abs_value)
    relative = 0.0 if scale == 0 and error == 0 else (math.inf if scale == 0 else error / scale)
    return kind, error, relative


def _direction_fields(prefix: str, observation: MatrixObservation | None) -> dict[str, str]:
    if observation is None:
        return {
            f"{prefix}_status": "direction_not_provided",
            f"{prefix}_uncomputed_reason": _MISSING_DIRECTION_REASON,
            f"{prefix}_value_kind": "missing",
            f"{prefix}_matrix_element_real": "",
            f"{prefix}_matrix_element_imag": "",
            f"{prefix}_abs_value": "",
            f"{prefix}_source_file": "",
            f"{prefix}_source_row": "",
        }
    return {
        f"{prefix}_status": observation.status,
        f"{prefix}_uncomputed_reason": observation.reason,
        f"{prefix}_value_kind": observation.value_kind,
        f"{prefix}_matrix_element_real": _format_float(observation.value.real if observation.value is not None else None),
        f"{prefix}_matrix_element_imag": _format_float(observation.value.imag if observation.value is not None else None),
        f"{prefix}_abs_value": _format_float(observation.abs_value),
        f"{prefix}_source_file": observation.source_file,
        f"{prefix}_source_row": str(observation.source_row),
    }


def build_edges_and_coverage(
    observations: Sequence[MatrixObservation],
) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    grouped: dict[tuple[object, ...], dict[str, MatrixObservation]] = {}
    for observation in observations:
        key = _observation_key(observation)
        directions = grouped.setdefault(key, {})
        if observation.direction in directions:
            previous = directions[observation.direction]
            raise AtlasInputError(
                f"Duplicate {observation.direction} matrix-element record for {_edge_id(key)}: "
                f"{previous.source_file} row {previous.source_row} and "
                f"{observation.source_file} row {observation.source_row}"
            )
        directions[observation.direction] = observation

    edges: list[dict[str, str]] = []
    coverage_details: list[dict[str, str]] = []
    for key in sorted(grouped, key=lambda item: tuple(str(value) for value in item)):
        nm, source_id, target_id, microscopic_operator, angular_l, angular_m, normalization = key
        directions = grouped[key]
        forward = directions.get("forward")
        backward = directions.get("backward")
        edge_id = _edge_id(key)
        bootstrap = _merge_bootstrap(directions.values(), context=edge_id)
        error_kind, error_abs, error_relative = _hermitian_error(forward, backward)
        source_atlas_id = _atlas_operator_id(int(nm), str(source_id))
        target_atlas_id = _atlas_operator_id(int(nm), str(target_id))

        edge = {
            "edge_id": edge_id,
            "nm": str(nm),
            "source_atlas_operator_id": source_atlas_id,
            "target_atlas_operator_id": target_atlas_id,
            "source_operator_id": str(source_id),
            "target_operator_id": str(target_id),
            "microscopic_operator": str(microscopic_operator),
            "L": _format_float(float(angular_l)),
            "M": _format_float(float(angular_m)),
            "normalization": str(normalization),
            **_direction_fields("forward", forward),
            **_direction_fields("backward", backward),
            "hermitian_error_kind": error_kind,
            "hermitian_error_abs": _format_float(error_abs),
            "hermitian_error_relative": _format_float(error_relative),
            **bootstrap,
        }
        edges.append(edge)

        for direction, observation, paired in (
            ("forward", forward, backward),
            ("backward", backward, forward),
        ):
            if observation is None:
                status = "direction_not_provided"
                reason = _MISSING_DIRECTION_REASON
                value_kind = "missing"
            else:
                status = observation.status
                reason = observation.reason
                value_kind = observation.value_kind
            paired_status = "direction_not_provided" if paired is None else paired.status
            actual_source = source_atlas_id if direction == "forward" else target_atlas_id
            actual_target = target_atlas_id if direction == "forward" else source_atlas_id
            coverage_details.append(
                {
                    "record_type": "edge_direction",
                    "nm": str(nm),
                    "edge_id": edge_id,
                    "direction": direction,
                    "source_atlas_operator_id": actual_source,
                    "target_atlas_operator_id": actual_target,
                    "microscopic_operator": str(microscopic_operator),
                    "L": _format_float(float(angular_l)),
                    "M": _format_float(float(angular_m)),
                    "normalization": str(normalization),
                    "status": status,
                    "uncomputed_reason": reason,
                    "value_kind": value_kind,
                    "paired_direction_status": paired_status,
                    "hermitian_error_kind": error_kind,
                    "hermitian_error_abs": _format_float(error_abs),
                    "hermitian_error_relative": _format_float(error_relative),
                    "declared_edge_count": "",
                    "expected_direction_count": "",
                    "computed_direction_count": "",
                    "not_computed_direction_count": "",
                    "coverage_fraction": "",
                    "uncomputed_reasons_json": "",
                    "coverage_universe": _COVERAGE_UNIVERSE,
                    **bootstrap,
                }
            )

    summaries = _coverage_summaries(coverage_details)
    return edges, coverage_details + summaries


def _coverage_summaries(details: Sequence[Mapping[str, str]]) -> list[dict[str, str]]:
    groups: dict[tuple[str, ...], list[Mapping[str, str]]] = {}
    for row in details:
        key = (
            row["nm"],
            row["microscopic_operator"],
            row["L"],
            row["M"],
            row["normalization"],
        )
        groups.setdefault(key, []).append(row)

    summaries: list[dict[str, str]] = []
    for key in sorted(groups):
        rows = groups[key]
        computed = sum(row["status"] == "computed" for row in rows)
        reasons: dict[str, int] = {}
        for row in rows:
            if row["status"] != "computed":
                reason = row["uncomputed_reason"]
                reasons[reason] = reasons.get(reason, 0) + 1
        nm, microscopic_operator, angular_l, angular_m, normalization = key
        summaries.append(
            {
                "record_type": "channel_summary",
                "nm": nm,
                "edge_id": "",
                "direction": "",
                "source_atlas_operator_id": "",
                "target_atlas_operator_id": "",
                "microscopic_operator": microscopic_operator,
                "L": angular_l,
                "M": angular_m,
                "normalization": normalization,
                "status": "complete" if computed == len(rows) else "incomplete",
                "uncomputed_reason": "",
                "value_kind": "",
                "paired_direction_status": "",
                "hermitian_error_kind": "",
                "hermitian_error_abs": "",
                "hermitian_error_relative": "",
                "declared_edge_count": str(len(rows) // 2),
                "expected_direction_count": str(len(rows)),
                "computed_direction_count": str(computed),
                "not_computed_direction_count": str(len(rows) - computed),
                "coverage_fraction": _format_float(computed / len(rows)),
                "uncomputed_reasons_json": json.dumps(reasons, ensure_ascii=False, sort_keys=True, separators=(",", ":")),
                "coverage_universe": _COVERAGE_UNIVERSE,
                **{field: "" for field in _BOOTSTRAP_ALIASES},
            }
        )
    return summaries


def build_atlas(spectrum_paths: Sequence[Path], matrix_paths: Sequence[Path]) -> AtlasTables:
    operators, operator_index = read_operators(spectrum_paths)
    observations = read_matrix_observations(matrix_paths, operator_index)
    edges, coverage = build_edges_and_coverage(observations)
    return AtlasTables(operators=operators, ope_edges=edges, coverage=coverage)


def write_csv(path: Path, rows: Iterable[Mapping[str, str]], columns: Sequence[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def write_atlas(tables: AtlasTables, output_dir: Path) -> tuple[Path, Path, Path]:
    operators_path = output_dir / "operators.csv"
    edges_path = output_dir / "ope_edges.csv"
    coverage_path = output_dir / "coverage.csv"
    write_csv(operators_path, tables.operators, OPERATOR_COLUMNS)
    write_csv(edges_path, tables.ope_edges, EDGE_COLUMNS)
    write_csv(coverage_path, tables.coverage, COVERAGE_COLUMNS)
    return operators_path, edges_path, coverage_path


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spectra", nargs="+", required=True, type=Path, help="one or more spectrum CSVs")
    parser.add_argument(
        "--matrix-elements", nargs="+", required=True, type=Path, help="one or more long-form matrix-element CSVs"
    )
    parser.add_argument("--output-dir", required=True, type=Path, help="directory for operators.csv, ope_edges.csv, and coverage.csv")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        tables = build_atlas(args.spectra, args.matrix_elements)
        outputs = write_atlas(tables, args.output_dir)
    except (AtlasInputError, OSError) as exc:
        print(f"OPE atlas input failure: {exc}", file=sys.stderr)
        return 2
    print(
        f"operators={len(tables.operators)} ope_edges={len(tables.ope_edges)} "
        f"coverage_rows={len(tables.coverage)}"
    )
    for path in outputs:
        print(path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
