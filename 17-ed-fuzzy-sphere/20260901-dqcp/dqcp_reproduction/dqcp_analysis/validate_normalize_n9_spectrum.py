#!/usr/bin/env python3
"""Validate and normalize the resume-safe local N=9 SO(5) spectrum run.

The validator never edits sector CSV/JSON artifacts.  It can be run while the
calculation is incomplete: manifest and validation JSON files are refreshed,
but the normalized spectrum is withheld until every hard gate passes.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import re
import tempfile
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any


HERE = Path(__file__).resolve().parent
PROJECT_STATE_VERSION = "dqcp-n9-extrapolation-v1"
CONTRACT_ID = "dqcp-n9-spectrum-validation/v1.0.0"
EXPECTED_NM = 9
EXPECTED_U0 = 1.0
EXPECTED_V0 = -0.9150
EXPECTED_SECTORS = 20
EXPECTED_STATES = 50
RESIDUAL_LIMIT = 5e-7
ENERGY_TOLERANCE = 2e-7
QUANTUM_TOLERANCE = 8e-4
LOW_ENERGY_DELTA = 5.5
STRESS_DELTA_TOLERANCE = 0.05

SECTOR_COLUMNS = (
    "nm",
    "sector_index",
    "state_index",
    "energy",
    "l2",
    "ell",
    "c2",
    "so5_rep",
    "particle_hole",
    "cartan_x1",
    "cartan_x2",
    "exchange_x",
    "rotation_y",
    "basis_dimension",
    "h_residual",
)

NORMALIZED_COLUMNS = (
    "nm",
    "u0",
    "v0",
    "calibration",
    "rank",
    "delta",
    "energy",
    "energy_gap",
    "l2",
    "ell",
    "c2",
    "so5_rep",
    "particle_hole",
    "cartan_x1",
    "cartan_x2",
    "exchange_x",
    "rotation_y",
    "basis_dimension",
    "zero_weight_multiplicity",
    "max_h_residual",
)

CASIMIR_TO_REP = {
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

DISCRETE_SECTORS = (
    (1, 1, 1),
    (1, 1, -1),
    (1, -1, 0),
    (-1, -1, 1),
    (-1, -1, -1),
)


@dataclass(frozen=True)
class AuditConfig:
    expected_sectors: int = EXPECTED_SECTORS
    states_per_sector: int = EXPECTED_STATES
    residual_limit: float = RESIDUAL_LIMIT
    energy_tolerance: float = ENERGY_TOLERANCE
    quantum_tolerance: float = QUANTUM_TOLERANCE
    low_energy_delta: float = LOW_ENERGY_DELTA
    stress_delta_tolerance: float = STRESS_DELTA_TOLERANCE


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat().replace("+00:00", "Z")


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temp_name = ""
    try:
        with tempfile.NamedTemporaryFile(
            "w", encoding="utf-8", newline="", dir=path.parent, delete=False
        ) as handle:
            temp_name = handle.name
            handle.write(text)
        os.replace(temp_name, path)
    finally:
        if temp_name:
            Path(temp_name).unlink(missing_ok=True)


def atomic_write_json(path: Path, payload: dict[str, Any]) -> None:
    atomic_write_text(path, json.dumps(payload, indent=2, ensure_ascii=False) + "\n")


def atomic_write_csv(
    path: Path, rows: list[dict[str, Any]], fieldnames: tuple[str, ...]
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temp_name = ""
    try:
        with tempfile.NamedTemporaryFile(
            "w", encoding="utf-8", newline="", dir=path.parent, delete=False
        ) as handle:
            temp_name = handle.name
            writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore")
            writer.writeheader()
            writer.writerows(rows)
        os.replace(temp_name, path)
    finally:
        if temp_name:
            Path(temp_name).unlink(missing_ok=True)


def expected_sector_labels(index: int) -> tuple[int, int, int, int, int]:
    labels: list[tuple[int, int, int, int, int]] = []
    for particle_hole in (1, -1):
        for cartan_x1, cartan_x2, exchange_x in DISCRETE_SECTORS:
            for rotation_y in (1, -1):
                labels.append(
                    (
                        particle_hole,
                        cartan_x1,
                        cartan_x2,
                        exchange_x,
                        rotation_y,
                    )
                )
    if not 1 <= index <= len(labels):
        raise ValueError(f"sector index outside 1..{len(labels)}: {index}")
    return labels[index - 1]


def canonical_rep_from_c2(c2: float, tolerance: float) -> str | None:
    for casimir, label in CASIMIR_TO_REP.items():
        if abs(c2 - casimir) < tolerance:
            return label
    return None


def as_int(value: Any, field: str) -> int:
    number = float(str(value))
    if not math.isfinite(number) or not number.is_integer():
        raise ValueError(f"{field} is not a finite integer: {value!r}")
    return int(number)


def as_float(value: Any, field: str) -> float:
    number = float(str(value))
    if not math.isfinite(number):
        raise ValueError(f"{field} is not finite: {value!r}")
    return number


def read_csv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        header = list(reader.fieldnames or [])
        return header, list(reader)


def add_check(
    checks: list[dict[str, Any]], name: str, status: str, detail: Any
) -> None:
    checks.append({"name": name, "status": status, "detail": detail})


def add_error(errors: list[str], message: str) -> None:
    if message not in errors:
        errors.append(message)


def audit_metadata(
    run_root: Path, config: AuditConfig, errors: list[str]
) -> tuple[dict[str, Any], Path]:
    path = run_root / "run_metadata.json"
    if not path.is_file():
        add_error(errors, f"missing run metadata: {path}")
        return {}, path
    try:
        metadata = json.loads(path.read_text(encoding="utf-8-sig"))
    except (OSError, json.JSONDecodeError) as exc:
        add_error(errors, f"invalid run metadata: {exc}")
        return {}, path

    expected = {
        "nm": EXPECTED_NM,
        "states_per_sector": config.states_per_sector,
    }
    for field, value in expected.items():
        if metadata.get(field) != value:
            add_error(
                errors,
                f"run metadata {field}={metadata.get(field)!r}, expected {value!r}",
            )
    try:
        v0 = as_float(metadata.get("v0"), "metadata.v0")
        if abs(v0 - EXPECTED_V0) > 5e-12:
            add_error(errors, f"run metadata v0={v0}, expected {EXPECTED_V0}")
    except (TypeError, ValueError) as exc:
        add_error(errors, str(exc))
    requested = metadata.get("sectors_requested")
    if requested != list(range(1, config.expected_sectors + 1)):
        add_error(errors, "run metadata sectors_requested is not exactly 1..20")
    recorded_root = metadata.get("run_root")
    if recorded_root:
        try:
            if Path(recorded_root).resolve() != run_root.resolve():
                add_error(errors, "run metadata run_root does not resolve to audited run root")
        except OSError as exc:
            add_error(errors, f"cannot resolve metadata run_root: {exc}")
    return metadata, path


def audit_sector_csv(
    path: Path,
    sector_index: int,
    config: AuditConfig,
) -> tuple[list[dict[str, Any]], list[str], dict[str, Any]]:
    errors: list[str] = []
    summary: dict[str, Any] = {
        "sector": sector_index,
        "csv": str(path),
        "csv_present": True,
    }
    try:
        header, source_rows = read_csv(path)
    except (OSError, csv.Error) as exc:
        return [], [f"sector {sector_index:02d} unreadable CSV: {exc}"], summary
    summary["header"] = header
    summary["row_count"] = len(source_rows)
    if len(header) != len(set(header)):
        errors.append(f"sector {sector_index:02d} has duplicate CSV column names")
    if tuple(header) != SECTOR_COLUMNS:
        errors.append(
            f"sector {sector_index:02d} schema mismatch: {header!r}"
        )
    if len(source_rows) != config.states_per_sector:
        errors.append(
            f"sector {sector_index:02d} has {len(source_rows)} rows, "
            f"expected {config.states_per_sector}"
        )

    rows: list[dict[str, Any]] = []
    seen_states: set[int] = set()
    expected_labels = expected_sector_labels(sector_index)
    basis_dimensions: set[int] = set()
    max_residual = 0.0
    for source_line, source in enumerate(source_rows, start=2):
        context = f"sector {sector_index:02d} line {source_line}"
        if not set(SECTOR_COLUMNS).issubset(source):
            errors.append(f"{context} is missing required fields")
            continue
        try:
            nm = as_int(source["nm"], "nm")
            row_sector = as_int(source["sector_index"], "sector_index")
            state_index = as_int(source["state_index"], "state_index")
            energy = as_float(source["energy"], "energy")
            l2 = as_float(source["l2"], "l2")
            ell = as_int(source["ell"], "ell")
            c2 = as_float(source["c2"], "c2")
            particle_hole = as_int(source["particle_hole"], "particle_hole")
            cartan_x1 = as_int(source["cartan_x1"], "cartan_x1")
            cartan_x2 = as_int(source["cartan_x2"], "cartan_x2")
            exchange_x = as_int(source["exchange_x"], "exchange_x")
            rotation_y = as_int(source["rotation_y"], "rotation_y")
            basis_dimension = as_int(source["basis_dimension"], "basis_dimension")
            residual = as_float(source["h_residual"], "h_residual")
        except (TypeError, ValueError) as exc:
            errors.append(f"{context}: {exc}")
            continue

        if nm != EXPECTED_NM:
            errors.append(f"{context}: nm={nm}, expected {EXPECTED_NM}")
        if row_sector != sector_index:
            errors.append(
                f"{context}: sector_index={row_sector}, expected {sector_index}"
            )
        if state_index in seen_states:
            errors.append(f"{context}: duplicate raw key ({sector_index},{state_index})")
        seen_states.add(state_index)
        labels = (particle_hole, cartan_x1, cartan_x2, exchange_x, rotation_y)
        if labels != expected_labels:
            errors.append(
                f"{context}: labels={labels}, expected {expected_labels}"
            )
        if basis_dimension <= 0:
            errors.append(f"{context}: non-positive basis_dimension={basis_dimension}")
        basis_dimensions.add(basis_dimension)
        if residual < 0:
            errors.append(f"{context}: negative h_residual={residual}")
        max_residual = max(max_residual, residual)
        if residual >= config.residual_limit:
            errors.append(
                f"{context}: h_residual={residual:.6g} is not below "
                f"{config.residual_limit:.6g}"
            )

        if ell < -1:
            errors.append(f"{context}: invalid ell={ell}")
        elif ell >= 0 and abs(l2 - ell * (ell + 1)) >= config.quantum_tolerance:
            errors.append(
                f"{context}: l2={l2:.12g} inconsistent with ell={ell}"
            )
        expected_rep = canonical_rep_from_c2(c2, config.quantum_tolerance)
        actual_rep = source["so5_rep"].strip()
        if expected_rep is not None and actual_rep != expected_rep:
            errors.append(
                f"{context}: so5_rep={actual_rep!r}, expected {expected_rep!r} "
                f"from c2={c2:.12g}"
            )
        if expected_rep is None and not actual_rep.startswith("C2="):
            errors.append(
                f"{context}: unrecognized c2={c2:.12g} lacks C2= placeholder"
            )

        enriched: dict[str, Any] = dict(source)
        enriched.update(
            {
                "_sector": sector_index,
                "_state": state_index,
                "_energy": energy,
                "_l2": l2,
                "_ell": ell,
                "_c2": c2,
                "_rep": actual_rep,
                "_particle_hole": particle_hole,
                "_residual": residual,
            }
        )
        rows.append(enriched)

    expected_states = set(range(1, config.states_per_sector + 1))
    if seen_states != expected_states:
        missing = sorted(expected_states - seen_states)
        extra = sorted(seen_states - expected_states)
        errors.append(
            f"sector {sector_index:02d} state_index inventory mismatch: "
            f"missing={missing}, extra={extra}"
        )
    if len(basis_dimensions) > 1:
        errors.append(
            f"sector {sector_index:02d} has inconsistent basis dimensions: "
            f"{sorted(basis_dimensions)}"
        )
    summary["basis_dimension"] = (
        next(iter(basis_dimensions)) if len(basis_dimensions) == 1 else None
    )
    summary["max_h_residual"] = max_residual if source_rows else None
    summary["expected_labels"] = list(expected_labels)
    return rows, errors, summary


def audit_sector_json(
    path: Path, sector_index: int, config: AuditConfig
) -> tuple[dict[str, Any] | None, list[str]]:
    errors: list[str] = []
    try:
        payload = json.loads(path.read_text(encoding="utf-8-sig"))
    except (OSError, json.JSONDecodeError) as exc:
        return None, [f"sector {sector_index:02d} invalid JSON: {exc}"]
    expected = {
        "sector": sector_index,
        "exit_code": 0,
        "termination": "completed",
        "states": config.states_per_sector,
    }
    for field, value in expected.items():
        if payload.get(field) != value:
            errors.append(
                f"sector {sector_index:02d} JSON {field}={payload.get(field)!r}, "
                f"expected {value!r}"
            )
    try:
        v0 = as_float(payload.get("v0"), f"sector {sector_index:02d} JSON v0")
        if abs(v0 - EXPECTED_V0) > 5e-12:
            errors.append(
                f"sector {sector_index:02d} JSON v0={v0}, expected {EXPECTED_V0}"
            )
    except (TypeError, ValueError) as exc:
        errors.append(str(exc))
    return payload, errors


def merge_match(a: dict[str, Any], b: dict[str, Any], config: AuditConfig) -> bool:
    return (
        abs(a["_energy"] - b["_energy"]) < config.energy_tolerance
        and abs(a["_l2"] - b["_l2"]) < config.quantum_tolerance
        and abs(a["_c2"] - b["_c2"]) < config.quantum_tolerance
        and a["_particle_hole"] == b["_particle_hole"]
    )


def find_anchor(
    rows: list[dict[str, Any]], ell: int, c2: float, parity: int, rep: str
) -> dict[str, Any] | None:
    candidates = [
        row
        for row in rows
        if row["_ell"] == ell
        and abs(row["_c2"] - c2) < QUANTUM_TOLERANCE
        and row["_particle_hole"] == parity
        and row["_rep"] == rep
    ]
    return min(candidates, key=lambda row: (row["_energy"], row["_sector"], row["_state"])) if candidates else None


def normalize_rows(
    rows: list[dict[str, Any]], config: AuditConfig, errors: list[str]
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    ordered = sorted(
        rows, key=lambda row: (row["_energy"], row["_sector"], row["_state"])
    )
    vacuum = ordered[0]
    current = find_anchor(ordered, ell=1, c2=3.0, parity=1, rep="10")
    stress = find_anchor(ordered, ell=2, c2=0.0, parity=1, rep="1")
    vacuum_ok = (
        vacuum["_ell"] == 0
        and abs(vacuum["_c2"]) < config.quantum_tolerance
        and vacuum["_particle_hole"] == 1
        and vacuum["_rep"] == "1"
    )
    if not vacuum_ok:
        add_error(
            errors,
            "global ground state is not the ell=0, SO(5)-singlet, particle-hole-even vacuum",
        )
    if current is None:
        add_error(errors, "no SO(5) current anchor (ell=1, c2=3, rep=10, parity=+1)")
    if stress is None:
        add_error(errors, "no stress anchor (ell=2, c2=0, rep=1, parity=+1)")
    if current is None or stress is None:
        return [], {
            "vacuum": row_identity(vacuum),
            "current": None if current is None else row_identity(current),
            "stress": None if stress is None else row_identity(stress),
        }

    scale = (current["_energy"] - vacuum["_energy"]) / 2.0
    if scale <= 0 or not math.isfinite(scale):
        add_error(errors, f"non-positive/non-finite current calibration scale: {scale}")
        return [], {}
    current_delta = (current["_energy"] - vacuum["_energy"]) / scale
    stress_delta = (stress["_energy"] - vacuum["_energy"]) / scale
    if abs(current_delta - 2.0) > 5e-13:
        add_error(errors, f"current calibration produced delta={current_delta:.17g}")
    if abs(stress_delta - 3.0) > config.stress_delta_tolerance:
        add_error(
            errors,
            f"stress delta={stress_delta:.12g} differs from 3 by more than "
            f"{config.stress_delta_tolerance}",
        )

    unique: list[dict[str, Any]] = []
    for row in ordered:
        gap = row["_energy"] - vacuum["_energy"]
        delta = gap / scale
        match = next(
            (level for level in unique if merge_match(row, level["_representative"], config)),
            None,
        )
        if match is None:
            unique.append(
                {
                    "_representative": row,
                    "_members": [row],
                    "_delta": delta,
                    "_gap": gap,
                }
            )
        else:
            match["_members"].append(row)

    normalized: list[dict[str, Any]] = []
    for rank, level in enumerate(unique, start=1):
        representative = level["_representative"]
        members = level["_members"]
        member_reps = {row["_rep"] for row in members}
        member_ells = {row["_ell"] for row in members}
        if len(member_reps) != 1 or len(member_ells) != 1:
            add_error(
                errors,
                f"merge cluster at energy {representative['_energy']:.12g} mixes "
                f"reps={sorted(member_reps)} or ell={sorted(member_ells)}",
            )
        if level["_delta"] < config.low_energy_delta:
            if representative["_ell"] < 0:
                add_error(
                    errors,
                    f"low-energy rank {rank} (delta={level['_delta']:.9g}) has unresolved ell",
                )
            if representative["_rep"].startswith("C2="):
                add_error(
                    errors,
                    f"low-energy rank {rank} (delta={level['_delta']:.9g}) has "
                    f"unresolved rep {representative['_rep']}",
                )
        normalized.append(
            {
                "nm": str(EXPECTED_NM),
                "u0": format(EXPECTED_U0, ".17g"),
                "v0": format(EXPECTED_V0, ".17g"),
                "calibration": "current",
                "rank": str(rank),
                "delta": format(level["_delta"], ".17g"),
                "energy": representative["energy"],
                "energy_gap": format(level["_gap"], ".17g"),
                "l2": representative["l2"],
                "ell": representative["ell"],
                "c2": representative["c2"],
                "so5_rep": representative["so5_rep"],
                "particle_hole": representative["particle_hole"],
                "cartan_x1": representative["cartan_x1"],
                "cartan_x2": representative["cartan_x2"],
                "exchange_x": representative["exchange_x"],
                "rotation_y": representative["rotation_y"],
                "basis_dimension": representative["basis_dimension"],
                "zero_weight_multiplicity": str(len(members)),
                "max_h_residual": format(
                    max(member["_residual"] for member in members), ".17g"
                ),
            }
        )

    for left_index, left in enumerate(unique):
        for right in unique[left_index + 1 :]:
            if merge_match(left["_representative"], right["_representative"], config):
                add_error(errors, "post-merge uniqueness gate found mergeable duplicate levels")
                break

    calibration = {
        "method": "Delta_J=2",
        "scale": scale,
        "vacuum_energy": vacuum["_energy"],
        "current_energy": current["_energy"],
        "current_delta": current_delta,
        "stress_energy": stress["_energy"],
        "stress_delta": stress_delta,
        "stress_absolute_deviation": abs(stress_delta - 3.0),
        "vacuum": row_identity(vacuum),
        "current": row_identity(current),
        "stress": row_identity(stress),
    }
    return normalized, calibration


def row_identity(row: dict[str, Any]) -> dict[str, Any]:
    return {
        "sector_index": row["_sector"],
        "state_index": row["_state"],
        "energy": row["_energy"],
        "ell": row["_ell"],
        "c2": row["_c2"],
        "so5_rep": row["_rep"],
        "particle_hole": row["_particle_hole"],
    }


def compare_legacy_merge(
    run_root: Path,
    normalized: list[dict[str, Any]],
    raw_rows: list[dict[str, Any]],
    errors: list[str],
) -> dict[str, Any]:
    merged_path = run_root / "so5_nm9_full_spectrum.csv"
    raw_path = run_root / "so5_nm9_full_spectrum_sector_states.csv"
    result: dict[str, Any] = {
        "merged_path": str(merged_path),
        "sector_states_path": str(raw_path),
        "merged_present": merged_path.is_file(),
        "sector_states_present": raw_path.is_file(),
        "status": "not_present_independent_normalization_used",
    }
    if merged_path.is_file():
        try:
            header, legacy = read_csv(merged_path)
            required = {
                "rank",
                "delta",
                "energy",
                "l2",
                "ell",
                "c2",
                "so5_rep",
                "particle_hole",
                "zero_weight_multiplicity",
            }
            if not required.issubset(header):
                raise ValueError(f"legacy merge missing columns {sorted(required - set(header))}")
            if len(legacy) != len(normalized):
                raise ValueError(
                    f"legacy merge has {len(legacy)} levels, independent merge has {len(normalized)}"
                )
            for index, (old, new) in enumerate(zip(legacy, normalized, strict=True), start=1):
                if as_int(old["rank"], "legacy.rank") != index:
                    raise ValueError(f"legacy merge rank mismatch at row {index}")
                for field, tolerance in (
                    ("energy", 5e-12),
                    ("delta", 5e-12),
                    ("l2", 5e-10),
                    ("c2", 5e-10),
                ):
                    if abs(as_float(old[field], field) - as_float(new[field], field)) > tolerance:
                        raise ValueError(f"legacy merge {field} mismatch at rank {index}")
                for field in ("ell", "so5_rep", "particle_hole", "zero_weight_multiplicity"):
                    if old[field] != new[field]:
                        raise ValueError(f"legacy merge {field} mismatch at rank {index}")
            result["merged_rows"] = len(legacy)
            result["status"] = "matched_independent_normalization"
        except (OSError, csv.Error, TypeError, ValueError) as exc:
            add_error(errors, f"legacy merged spectrum comparison failed: {exc}")
            result["status"] = "mismatch"
            result["error"] = str(exc)
    if raw_path.is_file():
        try:
            header, legacy_raw = read_csv(raw_path)
            required = {"sector_index", "state_index", "energy", "h_residual"}
            if not required.issubset(header):
                raise ValueError(
                    f"legacy sector-state merge missing columns {sorted(required - set(header))}"
                )
            if len(legacy_raw) != len(raw_rows):
                raise ValueError(
                    f"legacy sector-state merge has {len(legacy_raw)} rows, expected {len(raw_rows)}"
                )
            source_by_key = {(row["_sector"], row["_state"]): row for row in raw_rows}
            seen: set[tuple[int, int]] = set()
            for old in legacy_raw:
                key = (
                    as_int(old["sector_index"], "sector_index"),
                    as_int(old["state_index"], "state_index"),
                )
                if key in seen or key not in source_by_key:
                    raise ValueError(f"legacy sector-state invalid key {key}")
                seen.add(key)
                source = source_by_key[key]
                if abs(as_float(old["energy"], "energy") - source["_energy"]) > 5e-12:
                    raise ValueError(f"legacy sector-state energy mismatch at key {key}")
                if abs(as_float(old["h_residual"], "h_residual") - source["_residual"]) > 5e-15:
                    raise ValueError(f"legacy sector-state residual mismatch at key {key}")
            result["sector_state_rows"] = len(legacy_raw)
            result["sector_states_status"] = "matched_sources"
        except (OSError, csv.Error, TypeError, ValueError) as exc:
            add_error(errors, f"legacy sector-state comparison failed: {exc}")
            result["sector_states_status"] = "mismatch"
            result["sector_states_error"] = str(exc)
    return result


def build_manifest(
    run_root: Path,
    output_dir: Path,
    metadata_path: Path,
    expected_indices: list[int],
    status: str,
    normalized_written: bool,
) -> dict[str, Any]:
    sources: list[dict[str, Any]] = []
    candidates: list[tuple[str, Path]] = [
        ("run_metadata", metadata_path),
        ("runner", HERE / "run_local_n9_spectrum.ps1"),
        ("worker", HERE / "so5_dqcp_sector_task.jl"),
        ("legacy_merger", HERE / "merge_so5_dqcp_sectors.py"),
        ("validator", Path(__file__).resolve()),
    ]
    for index in expected_indices:
        candidates.extend(
            [
                (f"sector_{index:02d}_csv", run_root / "sectors" / f"sector_{index:02d}.csv"),
                (f"sector_{index:02d}_json", run_root / f"sector_{index:02d}.json"),
                (f"sector_{index:02d}_stdout", run_root / f"sector_{index:02d}.stdout.log"),
                (f"sector_{index:02d}_stderr", run_root / f"sector_{index:02d}.stderr.log"),
            ]
        )
    for role, path in candidates:
        if not path.is_file():
            continue
        stat = path.stat()
        sources.append(
            {
                "role": role,
                "path": str(path.resolve()),
                "size_bytes": stat.st_size,
                "mtime_utc": datetime.fromtimestamp(
                    stat.st_mtime, timezone.utc
                ).isoformat().replace("+00:00", "Z"),
                "sha256": sha256(path),
            }
        )
    digest_payload = "".join(
        f"{entry['role']}\0{entry['sha256']}\n"
        for entry in sorted(sources, key=lambda item: item["role"])
    ).encode("utf-8")
    return {
        "contract_id": CONTRACT_ID,
        "project_state_version": PROJECT_STATE_VERSION,
        "generated_utc": utc_now(),
        "run_root": str(run_root.resolve()),
        "status": status,
        "source_snapshot_sha256": hashlib.sha256(digest_payload).hexdigest(),
        "sources": sources,
        "outputs": {
            "manifest": str((output_dir / "n9_spectrum_manifest.json").resolve()),
            "validation": str((output_dir / "n9_spectrum_validation.json").resolve()),
            "normalized_spectrum": (
                str((output_dir / "so5_nm9_spectrum_normalized.csv").resolve())
                if normalized_written
                else None
            ),
        },
    }


def validate_run(
    run_root: Path,
    output_dir: Path | None = None,
    config: AuditConfig = AuditConfig(),
) -> dict[str, Any]:
    run_root = run_root.resolve()
    output_dir = (output_dir or run_root).resolve()
    checks: list[dict[str, Any]] = []
    errors: list[str] = []
    expected_indices = list(range(1, config.expected_sectors + 1))
    metadata, metadata_path = audit_metadata(run_root, config, errors)
    sector_dir = run_root / "sectors"
    present_csv: list[int] = []
    present_json: list[int] = []
    completed: list[int] = []
    raw_rows: list[dict[str, Any]] = []
    sector_summaries: list[dict[str, Any]] = []

    unexpected_files: list[str] = []
    if sector_dir.is_dir():
        pattern = re.compile(r"sector_(\d{2})\.csv$")
        for path in sorted(sector_dir.glob("sector_*.csv")):
            match = pattern.fullmatch(path.name)
            if match is None or int(match.group(1)) not in expected_indices:
                unexpected_files.append(path.name)
    else:
        add_error(errors, f"missing sector directory: {sector_dir}")
    if unexpected_files:
        add_error(errors, f"unexpected sector CSV artifacts: {unexpected_files}")

    for index in expected_indices:
        csv_path = sector_dir / f"sector_{index:02d}.csv"
        json_path = run_root / f"sector_{index:02d}.json"
        summary: dict[str, Any] = {
            "sector": index,
            "csv_present": csv_path.is_file(),
            "json_present": json_path.is_file(),
            "status": "missing",
        }
        sector_errors: list[str] = []
        sector_rows: list[dict[str, Any]] = []
        if csv_path.is_file():
            present_csv.append(index)
            sector_rows, csv_errors, csv_summary = audit_sector_csv(
                csv_path, index, config
            )
            summary.update(csv_summary)
            sector_errors.extend(csv_errors)
            raw_rows.extend(sector_rows)
        if json_path.is_file():
            present_json.append(index)
            payload, json_errors = audit_sector_json(json_path, index, config)
            sector_errors.extend(json_errors)
            if payload is not None:
                summary.update(
                    {
                        "termination": payload.get("termination"),
                        "exit_code": payload.get("exit_code"),
                        "wall_seconds": payload.get("wall_seconds"),
                        "peak_working_set_gib": payload.get("peak_working_set_gib"),
                    }
                )
        if csv_path.is_file() and json_path.is_file() and not sector_errors:
            summary["status"] = "completed_valid"
            completed.append(index)
        elif csv_path.is_file() or json_path.is_file():
            summary["status"] = "artifact_incomplete_or_invalid"
        summary["errors"] = sector_errors
        errors.extend(sector_errors)
        sector_summaries.append(summary)

    missing_csv = sorted(set(expected_indices) - set(present_csv))
    missing_json = sorted(set(expected_indices) - set(present_json))
    pending = sorted(set(expected_indices) - set(completed))
    add_check(
        checks,
        "sector_inventory",
        "pass" if not pending else "pending",
        {
            "completed": completed,
            "missing_csv": missing_csv,
            "missing_json": missing_json,
            "pending_or_invalid": pending,
        },
    )

    raw_keys = [(row["_sector"], row["_state"]) for row in raw_rows]
    unique_raw_keys = len(raw_keys) == len(set(raw_keys))
    if not unique_raw_keys:
        add_error(errors, "duplicate global raw (sector_index,state_index) keys")
    add_check(
        checks,
        "raw_key_uniqueness",
        "pass" if unique_raw_keys else "fail",
        {"rows_read": len(raw_rows), "unique_keys": len(set(raw_keys))},
    )
    maximum_residual = max((row["_residual"] for row in raw_rows), default=None)
    residual_ok = maximum_residual is None or maximum_residual < config.residual_limit
    add_check(
        checks,
        "hamiltonian_residual",
        "pass" if residual_ok else "fail",
        {"maximum": maximum_residual, "strict_upper_limit": config.residual_limit},
    )

    input_complete = (
        completed == expected_indices
        and len(raw_rows) == config.expected_sectors * config.states_per_sector
        and not errors
    )
    normalized: list[dict[str, Any]] = []
    calibration: dict[str, Any] | None = None
    merge_comparison: dict[str, Any] | None = None
    if input_complete:
        normalized, calibration = normalize_rows(raw_rows, config, errors)
        merge_comparison = compare_legacy_merge(
            run_root, normalized, raw_rows, errors
        )
        add_check(
            checks,
            "vacuum_current_stress_calibration",
            "pass" if calibration and not errors else "fail",
            calibration,
        )
        unresolved = [
            row
            for row in normalized
            if float(row["delta"]) < config.low_energy_delta
            and (int(row["ell"]) < 0 or row["so5_rep"].startswith("C2="))
        ]
        add_check(
            checks,
            "low_energy_quantum_labels",
            "pass" if not unresolved else "fail",
            {
                "delta_window": f"delta < {config.low_energy_delta}",
                "unresolved_ranks": [int(row["rank"]) for row in unresolved],
            },
        )
    else:
        add_check(
            checks,
            "full_20x50_and_calibration",
            "pending",
            "withheld until all 20 completed sector CSV/JSON pairs pass",
        )

    if errors:
        status = "failed"
    elif input_complete:
        status = "passed"
    else:
        status = "partial"

    normalized_path = output_dir / "so5_nm9_spectrum_normalized.csv"
    normalized_written = status == "passed"
    if normalized_written:
        atomic_write_csv(normalized_path, normalized, NORMALIZED_COLUMNS)

    manifest = build_manifest(
        run_root,
        output_dir,
        metadata_path,
        expected_indices,
        status,
        normalized_written,
    )
    manifest_path = output_dir / "n9_spectrum_manifest.json"
    validation_path = output_dir / "n9_spectrum_validation.json"
    report: dict[str, Any] = {
        "contract_id": CONTRACT_ID,
        "project_state_version": PROJECT_STATE_VERSION,
        "generated_utc": utc_now(),
        "status": status,
        "run_root": str(run_root),
        "configuration": {
            "expected_sectors": config.expected_sectors,
            "states_per_sector": config.states_per_sector,
            "expected_raw_rows": config.expected_sectors * config.states_per_sector,
            "residual_strict_upper_limit": config.residual_limit,
            "energy_merge_tolerance": config.energy_tolerance,
            "quantum_number_tolerance": config.quantum_tolerance,
            "low_energy_window": f"delta < {config.low_energy_delta}",
            "stress_delta_tolerance": config.stress_delta_tolerance,
        },
        "metadata": metadata,
        "inventory": {
            "completed_sectors": completed,
            "completed_count": len(completed),
            "present_csv_sectors": present_csv,
            "present_json_sectors": present_json,
            "missing_csv_sectors": missing_csv,
            "missing_json_sectors": missing_json,
            "pending_or_invalid_sectors": pending,
            "raw_rows_read": len(raw_rows),
            "normalized_unique_levels": len(normalized) if normalized_written else None,
            "maximum_h_residual": maximum_residual,
        },
        "sector_audit": sector_summaries,
        "checks": checks,
        "calibration": calibration,
        "legacy_merge_comparison": merge_comparison,
        "errors": errors,
        "source_snapshot_sha256": manifest["source_snapshot_sha256"],
        "outputs": {
            "manifest": str(manifest_path),
            "validation": str(validation_path),
            "normalized_spectrum": str(normalized_path) if normalized_written else None,
            "normalized_withheld_reason": (
                None
                if normalized_written
                else "full 20x50 validation has not passed"
            ),
            "stale_normalized_output_present": (
                normalized_path.is_file() and not normalized_written
            ),
        },
    }
    atomic_write_json(manifest_path, manifest)
    atomic_write_json(validation_path, report)
    return report


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_root", type=Path)
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--expected-sectors", type=int, default=EXPECTED_SECTORS)
    parser.add_argument("--states-per-sector", type=int, default=EXPECTED_STATES)
    parser.add_argument("--residual-limit", type=float, default=RESIDUAL_LIMIT)
    parser.add_argument("--low-energy-delta", type=float, default=LOW_ENERGY_DELTA)
    parser.add_argument(
        "--stress-delta-tolerance", type=float, default=STRESS_DELTA_TOLERANCE
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    config = AuditConfig(
        expected_sectors=args.expected_sectors,
        states_per_sector=args.states_per_sector,
        residual_limit=args.residual_limit,
        low_energy_delta=args.low_energy_delta,
        stress_delta_tolerance=args.stress_delta_tolerance,
    )
    report = validate_run(args.run_root, args.output_dir, config)
    inventory = report["inventory"]
    print(
        f"status={report['status']} completed={inventory['completed_count']}/"
        f"{config.expected_sectors} raw_rows={inventory['raw_rows_read']} "
        f"max_residual={inventory['maximum_h_residual']}"
    )
    if report["status"] == "partial":
        print(f"missing/pending sectors={inventory['pending_or_invalid_sectors']}")
        return 2
    if report["status"] == "failed":
        for error in report["errors"]:
            print(f"ERROR: {error}")
        return 1
    print(f"normalized spectrum={report['outputs']['normalized_spectrum']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
