#!/usr/bin/env python3
"""Strict N=6--10 full-spectrum extrapolation and bootstrap-sector comparison.

The calculation is deliberately non-lossy.  Every saved physical multiplet is
kept in ``level_inventory.csv``.  Fits use only the common Delta<=5.5 window,
and cross-N state identity is labelled *ordinal provisional*: exact SO(5), spin
and parity are enforced, but no wave-function fingerprint across different N
is invented.  Bootstrap roots are joined many-to-many by exact (SO(5), spin),
and only fuzzy-sphere even-parity levels are comparison eligible.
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
from collections import Counter, defaultdict
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable, Sequence

MODEL_ID = "so5_dqcp_sp4_half_filled"
CONTRACT = "dqcp-full-spectrum-n6-n10-extrapolation/v1"
N_VALUES = (6, 7, 8, 9, 10)
DELTA_MAX = 5.5
EXPECTED_COUNTS = {
    6: (946, 209),
    7: (969, 217),
    8: (975, 214),
    9: (691, 215),
    10: (703, 206),
}
COMMON_REPS = ("1", "5", "10", "14", "30", "35", "35prime", "55", "81", "91")
REP_ORDER = {rep: index for index, rep in enumerate(COMMON_REPS)}
TARGET_RE = re.compile(r"^n(?P<n>\d+)_(?P<window>saved|outside)_(?P<ordinal>\d+)$")
OUTSIDE_STATUS = "out_of_saved_window_Delta_gt_5p5"


def read_csv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise ValueError(f"missing CSV: {path}")
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames:
            raise ValueError(f"CSV has no header: {path}")
        rows = list(reader)
    if not rows:
        raise ValueError(f"CSV has no rows: {path}")
    return rows


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def csv_data_rows(path: Path) -> int:
    with path.open(encoding="utf-8") as handle:
        return max(sum(1 for _ in handle) - 1, 0)


def atomic_text(path: Path, text: str) -> None:
    if path.exists():
        raise ValueError(f"refuse overwrite: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(prefix=f".{path.name}.", dir=path.parent)
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="") as handle:
            handle.write(text)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, path)
    except Exception:
        try:
            os.unlink(temporary)
        except FileNotFoundError:
            pass
        raise


def write_csv(path: Path, rows: Sequence[dict[str, Any]], fields: Sequence[str] | None = None) -> None:
    if not rows:
        raise ValueError(f"refuse empty output: {path}")
    columns = list(fields or dict.fromkeys(key for row in rows for key in row))
    buffer: list[str] = []
    import io

    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=columns, extrasaction="raise", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    buffer.append(stream.getvalue())
    atomic_text(path, "".join(buffer))


def finite(raw: Any, *, context: str) -> float:
    try:
        value = float(raw)
    except (TypeError, ValueError) as error:
        raise ValueError(f"invalid number in {context}: {raw!r}") from error
    if not math.isfinite(value):
        raise ValueError(f"nonfinite number in {context}: {raw!r}")
    return value


def exact_sector(row: dict[str, Any]) -> tuple[str, int, str]:
    return str(row["so5_rep"]), int(row["spin"]), str(row["parity"])


def sort_key(row: dict[str, Any]) -> tuple[Any, ...]:
    rep, spin, parity = exact_sector(row)
    return (int(row["nm"]), REP_ORDER.get(rep, 999), rep, spin, parity, float(row["delta"]), int(row["rank"]))


def parse_bool(value: str) -> bool:
    normalized = value.strip().lower()
    if normalized in {"true", "1", "yes"}:
        return True
    if normalized in {"false", "0", "no", ""}:
        return False
    raise ValueError(f"invalid boolean: {value!r}")


def load_coverage(path: Path | None) -> dict[tuple[int, int], dict[str, str]]:
    if path is None:
        return {}
    result: dict[tuple[int, int], dict[str, str]] = {}
    for row_number, row in enumerate(read_csv(path), 2):
        for field in (
            "model_id", "nm", "target_id", "delta", "production_disposition",
            "bootstrap_comparable", "evidence_source", "classification",
        ):
            if field not in row:
                raise ValueError(f"coverage missing {field}: row {row_number}")
        if row["model_id"] != MODEL_ID:
            raise ValueError(f"coverage model mismatch: row {row_number}")
        match = TARGET_RE.fullmatch(row["target_id"])
        if match is None:
            raise ValueError(f"invalid coverage target_id: {row['target_id']}")
        nm = int(row["nm"])
        if nm != int(match.group("n")) or nm not in EXPECTED_COUNTS:
            raise ValueError(f"coverage target/N mismatch: row {row_number}")
        total_count, saved_count = EXPECTED_COUNTS[nm]
        ordinal = int(match.group("ordinal"))
        if ordinal <= 0:
            raise ValueError(f"coverage ordinal must be positive: row {row_number}")
        window = match.group("window")
        if window == "saved":
            if ordinal > saved_count:
                raise ValueError(f"saved coverage ordinal out of range: row {row_number}")
            rank = ordinal
            if finite(row["delta"], context=f"coverage row {row_number} delta") > DELTA_MAX:
                raise ValueError(f"saved coverage exceeds analysis window: row {row_number}")
        else:
            if ordinal > total_count - saved_count:
                raise ValueError(f"outside coverage ordinal out of range: row {row_number}")
            rank = saved_count + ordinal
            if finite(row["delta"], context=f"coverage row {row_number} delta") <= DELTA_MAX:
                raise ValueError(f"outside coverage is inside analysis window: row {row_number}")
            if (
                row["production_disposition"] != OUTSIDE_STATUS
                or row["classification"] != OUTSIDE_STATUS
                or parse_bool(row["bootstrap_comparable"])
                or row["evidence_source"] != "none"
                or row.get("channel_id", "")
                or row.get("evidence_channel_id", "")
            ):
                raise ValueError(f"invalid outside-window coverage disposition: row {row_number}")
        key = (nm, rank)
        if key in result:
            raise ValueError(f"duplicate coverage target: {key}")
        result[key] = row
    return result


def load_inventory(atlas_root: Path, coverage_path: Path | None) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    coverage = load_coverage(coverage_path)
    inventory: list[dict[str, Any]] = []
    sources: list[dict[str, Any]] = []
    seen_raw: set[tuple[int, str]] = set()
    for nm in N_VALUES:
        path = atlas_root / f"nm{nm}" / "spectrum_normalized.csv"
        source_rows = read_csv(path)
        sources.append({
            "role": f"validated_physical_spectrum_N{nm}",
            "path": str(path.resolve()),
            "sha256": sha256(path),
            "rows": len(source_rows),
        })
        inside = 0
        for position, source in enumerate(source_rows, 1):
            if int(source["nm"]) != nm or source["model_id"] != MODEL_ID:
                raise ValueError(f"spectrum identity mismatch: N={nm} row={position + 1}")
            rank = int(source["rank"])
            if rank != position:
                raise ValueError(f"noncontiguous physical rank at N={nm}: {rank} != {position}")
            delta = finite(source["delta"], context=f"N={nm} rank={rank} delta")
            spin = int(source["ell"])
            rep = source["so5_rep"]
            parity = source["parity"]
            if not rep or spin < 0 or parity not in {"+", "-"}:
                raise ValueError(f"invalid exact quantum labels at N={nm} rank={rank}")
            raw_key = source["raw_key"]
            if (nm, raw_key) in seen_raw:
                raise ValueError(f"duplicate physical raw key: N={nm} {raw_key}")
            seen_raw.add((nm, raw_key))
            in_window = delta <= DELTA_MAX
            inside += int(in_window)
            kk = coverage.get((nm, rank))
            if kk is not None:
                if (
                    kk["so5_rep"] != rep
                    or int(kk["spin"]) != spin
                    or kk["parity"] != parity
                    or abs(float(kk["delta"]) - delta) > 2e-10
                ):
                    raise ValueError(f"coverage/atlas mismatch at N={nm} rank={rank}")
                kk_status = kk["classification"]
                kk_confidence = kk["confidence"]
                kk_sensitive = parse_bool(kk["cutoff_sensitive"])
                kk_channel = kk["evidence_channel_id"] or kk["channel_id"]
                primary_weight = kk["primary_weight_t0p25"]
            else:
                kk_status = "pending_or_outside_KK_scope"
                kk_confidence = "none"
                kk_sensitive = False
                kk_channel = ""
                primary_weight = ""
            inventory.append({
                "level_id": f"N{nm}::{raw_key}",
                "model_id": MODEL_ID,
                "nm": nm,
                "rank": rank,
                "raw_key": raw_key,
                "delta": format(delta, ".17g"),
                "energy": source["energy"],
                "spin": spin,
                "so5_rep": rep,
                "parity": parity,
                "exact_sector": f"SO5[{rep}]|l={spin}|P={parity}",
                "analysis_window": "inside_Delta_le_5p5" if in_window else "retained_outside_fit_window",
                "zero_weight_multiplicity": source["zero_weight_multiplicity"],
                "max_h_residual": source["max_h_residual"],
                "kk_classification": kk_status,
                "kk_confidence": kk_confidence,
                "kk_cutoff_sensitive": str(kk_sensitive).lower(),
                "kk_channel_id": kk_channel,
                "kk_primary_weight_t0p25": primary_weight,
            })
        expected_total, expected_inside = EXPECTED_COUNTS[nm]
        if (len(source_rows), inside) != (expected_total, expected_inside):
            raise ValueError(
                f"N={nm} census mismatch: got total/inside={(len(source_rows), inside)}, "
                f"expected={(expected_total, expected_inside)}"
            )
    if coverage:
        inventory_keys = {(int(row["nm"]), int(row["rank"])) for row in inventory}
        unmatched = set(coverage) - inventory_keys
        if unmatched:
            raise ValueError(f"coverage contains unknown atlas targets: {sorted(unmatched)[:5]}")
        missing = inventory_keys - set(coverage)
        if missing:
            raise ValueError(f"coverage is missing atlas targets: {sorted(missing)[:5]}")
        sources.append({
            "role": "validated_full_spectrum_KK_coverage",
            "path": str(coverage_path.resolve()),
            "sha256": sha256(coverage_path),
            "rows": len(coverage),
        })
    inventory.sort(key=sort_key)
    return inventory, sources


def build_sector_census(inventory: Sequence[dict[str, Any]]) -> list[dict[str, Any]]:
    counts: Counter[tuple[int, str, int, str, str]] = Counter()
    for row in inventory:
        counts[(int(row["nm"]), str(row["so5_rep"]), int(row["spin"]), str(row["parity"]), str(row["analysis_window"]))] += 1
    output = []
    for (nm, rep, spin, parity, window), count in sorted(
        counts.items(), key=lambda item: (item[0][0], REP_ORDER.get(item[0][1], 999), item[0][1], item[0][2], item[0][3], item[0][4])
    ):
        output.append({"nm": nm, "so5_rep": rep, "spin": spin, "parity": parity, "analysis_window": window, "level_count": count})
    return output


@dataclass(frozen=True)
class Track:
    track_id: str
    sector: tuple[str, int, str]
    ordinal: int
    members: tuple[dict[str, Any], ...]
    cardinality_changed: bool


def build_tracks(inventory: Sequence[dict[str, Any]]) -> tuple[list[Track], list[dict[str, Any]], list[dict[str, Any]]]:
    pools: dict[tuple[int, str, int, str], list[dict[str, Any]]] = defaultdict(list)
    for row in inventory:
        if row["analysis_window"] == "inside_Delta_le_5p5":
            rep, spin, parity = exact_sector(row)
            pools[(int(row["nm"]), rep, spin, parity)].append(row)
    for rows in pools.values():
        rows.sort(key=lambda item: (float(item["delta"]), int(item["rank"])))

    sectors = sorted(
        {(rep, spin, parity) for _, rep, spin, parity in pools},
        key=lambda value: (REP_ORDER.get(value[0], 999), value[0], value[1], value[2]),
    )
    tracks: list[Track] = []
    memberships: list[dict[str, Any]] = []
    dispositions: list[dict[str, Any]] = []
    assigned: set[str] = set()
    for rep, spin, parity in sectors:
        counts = [len(pools[(nm, rep, spin, parity)]) for nm in N_VALUES]
        maximum = max(counts)
        changed = len(set(counts)) > 1
        for ordinal in range(1, maximum + 1):
            members = tuple(
                pools[(nm, rep, spin, parity)][ordinal - 1]
                for nm in N_VALUES
                if len(pools[(nm, rep, spin, parity)]) >= ordinal
            )
            track_id = f"ord|SO5[{rep}]|l{spin}|P{parity}|r{ordinal:03d}"
            track = Track(track_id, (rep, spin, parity), ordinal, members, changed)
            tracks.append(track)
            for row in members:
                if row["level_id"] in assigned:
                    raise ValueError(f"level assigned to multiple ordinal tracks: {row['level_id']}")
                assigned.add(row["level_id"])
                memberships.append({
                    "track_id": track_id,
                    "level_id": row["level_id"],
                    "nm": row["nm"],
                    "ordinal_in_exact_sector": ordinal,
                    "delta": row["delta"],
                    "so5_rep": rep,
                    "spin": spin,
                    "parity": parity,
                    "kk_classification": row["kk_classification"],
                    "membership_basis": "exact_sector_then_energy_ordinal",
                    "identity_status": "ordinal_provisional_no_cross_N_wavefunction_fingerprint",
                })
            if len(members) < 3:
                dispositions.append({
                    "record_type": "trajectory",
                    "record_id": track_id,
                    "disposition": "insufficient_sizes_for_fit",
                    "reason": f"only {len(members)} sizes present inside Delta<=5.5",
                })

    inside_ids = {row["level_id"] for row in inventory if row["analysis_window"] == "inside_Delta_le_5p5"}
    if assigned != inside_ids:
        raise ValueError("ordinal tracks are not an exact partition of the common analysis inventory")
    for row in inventory:
        if row["analysis_window"] != "inside_Delta_le_5p5":
            dispositions.append({
                "record_type": "level",
                "record_id": row["level_id"],
                "disposition": "retained_not_fitted",
                "reason": "Delta exceeds validated common extrapolation window 5.5",
            })
    return tracks, memberships, dispositions


def solve_small(matrix: Sequence[Sequence[float]], vector: Sequence[float]) -> list[float]:
    augmented = [list(map(float, row)) + [float(value)] for row, value in zip(matrix, vector)]
    size = len(augmented)
    for column in range(size):
        pivot = max(range(column, size), key=lambda row: abs(augmented[row][column]))
        if abs(augmented[pivot][column]) <= 1e-15:
            raise ValueError("singular regression normal matrix")
        augmented[column], augmented[pivot] = augmented[pivot], augmented[column]
        scale = augmented[column][column]
        augmented[column] = [value / scale for value in augmented[column]]
        for row in range(size):
            if row == column:
                continue
            factor = augmented[row][column]
            augmented[row] = [left - factor * right for left, right in zip(augmented[row], augmented[column])]
    return [augmented[row][-1] for row in range(size)]


def inverse_small(matrix: Sequence[Sequence[float]]) -> list[list[float]]:
    size = len(matrix)
    columns = [solve_small(matrix, [1.0 if row == column else 0.0 for row in range(size)]) for column in range(size)]
    return [[columns[column][row] for column in range(size)] for row in range(size)]


def regression(ns: Sequence[int], values: Sequence[float], degree: int) -> dict[str, Any]:
    x = [1.0 / float(nm) for nm in ns]
    y = [float(value) for value in values]
    design = [[value ** power for power in range(degree + 1)] for value in x]
    normal = [[sum(row[left] * row[right] for row in design) for right in range(degree + 1)] for left in range(degree + 1)]
    rhs = [sum(row[column] * value for row, value in zip(design, y)) for column in range(degree + 1)]
    coefficients = solve_small(normal, rhs)
    residual = [value - sum(coefficient * cell for coefficient, cell in zip(coefficients, row)) for value, row in zip(y, design)]
    rss = sum(value * value for value in residual)
    inverse = inverse_small(normal)
    norm_normal = max(sum(abs(value) for value in row) for row in normal)
    norm_inverse = max(sum(abs(value) for value in row) for row in inverse)
    condition = math.sqrt(norm_normal * norm_inverse)
    return {
        "intercept": float(coefficients[0]),
        "coefficient_1_over_n": float(coefficients[1]),
        "coefficient_1_over_n2": float(coefficients[2]) if degree == 2 else "",
        "rss": rss,
        "rmse": math.sqrt(rss / len(y)),
        "max_abs_residual": max(abs(value) for value in residual),
        "rank": degree + 1,
        "condition_number": condition,
    }


def fit_tracks(tracks: Sequence[Track]) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    fits: list[dict[str, Any]] = []
    summaries: list[dict[str, Any]] = []
    for track in tracks:
        if len(track.members) < 3:
            continue
        ns = [int(row["nm"]) for row in track.members]
        ys = [float(row["delta"]) for row in track.members]
        variants: list[tuple[str, list[int], int]] = [("linear_all", list(range(len(ns))), 1)]
        if len(ns) >= 4:
            variants.append(("quadratic_all", list(range(len(ns))), 2))
        late = [index for index, nm in enumerate(ns) if nm >= 7]
        if len(late) >= 3:
            variants.append(("linear_N7plus", late, 1))
        if len(ns) >= 4:
            for omitted in range(len(ns)):
                keep = [index for index in range(len(ns)) if index != omitted]
                if len(keep) >= 3:
                    variants.append((f"linear_LOO_N{ns[omitted]}", keep, 1))

        estimates: list[float] = []
        primary_estimate: float | None = None
        for fit_name, indices, degree in variants:
            fit_ns = [ns[index] for index in indices]
            fit_ys = [ys[index] for index in indices]
            result = regression(fit_ns, fit_ys, degree)
            estimates.append(result["intercept"])
            if fit_name == "linear_all":
                primary_estimate = result["intercept"]
            fits.append({
                "fit_id": f"{track.track_id}|{fit_name}",
                "track_id": track.track_id,
                "fit_variant": fit_name,
                "model": "a+b/N" if degree == 1 else "a+b/N+c/N^2",
                "sizes": ";".join(map(str, fit_ns)),
                "n_points": len(fit_ns),
                "degrees_of_freedom": len(fit_ns) - degree - 1,
                **result,
            })
        assert primary_estimate is not None
        classifications = Counter(str(row["kk_classification"]) for row in track.members)
        rep, spin, parity = track.sector
        summaries.append({
            "track_id": track.track_id,
            "so5_rep": rep,
            "spin": spin,
            "parity": parity,
            "ordinal_in_exact_sector": track.ordinal,
            "sizes_present": ";".join(map(str, ns)),
            "size_count": len(ns),
            "delta_infinity_linear": format(primary_estimate, ".17g"),
            "envelope_lower": format(min(estimates), ".17g"),
            "envelope_upper": format(max(estimates), ".17g"),
            "model_window_loo_spread": format(max(estimates) - min(estimates), ".17g"),
            "sector_cardinality_status": "changed_across_N" if track.cardinality_changed else "constant_across_N",
            "kk_classification_counts": ";".join(f"{key}:{value}" for key, value in sorted(classifications.items())),
            "identity_status": "ordinal_provisional_no_cross_N_wavefunction_fingerprint",
            "uncertainty_status": "nonstatistical_model_window_LOO_envelope",
        })
    return fits, summaries


def load_bootstrap(path: Path) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    source = read_csv(path)
    eligible: list[dict[str, Any]] = []
    for row in source:
        rep = row["canonical_representation"]
        spin = int(row["spin"])
        delta = finite(row["delta"], context=f"bootstrap {row['bootstrap_root_id']}")
        comparison = parse_bool(row["comparison_eligible"])
        if comparison:
            eligible.append({**row, "canonical_representation": rep, "spin": spin, "delta": delta})
    return eligible, {
        "role": "vst_mixing_bootstrap_lambda19_raw_roots",
        "path": str(path.resolve()),
        "sha256": sha256(path),
        "rows": len(source),
        "eligible_rows": len(eligible),
    }


def bootstrap_edges(summaries: Sequence[dict[str, Any]], roots: Sequence[dict[str, Any]]) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    by_sector: dict[tuple[str, int], list[dict[str, Any]]] = defaultdict(list)
    for root in roots:
        by_sector[(str(root["canonical_representation"]), int(root["spin"]))].append(root)
    edges: list[dict[str, Any]] = []
    dispositions: list[dict[str, Any]] = []
    for summary in summaries:
        if summary["parity"] != "+":
            dispositions.append({
                "record_type": "trajectory",
                "record_id": summary["track_id"],
                "disposition": "bootstrap_out_of_scope_odd_fuzzy_parity",
                "reason": "v-s-t mixing bootstrap comparison admits only even fuzzy parity",
            })
            continue
        matches = by_sector[(str(summary["so5_rep"]), int(summary["spin"]))]
        if not matches:
            dispositions.append({
                "record_type": "trajectory",
                "record_id": summary["track_id"],
                "disposition": "no_exact_bootstrap_sector_root",
                "reason": "no comparison-eligible Lambda=19 root in exact (SO5, spin) sector",
            })
            continue
        estimate = float(summary["delta_infinity_linear"])
        lower = float(summary["envelope_lower"])
        upper = float(summary["envelope_upper"])
        for root in sorted(matches, key=lambda item: (float(item["delta"]), item["bootstrap_root_id"])):
            delta = float(root["delta"])
            residual = delta - estimate
            edges.append({
                "edge_id": f"bootstrap_edge_{len(edges) + 1:06d}",
                "track_id": summary["track_id"],
                "bootstrap_root_id": root["bootstrap_root_id"],
                "so5_rep": summary["so5_rep"],
                "spin": summary["spin"],
                "fuzzy_parity": summary["parity"],
                "delta_infinity": summary["delta_infinity_linear"],
                "envelope_lower": summary["envelope_lower"],
                "envelope_upper": summary["envelope_upper"],
                "delta_bootstrap": format(delta, ".17g"),
                "delta_difference": format(residual, ".17g"),
                "residual_percent": format(100.0 * residual / estimate, ".17g"),
                "bootstrap_inside_extrapolation_envelope": str(lower <= delta <= upper).lower(),
                "join_basis": "exact_SO5_rep_and_spin_many_to_many",
                "assignment_status": "candidate_edge_not_operator_identification",
                "identity_status": "not_identified",
            })
    return edges, dispositions


def manifest_rows(sources: Sequence[dict[str, Any]], outputs: Sequence[Path]) -> list[dict[str, Any]]:
    rows = [dict(source) for source in sources]
    for path in outputs:
        rows.append({
            "role": "derived_output",
            "path": str(path.resolve()),
            "sha256": sha256(path),
            "rows": csv_data_rows(path) if path.suffix == ".csv" else "",
        })
    return rows


def run(atlas_root: Path, bootstrap_path: Path, outdir: Path, coverage_path: Path | None = None) -> dict[str, Any]:
    if outdir.exists():
        raise ValueError(f"output directory already exists: {outdir}")
    outdir.mkdir(parents=True)
    inventory, sources = load_inventory(atlas_root, coverage_path)
    census = build_sector_census(inventory)
    tracks, memberships, dispositions = build_tracks(inventory)
    fits, summaries = fit_tracks(tracks)
    roots, bootstrap_source = load_bootstrap(bootstrap_path)
    sources.append(bootstrap_source)
    edges, bootstrap_dispositions = bootstrap_edges(summaries, roots)
    dispositions.extend(bootstrap_dispositions)

    tables = {
        "level_inventory.csv": inventory,
        "sector_census.csv": census,
        "trajectory_membership.csv": memberships,
        "finite_size_fits.csv": fits,
        "continuum_summary.csv": summaries,
        "bootstrap_comparison_edges.csv": edges,
        "dispositions.csv": dispositions,
    }
    output_paths: list[Path] = []
    for name, rows in tables.items():
        path = outdir / name
        write_csv(path, rows)
        output_paths.append(path)

    expected_inside = sum(value[1] for value in EXPECTED_COUNTS.values())
    checks = [
        {"id": "inventory_complete", "status": "PASS" if len(inventory) == sum(value[0] for value in EXPECTED_COUNTS.values()) else "FAIL"},
        {"id": "analysis_window_complete", "status": "PASS" if sum(row["analysis_window"] == "inside_Delta_le_5p5" for row in inventory) == expected_inside else "FAIL"},
        {"id": "membership_partition", "status": "PASS" if len(memberships) == expected_inside else "FAIL"},
        {"id": "fit_inputs_minimum_three_sizes", "status": "PASS" if all(int(row["n_points"]) >= 3 for row in fits) else "FAIL"},
        {"id": "bootstrap_even_parity_only", "status": "PASS" if all(row["fuzzy_parity"] == "+" for row in edges) else "FAIL"},
        {"id": "bootstrap_many_to_many_unassigned", "status": "PASS" if all(row["identity_status"] == "not_identified" for row in edges) else "FAIL"},
        {"id": "no_state_identity_overclaim", "status": "PASS" if all("ordinal_provisional" in row["identity_status"] for row in summaries) else "FAIL"},
    ]
    if any(row["status"] != "PASS" for row in checks):
        raise ValueError(f"validation failed: {checks}")
    validation = {
        "contract": CONTRACT,
        "status": "PASS",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "delta_max": DELTA_MAX,
        "counts": {
            "inventory": len(inventory),
            "inside_window": expected_inside,
            "tracks": len(tracks),
            "fitted_tracks": len(summaries),
            "fit_rows": len(fits),
            "bootstrap_edges": len(edges),
            "dispositions": len(dispositions),
        },
        "checks": checks,
        "nonclaims": [
            "Energy ordinal inside an exact symmetry sector is not a cross-N wave-function identity.",
            "The fit envelope is a non-statistical model/window/leave-one-out sensitivity range.",
            "A bootstrap edge is a sector-compatible candidate, not an operator assignment.",
            "Levels above Delta=5.5 are retained in the inventory but not extrapolated.",
        ],
    }
    validation_path = outdir / "validation.json"
    atomic_text(validation_path, json.dumps(validation, indent=2, sort_keys=True) + "\n")
    output_paths.append(validation_path)
    manifest = manifest_rows(sources, output_paths)
    manifest_path = outdir / "source_manifest.csv"
    write_csv(manifest_path, manifest)
    success = {
        "status": "PASS",
        "contract": CONTRACT,
        "validation_sha256": sha256(validation_path),
        "manifest_sha256": sha256(manifest_path),
    }
    atomic_text(outdir / "SUCCESS", "\n".join(f"{key}={value}" for key, value in success.items()) + "\n")
    return validation


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--atlas-root", required=True, type=Path)
    parser.add_argument("--bootstrap-roots", required=True, type=Path)
    parser.add_argument("--coverage", type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    validation = run(args.atlas_root.resolve(), args.bootstrap_roots.resolve(), args.outdir.resolve(), args.coverage.resolve() if args.coverage else None)
    print(json.dumps(validation["counts"], sort_keys=True))
    print(f"wrote {args.outdir.resolve()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
