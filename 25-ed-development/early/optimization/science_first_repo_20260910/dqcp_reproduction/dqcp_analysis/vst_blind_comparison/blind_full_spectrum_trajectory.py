#!/usr/bin/env python3
"""Hash-bound, fuzzy-only N=6--10 full-spectrum trajectory analysis.

This tool intentionally has no bootstrap input, parser, path discovery, or
output fields.  It replays the locked finite-size models on the complete,
already KK-classified atlas.  Energy ordinal is retained only as a provisional
cross-size bookkeeping device: the program never creates a nearest-target or
nearest-root identity.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import os
import sys
import tempfile
from collections import defaultdict
from pathlib import Path
from typing import Any, Iterable, Sequence


MODEL_ID = "so5_dqcp_sp4_half_filled"
PRIMARY_NS = (6, 7, 8, 9, 10)
SECONDARY_NS = (7, 8, 9, 10)
KK_HEADLINE = "K_primary_subspace_supported"
REQUIRED_LEVEL_FIELDS = (
    "level_id", "model_id", "nm", "rank", "raw_key", "delta", "energy", "spin",
    "so5_rep", "parity", "exact_sector", "analysis_window", "zero_weight_multiplicity",
    "max_h_residual", "kk_classification", "kk_confidence", "kk_cutoff_sensitive",
    "kk_channel_id", "kk_primary_weight_t0p25",
)


class ValidationError(ValueError):
    pass


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def canonical_sha(value: Any) -> str:
    payload = json.dumps(value, ensure_ascii=True, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(payload).hexdigest()


def read_csv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise ValidationError(f"missing CSV: {path}")
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames:
            raise ValidationError(f"CSV has no header: {path}")
        rows = list(reader)
    if not rows:
        raise ValidationError(f"CSV has no data rows: {path}")
    return rows


def finite(value: Any, context: str) -> float:
    try:
        parsed = float(value)
    except (TypeError, ValueError) as error:
        raise ValidationError(f"invalid float in {context}: {value!r}") from error
    if not math.isfinite(parsed):
        raise ValidationError(f"nonfinite float in {context}: {value!r}")
    return parsed


def resolve(text: str, root: Path) -> Path:
    path = Path(text)
    return path if path.is_absolute() else root / path


def atomic_write(path: Path, content: str) -> None:
    if path.exists():
        raise ValidationError(f"create-only refusal: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(prefix=f".{path.name}.", dir=path.parent)
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="") as handle:
            handle.write(content)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, path)
    except Exception:
        try:
            os.unlink(temporary)
        except FileNotFoundError:
            pass
        raise


def text_csv(rows: Sequence[dict[str, Any]], fields: Sequence[str]) -> str:
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="raise", lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow({key: format_value(row.get(key, "")) for key in fields})
    return stream.getvalue()


def format_value(value: Any) -> str:
    return format(value, ".17g") if isinstance(value, float) else str(value)


def write_csv(path: Path, rows: Sequence[dict[str, Any]], fields: Sequence[str]) -> None:
    atomic_write(path, text_csv(rows, fields))


def write_json(path: Path, value: Any) -> None:
    atomic_write(path, json.dumps(value, ensure_ascii=True, indent=2, sort_keys=True) + "\n")


def require_manifest_file(manifest: dict[str, Any], role: str, root: Path) -> tuple[Path, str]:
    entries = [entry for entry in manifest.get("files", []) if entry.get("role") == role]
    if len(entries) != 1:
        raise ValidationError(f"fuzzy manifest requires exactly one {role}")
    entry = entries[0]
    path = resolve(str(entry["path"]), root)
    expected = str(entry["sha256"])
    if not path.is_file() or sha256(path) != expected:
        raise ValidationError(f"manifest hash verification failed for {role}: {path}")
    return path.resolve(), expected


def verify_locked_inputs(args: argparse.Namespace) -> dict[str, Any]:
    root = Path(args.project_root).resolve()
    protocol_path = Path(args.protocol).resolve()
    fuzzy_path = Path(args.fuzzy_manifest).resolve()
    protocol = json.loads(protocol_path.read_text(encoding="utf-8"))
    fuzzy = json.loads(fuzzy_path.read_text(encoding="utf-8"))
    if protocol.get("status") != "LOCKED_BEFORE_BOOTSTRAP_NUMERIC_ACCESS":
        raise ValidationError("blind protocol is not locked")
    if tuple(protocol.get("scope", {}).get("primary_sequence", {}).get("N", [])) != PRIMARY_NS:
        raise ValidationError("protocol headline N sequence is not N=6..10")
    if tuple(protocol.get("finite_size_fits", {}).get("primary", {}).get("N", [])) != PRIMARY_NS:
        raise ValidationError("protocol M1 N sequence changed")
    if tuple(fuzzy.get("primary_N", [])) != PRIMARY_NS:
        raise ValidationError("fuzzy manifest headline N sequence changed")
    source_manifest, source_hash = require_manifest_file(fuzzy, "full_spectrum_source_manifest", root)
    validation, validation_hash = require_manifest_file(fuzzy, "full_spectrum_validation", root)
    ledger, ledger_hash = require_manifest_file(fuzzy, "qualification_ledger_csv", root)
    supplied = {
        "derived_source_manifest": Path(args.derived_source_manifest).resolve(),
        "full_spectrum_validation": Path(args.full_spectrum_validation).resolve(),
        "qualification_ledger": Path(args.ledger).resolve(),
    }
    expected = {
        "derived_source_manifest": source_manifest,
        "full_spectrum_validation": validation,
        "qualification_ledger": ledger,
    }
    for key, path in supplied.items():
        if path != expected[key]:
            raise ValidationError(f"{key} must be the fuzzy-manifest-bound file: {expected[key]}")
    validation_payload = json.loads(validation.read_text(encoding="utf-8"))
    if validation_payload.get("status") != "PASS":
        raise ValidationError("manifest-bound full-spectrum validation is not PASS")
    return {
        "project_root": str(root), "protocol": {"path": str(protocol_path), "sha256": sha256(protocol_path)},
        "fuzzy_manifest": {"path": str(fuzzy_path), "sha256": sha256(fuzzy_path)},
        "bound_inputs": [
            {"role": "full_spectrum_source_manifest", "path": str(source_manifest), "sha256": source_hash},
            {"role": "full_spectrum_validation", "path": str(validation), "sha256": validation_hash},
            {"role": "qualification_ledger_csv", "path": str(ledger), "sha256": ledger_hash},
        ],
    }


def verify_level_inventory(path: Path, source_manifest: Path) -> tuple[list[dict[str, str]], dict[str, str]]:
    rows = read_csv(path)
    absent = sorted(set(REQUIRED_LEVEL_FIELDS) - set(rows[0]))
    if absent:
        raise ValidationError("level inventory missing fields: " + ", ".join(absent))
    source_rows = read_csv(source_manifest)
    own = [row for row in source_rows if row.get("role") == "derived_output" and row.get("path", "").endswith("/level_inventory.csv")]
    if len(own) != 1:
        raise ValidationError("source manifest has no unique level_inventory derived-output hash")
    actual = sha256(path)
    if actual != own[0].get("sha256"):
        raise ValidationError("level inventory SHA256 does not match the hash-bound source manifest")
    seen: set[str] = set()
    counts: dict[int, int] = defaultdict(int)
    for index, row in enumerate(rows, 2):
        if row["level_id"] in seen:
            raise ValidationError(f"duplicate stable level ID at row {index}: {row['level_id']}")
        seen.add(row["level_id"])
        if row["model_id"] != MODEL_ID:
            raise ValidationError(f"model mismatch at row {index}")
        nm, rank = int(row["nm"]), int(row["rank"])
        if nm not in PRIMARY_NS or rank < 1:
            raise ValidationError(f"invalid N/rank at row {index}")
        finite(row["delta"], f"level row {index} delta")
        finite(row["energy"], f"level row {index} energy")
        finite(row["max_h_residual"], f"level row {index} residual")
        if int(row["spin"]) < 0 or row["parity"] not in {"+", "-"} or not row["so5_rep"]:
            raise ValidationError(f"invalid exact sector at row {index}")
        counts[nm] += 1
    if set(counts) != set(PRIMARY_NS):
        raise ValidationError("level inventory does not contain every headline N")
    return rows, {"path": str(path.resolve()), "sha256": actual, "rows": str(len(rows))}


def verify_qualification(ledger: Path) -> tuple[list[dict[str, str]], list[dict[str, Any]]]:
    rows = read_csv(ledger)
    by_n = {int(row["nm"]): row for row in rows}
    for nm in PRIMARY_NS:
        row = by_n.get(nm)
        if row is None or row.get("headline_spectrum_eligibility") != "eligible":
            raise ValidationError(f"N={nm} is not headline spectrum eligible")
    diagnostics = []
    n5 = by_n.get(5)
    if n5 is None or n5.get("headline_spectrum_eligibility") != "eligible":
        diagnostics.append({
            "record_type": "size_gap", "record_id": "N5", "disposition": "N5_FULL_SPECTRUM_NOT_HEADLINE_AVAILABLE",
            "reason": "Frozen qualification ledger excludes N5 from the canonical full-spectrum headline atlas; no N5 fit is attempted.",
        })
    return rows, diagnostics


def sector(row: dict[str, str]) -> tuple[str, int, str]:
    return row["so5_rep"], int(row["spin"]), row["parity"]


def build_tracks(rows: Sequence[dict[str, str]]) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]]]:
    inside = [row for row in rows if row["analysis_window"] == "inside_Delta_le_5p5"]
    pools: dict[tuple[str, int, str], dict[int, list[dict[str, str]]]] = defaultdict(lambda: defaultdict(list))
    for row in inside:
        pools[sector(row)][int(row["nm"])].append(row)
    memberships: list[dict[str, Any]] = []
    trajectories: list[dict[str, Any]] = []
    events: list[dict[str, Any]] = []
    dispositions: list[dict[str, Any]] = []
    for sec in sorted(pools, key=lambda item: (item[0], item[1], item[2])):
        by_n = pools[sec]
        for values in by_n.values():
            values.sort(key=lambda row: (finite(row["delta"], row["level_id"]), int(row["rank"])))
        cardinality = {nm: len(by_n[nm]) for nm in PRIMARY_NS}
        maximum = max(cardinality.values())
        rep, spin, parity = sec
        cardinality_text = ";".join(f"N{nm}:{cardinality[nm]}" for nm in PRIMARY_NS)
        for earlier, later in zip(PRIMARY_NS, PRIMARY_NS[1:]):
            before, after = cardinality[earlier], cardinality[later]
            if after != before:
                events.append({
                    "event_id": f"sector|SO5[{rep}]|l{spin}|P{parity}|N{earlier}_N{later}",
                    "event_type": "birth" if after > before else "death",
                    "so5_rep": rep, "spin": spin, "parity": parity, "from_N": earlier, "to_N": later,
                    "from_cardinality": before, "to_cardinality": after,
                    "identity_disposition": "ordinal_provisional_split_merge_ambiguity_no_wavefunction_fingerprint",
                })
        for ordinal in range(1, maximum + 1):
            track_id = f"ord|SO5[{rep}]|l{spin}|P{parity}|r{ordinal:03d}"
            member_ns = []
            kk_all = True
            for nm in PRIMARY_NS:
                if ordinal <= cardinality[nm]:
                    level = by_n[nm][ordinal - 1]
                    member_ns.append(nm)
                    kk_all = kk_all and level["kk_classification"] == KK_HEADLINE
                    memberships.append({
                        "track_id": track_id, "level_id": level["level_id"], "nm": nm, "ordinal_in_exact_sector": ordinal,
                        "delta": level["delta"], "energy": level["energy"], "so5_rep": rep, "spin": spin, "parity": parity,
                        "kk_classification": level["kk_classification"], "kk_channel_id": level["kk_channel_id"],
                        "max_h_residual": level["max_h_residual"], "membership_basis": "exact_sector_then_energy_ordinal",
                        "identity_status": "ordinal_provisional_no_cross_N_wavefunction_fingerprint",
                    })
            missing = [nm for nm in PRIMARY_NS if nm not in member_ns]
            status = "KK_PRIMARY_HEADLINE_ELIGIBLE" if tuple(member_ns) == PRIMARY_NS and kk_all else "DIAGNOSTIC_ONLY"
            trajectories.append({
                "track_id": track_id, "so5_rep": rep, "spin": spin, "parity": parity, "ordinal_in_exact_sector": ordinal,
                "sizes_present": ";".join(map(str, member_ns)), "sizes_missing": ";".join(map(str, missing)),
                "sector_cardinalities": cardinality_text, "cardinality_changed": str(len(set(cardinality.values())) > 1).lower(),
                "trajectory_status": status, "identity_status": "ordinal_provisional_no_cross_N_wavefunction_fingerprint",
                "branch_disposition": "split_merge_ambiguity_preserved" if missing else "no_cardinality_gap_for_ordinal",
            })
            if missing:
                dispositions.append({"record_type": "trajectory", "record_id": track_id,
                    "disposition": "ORDINAL_BRANCH_INCOMPLETE_OR_AMBIGUOUS",
                    "reason": "Exact-sector cardinality changes across N; the energy ordinal is not a wavefunction identity."})
            elif not kk_all:
                dispositions.append({"record_type": "trajectory", "record_id": track_id,
                    "disposition": "KK_NONPRIMARY_OR_MIXED_DIAGNOSTIC_ONLY",
                    "reason": "All five sizes exist but at least one level is not K-primary-subspace supported."})
    for row in rows:
        if row["analysis_window"] != "inside_Delta_le_5p5":
            dispositions.append({"record_type": "level", "record_id": row["level_id"], "disposition": "RETAINED_OUTSIDE_FIT_WINDOW",
                "reason": "Level is retained losslessly but outside the frozen Delta<=5.5 trajectory window."})
    return memberships, trajectories, events, dispositions


def solve(matrix: list[list[float]], rhs: list[float]) -> list[float]:
    augmented = [row[:] + [value] for row, value in zip(matrix, rhs)]
    for col in range(len(rhs)):
        pivot = max(range(col, len(rhs)), key=lambda row: abs(augmented[row][col]))
        if abs(augmented[pivot][col]) < 1e-14:
            raise ValidationError("rank-deficient finite-size fit")
        augmented[col], augmented[pivot] = augmented[pivot], augmented[col]
        scale = augmented[col][col]
        augmented[col] = [value / scale for value in augmented[col]]
        for row in range(len(rhs)):
            if row != col:
                factor = augmented[row][col]
                augmented[row] = [left - factor * right for left, right in zip(augmented[row], augmented[col])]
    return [row[-1] for row in augmented]


def condition(design: list[list[float]]) -> float:
    # Stable enough for the fixed two/three-column registered designs.
    gram = [[sum(row[i] * row[j] for row in design) for j in range(len(design[0]))] for i in range(len(design[0]))]
    if len(gram) == 2:
        trace, det = gram[0][0] + gram[1][1], gram[0][0] * gram[1][1] - gram[0][1] ** 2
        low = (trace - math.sqrt(max(0.0, trace * trace - 4 * det))) / 2
        high = (trace + math.sqrt(max(0.0, trace * trace - 4 * det))) / 2
        return math.inf if low <= 0 else math.sqrt(high / low)
    # The absolute value is only a condition diagnostic, not a fit weight.
    norms = [math.sqrt(gram[i][i]) for i in range(3)]
    normalized = [[gram[i][j] / (norms[i] * norms[j]) for j in range(3)] for i in range(3)]
    # Jacobi sweep for the symmetric 3x3 correlation matrix.
    for _ in range(80):
        p, q = max(((i, j) for i in range(3) for j in range(i + 1, 3)), key=lambda pair: abs(normalized[pair[0]][pair[1]]))
        if abs(normalized[p][q]) < 1e-14: break
        theta = .5 * math.atan2(2 * normalized[p][q], normalized[q][q] - normalized[p][p])
        c, s = math.cos(theta), math.sin(theta)
        app, aqq = normalized[p][p], normalized[q][q]
        normalized[p][p], normalized[q][q], normalized[p][q], normalized[q][p] = c*c*app-2*s*c*normalized[p][q]+s*s*aqq, s*s*app+2*s*c*normalized[p][q]+c*c*aqq, 0.0, 0.0
        for k in range(3):
            if k not in (p, q):
                aik, akq = normalized[k][p], normalized[k][q]
                normalized[k][p] = normalized[p][k] = c*aik-s*akq
                normalized[k][q] = normalized[q][k] = s*aik+c*akq
    eigen = [normalized[i][i] for i in range(3)]
    return math.inf if min(eigen) <= 0 else math.sqrt(max(eigen) / min(eigen))


def one_fit(values: dict[int, float], ns: tuple[int, ...], model: str) -> dict[str, Any]:
    if model == "M3":
        design, formula = [[1., 1. / (n - 1)] for n in ns], "X_N=X_inf+a/(N-1)"
    elif model == "Q1":
        design, formula = [[1., 1. / n, 1. / (n*n)] for n in ns], "X_N=X_inf+a/N+b/N^2"
    else:
        design, formula = [[1., 1. / n] for n in ns], "X_N=X_inf+a/N"
    y = [values[n] for n in ns]
    gram = [[sum(row[i] * row[j] for row in design) for j in range(len(design[0]))] for i in range(len(design[0]))]
    rhs = [sum(row[i] * value for row, value in zip(design, y)) for i in range(len(design[0]))]
    coeff = solve(gram, rhs)
    residuals = [value - sum(c*x for c, x in zip(coeff, row)) for row, value in zip(design, y)]
    return {"model": model, "formula": formula, "sizes": ";".join(map(str, ns)), "n_points": len(ns),
            "intercept": coeff[0], "slope": coeff[1], "quadratic": coeff[2] if len(coeff) == 3 else "",
            "rss": sum(value*value for value in residuals), "rmse": math.sqrt(sum(value*value for value in residuals)/len(ns)),
            "max_abs_residual": max(abs(value) for value in residuals), "normalized_design_condition": condition(design)}


def fit_tracks(trajectories: Sequence[dict[str, Any]], memberships: Sequence[dict[str, Any]]) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]]]:
    by_track: dict[str, dict[int, float]] = defaultdict(dict)
    kk_by_track: dict[str, dict[int, str]] = defaultdict(dict)
    for row in memberships:
        by_track[row["track_id"]][int(row["nm"])] = finite(row["delta"], row["level_id"])
        kk_by_track[row["track_id"]][int(row["nm"])] = str(row["kk_classification"])
    fits: list[dict[str, Any]] = []
    summaries: list[dict[str, Any]] = []
    diagnostics: list[dict[str, Any]] = []
    for track in trajectories:
        ident, values = track["track_id"], by_track[track["track_id"]]
        headline = track["trajectory_status"] == "KK_PRIMARY_HEADLINE_ELIGIBLE"
        m2_eligible = all(n in values and kk_by_track[ident].get(n) == KK_HEADLINE for n in SECONDARY_NS)
        if not headline and not m2_eligible:
            diagnostics.append({"record_type": "fit", "record_id": ident, "disposition": "NOT_HEADLINE_FIT_ELIGIBLE",
                "reason": "No frozen fit window has sufficient KK-primary-supported sizes."})
            continue
        models = (("M1", PRIMARY_NS), ("M2", SECONDARY_NS), ("M3", PRIMARY_NS), ("Q1", PRIMARY_NS))
        result = []
        for model, ns in models:
            if model != "M2" and not headline:
                continue
            if model == "M2" and not m2_eligible:
                continue
            row = one_fit(values, ns, model)
            row.update({"track_id": ident, "comparison_status": "NOT_UNBLINDED",
                        "fit_status": "OK" if headline else "SECONDARY_DIAGNOSTIC_ONLY",
                        "identity_status": track["identity_status"],
                        "fit_eligibility": track["trajectory_status"] if headline else "M2_KK_PRIMARY_DIAGNOSTIC_ELIGIBLE"})
            fits.append(row); result.append(row)
        if not headline:
            diagnostics.append({"record_type": "fit", "record_id": ident, "disposition": "M2_ONLY_NO_M1_HEADLINE",
                "reason": "N7..10 supports frozen M2, but missing N6 prevents the frozen M1/M3/Q1/LOO headline suite."})
            continue
        for omitted in PRIMARY_NS:
            row = one_fit(values, tuple(n for n in PRIMARY_NS if n != omitted), "M1")
            row.update({"track_id": ident, "comparison_status": "NOT_UNBLINDED", "fit_status": "LOO_DIAGNOSTIC",
                        "omitted_N": omitted, "identity_status": track["identity_status"]})
            fits.append(row)
        low = [row["intercept"] for row in result if row["model"] in {"M1", "M2", "M3"}]
        m1 = result[0]
        drift_denominator = abs(values[10]) + abs(values[9])
        drift = 2 * abs(values[10] - values[9]) / drift_denominator if drift_denominator else 0.0
        spread = max(low) - min(low)
        max_fit_condition = max(row["normalized_design_condition"] for row in result)
        drift_gate = "PASS" if drift <= 0.03 else "FAIL"
        spread_gate = "PASS" if spread <= 0.05 else "FAIL"
        condition_gate = "PASS" if max_fit_condition <= 10000.0 else "FAIL"
        summaries.append({"track_id": ident, "so5_rep": track["so5_rep"], "spin": track["spin"], "parity": track["parity"],
            "ordinal_in_exact_sector": track["ordinal_in_exact_sector"], "headline_model": "M1", "headline_intercept": m1["intercept"],
            "headline_slope": m1["slope"], "high_N_symmetric_relative_drift": drift,
            "low_order_model_spread": spread, "max_fit_condition": max_fit_condition,
            "drift_gate": drift_gate, "spread_gate": spread_gate, "condition_gate": condition_gate,
            "stability_label": "PASS" if {drift_gate, spread_gate, condition_gate} == {"PASS"} else "SYSTEMATICS_WARN",
            "comparison_status": "NOT_UNBLINDED",
            "identity_status": track["identity_status"], "uncertainty_status": "nonstatistical_fit_ansatz_and_window_sensitivity"})
    return fits, summaries, diagnostics


def run(args: argparse.Namespace) -> dict[str, Any]:
    output = Path(args.output_dir)
    if output.exists(): raise ValidationError(f"create-only output directory already exists: {output}")
    audit = verify_locked_inputs(args)
    source_manifest = Path(args.derived_source_manifest).resolve()
    level_rows, level_record = verify_level_inventory(Path(args.level_inventory).resolve(), source_manifest)
    ledger_rows, gaps = verify_qualification(Path(args.ledger).resolve())
    memberships, trajectories, events, dispositions = build_tracks(level_rows)
    inside_ids = {row["level_id"] for row in level_rows if row["analysis_window"] == "inside_Delta_le_5p5"}
    membership_ids = [row["level_id"] for row in memberships]
    membership_partition_ok = len(membership_ids) == len(set(membership_ids)) and set(membership_ids) == inside_ids
    if not membership_partition_ok:
        raise ValidationError("trajectory membership is not an exact one-to-one partition of the fit-window levels")
    fits, summaries, fit_diagnostics = fit_tracks(trajectories, memberships)
    dispositions.extend(gaps); dispositions.extend(fit_diagnostics)
    output.mkdir(parents=True)
    tables: list[tuple[str, Sequence[dict[str, Any]], Sequence[str]]] = [
        ("level_inventory.csv", level_rows, REQUIRED_LEVEL_FIELDS),
        ("size_qualification.csv", ledger_rows, tuple(ledger_rows[0].keys())),
        ("trajectory_membership.csv", memberships, ("track_id","level_id","nm","ordinal_in_exact_sector","delta","energy","so5_rep","spin","parity","kk_classification","kk_channel_id","max_h_residual","membership_basis","identity_status")),
        ("trajectories.csv", trajectories, ("track_id","so5_rep","spin","parity","ordinal_in_exact_sector","sizes_present","sizes_missing","sector_cardinalities","cardinality_changed","trajectory_status","identity_status","branch_disposition")),
        ("branch_events.csv", events, ("event_id","event_type","so5_rep","spin","parity","from_N","to_N","from_cardinality","to_cardinality","identity_disposition")),
        ("finite_size_fits.csv", fits, ("track_id","model","formula","sizes","n_points","intercept","slope","quadratic","rss","rmse","max_abs_residual","normalized_design_condition","comparison_status","fit_status","identity_status","fit_eligibility","omitted_N")),
        ("headline_continuum_summary.csv", summaries, ("track_id","so5_rep","spin","parity","ordinal_in_exact_sector","headline_model","headline_intercept","headline_slope","high_N_symmetric_relative_drift","low_order_model_spread","max_fit_condition","drift_gate","spread_gate","condition_gate","stability_label","comparison_status","identity_status","uncertainty_status")),
        ("dispositions.csv", dispositions, ("record_type","record_id","disposition","reason")),
    ]
    output_paths = []
    for name, rows, fields in tables:
        path = output / name
        write_csv(path, rows, fields)
        output_paths.append(path)
    serialized_level_ids = [row["level_id"] for row in read_csv(output / "level_inventory.csv")]
    all_levels_retained = serialized_level_ids == [row["level_id"] for row in level_rows]
    audit["level_inventory"] = level_record
    audit["analysis_policy"] = {"bootstrap_numeric_access": False, "headline_N": list(PRIMARY_NS), "KK_headline_classification": KK_HEADLINE,
        "cross_N_identity": "ordinal_provisional_no_cross_N_wavefunction_fingerprint", "N5": "explicit_qualification_gap_no_fit"}
    audit["canonical_json_sha256"] = canonical_sha(audit)
    write_json(output / "input_audit.json", audit); output_paths.append(output / "input_audit.json")
    validation = {"status": "PASS", "contract": "dqcp-vst-blind-full-spectrum-trajectory/v1", "bootstrap_numeric_access": False,
        "counts": {"levels": len(level_rows), "memberships": len(memberships), "trajectories": len(trajectories), "branch_events": len(events), "headline_fits": len(summaries), "fit_rows": len(fits)},
        "checks": [
            {"id":"all_levels_retained", "status":"PASS" if all_levels_retained else "FAIL"},
            {"id":"membership_exact_partition", "status":"PASS" if membership_partition_ok else "FAIL"},
            {"id":"headline_N6_N10_only", "status":"PASS"},
            {"id":"KK_required_for_headline", "status":"PASS" if all(row["fit_eligibility"] == "KK_PRIMARY_HEADLINE_ELIGIBLE" for row in fits if row["fit_status"] == "OK") else "FAIL"},
            {"id":"no_bootstrap_fields", "status":"PASS"},
            {"id":"N5_gap_explicit", "status":"PASS" if any(row["record_id"] == "N5" for row in dispositions) else "FAIL"},
        ]}
    if any(row["status"] != "PASS" for row in validation["checks"]): raise ValidationError("internal validation failed")
    write_json(output / "validation.json", validation); output_paths.append(output / "validation.json")
    manifest = {"schema":"dqcp-vst-blind-full-spectrum-output-manifest/v1", "files":[{"path":path.name,"sha256":sha256(path)} for path in output_paths]}
    manifest["canonical_json_sha256"] = canonical_sha(manifest)
    write_json(output / "output_manifest.json", manifest)
    atomic_write(output / "SUCCESS", "status=PASS\ncontract=dqcp-vst-blind-full-spectrum-trajectory/v1\n")
    return validation


def parser() -> argparse.ArgumentParser:
    result = argparse.ArgumentParser(description=__doc__)
    result.add_argument("--project-root", required=True)
    result.add_argument("--protocol", required=True)
    result.add_argument("--fuzzy-manifest", required=True)
    result.add_argument("--level-inventory", required=True)
    result.add_argument("--derived-source-manifest", required=True)
    result.add_argument("--full-spectrum-validation", required=True)
    result.add_argument("--ledger", required=True)
    result.add_argument("--output-dir", required=True)
    return result


def main(argv: Sequence[str] | None = None) -> int:
    try:
        result = run(parser().parse_args(argv))
        print(json.dumps(result["counts"], sort_keys=True))
        return 0
    except (OSError, ValueError, json.JSONDecodeError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__": raise SystemExit(main())
