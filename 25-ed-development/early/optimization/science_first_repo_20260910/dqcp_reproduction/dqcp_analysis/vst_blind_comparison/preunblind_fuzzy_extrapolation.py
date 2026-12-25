#!/usr/bin/env python3
"""Deterministic, fuzzy-only finite-size extrapolations for the locked V-S-T protocol.

This program deliberately has no bootstrap input, parser, or output columns.  It
only consumes the hash-bound projected fuzzy-sphere table, its qualification
ledger, and (optionally) a separately hash-bound N=5 OPE table.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import shutil
import sys
from pathlib import Path
from typing import Any, Iterable


PRIMARY_NS = (6, 7, 8, 9, 10)
SECONDARY_NS = (7, 8, 9, 10)
AVAILABLE = (
    ("delta_phi", "dimension", "FUZZY_ONLY_PREDICTION"),
    ("delta_s", "dimension", "FUZZY_ONLY_PREDICTION"),
    ("delta_t", "dimension", "FUZZY_ONLY_PREDICTION"),
    ("lambda_VVS", "ope", "FUZZY_ONLY_PREDICTION"),
    ("lambda_VVT", "ope", "FUZZY_ONLY_PREDICTION"),
    ("lambda_VVS_over_VVT", "ope_ratio", "FUZZY_ONLY_RATIO_TO_VVT"),
)
MISSING = ("lambda_SSS", "lambda_STT", "lambda_TTT")
EXTERNAL_OPE_FIELDS = (
    ("lambda_SSS", "ope", "FUZZY_ONLY_PREDICTION"),
    ("lambda_STT", "ope", "FUZZY_ONLY_PREDICTION"),
    ("lambda_TTT_trace", "ope", "FUZZY_ONLY_DUAL_CG_CONVENTION"),
    ("lambda_TTT_isometric", "ope", "FUZZY_ONLY_DUAL_CG_CONVENTION"),
    ("lambda_SSS_over_VVT", "ope_ratio", "FUZZY_ONLY_RATIO_TO_VVT"),
    ("lambda_STT_over_VVT", "ope_ratio", "FUZZY_ONLY_RATIO_TO_VVT"),
    ("lambda_TTT_trace_over_VVT", "ope_ratio", "FUZZY_ONLY_DUAL_CG_CONVENTION"),
    ("lambda_TTT_isometric_over_VVT", "ope_ratio", "FUZZY_ONLY_DUAL_CG_CONVENTION"),
)
EXTERNAL_PROXY_FIELDS = (
    ("lambda_STT_cross_proxy", "ope_diagnostic", "FUZZY_ONLY_CROSS_PROXY"),
    ("lambda_SSS_density_proxy", "ope_diagnostic", "FUZZY_ONLY_OPERATOR_PROXY"),
    ("lambda_SSS_pairing_proxy", "ope_diagnostic", "FUZZY_ONLY_OPERATOR_PROXY"),
)
INPUT_COLUMNS = {
    "delta_phi": "delta_phi",
    "delta_s": "delta_s",
    "delta_t": "delta_t",
    "lambda_VVS": "f_phi_phi_s_projected",
    "lambda_VVT": "f_phi_phi_t_projected",
}
RESULT_FIELDS = (
    "observable_id", "observable_kind", "interpretation_label", "comparison_status",
    "model_id", "fit_status", "N_values", "formula", "intercept", "slope",
    "quadratic", "normalized_design_condition", "rss", "rmse", "max_abs_residual",
    "high_N_symmetric_relative_drift", "model_spread", "drift_gate", "spread_gate",
    "condition_gate", "stability_label",
)
SUMMARY_FIELDS = (
    "observable_id", "observable_kind", "interpretation_label", "comparison_status",
    "availability", "headline_model", "headline_intercept", "headline_slope",
    "high_N_symmetric_relative_drift", "model_spread", "stability_label", "note",
)


class ValidationError(ValueError):
    """Raised for a protocol/input violation before output is created."""


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def canonical_json_bytes(value: Any) -> bytes:
    return json.dumps(value, ensure_ascii=True, sort_keys=True, separators=(",", ":")).encode("utf-8")


def canonical_json_sha256(value: Any) -> str:
    return hashlib.sha256(canonical_json_bytes(value)).hexdigest()


def fmt(value: Any) -> str:
    if value is None:
        return ""
    if isinstance(value, float):
        return format(value, ".17g")
    return str(value)


def write_csv(path: Path, fields: Iterable[str], rows: Iterable[dict[str, Any]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(fields), lineterminator="\n", extrasaction="raise")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: fmt(row.get(key)) for key in writer.fieldnames})


def write_canonical_json(path: Path, value: Any) -> None:
    path.write_bytes(canonical_json_bytes(value) + b"\n")


def resolve_path(path_text: str, project_root: Path) -> Path:
    path = Path(path_text)
    return path if path.is_absolute() else project_root / path


def verify_manifest(manifest_path: Path, project_root: Path, required_roles: set[str]) -> list[dict[str, str]]:
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    files = manifest.get("files")
    if not isinstance(files, list):
        raise ValidationError("manifest.files must be a list")
    found: dict[str, dict[str, str]] = {}
    for entry in files:
        if entry.get("role") in required_roles:
            found[entry["role"]] = entry
    absent = sorted(required_roles - set(found))
    if absent:
        raise ValidationError("manifest is missing required role(s): " + ", ".join(absent))
    verified = []
    for role in sorted(required_roles):
        entry = found[role]
        source = resolve_path(entry["path"], project_root)
        if not source.is_file():
            raise ValidationError(f"manifest source is missing for {role}: {source}")
        actual = sha256_file(source)
        if actual != entry["sha256"]:
            raise ValidationError(f"SHA256 mismatch for {role}: expected {entry['sha256']}, got {actual}")
        verified.append({"role": role, "path": str(source), "sha256": actual})
    return verified


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def read_observations(path: Path, required_ns: tuple[int, ...]) -> dict[int, dict[str, str]]:
    rows = read_csv(path)
    if not rows:
        raise ValidationError(f"input table is empty: {path}")
    missing_columns = {"nm", *INPUT_COLUMNS.values()} - set(rows[0])
    if missing_columns:
        raise ValidationError("input table missing column(s): " + ", ".join(sorted(missing_columns)))
    by_n: dict[int, dict[str, str]] = {}
    for row in rows:
        try:
            n = int(row["nm"])
        except (KeyError, ValueError) as error:
            raise ValidationError("input nm must be an integer") from error
        if n in by_n:
            raise ValidationError(f"duplicate nm={n} in input table")
        by_n[n] = row
    absent = [str(n) for n in required_ns if n not in by_n]
    if absent:
        raise ValidationError("input table missing required N value(s): " + ", ".join(absent))
    return by_n


def available_value(observable_id: str, row: dict[str, str]) -> float:
    if observable_id == "lambda_VVS_over_VVT":
        denominator = float(row[INPUT_COLUMNS["lambda_VVT"]])
        if abs(denominator) <= 1e-14:
            raise ValidationError("lambda_VVT denominator vanished")
        return float(row[INPUT_COLUMNS["lambda_VVS"]]) / denominator
    return float(row[INPUT_COLUMNS[observable_id]])


def read_external_ope(path: Path) -> dict[int, dict[str, float]]:
    """Read only a complete PASS-only Task-D table; no external target data."""
    rows = read_csv(path)
    required = {"nm", "status", "lambda_SSS", "lambda_STT", "lambda_TTT_trace", "lambda_TTT_isometric", "lambda_VVT",
                "lambda_STT_cross_proxy", "lambda_SSS_density_proxy", "lambda_SSS_pairing_proxy"}
    if not rows or not required.issubset(rows[0]):
        raise ValidationError("external OPE table has missing required columns")
    result: dict[int, dict[str, float]] = {}
    for row in rows:
        try:
            n = int(row["nm"])
        except ValueError as error:
            raise ValidationError("external OPE nm must be an integer") from error
        if n in result:
            raise ValidationError(f"duplicate external OPE nm={n}")
        if row["status"] != "PASS":
            raise ValidationError(f"external OPE N={n} is not PASS")
        try:
            values = {key: float(row[key]) for key in required - {"nm", "status"}}
        except ValueError as error:
            raise ValidationError(f"external OPE N={n} contains nonnumeric value") from error
        if not all(math.isfinite(value) for value in values.values()):
            raise ValidationError(f"external OPE N={n} contains non-finite value")
        if abs(values["lambda_VVT"]) <= 1e-14:
            raise ValidationError(f"external OPE N={n} has zero lambda_VVT")
        values["lambda_SSS_over_VVT"] = values["lambda_SSS"] / values["lambda_VVT"]
        values["lambda_STT_over_VVT"] = values["lambda_STT"] / values["lambda_VVT"]
        values["lambda_TTT_trace_over_VVT"] = values["lambda_TTT_trace"] / values["lambda_VVT"]
        values["lambda_TTT_isometric_over_VVT"] = values["lambda_TTT_isometric"] / values["lambda_VVT"]
        result[n] = values
    absent = [str(n) for n in PRIMARY_NS if n not in result]
    if absent:
        raise ValidationError("external OPE table missing PASS N value(s): " + ", ".join(absent))
    extras = sorted(set(result) - set(PRIMARY_NS))
    if extras:
        raise ValidationError("external OPE table has unregistered N value(s): " + ", ".join(map(str, extras)))
    factor = math.sqrt(27.0 / 20.0)
    for n in PRIMARY_NS:
        if symmetric_relative_drift(result[n]["lambda_TTT_isometric"], factor * result[n]["lambda_TTT_trace"]) > 1e-10:
            raise ValidationError(f"external OPE N={n} violates locked TTT convention conversion")
    return result


def check_ledger(ledger_path: Path) -> dict[int, dict[str, str]]:
    rows = read_csv(ledger_path)
    required = {"nm", "headline_ope_eligibility", "headline_spectrum_eligibility"}
    if not rows or not required.issubset(rows[0]):
        raise ValidationError("qualification ledger has no required eligibility columns")
    by_n = {int(row["nm"]): row for row in rows}
    for n in PRIMARY_NS:
        row = by_n.get(n)
        if row is None or row["headline_ope_eligibility"] != "eligible" or row["headline_spectrum_eligibility"] != "eligible":
            raise ValidationError(f"N={n} is not headline eligible in qualification ledger")
    return by_n


def solve_linear(matrix: list[list[float]], vector: list[float]) -> list[float]:
    """Small, deterministic Gaussian elimination with partial pivoting."""
    augmented = [row[:] + [rhs] for row, rhs in zip(matrix, vector)]
    n = len(vector)
    for col in range(n):
        pivot = max(range(col, n), key=lambda row: abs(augmented[row][col]))
        if abs(augmented[pivot][col]) < 1e-14:
            raise ValidationError("rank-deficient fit design")
        augmented[col], augmented[pivot] = augmented[pivot], augmented[col]
        scale = augmented[col][col]
        for j in range(col, n + 1):
            augmented[col][j] /= scale
        for row in range(n):
            if row == col:
                continue
            factor = augmented[row][col]
            for j in range(col, n + 1):
                augmented[row][j] -= factor * augmented[col][j]
    return [augmented[i][n] for i in range(n)]


def symmetric_eigenvalues(matrix: list[list[float]]) -> list[float]:
    """Jacobi eigenvalues for the 2x2/3x3 Gram matrices used here."""
    a = [row[:] for row in matrix]
    n = len(a)
    for _ in range(80):
        p, q = max(((i, j) for i in range(n) for j in range(i + 1, n)), key=lambda pair: abs(a[pair[0]][pair[1]]), default=(0, 0))
        if abs(a[p][q]) < 1e-14:
            break
        theta = 0.5 * math.atan2(2.0 * a[p][q], a[q][q] - a[p][p])
        c, s = math.cos(theta), math.sin(theta)
        app, aqq = a[p][p], a[q][q]
        a[p][p] = c * c * app - 2 * s * c * a[p][q] + s * s * aqq
        a[q][q] = s * s * app + 2 * s * c * a[p][q] + c * c * aqq
        a[p][q] = a[q][p] = 0.0
        for k in range(n):
            if k in (p, q):
                continue
            aik, akq = a[k][p], a[k][q]
            a[k][p] = a[p][k] = c * aik - s * akq
            a[k][q] = a[q][k] = s * aik + c * akq
    return [a[i][i] for i in range(n)]


def normalized_condition(design: list[list[float]]) -> float:
    columns = list(zip(*design))
    norms = [math.sqrt(sum(value * value for value in column)) for column in columns]
    if any(norm == 0.0 for norm in norms):
        return math.inf
    gram = [[sum(design[row][i] * design[row][j] for row in range(len(design))) / (norms[i] * norms[j])
             for j in range(len(columns))] for i in range(len(columns))]
    eigenvalues = symmetric_eigenvalues(gram)
    low, high = min(eigenvalues), max(eigenvalues)
    return math.inf if low <= 0.0 else math.sqrt(high / low)


def fit(values: dict[int, float], ns: tuple[int, ...], model_id: str) -> dict[str, Any]:
    if model_id in ("M1", "M2", "N5_EXTENSION"):
        design = [[1.0, 1.0 / n] for n in ns]
        formula = "X_N=X_inf+a/N"
    elif model_id == "M3":
        design = [[1.0, 1.0 / (n - 1)] for n in ns]
        formula = "X_N=X_inf+a/(N-1)"
    elif model_id == "Q1":
        design = [[1.0, 1.0 / n, 1.0 / (n * n)] for n in ns]
        formula = "X_N=X_inf+a/N+b/N^2"
    else:
        raise ValidationError(f"unknown model {model_id}")
    y = [values[n] for n in ns]
    gram = [[sum(row[i] * row[j] for row in design) for j in range(len(design[0]))] for i in range(len(design[0]))]
    rhs = [sum(row[i] * value for row, value in zip(design, y)) for i in range(len(design[0]))]
    parameters = solve_linear(gram, rhs)
    residuals = [value - sum(coefficient * x for coefficient, x in zip(parameters, row)) for row, value in zip(design, y)]
    rss = sum(residual * residual for residual in residuals)
    return {
        "model_id": model_id, "N_values": ",".join(map(str, ns)), "formula": formula,
        "intercept": parameters[0], "slope": parameters[1],
        "quadratic": parameters[2] if len(parameters) == 3 else None,
        "normalized_design_condition": normalized_condition(design), "rss": rss,
        "rmse": math.sqrt(rss / len(ns)), "max_abs_residual": max(abs(residual) for residual in residuals),
    }


def symmetric_relative_drift(left: float, right: float) -> float:
    denominator = abs(left) + abs(right)
    if denominator == 0.0:
        return 0.0 if left == right else math.inf
    return 2.0 * abs(right - left) / denominator


def threshold_for(kind: str) -> tuple[float, float]:
    return (0.03, 0.05) if kind == "dimension" else (0.10, 0.15)


def fit_rows(observable_id: str, kind: str, label: str, values: dict[int, float], include_n5: bool) -> tuple[list[dict[str, Any]], list[dict[str, Any]], dict[str, Any]]:
    models = [("M1", PRIMARY_NS), ("M2", SECONDARY_NS), ("M3", PRIMARY_NS), ("Q1", PRIMARY_NS)]
    if include_n5:
        models.append(("N5_EXTENSION", (5, 6, 7, 8, 9, 10)))
    fitted = [fit(values, ns, model) for model, ns in models]
    low_order = [row["intercept"] for row in fitted if row["model_id"] in ("M1", "M2", "M3")]
    spread = max(low_order) - min(low_order)
    drift = symmetric_relative_drift(values[9], values[10])
    drift_limit, spread_limit = threshold_for(kind)
    loo = []
    for omitted in PRIMARY_NS:
        ns = tuple(n for n in PRIMARY_NS if n != omitted)
        row = fit(values, ns, "M1")
        row["omitted_N"] = omitted
        loo.append(row)
    for row in fitted:
        row.update({
            "observable_id": observable_id, "observable_kind": kind, "interpretation_label": label,
            "comparison_status": "NOT_UNBLINDED", "fit_status": "OK",
            "high_N_symmetric_relative_drift": drift, "model_spread": spread,
            "drift_gate": "PASS" if drift <= drift_limit else "FAIL",
            "spread_gate": "PASS" if spread <= spread_limit else "FAIL",
            "condition_gate": "PASS" if row["normalized_design_condition"] <= 10000.0 else "FAIL",
            "stability_label": "PASS" if drift <= drift_limit and spread <= spread_limit and row["normalized_design_condition"] <= 10000.0 else "TUNE_INVESTIGATE",
        })
    for row in loo:
        row.update({"observable_id": observable_id, "observable_kind": kind, "interpretation_label": label, "comparison_status": "NOT_UNBLINDED"})
    primary = next(row for row in fitted if row["model_id"] == "M1")
    return fitted, loo, primary


def inventory_rows(ledger: dict[int, dict[str, str]], observations: dict[int, dict[str, str]], n5_supplied: bool) -> list[dict[str, Any]]:
    rows = []
    for n in sorted(ledger):
        ledger_row = ledger[n]
        rows.append({
            "N": n,
            "ope_input_status": "AVAILABLE" if n in observations else "MISSING",
            "N5_extension_status": "EXPLICITLY_HASH_BOUND" if n == 5 and n5_supplied else ("NOT_REQUESTED" if n == 5 else "NOT_APPLICABLE"),
            "headline_ope_eligibility": ledger_row.get("headline_ope_eligibility", ""),
            "headline_spectrum_eligibility": ledger_row.get("headline_spectrum_eligibility", ""),
            "reason": ledger_row.get("reason", ""),
        })
    return rows


def run(args: argparse.Namespace) -> None:
    output_dir = Path(args.output_dir)
    if output_dir.exists():
        raise ValidationError(f"create-only output directory already exists: {output_dir}")
    project_root = Path(args.project_root)
    manifest_path, input_path, ledger_path = Path(args.manifest), Path(args.input_csv), Path(args.ledger_csv)
    required_roles = {"qualification_ledger_csv", "projected_OPE_N6_N10"}
    verified = verify_manifest(manifest_path, project_root, required_roles)
    for path, role in ((input_path, "projected_OPE_N6_N10"), (ledger_path, "qualification_ledger_csv")):
        expected = next(item["path"] for item in verified if item["role"] == role)
        if path.resolve() != Path(expected).resolve():
            raise ValidationError(f"{role} must be the manifest-bound file: {expected}")
    observations = read_observations(input_path, PRIMARY_NS)
    ledger = check_ledger(ledger_path)
    include_n5 = bool(args.n5_input or args.n5_sha256)
    if include_n5 and not (args.n5_input and args.n5_sha256):
        raise ValidationError("N5 extension requires both --n5-input and --n5-sha256")
    n5_record = None
    if include_n5:
        n5_path = Path(args.n5_input)
        actual_n5_hash = sha256_file(n5_path)
        if actual_n5_hash != args.n5_sha256.lower():
            raise ValidationError("SHA256 mismatch for explicit N5 input")
        n5_observations = read_observations(n5_path, (5,))
        observations[5] = n5_observations[5]
        n5_record = {"path": str(n5_path.resolve()), "sha256": actual_n5_hash}
    include_external_ope = bool(args.external_ope_csv or args.external_ope_sha256)
    if include_external_ope and not (args.external_ope_csv and args.external_ope_sha256 and args.external_ope_addendum and args.external_ope_addendum_sha256):
        raise ValidationError("external OPE input requires CSV/hash and blind addendum/hash")
    external_ope_record = None
    external_ope = None
    external_addendum_record = None
    if include_external_ope:
        addendum_path=Path(args.external_ope_addendum)
        addendum_hash=sha256_file(addendum_path)
        if addendum_hash!=args.external_ope_addendum_sha256.lower():
            raise ValidationError("SHA256 mismatch for external OPE blind addendum")
        addendum=json.loads(addendum_path.read_text(encoding="utf-8"))
        if addendum.get("addendum_id")!="dqcp-vst-external-ope-finite-proxy/v1" or addendum.get("parent_protocol_sha256")!="820b0c1825aae6b2c7d3a313d5a61bf717ee1c5d6041d9dd97a8a82ec2dcaccf":
            raise ValidationError("external OPE addendum identity mismatch")
        external_addendum_record={"path":str(addendum_path.resolve()),"sha256":addendum_hash}
        external_path = Path(args.external_ope_csv)
        external_hash = sha256_file(external_path)
        if external_hash != args.external_ope_sha256.lower():
            raise ValidationError("SHA256 mismatch for external OPE input")
        external_ope = read_external_ope(external_path)
        # The independently extracted denominator must match the previously
        # frozen projected VVT table before ratios can be admitted.
        for n in PRIMARY_NS:
            old_value = float(observations[n][INPUT_COLUMNS["lambda_VVT"]])
            if symmetric_relative_drift(old_value, external_ope[n]["lambda_VVT"]) > 1e-10:
                raise ValidationError(f"external OPE lambda_VVT normalization mismatch at N={n}")
        external_ope_record = {"path": str(external_path.resolve()), "sha256": external_hash}
    output_dir.mkdir(parents=True)
    input_manifest = {
        "schema": "dqcp-preunblind-fuzzy-input-manifest/v1", "frozen_protocol_commit": args.frozen_protocol_commit,
        "manifest_path": str(manifest_path.resolve()), "verified_files": verified, "n5_extension": n5_record,
        "external_ope": external_ope_record, "external_ope_blind_addendum": external_addendum_record,
    }
    input_manifest["canonical_json_sha256"] = canonical_json_sha256(input_manifest)
    write_canonical_json(output_dir / "input_manifest.json", input_manifest)
    write_csv(output_dir / "all_n_inventory.csv", ("N", "ope_input_status", "N5_extension_status", "headline_ope_eligibility", "headline_spectrum_eligibility", "reason"), inventory_rows(ledger, observations, include_n5))
    fit_output: list[dict[str, Any]] = []
    loo_output: list[dict[str, Any]] = []
    summary: list[dict[str, Any]] = []
    for observable_id, kind, label in AVAILABLE:
        values = {n: available_value(observable_id, observations[n]) for n in PRIMARY_NS}
        if include_n5:
            values[5] = available_value(observable_id, observations[5])
        rows, loo, primary = fit_rows(observable_id, kind, label, values, include_n5)
        fit_output.extend(rows)
        loo_output.extend(loo)
        summary.append({
            "observable_id": observable_id, "observable_kind": kind, "interpretation_label": label,
            "comparison_status": "NOT_UNBLINDED", "availability": "AVAILABLE",
            "headline_model": "M1", "headline_intercept": primary["intercept"], "headline_slope": primary["slope"],
            "high_N_symmetric_relative_drift": primary["high_N_symmetric_relative_drift"], "model_spread": primary["model_spread"],
            "stability_label": primary["stability_label"], "note": "unweighted deterministic fuzzy-only fit",
        })
    if external_ope is not None:
        external_fits: dict[str, tuple[list[dict[str, Any]], dict[str, Any]]] = {}
        for observable_id, kind, label in EXTERNAL_OPE_FIELDS:
            values = {n: external_ope[n][observable_id] for n in PRIMARY_NS}
            rows, loo, primary = fit_rows(observable_id, kind, label, values, False)
            fit_output.extend(rows)
            loo_output.extend(loo)
            external_fits[observable_id]=(rows,primary)
            summary.append({
                "observable_id": observable_id, "observable_kind": kind, "interpretation_label": label,
                "comparison_status": "NOT_UNBLINDED", "availability": "AVAILABLE_HASH_BOUND_EXTERNAL_OPE",
                "headline_model": "M1", "headline_intercept": primary["intercept"], "headline_slope": primary["slope"],
                "high_N_symmetric_relative_drift": primary["high_N_symmetric_relative_drift"], "model_spread": primary["model_spread"],
                "stability_label": primary["stability_label"],
                "note": "unweighted fuzzy-only fit; TTT conventions intentionally remain separate",
            })
        for observable_id,kind,label in EXTERNAL_PROXY_FIELDS:
            values={n:external_ope[n][observable_id] for n in PRIMARY_NS}
            rows,loo,primary=fit_rows(observable_id,kind,label,values,False)
            fit_output.extend(rows);loo_output.extend(loo);external_fits[observable_id]=(rows,primary)
            summary.append({
                "observable_id":observable_id,"observable_kind":kind,"interpretation_label":label,
                "comparison_status":"DIAGNOSTIC_NOT_FOR_BOOTSTRAP","availability":"AVAILABLE_HASH_BOUND_EXTERNAL_OPE",
                "headline_model":"M1","headline_intercept":primary["intercept"],"headline_slope":primary["slope"],
                "high_N_symmetric_relative_drift":primary["high_N_symmetric_relative_drift"],"model_spread":primary["model_spread"],
                "stability_label":primary["stability_label"],"note":"pre-registered finite-proxy diagnostic; cannot select by bootstrap proximity",
            })
        def low_order_band(observable_id: str) -> tuple[float,float]:
            values=[row["intercept"] for row in external_fits[observable_id][0] if row["model_id"] in ("M1","M2","M3")]
            return min(values),max(values)
        stt_primary=external_fits["lambda_STT"][1]["intercept"]
        stt_cross=external_fits["lambda_STT_cross_proxy"][1]["intercept"]
        stt_relative=symmetric_relative_drift(stt_primary,stt_cross)
        stt_a,stt_b=low_order_band("lambda_STT"),low_order_band("lambda_STT_cross_proxy")
        stt_overlap=max(stt_a[0],stt_b[0])<=min(stt_a[1],stt_b[1])
        sss_density=external_fits["lambda_SSS_density_proxy"][1]["intercept"]
        sss_pairing=external_fits["lambda_SSS_pairing_proxy"][1]["intercept"]
        sss_relative=symmetric_relative_drift(sss_density,sss_pairing)
        stt_pass=stt_relative<=0.15 and stt_overlap
        sss_pass=sss_relative<=0.15
        normalization_gate={
            "schema":"dqcp-external-ope-normalization-gate/v1","external_values_accessed":False,
            "STT_primary_M1":stt_primary,"STT_cross_proxy_M1":stt_cross,
            "STT_symmetric_relative_difference":stt_relative,"STT_low_order_bands_overlap":stt_overlap,
            "STT_status":"PASS" if stt_pass else "FAIL",
            "SSS_density_proxy_M1":sss_density,"SSS_pairing_proxy_M1":sss_pairing,
            "SSS_proxy_symmetric_relative_spread":sss_relative,"SSS_status":"PASS" if sss_pass else "FAIL",
            "individual_external_comparison_allowed":{"lambda_SSS":sss_pass,"lambda_STT":stt_pass,"lambda_TTT":True},
        }
        for row in summary:
            oid=row["observable_id"]
            if oid in ("lambda_SSS","lambda_SSS_over_VVT") and not sss_pass:
                row["comparison_status"]="NOT_COMPARABLE_NORMALIZATION_GATE";row["stability_label"]="NORMALIZATION_FAIL"
            if oid in ("lambda_STT","lambda_STT_over_VVT") and not stt_pass:
                row["comparison_status"]="NOT_COMPARABLE_NORMALIZATION_GATE";row["stability_label"]="NORMALIZATION_FAIL"
        write_canonical_json(output_dir / "external_ope_normalization_gate.json",normalization_gate)
    else:
        for observable_id in MISSING:
            summary.append({
                "observable_id": observable_id, "observable_kind": "ope", "interpretation_label": "MISSING_REQUIRED_OPE",
                "comparison_status": "NOT_UNBLINDED", "availability": "MISSING_REQUIRED_OPE", "headline_model": "",
                "headline_intercept": None, "headline_slope": None, "high_N_symmetric_relative_drift": None,
                "model_spread": None, "stability_label": "MISSING_REQUIRED_OPE",
                "note": "reserved until Task D supplies projected fuzzy-only OPE input",
            })
    write_csv(output_dir / "fit_results.csv", RESULT_FIELDS, fit_output)
    write_csv(output_dir / "loo_results.csv", ("observable_id", "observable_kind", "interpretation_label", "comparison_status", "omitted_N", "N_values", "formula", "intercept", "slope", "quadratic", "normalized_design_condition", "rss", "rmse", "max_abs_residual"), loo_output)
    write_csv(output_dir / "summary.csv", SUMMARY_FIELDS, summary)
    output_files = ["input_manifest.json", "all_n_inventory.csv", "fit_results.csv", "loo_results.csv", "summary.csv"]
    if external_ope is not None: output_files.append("external_ope_normalization_gate.json")
    output_manifest = {
        "schema": "dqcp-preunblind-fuzzy-output-manifest/v1", "frozen_protocol_commit": args.frozen_protocol_commit,
        "files": [{"path": name, "sha256": sha256_file(output_dir / name)} for name in output_files],
    }
    output_manifest["canonical_json_sha256"] = canonical_json_sha256(output_manifest)
    write_canonical_json(output_dir / "output_manifest.json", output_manifest)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True, help="fuzzy_input_manifest_v1.json")
    parser.add_argument("--project-root", required=True, help="root used to resolve manifest-relative paths")
    parser.add_argument("--input-csv", required=True, help="manifest-bound projected OPE input_snapshot.csv")
    parser.add_argument("--ledger-csv", required=True, help="manifest-bound all-N qualification ledger")
    parser.add_argument("--output-dir", required=True, help="new output directory; it must not already exist")
    parser.add_argument("--n5-input", help="optional explicit N=5 projected OPE CSV")
    parser.add_argument("--n5-sha256", help="required SHA256 for --n5-input")
    parser.add_argument("--external-ope-csv", help="PASS-only N6--N10 Task-D external OPE table")
    parser.add_argument("--external-ope-sha256", help="required SHA256 for --external-ope-csv")
    parser.add_argument("--external-ope-addendum", help="hash-bound finite-proxy blind addendum")
    parser.add_argument("--external-ope-addendum-sha256", help="required SHA256 for --external-ope-addendum")
    parser.add_argument("--frozen-protocol-commit", default="ea38efb")
    return parser


def main(argv: list[str] | None = None) -> int:
    try:
        run(build_parser().parse_args(argv))
    except (OSError, ValueError, json.JSONDecodeError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
