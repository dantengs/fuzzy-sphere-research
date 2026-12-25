#!/usr/bin/env python3
r"""Audit ordinary O(5) Fitzpatrick continuation artifacts using only stdlib.

Usage (each PATH is a CSV, or a directory directly containing
generator_ope_comparison.csv; each CSV may contain several distinct nm rows)::

    python audit_fitzpatrick_continuation.py --baseline OLD --candidate NEW
    python audit_fitzpatrick_continuation.py --coarse SMALL --fine LARGE
    python audit_fitzpatrick_continuation.py --baseline OLD --candidate NEW \
        --coarse SMALL --fine LARGE --output new_audit.json

Regression requires stress scale and identical source/target/anchor windows.
It checks the named physical scalars and complete K2 spectra at atol=5e-8.
Cutoff comparison requires modern rows, equal positive finite scalar_delta_max,
and nondecreasing source/target/anchor windows with at least one increase per N.
It checks dimensions, OPEs, improved fidelities and the descendant CFT
ratio; complete spectra and subspace sizes are diagnostics, since deeper
windows can change their lengths and state identities. No spectral prefix is
assumed to identify the same physical states across cutoffs.

Modern rows require explicit scale, eig_tol, scalar_delta_max, all five main
dimension fields, and local/projection acceptance flags. Current scale requires
five finite dimensions and delta_current=2 within 5e-8. Stress scale requires
delta_stress=3 within 5e-8 and permits only delta_current to be NaN (not missing),
because that diagnostic sector need not be solved; its omission from numerical
comparison is recorded. Legacy rows are identified by the three
*_stress dimensions and absence of modern dimension/local-validation fields.
Only those rows may default absent scale to stress and absent eig_tol to the
historical generator default 1e-8. Every such assumption is reported. Empty or
nonfinite values never trigger a default. Legacy missing scalar_delta_max is
recorded as historical Inf: usable only for regression against the same window,
never for cutoff certification. Present provenance fields must match;
only a recognized legacy stress regression baseline may omit model,
hamiltonian, or sector_convention, reported as "not recorded" without inferring
their values. Candidate identifiers, when present, must name the supported
ordinary O5 model. Modern comparisons require these three identifiers on both
sides; other present provenance fields retain strict matching. Classification/branch/descendant labels
are reported separately, not interpreted as physical confirmation.

Cutoff comparisons additionally require matching generator_source_sha256,
manifest_sha256, julia_version and fuzzified_version. Regression records these
build fields without requiring equality, since it compares implementations;
missing build fields remain unrecorded, never inferred. Present build fields
must have valid SHA256/version syntax. These checks compare declared metadata,
not local source files or independent authenticity of the input CSVs.

Acceptance flags are reported, not used as numerical convergence criteria.
physical_accepted is always false pending branch/descendant confirmation.
Budgets are initial numerical comparison budgets, not statistical uncertainties.
Exit codes: 0 requested numerical checks pass, 1 audit/I/O failure, 2 bad usage.
JSON is printed to stdout; --output creates a NEW file and never overwrites one.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
import re
import sys
from typing import Sequence


REGRESSION_ATOL = 5e-8
LEGACY_EIG_TOL = 1e-8
WINDOWS = ("nstates", "target_nstates", "anchor_nstates")
MAIN_DIMS = ("delta_phi", "delta_s", "delta_t2", "delta_stress", "delta_current")
LEGACY_DIMS = {name: name + "_stress" for name in MAIN_DIMS[:3]}
OPES = ("lambda_s_k", "lambda_t2_k", "lambda_sprime_k_candidate")
DIAGNOSTIC_SCALARS = (
    "descendant_k2_cft_ratio", "fidelity_phi_improved", "fidelity_t2_improved",
)
SPECTRA = tuple("k2_spectrum_" + sector for sector in ("singlet", "vector", "t2"))
MODERN_FLAGS = ("local_validation_accepted",) + tuple(
    "projection_accepted_" + sector for sector in ("singlet", "vector", "t2")
)
PROVENANCE_FIELDS = {
    "provenance", "model", "symmetry", "hamiltonian", "normalization",
    "basis", "sector_convention", "k2_threshold",
}
ORDINARY_O5_IDENTIFIERS = {
    "model": "ordinary-o5-six-flavor-nu1",
    "hamiltonian": "density-u1*gradient+h1*field",
    "sector_convention": "highest-weight-C2vector2",
}
BUILD_PROVENANCE_FIELDS = (
    "generator_source_sha256", "manifest_sha256", "julia_version", "fuzzified_version",
)


def number(row: dict[str, str], field: str) -> float:
    try:
        value = float(row[field])
    except (KeyError, ValueError, TypeError) as exc:
        raise ValueError(f"{field}: missing or invalid number") from exc
    if not math.isfinite(value):
        raise ValueError(f"{field}: nonfinite number")
    return value


def positive_integer(row: dict[str, str], field: str) -> int:
    value = number(row, field)
    if value <= 0 or not value.is_integer():
        raise ValueError(f"{field}: expected positive integer")
    return int(value)


def is_flag(field: str, value: str) -> bool:
    return (
        "accepted" in field or field.startswith("generator_fit_")
        or field.endswith(("_flag", "_bracketed"))
        or value.lower() in ("true", "false")
    )


def reported_flags(row: dict[str, str]) -> dict[str, object]:
    return {
        key: {"true": True, "false": False}.get(value.lower(), value)
        for key, value in row.items() if is_flag(key, value)
    }


def read_rows(path: Path) -> dict[int, dict[str, str]]:
    if path.is_dir():
        path = path / "generator_ope_comparison.csv"
    rows = {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, strict=True)
        headers = reader.fieldnames
        if not headers or any(not key or key != key.strip() for key in headers):
            raise ValueError(f"{path}: missing or invalid CSV header")
        if len(set(headers)) != len(headers):
            raise ValueError(f"{path}: duplicate CSV headers")
        for line, raw in enumerate(reader, 2):
            if None in raw or any(value is None for value in raw.values()):
                raise ValueError(f"{path}:{line}: wrong number of CSV cells")
            row = {key: value.strip() for key, value in raw.items()}
            nm = positive_integer(row, "nm")
            if nm in rows:
                raise ValueError(f"{path}:{line}: duplicate nm={nm}")
            rows[nm] = row
    if not rows:
        raise ValueError(f"{path}: no data rows")
    return rows


def validate_row(row: dict[str, str]) -> dict:
    legacy = all(field in row for field in LEGACY_DIMS.values()) and not any(
        field in row for field in (*MAIN_DIMS, "local_validation_accepted")
    )
    assumptions = []
    for field in BUILD_PROVENANCE_FIELDS:
        if field not in row:
            continue
        pattern = r"[0-9a-fA-F]{64}" if field.endswith("_sha256") else r"\d+\.\d+\.\d+(?:[-+][0-9A-Za-z.-]+)?"
        if re.fullmatch(pattern, row[field]) is None:
            raise ValueError(f"{field}: invalid declared build provenance")
    if "scale" not in row and legacy:
        scale = "stress"
        assumptions.append("legacy missing scale: stress")
    else:
        scale = row.get("scale", "")
    if scale not in ("stress", "current"):
        raise ValueError("scale: missing or invalid; default allowed only for legacy rows")
    if legacy and scale != "stress":
        raise ValueError("legacy *_stress dimensions require scale=stress")

    if "eig_tol" not in row and legacy:
        eig_tol = LEGACY_EIG_TOL
        assumptions.append("legacy missing eig_tol: historical default 1e-8 (inferred)")
    else:
        eig_tol = number(row, "eig_tol")
    if eig_tol <= 0:
        raise ValueError("eig_tol: must be positive")
    if "scalar_delta_max" not in row and legacy:
        scalar_delta_max = math.inf
        assumptions.append("legacy missing scalar_delta_max: historical Inf; regression only")
    else:
        try:
            scalar_delta_max = float(row["scalar_delta_max"])
        except (KeyError, ValueError) as exc:
            raise ValueError("scalar_delta_max: missing or invalid scalar window") from exc
    if math.isnan(scalar_delta_max) or scalar_delta_max <= 0:
        raise ValueError("scalar_delta_max: expected positive scalar window or Inf for regression only")
    scalars = {field: number(row, field) for field in (
        *OPES, "delta_sprime_k_candidate", *DIAGNOSTIC_SCALARS,
    )}
    for field in MAIN_DIMS[:3] if legacy else MAIN_DIMS:
        if not legacy and scale == "stress" and field == "delta_current":
            try:
                diagnostic = float(row[field])
            except (KeyError, ValueError) as exc:
                raise ValueError("delta_current: stress requires a numeric or NaN field, not missing") from exc
            if math.isinf(diagnostic):
                raise ValueError("delta_current: infinity is invalid even for stress scale")
            scalars[field] = None if math.isnan(diagnostic) else diagnostic
        else:
            scalars[field] = number(row, LEGACY_DIMS[field] if legacy else field)
    if not legacy:
        anchor, expected = ("delta_current", 2.0) if scale == "current" else ("delta_stress", 3.0)
        if abs(scalars[anchor] - expected) > REGRESSION_ATOL:
            raise ValueError(f"{anchor}: {scale} normalization must equal {expected:g} within {REGRESSION_ATOL:g}")
    spectra = {}
    for field in SPECTRA:
        raw = row.get(field, "")
        try:
            values = [float(value) for value in raw.split(";")]
        except ValueError as exc:
            raise ValueError(f"{field}: missing or invalid complete semicolon vector") from exc
        if not values or not all(math.isfinite(value) for value in values):
            raise ValueError(f"{field}: nonfinite or empty vector")
        spectra[field] = values
    flags = reported_flags(row)
    for field, value in flags.items():
        # generator_fit_* can also contain numerical diagnostics; only fields
        # explicitly naming acceptance/flags, or Boolean values, are flags.
        if ("accepted" in field or field.endswith(("_flag", "_bracketed"))) and not isinstance(value, bool):
            raise ValueError(f"{field}: expected true or false")
    if not legacy:
        for field in MODERN_FLAGS:
            if field not in flags:
                raise ValueError(f"{field}: missing modern validation flag")
    return {
        "legacy": legacy, "scale": scale, "eig_tol": eig_tol,
        "scalar_delta_max": scalar_delta_max if math.isfinite(scalar_delta_max) else "Inf",
        "u1": number(row, "u1"), "h1": number(row, "h1"),
        "windows": {field: positive_integer(row, field) for field in WINDOWS},
        "scalars": scalars, "spectra": spectra, "assumptions": assumptions,
    }


def difference(left: float, right: float, atol: float, rtol: float = 0.0) -> dict:
    absolute = abs(right - left)
    limit = atol + rtol * abs(left)
    finite = math.isfinite(absolute) and math.isfinite(limit)
    return {
        "reference": left, "candidate": right,
        "absolute_difference": absolute if math.isfinite(absolute) else None,
        "allowed_difference": limit if math.isfinite(limit) else None,
        "passed": finite and absolute <= limit,
    }


def provenance_field(field: str) -> bool:
    return (field in PROVENANCE_FIELDS or field in BUILD_PROVENANCE_FIELDS
            or field.startswith("provenance_") or field.endswith("_provenance"))


def context(row: dict[str, str]) -> dict:
    """Keep classifications and dimension diagnostics distinct from gates."""
    return {
        "flags": reported_flags(row),
        "provenance": {key: value for key, value in row.items() if provenance_field(key)},
        "classification_data": {
            key: value for key, value in row.items()
            if any(token in key for token in ("classification", "branch", "descendant"))
        },
        "subspace_data": {
            key: value for key, value in row.items()
            if key.startswith(("projection_dim_", "threshold_dim_"))
            or "scalar_count" in key
        },
    }


def compare_pair(left_path: Path, right_path: Path, mode: str, *,
                 atol_dim: float, rtol_ope: float, atol_ope: float) -> dict:
    result = {
        "passed": False, "reference_path": str(left_path.resolve()),
        "candidate_path": str(right_path.resolve()), "errors": [], "rows": [],
    }
    try:
        left_rows, right_rows = read_rows(left_path), read_rows(right_path)
    except (OSError, ValueError, csv.Error) as exc:
        result["errors"].append(str(exc))
        return result
    result["reference_n_set"] = sorted(left_rows)
    result["candidate_n_set"] = sorted(right_rows)
    if left_rows.keys() != right_rows.keys():
        result["errors"].append("nm/N set mismatch")
    for nm in sorted(left_rows.keys() | right_rows.keys()):
        left_raw, right_raw = left_rows.get(nm), right_rows.get(nm)
        record = {
            "nm": nm, "passed": False, "errors": [],
            "reference": context(left_raw) if left_raw is not None else None,
            "candidate": context(right_raw) if right_raw is not None else None,
        }
        result["rows"].append(record)
        if left_raw is None or right_raw is None:
            record["errors"].append("missing counterpart for nm")
            continue
        parsed = []
        for label, raw in (("reference", left_raw), ("candidate", right_raw)):
            try:
                value = validate_row(raw)
                parsed.append(value)
                record[label].update(value)
            except ValueError as exc:
                record["errors"].append(f"{label}: {exc}")
        if len(parsed) != 2:
            continue
        left, right = parsed
        for field in ("scale", "u1", "h1", "scalar_delta_max"):
            if left[field] != right[field]:
                record["errors"].append(f"{field}: mismatch")
        record["build_provenance_comparison"] = {}
        for field in sorted(left_raw.keys() | right_raw.keys() | ORDINARY_O5_IDENTIFIERS.keys()
                            | set(BUILD_PROVENANCE_FIELDS)):
            if provenance_field(field):
                a, b = left_raw.get(field), right_raw.get(field)
                if field in BUILD_PROVENANCE_FIELDS:
                    matches = a is not None and b is not None and (
                        a.lower() == b.lower() if field.endswith("_sha256") else a == b
                    )
                    record["build_provenance_comparison"][field] = {
                        "reference": a, "candidate": b, "matches": matches,
                        "used_for_pass": mode == "cutoff",
                        "note": "regression build metadata are diagnostic; missing values are not inferred",
                    }
                    if mode == "cutoff" and not matches:
                        record["errors"].append(f"{field}: missing or mismatched cutoff build provenance")
                    continue
                if field in ORDINARY_O5_IDENTIFIERS:
                    if field in right_raw and b != ORDINARY_O5_IDENTIFIERS[field]:
                        record["errors"].append(f"candidate {field}: unsupported ordinary O5 identifier")
                    if (mode == "regression" and left["legacy"]
                            and left["scale"] == right["scale"] == "stress"
                            and field not in left_raw):
                        record["reference"]["assumptions"].append(
                            f"legacy stress baseline {field}: not recorded; no value inferred"
                        )
                        continue
                if not a or not b or a != b:
                    record["errors"].append(f"{field}: missing or mismatched provenance")
        if right["eig_tol"] > left["eig_tol"]:
            record["errors"].append("eig_tol: solver tolerance worsened")
        if mode == "regression":
            if left["scale"] != "stress" or right["scale"] != "stress":
                record["errors"].append("stress scale required for legacy regression")
            if left["windows"] != right["windows"]:
                record["errors"].append("regression requires identical source/target/anchor windows")
        else:
            if left["legacy"] or right["legacy"]:
                record["errors"].append("cutoff comparison requires modern main dimensions and validation fields")
            for label, value in (("reference", left), ("candidate", right)):
                if value["scalar_delta_max"] == "Inf":
                    record["errors"].append(f"{label}: scalar_delta_max must be finite for cutoff comparison; Inf is regression only")
            for field in WINDOWS:
                if right["windows"][field] < left["windows"][field]:
                    record["errors"].append(f"{field}: fine cutoff decreased")
            if not any(right["windows"][field] > left["windows"][field] for field in WINDOWS):
                record["errors"].append("fine cutoff not increased")

        scalar_checks = {}
        # Only the explicitly supported legacy stress dimensions can be absent.
        # Modern rows are validated above, so missing fields cannot disappear
        # through an intersection of headers.
        fields = (*OPES, "delta_sprime_k_candidate", *DIAGNOSTIC_SCALARS, *MAIN_DIMS)
        record["uncompared_dimensions"] = []
        for field in fields:
            if left["scalars"].get(field) is None or right["scalars"].get(field) is None:
                reason = "not exported by legacy stress artifact" if (
                    field not in left["scalars"] or field not in right["scalars"]
                ) else "stress scale: current diagnostic not computed (NaN)"
                record["uncompared_dimensions"].append({
                    "field": field, "reason": reason,
                    "reference": left["scalars"].get(field),
                    "candidate": right["scalars"].get(field),
                })
                continue
            atol, rtol = (REGRESSION_ATOL, 0.0) if mode == "regression" else (
                (atol_ope, rtol_ope) if field in OPES else (atol_dim, 0.0)
            )
            scalar_checks[field] = difference(left["scalars"][field], right["scalars"][field], atol, rtol)
        record["scalar_checks"] = scalar_checks
        record["spectrum_checks"] = {}
        for field in SPECTRA:
            a, b = left["spectra"][field], right["spectra"][field]
            elements = [difference(x, y, REGRESSION_ATOL) for x, y in zip(a, b)]
            record["spectrum_checks"][field] = {
                "used_for_pass": mode == "regression",
                "reference_length": len(a), "candidate_length": len(b),
                "length_difference": len(b) - len(a),
                "common_index_differences": elements,
                "reference_tail": a[len(b):], "candidate_tail": b[len(a):],
                "passed": (len(a) == len(b) and all(item["passed"] for item in elements))
                if mode == "regression" else None,
                "note": "cutoff spectral indices do not establish branch identity",
            }
        record["subspace_differences"] = {
            field: {"reference": record["reference"]["subspace_data"].get(field),
                    "candidate": record["candidate"]["subspace_data"].get(field)}
            for field in sorted(record["reference"]["subspace_data"].keys() | record["candidate"]["subspace_data"].keys())
            if record["reference"]["subspace_data"].get(field) != record["candidate"]["subspace_data"].get(field)
        }
        record["passed"] = (
            not record["errors"] and all(item["passed"] for item in scalar_checks.values())
            and all(item["passed"] for item in record["spectrum_checks"].values() if item["used_for_pass"])
        )
    result["passed"] = not result["errors"] and bool(result["rows"]) and all(row["passed"] for row in result["rows"])
    return result


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("baseline", "candidate", "coarse", "fine", "output"):
        parser.add_argument("--" + name, type=Path, metavar="PATH")
    parser.add_argument("--atol-dim", "--atol_dim", type=float, default=0.005,
                        help="absolute budget for dimensions, fidelities, descendant ratio (default .005)")
    parser.add_argument("--rtol-ope", "--rtol_ope", type=float, default=0.02,
                        help="OPE relative budget, referenced to coarse value (default .02)")
    parser.add_argument("--atol-ope", "--atol_ope", type=float, default=1e-4,
                        help="OPE absolute floor (default 1e-4); limit = atol + rtol*abs(coarse)")
    args = parser.parse_args(argv)
    for left, right in (("baseline", "candidate"), ("coarse", "fine")):
        if (getattr(args, left) is None) != (getattr(args, right) is None):
            parser.error(f"--{left} and --{right} must be supplied together")
    if args.baseline is None and args.coarse is None:
        parser.error("supply --baseline/--candidate and/or --coarse/--fine")
    for name in ("atol_dim", "rtol_ope", "atol_ope"):
        if not math.isfinite(getattr(args, name)) or getattr(args, name) < 0:
            parser.error(f"--{name.replace('_', '-')} must be finite and nonnegative")
    return args


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    report = {
        "physical_accepted": False,
        "physical_acceptance_reason": "pending branch/descendant confirmation; flags do not establish physical acceptance",
        "budget_note": "initial numerical comparison budgets, not statistical uncertainties",
        "budgets": {"regression_atol": REGRESSION_ATOL, "atol_dim": args.atol_dim,
                    "rtol_ope": args.rtol_ope, "atol_ope": args.atol_ope},
        "errors": [],
    }
    outcomes = []
    for mode, left, right, key in (
        ("regression", args.baseline, args.candidate, "regression_passed"),
        ("cutoff", args.coarse, args.fine, "cutoff_comparison_passed"),
    ):
        if left is not None:
            comparison = compare_pair(left, right, mode, atol_dim=args.atol_dim,
                                      rtol_ope=args.rtol_ope, atol_ope=args.atol_ope)
            report[mode] = comparison
            report[key] = comparison["passed"]
            outcomes.append(comparison["passed"])
    report["audit_passed"] = all(outcomes)
    if args.output is not None:
        try:
            # Exclusive creation protects inputs and any existing report.
            with args.output.open("x", encoding="utf-8") as stream:
                stream.write(json.dumps(report, indent=2, allow_nan=False) + "\n")
        except OSError as exc:
            report["errors"].append(f"output: {exc}")
            report["audit_passed"] = False
    print(json.dumps(report, indent=2, allow_nan=False))
    return 0 if report["audit_passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
