#!/usr/bin/env python3
"""Create a hash-bound V-S-T projected-OPE inventory and point-only comparison.

This is intentionally a small *consumer* of the frozen pre-unblind output.  It
does not inspect ``lambda_eff`` and it does not infer a sign for the legacy
VVS/VVT data.  An optional exact N=6..10 external-OPE merge may contribute
signed-complex projected matrix elements, but only the frozen ratio mappings
are exposed to a bootstrap comparison.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import sys
from pathlib import Path
from typing import Any, Iterable

import preunblind_fuzzy_extrapolation as extrapolation


PRIMARY_NS = (6, 7, 8, 9, 10)
MAP = {
    "Delta_v": "delta_phi", "Delta_s": "delta_s", "Delta_t": "delta_t",
    "vvs_over_vvt": "lambda_VVS_over_VVT",
    "sss_over_vvt": "lambda_SSS_over_VVT",
    "stt_over_vvt": "lambda_STT_over_VVT",
    "ttt_over_vvt": "lambda_TTT_over_VVT",
}
EXACT_COLUMNS = {
    "nm", "status", "lambda_VVT", "lambda_SSS", "lambda_STT",
    "lambda_TTT_trace", "lambda_TTT_isometric", "lambda_STT_cross_proxy",
    "lambda_SSS_density_proxy", "lambda_SSS_pairing_proxy",
}
INVENTORY_FIELDS = (
    "observable_id", "bootstrap_quantity", "value_kind", "source_family",
    "value_semantics", "N_values", "headline_model", "headline_value",
    "sensitivity_band_low", "sensitivity_band_high", "band_semantics",
    "inventory_status", "note",
)
COMPARISON_FIELDS = (
    "bootstrap_quantity", "observable_id", "fuzzy_value", "fuzzy_band_low",
    "fuzzy_band_high", "fuzzy_band_semantics", "external_value",
    "external_interval_low", "external_interval_high", "external_interval_semantics",
    "signed_center_difference", "symmetric_relative_difference", "interval_overlap",
    "interval_gap", "comparison_status", "note",
)


class ValidationError(ValueError):
    pass


def sha256_file(path: Path) -> str:
    return extrapolation.sha256_file(path)


def canonical_json(value: Any) -> bytes:
    return json.dumps(value, sort_keys=True, ensure_ascii=True, separators=(",", ":")).encode("utf-8")


def canonical_hash(value: Any) -> str:
    return hashlib.sha256(canonical_json(value)).hexdigest()


def write_json(path: Path, value: Any) -> None:
    path.write_bytes(canonical_json(value) + b"\n")


def fmt(value: Any) -> str:
    return "" if value is None else (format(value, ".17g") if isinstance(value, float) else str(value))


def write_csv(path: Path, fields: Iterable[str], rows: Iterable[dict[str, Any]]) -> None:
    with path.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(fields), lineterminator="\n", extrasaction="raise")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: fmt(row.get(key)) for key in writer.fieldnames})


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def require_hash(path: Path, expected: str, name: str) -> str:
    actual = sha256_file(path)
    if actual != expected.lower():
        raise ValidationError(f"SHA256 mismatch for {name}")
    return actual


def verify_fuzzy_output(output_dir: Path) -> tuple[dict[str, dict[str, str]], list[dict[str, str]], dict[str, Any]]:
    manifest_path = output_dir / "output_manifest.json"
    summary_path, fit_path = output_dir / "summary.csv", output_dir / "fit_results.csv"
    if not all(path.is_file() for path in (manifest_path, summary_path, fit_path)):
        raise ValidationError("fuzzy output needs output_manifest.json, summary.csv, and fit_results.csv")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    recorded = manifest.pop("canonical_json_sha256", None)
    if recorded != canonical_hash(manifest):
        raise ValidationError("fuzzy output manifest canonical hash mismatch")
    expected = {entry.get("path"): entry.get("sha256") for entry in manifest.get("files", [])}
    for name in ("summary.csv", "fit_results.csv"):
        if expected.get(name) != sha256_file(output_dir / name):
            raise ValidationError(f"fuzzy output manifest does not bind {name}")
    summary = read_csv(summary_path)
    fits = read_csv(fit_path)
    required_summary = {"observable_id", "headline_model", "headline_intercept", "availability"}
    required_fits = {"observable_id", "model_id", "intercept"}
    if not summary or not required_summary.issubset(summary[0]) or not fits or not required_fits.issubset(fits[0]):
        raise ValidationError("fuzzy output schema is incompatible")
    by_id = {row["observable_id"]: row for row in summary}
    return by_id, fits, manifest


def fit_band(fits: list[dict[str, str]], observable_id: str) -> tuple[float | None, float | None]:
    values = []
    for row in fits:
        if row["observable_id"] == observable_id and row["model_id"] in {"M1", "M2", "M3"} and row.get("intercept", ""):
            values.append(float(row["intercept"]))
    return (min(values), max(values)) if values else (None, None)


def headline(summary: dict[str, dict[str, str]], fits: list[dict[str, str]], observable_id: str) -> tuple[float | None, float | None, float | None, str]:
    row = summary.get(observable_id)
    if row is None or not row.get("headline_intercept"):
        return None, None, None, "MISSING"
    low, high = fit_band(fits, observable_id)
    return float(row["headline_intercept"]), low, high, row.get("headline_model") or ""


def read_exact(path: Path, receipt: Path) -> dict[int, dict[str, float]]:
    payload = json.loads(receipt.read_text(encoding="utf-8"))
    if payload.get("schema") != "dqcp-external-ope-exact-set/v1" or payload.get("N_values") != list(PRIMARY_NS):
        raise ValidationError("exact external OPE receipt identity mismatch")
    if payload.get("output_sha256") != sha256_file(path):
        raise ValidationError("exact external OPE receipt does not bind CSV")
    rows = read_csv(path)
    if not rows or not EXACT_COLUMNS.issubset(rows[0]):
        raise ValidationError("exact external OPE CSV schema is incompatible")
    result: dict[int, dict[str, float]] = {}
    for row in rows:
        n = int(row["nm"])
        if n in result or row["status"] != "PASS":
            raise ValidationError("exact external OPE must have one PASS row per N")
        values = {key: float(row[key]) for key in EXACT_COLUMNS - {"nm", "status"}}
        if not all(math.isfinite(value) for value in values.values()) or abs(values["lambda_VVT"]) <= 1e-14:
            raise ValidationError(f"invalid exact external OPE values at N={n}")
        result[n] = values
    if tuple(sorted(result)) != PRIMARY_NS:
        raise ValidationError("exact external OPE requires exactly N=6..10")
    return result


def exact_fit(values: dict[int, dict[str, float]], observable_id: str) -> tuple[float, float, float]:
    numerator = observable_id.removeprefix("lambda_").removesuffix("_over_VVT")
    if numerator == "TTT":
        raise ValidationError("TTT needs an explicit convention")
    key = "lambda_" + numerator
    ratio = {n: values[n][key] / values[n]["lambda_VVT"] for n in PRIMARY_NS}
    rows = [extrapolation.fit(ratio, ns, model) for model, ns in (("M1", PRIMARY_NS), ("M2", (7, 8, 9, 10)), ("M3", PRIMARY_NS))]
    numbers = [row["intercept"] for row in rows]
    return numbers[0], min(numbers), max(numbers)


def exact_coefficient_fit(values: dict[int, dict[str, float]], key: str) -> tuple[float, float, float]:
    series = {n: values[n][key] for n in PRIMARY_NS}
    rows = [extrapolation.fit(series, ns, model) for model, ns in (("M1", PRIMARY_NS), ("M2", (7, 8, 9, 10)), ("M3", PRIMARY_NS))]
    numbers = [row["intercept"] for row in rows]
    return numbers[0], min(numbers), max(numbers)


def exact_ttt_fit(values: dict[int, dict[str, float]], convention: str) -> tuple[float, float, float]:
    key = {"trace_tensor": "lambda_TTT_trace", "isometric_CG": "lambda_TTT_isometric"}.get(convention)
    if key is None:
        raise ValidationError("TTT convention audit must select trace_tensor or isometric_CG")
    ratio = {n: values[n][key] / values[n]["lambda_VVT"] for n in PRIMARY_NS}
    rows = [extrapolation.fit(ratio, ns, model) for model, ns in (("M1", PRIMARY_NS), ("M2", (7, 8, 9, 10)), ("M3", PRIMARY_NS))]
    numbers = [row["intercept"] for row in rows]
    return numbers[0], min(numbers), max(numbers)


def read_targets(path: Path | None, expected_hash: str | None) -> dict[str, dict[str, Any]]:
    if path is None:
        return {}
    if not expected_hash:
        raise ValidationError("bootstrap comparison CSV requires --bootstrap-comparison-sha256")
    require_hash(path, expected_hash, "bootstrap comparison CSV")
    rows = read_csv(path)
    required = {"bootstrap_quantity", "center", "interval_semantics", "interval_low", "interval_high"}
    if not rows or not required.issubset(rows[0]):
        raise ValidationError("bootstrap comparison CSV schema is incompatible")
    if "lambda_eff" in rows[0]:
        raise ValidationError("lambda_eff is forbidden in an individual-OPE comparison source")
    result = {}
    for row in rows:
        quantity = row["bootstrap_quantity"]
        if quantity not in MAP or quantity in result:
            raise ValidationError("bootstrap comparison has an unknown or duplicate frozen quantity")
        center = float(row["center"])
        semantics = row["interval_semantics"]
        low = float(row["interval_low"]) if row["interval_low"] else None
        high = float(row["interval_high"]) if row["interval_high"] else None
        if not math.isfinite(center) or semantics not in {"INTERVAL", "ABSENT"}:
            raise ValidationError("invalid bootstrap comparison value or interval semantics")
        if semantics == "INTERVAL" and (low is None or high is None or not low <= high):
            raise ValidationError("INTERVAL requires ordered bounds")
        if semantics == "ABSENT" and (low is not None or high is not None):
            raise ValidationError("ABSENT interval semantics requires null bounds")
        result[quantity] = {"center": center, "semantics": semantics, "low": low, "high": high}
    return result


def ttt_audit(path: Path | None, expected_hash: str | None) -> tuple[str | None, dict[str, Any] | None]:
    if path is None:
        return None, None
    if not expected_hash:
        raise ValidationError("TTT convention audit requires --ttt-convention-audit-sha256")
    require_hash(path, expected_hash, "TTT convention audit")
    payload = json.loads(path.read_text(encoding="utf-8"))
    if payload.get("schema") != "dqcp-vst-ttt-bootstrap-convention-audit/v1" or payload.get("bootstrap_quantity") != "ttt_over_vvt" or payload.get("producer_attested") is not True:
        raise ValidationError("TTT convention audit identity mismatch")
    convention = payload.get("convention")
    if convention not in {"trace_tensor", "isometric_CG"}:
        raise ValidationError("TTT convention audit is unresolved")
    return convention, payload


def compare(quantity: str, item: dict[str, Any], target: dict[str, Any] | None) -> dict[str, Any]:
    row = {
        "bootstrap_quantity": quantity, "observable_id": item["observable_id"],
        "fuzzy_value": item["headline_value"], "fuzzy_band_low": item["sensitivity_band_low"],
        "fuzzy_band_high": item["sensitivity_band_high"], "fuzzy_band_semantics": item["band_semantics"],
        "external_value": None, "external_interval_low": None, "external_interval_high": None,
        "external_interval_semantics": "ABSENT", "signed_center_difference": None,
        "symmetric_relative_difference": None, "interval_overlap": None, "interval_gap": None,
        "comparison_status": "NOT_UNBLINDED", "note": "no hash-bound external comparison row supplied",
    }
    if item["inventory_status"].startswith("NOT_COMPARABLE"):
        row.update(comparison_status=item["inventory_status"], note=item["note"])
        return row
    if target is None:
        return row
    row.update(external_value=target["center"], external_interval_low=target["low"], external_interval_high=target["high"], external_interval_semantics=target["semantics"])
    if item["value_semantics"] == "MAGNITUDE_ONLY_LEGACY":
        row.update(comparison_status="NOT_COMPARABLE_MAGNITUDE_ONLY_LEGACY", note="legacy projected magnitude has no signed-complex phase map")
        return row
    fuzzy, external = float(item["headline_value"]), target["center"]
    denominator = abs(fuzzy) + abs(external)
    row.update(signed_center_difference=fuzzy - external, symmetric_relative_difference=(0.0 if denominator == 0.0 else 2.0 * abs(fuzzy - external) / denominator))
    # The registered M1/M2/M3 envelope is explicitly non-statistical.  It is
    # never silently promoted to an interval for overlap/gap claims.
    row.update(comparison_status="POINT_ONLY_DIAGNOSTIC", note="fuzzy M1/M2/M3 band is non-statistical; overlap and gap are undefined")
    return row


def run(args: argparse.Namespace) -> None:
    output = Path(args.output_dir)
    if output.exists():
        raise ValidationError(f"create-only output directory already exists: {output}")
    fuzzy_dir = Path(args.fuzzy_output_dir)
    summary, fits, fuzzy_manifest = verify_fuzzy_output(fuzzy_dir)
    operator_map_path = Path(args.operator_map)
    if not operator_map_path.is_file():
        raise ValidationError("frozen operator map is missing")
    operator_map = json.loads(operator_map_path.read_text(encoding="utf-8"))
    frozen = {row.get("bootstrap_quantity"): row.get("fuzzy_expression") for row in operator_map.get("observables", [])}
    expected = {"Delta_v": "delta_phi", "Delta_s": "delta_s", "Delta_t": "delta_t", "vvs_over_vvt": "lambda_VVS/lambda_VVT", "sss_over_vvt": "lambda_SSS/lambda_VVT", "stt_over_vvt": "lambda_STT/lambda_VVT", "ttt_over_vvt": "lambda_TTT/lambda_VVT"}
    forbidden = {(item.get("bootstrap_field"), item.get("fuzzy_expression")) for item in operator_map.get("forbidden_mappings", [])}
    if frozen != expected or forbidden != {("lambda_eff", "any_individual_external_OPE")}:
        raise ValidationError("operator map is not the frozen V-S-T mapping")
    exact = None
    exact_record = None
    if bool(args.exact_ope_csv) != bool(args.exact_ope_receipt):
        raise ValidationError("exact external OPE requires both CSV and receipt")
    if args.exact_ope_csv:
        if not args.exact_ope_csv_sha256 or not args.exact_ope_receipt_sha256:
            raise ValidationError("exact external OPE CSV and receipt require SHA256 arguments")
        exact_csv, exact_receipt = Path(args.exact_ope_csv), Path(args.exact_ope_receipt)
        exact = read_exact(exact_csv, exact_receipt)
        exact_record = {"csv": {"path": str(exact_csv.resolve()), "sha256": require_hash(exact_csv, args.exact_ope_csv_sha256, "exact external OPE CSV")}, "receipt": {"path": str(exact_receipt.resolve()), "sha256": require_hash(exact_receipt, args.exact_ope_receipt_sha256, "exact external OPE receipt")}}
    audit_convention, audit_payload = ttt_audit(Path(args.ttt_convention_audit) if args.ttt_convention_audit else None, args.ttt_convention_audit_sha256)
    targets = read_targets(Path(args.bootstrap_comparison_csv) if args.bootstrap_comparison_csv else None, args.bootstrap_comparison_sha256)

    inventory: list[dict[str, Any]] = []
    # Keep the raw projected coefficients in the inventory, but deliberately
    # leave bootstrap_quantity blank: the frozen map licenses ratios, never
    # individual OPEs (and never lambda_eff).
    for observable in ("lambda_VVS", "lambda_VVT"):
        value, low, high, model = headline(summary, fits, observable)
        inventory.append({"observable_id": observable, "bootstrap_quantity": "", "value_kind": "ope", "source_family": "legacy_projected_fuzzy", "value_semantics": "MAGNITUDE_ONLY_LEGACY", "N_values": "6,7,8,9,10", "headline_model": model, "headline_value": value, "sensitivity_band_low": low, "sensitivity_band_high": high, "band_semantics": "NON_STATISTICAL_M1_M2_M3_SENSITIVITY_BAND", "inventory_status": "AVAILABLE" if value is not None else "MISSING", "note": "raw legacy projected coefficient; no signed-complex external comparison is licensed"})
    if exact is not None:
        for observable in ("lambda_VVT", "lambda_SSS", "lambda_STT", "lambda_TTT_trace", "lambda_TTT_isometric"):
            value, low, high = exact_coefficient_fit(exact, observable)
            inventory.append({"observable_id": observable, "bootstrap_quantity": "", "value_kind": "ope", "source_family": "exact_external_ope", "value_semantics": "SIGNED_COMPLEX_EXTERNAL", "N_values": "6,7,8,9,10", "headline_model": "M1", "headline_value": value, "sensitivity_band_low": low, "sensitivity_band_high": high, "band_semantics": "NON_STATISTICAL_M1_M2_M3_SENSITIVITY_BAND", "inventory_status": "AVAILABLE", "note": "raw signed-complex projected coefficient; only frozen ratios are comparison-eligible"})
    for quantity in ("Delta_v", "Delta_s", "Delta_t", "vvs_over_vvt"):
        observable = MAP[quantity]
        value, low, high, model = headline(summary, fits, observable)
        semantics = "SCALAR_DIMENSION" if quantity.startswith("Delta_") else "MAGNITUDE_ONLY_LEGACY"
        inventory.append({"observable_id": observable, "bootstrap_quantity": quantity, "value_kind": "dimension" if quantity.startswith("Delta_") else "ope_ratio", "source_family": "legacy_projected_fuzzy", "value_semantics": semantics, "N_values": "6,7,8,9,10", "headline_model": model, "headline_value": value, "sensitivity_band_low": low, "sensitivity_band_high": high, "band_semantics": "NON_STATISTICAL_M1_M2_M3_SENSITIVITY_BAND", "inventory_status": "AVAILABLE" if value is not None else "MISSING", "note": "legacy coefficient values preserve magnitude-only semantics" if semantics.startswith("MAGNITUDE") else "frozen scaling-dimension mapping"})
    for quantity in ("sss_over_vvt", "stt_over_vvt", "ttt_over_vvt"):
        observable = MAP[quantity]
        if exact is None:
            inventory.append({"observable_id": observable, "bootstrap_quantity": quantity, "value_kind": "ope_ratio", "source_family": "exact_external_ope", "value_semantics": "SIGNED_COMPLEX_EXTERNAL", "N_values": "", "headline_model": "", "headline_value": None, "sensitivity_band_low": None, "sensitivity_band_high": None, "band_semantics": "NON_STATISTICAL_M1_M2_M3_SENSITIVITY_BAND", "inventory_status": "MISSING_EXACT_EXTERNAL_OPE", "note": "optional exact N6..10 merged external OPE source was not supplied"})
            continue
        if quantity == "ttt_over_vvt" and audit_convention is None:
            inventory.append({"observable_id": observable, "bootstrap_quantity": quantity, "value_kind": "ope_ratio", "source_family": "exact_external_ope", "value_semantics": "SIGNED_COMPLEX_EXTERNAL", "N_values": "6,7,8,9,10", "headline_model": "", "headline_value": None, "sensitivity_band_low": None, "sensitivity_band_high": None, "band_semantics": "NON_STATISTICAL_M1_M2_M3_SENSITIVITY_BAND", "inventory_status": "NOT_COMPARABLE_CONVENTION_UNAUDITED", "note": "TTT remains not comparable until the bootstrap CG convention is explicitly producer-audited"})
            continue
        value, low, high = exact_ttt_fit(exact, audit_convention) if quantity == "ttt_over_vvt" else exact_fit(exact, observable)
        inventory.append({"observable_id": observable, "bootstrap_quantity": quantity, "value_kind": "ope_ratio", "source_family": "exact_external_ope", "value_semantics": "SIGNED_COMPLEX_EXTERNAL", "N_values": "6,7,8,9,10", "headline_model": "M1", "headline_value": value, "sensitivity_band_low": low, "sensitivity_band_high": high, "band_semantics": "NON_STATISTICAL_M1_M2_M3_SENSITIVITY_BAND", "inventory_status": "AVAILABLE", "note": "signed-complex projected external OPE ratio; M1/M2/M3 are sensitivity fits"})
    comparisons = [compare(item["bootstrap_quantity"], item, targets.get(item["bootstrap_quantity"])) for item in inventory if item["bootstrap_quantity"]]
    output.mkdir(parents=True)
    write_csv(output / "all_ope_inventory.csv", INVENTORY_FIELDS, inventory)
    write_csv(output / "comparison.csv", COMPARISON_FIELDS, comparisons)
    input_manifest = {"schema": "dqcp-vst-ope-inventory-input-manifest/v1", "fuzzy_output": {"path": str(fuzzy_dir.resolve()), "output_manifest_sha256": sha256_file(fuzzy_dir / "output_manifest.json"), "output_manifest": fuzzy_manifest}, "operator_map": {"path": str(operator_map_path.resolve()), "sha256": sha256_file(operator_map_path)}, "exact_external_ope": exact_record, "ttt_convention_audit": None if audit_payload is None else {"path": str(Path(args.ttt_convention_audit).resolve()), "sha256": sha256_file(Path(args.ttt_convention_audit)), "convention": audit_convention}, "bootstrap_comparison": None if not args.bootstrap_comparison_csv else {"path": str(Path(args.bootstrap_comparison_csv).resolve()), "sha256": sha256_file(Path(args.bootstrap_comparison_csv))}}
    write_json(output / "input_manifest.json", input_manifest)
    files = ["all_ope_inventory.csv", "comparison.csv", "input_manifest.json"]
    output_manifest = {"schema": "dqcp-vst-ope-inventory-output-manifest/v1", "files": [{"path": name, "sha256": sha256_file(output / name)} for name in files]}
    output_manifest["canonical_json_sha256"] = canonical_hash(output_manifest)
    write_json(output / "output_manifest.json", output_manifest)


def parser() -> argparse.ArgumentParser:
    result = argparse.ArgumentParser(description=__doc__)
    result.add_argument("--fuzzy-output-dir", required=True, help="create-only preunblind_fuzzy_extrapolation output")
    result.add_argument("--operator-map", required=True, help="frozen bootstrap_operator_map_v1.json")
    result.add_argument("--output-dir", required=True)
    result.add_argument("--exact-ope-csv", help="optional exact N6..10 merged external OPE CSV")
    result.add_argument("--exact-ope-csv-sha256")
    result.add_argument("--exact-ope-receipt", help="receipt produced with the exact merged CSV")
    result.add_argument("--exact-ope-receipt-sha256")
    result.add_argument("--ttt-convention-audit", help="producer-attested TTT bootstrap CG convention JSON")
    result.add_argument("--ttt-convention-audit-sha256")
    result.add_argument("--bootstrap-comparison-csv", help="optional frozen target table; no lambda_eff columns")
    result.add_argument("--bootstrap-comparison-sha256")
    return result


def main(argv: list[str] | None = None) -> int:
    try:
        run(parser().parse_args(argv))
    except (OSError, ValueError, KeyError, json.JSONDecodeError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
