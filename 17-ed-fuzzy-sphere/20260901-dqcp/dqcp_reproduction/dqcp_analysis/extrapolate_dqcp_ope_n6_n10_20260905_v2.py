#!/usr/bin/env python3
"""Extrapolate validated raw/projected DQCP OPE data for N=6--10.

Individual fuzzy-sphere OPE coefficients are not compared with the bootstrap
``lambda_eff`` column: those are different convention-dependent objects.  The
named scaling dimensions are compared directly, while f(phi phi S)/f(phi phi
T) is reported as a conditional magnitude-ratio comparison only.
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
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Sequence

MODEL_ID = "so5_dqcp_sp4_half_filled"
CONTRACT = "dqcp-ope-n6-n10-raw-projected-extrapolation/v2"
N_VALUES = (6, 7, 8, 9, 10)
DIMENSIONS = ("delta_phi", "delta_s", "delta_t", "delta_j", "delta_stress", "delta_tprime_projected")
PROJECTED_OPES = (
    "f_phi_phi_s_projected",
    "f_phi_phi_j_projected",
    "f_phi_phi_t_projected",
    "f_phi_phi_stress_projected",
    "f_phi_phi_tprime_projected",
)
RAW_PROJECTED = (
    ("S", "f_phi_phi_s_raw", "f_phi_phi_s_projected"),
    ("J", "f_phi_phi_j_raw", "f_phi_phi_j_projected"),
    ("T", "f_phi_phi_t_raw", "f_phi_phi_t_projected"),
    ("stress", "f_phi_phi_stress_raw", "f_phi_phi_stress_projected"),
    ("Tprime", "f_phi_phi_tprime_raw_candidate", "f_phi_phi_tprime_projected"),
)


def read(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise ValueError(f"missing CSV: {path}")
    with path.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        raise ValueError(f"empty CSV: {path}")
    return rows


def digest(path: Path) -> str:
    result = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            result.update(block)
    return result.hexdigest()


def atomic_text(path: Path, value: str) -> None:
    if path.exists():
        raise ValueError(f"refuse overwrite: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(prefix=f".{path.name}.", dir=path.parent)
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="") as handle:
            handle.write(value)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, path)
    except Exception:
        try:
            os.unlink(temporary)
        except FileNotFoundError:
            pass
        raise


def write(path: Path, rows: Sequence[dict[str, Any]]) -> None:
    if not rows:
        raise ValueError(f"refuse empty output: {path}")
    fields = list(dict.fromkeys(key for row in rows for key in row))
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="raise", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    atomic_text(path, stream.getvalue())


def number(row: dict[str, str], field: str, context: str) -> float:
    if field not in row or row[field] == "":
        raise ValueError(f"missing {field}: {context}")
    try:
        value = float(row[field])
    except ValueError as error:
        raise ValueError(f"invalid {field}: {context}") from error
    if not math.isfinite(value):
        raise ValueError(f"nonfinite {field}: {context}")
    return value


def load_snapshot(paths: Sequence[Path]) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    by_n: dict[int, dict[str, Any]] = {}
    sources: list[dict[str, Any]] = []
    for path in paths:
        rows = read(path)
        if len(rows) != 1:
            raise ValueError(f"expected one OPE row: {path}")
        source = rows[0]
        nm = int(source["nm"])
        if nm in by_n:
            raise ValueError(f"duplicate OPE input N={nm}")
        context = f"N={nm} {path}"
        if source.get("model_id") != MODEL_ID:
            raise ValueError(f"model mismatch: {context}")
        if source.get("selected_generator") != "fitted_dqcp_generator":
            raise ValueError(f"unvalidated generator: {context}")
        if source.get("normalization") != "paper_unit_2pt":
            raise ValueError(f"normalization mismatch: {context}")
        if source.get("status") not in {"dqcp_projected_ope_validated", "dqcp_cached_projected_ope_validated"}:
            raise ValueError(f"status mismatch: {context}")
        if abs(number(source, "k2_threshold", context) - 0.25) > 1e-15:
            raise ValueError(f"K2 threshold mismatch: {context}")
        if number(source, "max_h_residual", context) > 5e-7:
            raise ValueError(f"Hamiltonian residual gate failed: {context}")
        for field in ("max_projection_norm_error", "max_projection_orthogonality_error", "max_k2_subspace_residual"):
            if number(source, field, context) > 1e-10:
                raise ValueError(f"projection gate failed for {field}: {context}")
        if number(source, "max_ope_conjugacy_error", context) > 1e-8:
            raise ValueError(f"OPE conjugacy gate failed: {context}")

        row: dict[str, Any] = {
            "model_id": MODEL_ID,
            "nm": nm,
            "u0": number(source, "u0", context),
            "v0": number(source, "v0", context),
            "normalization": source["normalization"],
            "source_path": str(path.resolve()),
            "source_sha256": digest(path),
            "source_status": source["status"],
        }
        for field in DIMENSIONS + PROJECTED_OPES:
            row[field] = number(source, field, context)
        for _, raw_field, _ in RAW_PROJECTED:
            row[raw_field] = number(source, raw_field, context)
        row["f_phi_phi_tprime_raw_partner"] = number(source, "f_phi_phi_tprime_raw_partner", context)
        row["f_phi_phi_tprime_raw_subspace_norm"] = number(source, "f_phi_phi_tprime_raw_subspace_norm", context)
        row["f_s_over_f_t_projected"] = row["f_phi_phi_s_projected"] / row["f_phi_phi_t_projected"]
        by_n[nm] = row
        sources.append({"role": f"validated_projected_OPE_N{nm}", "path": str(path.resolve()), "sha256": digest(path), "rows": 1})
    if set(by_n) != set(N_VALUES):
        raise ValueError(f"OPE N coverage mismatch: {sorted(by_n)}")
    return [by_n[nm] for nm in N_VALUES], sources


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


def regression(ns: Sequence[int], ys: Sequence[float], degree: int) -> dict[str, Any]:
    x = [1.0 / float(nm) for nm in ns]
    y = [float(value) for value in ys]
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
        "continuum_value": float(coefficients[0]),
        "coefficient_1_over_n": float(coefficients[1]),
        "coefficient_1_over_n2": float(coefficients[2]) if degree == 2 else "",
        "rss": rss,
        "rmse": math.sqrt(rss / len(y)),
        "max_abs_residual": max(abs(value) for value in residual),
        "numerical_rank": degree + 1,
        "condition_number": condition,
    }


def build_fits(snapshot: Sequence[dict[str, Any]]) -> list[dict[str, Any]]:
    observables = list(DIMENSIONS) + list(PROJECTED_OPES) + ["f_s_over_f_t_projected"]
    rows: list[dict[str, Any]] = []
    for observable in observables:
        ns = [int(row["nm"]) for row in snapshot]
        ys = [float(row[observable]) for row in snapshot]
        variants: list[tuple[str, list[int], int]] = [
            ("M1_N6_10", list(range(5)), 1),
            ("M2_N6_10", list(range(5)), 2),
            ("M1_N7_10", list(range(1, 5)), 1),
            ("M2_N7_10", list(range(1, 5)), 2),
        ]
        variants.extend((f"M1_LOO_N{ns[omit]}", [index for index in range(5) if index != omit], 1) for omit in range(5))
        for fit_id, indices, degree in variants:
            fit_ns = [ns[index] for index in indices]
            fit_ys = [ys[index] for index in indices]
            result = regression(fit_ns, fit_ys, degree)
            rows.append({
                "observable": observable,
                "quantity_kind": "dimension" if observable.startswith("delta_") else "projected_ope_ratio" if observable.endswith("over_f_t_projected") else "projected_ope",
                "fit_id": fit_id,
                "model": "a+b/N" if degree == 1 else "a+b/N+c/N^2",
                "sizes": ";".join(map(str, fit_ns)),
                "n_points": len(fit_ns),
                "degrees_of_freedom": len(fit_ns) - degree - 1,
                **result,
                "conditioning_status": "stable" if result["condition_number"] <= 100 else "sensitivity_only_ill_conditioned" if result["condition_number"] <= 1e4 else "reject_numerically_unstable",
            })
    return rows


def continuum_summary(fits: Sequence[dict[str, Any]]) -> list[dict[str, Any]]:
    by_observable: dict[str, list[dict[str, Any]]] = {}
    for row in fits:
        by_observable.setdefault(str(row["observable"]), []).append(row)
    output: list[dict[str, Any]] = []
    for observable, rows in by_observable.items():
        index = {str(row["fit_id"]): row for row in rows}
        primary = float(index["M1_N6_10"]["continuum_value"])
        late = float(index["M1_N7_10"]["continuum_value"])
        quadratic = [float(index[name]["continuum_value"]) for name in ("M2_N6_10", "M2_N7_10")]
        loo = [float(row["continuum_value"]) for row in rows if str(row["fit_id"]).startswith("M1_LOO_")]
        sensitivity = [primary, late, *quadratic, *loo]
        output.append({
            "observable": observable,
            "primary_fit_id": "M1_N6_10",
            "primary_continuum_value": primary,
            "linear_window_shift": late - primary,
            "quadratic_sensitivity_min": min(quadratic),
            "quadratic_sensitivity_max": max(quadratic),
            "loo_linear_min": min(loo),
            "loo_linear_max": max(loo),
            "nonstatistical_envelope_lower": min(sensitivity),
            "nonstatistical_envelope_upper": max(sensitivity),
            "release_status": "conditional_model_window_LOO_sensitivity",
            "note": "Quadratic fits are retained as ill-conditioned sensitivity diagnostics, not preferred estimates.",
        })
    return output


def raw_vs_projected(snapshot: Sequence[dict[str, Any]]) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for source in snapshot:
        for label, raw_field, projected_field in RAW_PROJECTED:
            raw = float(source[raw_field])
            projected = float(source[projected_field])
            tprime = label == "Tprime"
            rows.append({
                "nm": source["nm"],
                "operator": label,
                "raw_field": raw_field,
                "projected_field": projected_field,
                "raw_value": raw,
                "projected_value": projected,
                "projected_minus_raw": projected - raw,
                "relative_difference": abs(projected - raw) / max(abs(raw), abs(projected), sys.float_info.epsilon),
                "raw_partner": source["f_phi_phi_tprime_raw_partner"] if tprime else "",
                "raw_subspace_norm": source["f_phi_phi_tprime_raw_subspace_norm"] if tprime else "",
                "comparison_status": "raw_candidate_not_same_projected_operator;subspace_norm_is_basis_robust_diagnostic" if tprime else "same_named_leading_or_protected_operator",
            })
    return rows


def bootstrap_targets(parameters_path: Path, declared_path: Path) -> tuple[dict[str, dict[str, Any]], list[dict[str, Any]]]:
    parameters = {row["quantity"]: row for row in read(parameters_path)}
    declared = {row["pair_id"]: row for row in read(declared_path)}
    targets = {
        "delta_phi": {"target": "Delta_v", "value": float(parameters["Delta_v"]["lambda19"]), "mode": "direct_dimension", "identity": "external_parameter"},
        "delta_s": {"target": "Delta_s", "value": float(parameters["Delta_s"]["lambda19"]), "mode": "direct_dimension", "identity": "external_parameter"},
        "delta_t": {"target": "Delta_t", "value": float(parameters["Delta_t"]["lambda19"]), "mode": "direct_dimension", "identity": "external_parameter"},
        "delta_j": {"target": "J", "value": float(declared["J"]["lambda19"]), "mode": "protected_dimension", "identity": "protected"},
        "delta_stress": {"target": "stress", "value": float(declared["stress"]["lambda19"]), "mode": "protected_dimension", "identity": "protected"},
        "delta_tprime_projected": {"target": "Tprime", "value": float(declared["Tprime"]["lambda19"]), "mode": "ordered_dimension_only", "identity": "ordered_non_identifying"},
        "f_s_over_f_t_projected": {"target": "vvs_over_vvt", "value": float(parameters["vvs_over_vvt"]["lambda19"]), "mode": "conditional_direct_magnitude_ratio", "identity": "conditional_missing_full_2pt_CG_phase_mapping"},
    }
    sources = [
        {"role": "bootstrap_lambda19_parameters", "path": str(parameters_path.resolve()), "sha256": digest(parameters_path), "rows": len(parameters)},
        {"role": "bootstrap_declared_pairs", "path": str(declared_path.resolve()), "sha256": digest(declared_path), "rows": len(declared)},
    ]
    return targets, sources


def comparisons(fits: Sequence[dict[str, Any]], targets: dict[str, dict[str, Any]]) -> list[dict[str, Any]]:
    allowed = {"M1_N6_10", "M2_N6_10", "M1_N7_10", "M2_N7_10"}
    rows: list[dict[str, Any]] = []
    for fit in fits:
        if fit["fit_id"] not in allowed or fit["observable"] not in targets:
            continue
        target = targets[fit["observable"]]
        value = float(fit["continuum_value"])
        difference = value - target["value"]
        rows.append({
            "observable": fit["observable"],
            "fit_id": fit["fit_id"],
            "extrapolated_value": value,
            "bootstrap_target": target["target"],
            "bootstrap_lambda19_value": target["value"],
            "difference": difference,
            "relative_difference": difference / target["value"],
            "comparison_mode": target["mode"],
            "identity_status": target["identity"],
            "comparison_claim": "ordered_spectral_correspondence_only_not_operator_identification" if target["identity"] == "ordered_non_identifying" else "conditional_magnitude_ratio_not_strict_convention_equivalence" if target["mode"] == "conditional_direct_magnitude_ratio" else "numerical_comparison_under_named_common_quantity",
        })
    return rows


def comparability() -> list[dict[str, Any]]:
    rows = []
    for observable in PROJECTED_OPES:
        rows.append({
            "quantity": observable,
            "comparison_target": "bootstrap_lambda_eff",
            "comparable": "false",
            "mode": "forbidden_direct_comparison",
            "reason": "projected phi-phi OPE is not the bootstrap root lambda_eff field and a complete convention map is unavailable",
        })
    rows.append({
        "quantity": "f_s_over_f_t_projected",
        "comparison_target": "bootstrap_vvs_over_vvt",
        "comparable": "true",
        "mode": "conditional_direct_magnitude_ratio",
        "reason": "matching channel labels, but full two-point, Clebsch-Gordan and phase convention mapping remains incomplete",
    })
    for observable in DIMENSIONS:
        rows.append({
            "quantity": observable,
            "comparison_target": "named_bootstrap_dimension_or_declared_root",
            "comparable": "true",
            "mode": "ordered_only" if observable == "delta_tprime_projected" else "direct_dimension",
            "reason": "Tprime is order-correspondence only" if observable == "delta_tprime_projected" else "same named scaling dimension",
        })
    return rows


def run(inputs: Sequence[Path], parameters: Path, declared: Path, outdir: Path) -> dict[str, Any]:
    if outdir.exists():
        raise ValueError(f"output directory exists: {outdir}")
    outdir.mkdir(parents=True)
    snapshot, sources = load_snapshot(inputs)
    fits = build_fits(snapshot)
    summaries = continuum_summary(fits)
    raw_projected = raw_vs_projected(snapshot)
    targets, bootstrap_sources = bootstrap_targets(parameters, declared)
    sources.extend(bootstrap_sources)
    comparison_rows = comparisons(fits, targets)
    matrix = comparability()
    tables = {
        "input_snapshot.csv": snapshot,
        "finite_size_fits.csv": fits,
        "continuum_summary.csv": summaries,
        "raw_vs_projected.csv": raw_projected,
        "bootstrap_comparison.csv": comparison_rows,
        "comparability_matrix.csv": matrix,
    }
    outputs: list[Path] = []
    for name, rows in tables.items():
        path = outdir / name
        write(path, rows)
        outputs.append(path)
    checks = [
        {"id": "exact_N6_N10_coverage", "status": "PASS" if [row["nm"] for row in snapshot] == list(N_VALUES) else "FAIL"},
        {"id": "all_source_quality_gates", "status": "PASS"},
        {"id": "fit_row_count", "status": "PASS" if len(fits) == (len(DIMENSIONS) + len(PROJECTED_OPES) + 1) * 9 else "FAIL"},
        {"id": "one_continuum_summary_per_observable", "status": "PASS" if len(summaries) == len(DIMENSIONS) + len(PROJECTED_OPES) + 1 else "FAIL"},
        {"id": "individual_OPE_lambda_eff_comparison_forbidden", "status": "PASS" if all(row["comparable"] == "false" for row in matrix if row["quantity"] in PROJECTED_OPES) else "FAIL"},
        {"id": "Tprime_raw_identity_not_overclaimed", "status": "PASS" if all("not_same_projected_operator" in row["comparison_status"] for row in raw_projected if row["operator"] == "Tprime") else "FAIL"},
    ]
    if any(check["status"] != "PASS" for check in checks):
        raise ValueError(f"validation failed: {checks}")
    validation = {
        "contract": CONTRACT,
        "status": "PASS",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "counts": {"input_sizes": len(snapshot), "fits": len(fits), "continuum_summaries": len(summaries), "raw_projected_rows": len(raw_projected), "bootstrap_comparisons": len(comparison_rows)},
        "checks": checks,
        "nonclaims": [
            "Individual projected OPE coefficients are not bootstrap lambda_eff values.",
            "The projected Tprime is not the same object as either raw energy eigenstate candidate.",
            "The projected Tprime dimension is an H expectation with nonzero energy variance, not an exact H eigenvalue.",
        ],
    }
    validation_path = outdir / "validation.json"
    atomic_text(validation_path, json.dumps(validation, indent=2, sort_keys=True) + "\n")
    outputs.append(validation_path)
    manifest = sources + [{"role": "derived_output", "path": str(path.resolve()), "sha256": digest(path), "rows": ""} for path in outputs]
    manifest_path = outdir / "source_manifest.csv"
    write(manifest_path, manifest)
    atomic_text(outdir / "SUCCESS", f"status=PASS\ncontract={CONTRACT}\nvalidation_sha256={digest(validation_path)}\nmanifest_sha256={digest(manifest_path)}\n")
    return validation


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", action="append", required=True, type=Path)
    parser.add_argument("--bootstrap-parameters", required=True, type=Path)
    parser.add_argument("--declared-pairs", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    validation = run([path.resolve() for path in args.input], args.bootstrap_parameters.resolve(), args.declared_pairs.resolve(), args.outdir.resolve())
    print(json.dumps(validation["counts"], sort_keys=True))
    print(f"wrote {args.outdir.resolve()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
