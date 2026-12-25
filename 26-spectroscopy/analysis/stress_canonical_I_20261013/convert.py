"""Canonical-I result release. Reads archived inputs; never rewrites producers."""
from pathlib import Path
import csv
import hashlib
import json
import math
import numpy as np

BASE = Path(__file__).resolve().parent
ROOT = BASE.parents[1]
OLD_FACTOR = math.sqrt(15 / 8)
NEW_FACTOR = math.sqrt(15 / 2)
INPUTS = {}


def read(path):
    path = Path(path)
    INPUTS[str(path)] = hashlib.sha256(path.read_bytes()).hexdigest()
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write(name, rows):
    assert rows
    keys = list(dict.fromkeys(k for row in rows for k in row))
    with (BASE / name).open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.DictWriter(f, keys)
        writer.writeheader()
        writer.writerows(rows)


def close(a, b):
    assert math.isclose(a, b, rel_tol=1e-12, abs_tol=1e-14), (a, b)


# Independent integration of the normalized spherical harmonic and tensor state.
x, w = np.polynomial.legendre.leggauss(16)
q = np.diag([-1., -1., 2.]) / math.sqrt(6)
close(np.trace(q @ q), 1)
close(np.trace(q), 0)
ratio_per_lambda = (
    2 * math.pi * math.sqrt(5 / (16 * math.pi))
    * np.dot(w, (3 * x * x - 1) ** 2)
    / math.sqrt(6) / math.sqrt(4 * math.pi)
)
close(ratio_per_lambda, math.sqrt(2 / 15))
close(1 / ratio_per_lambda, NEW_FACTOR)
close(NEW_FACTOR / OLD_FACTOR, 2)

leading_source = ROOT / "analysis/stress_norm_review/stress_leading_N5_N12_unit_I.csv"
leading = read(leading_source)
assert [int(r["N"]) for r in leading] == list(range(5, 13))
for row in leading:
    f = float(row["stored_f_H"])
    ratio = float(row["matrix_element_ratio_magnitude"])
    close(f, OLD_FACTOR * ratio)
    close(float(row["lambda_unit_I"]), NEW_FACTOR * ratio)
    row.update(
        normalization_id="SO5_fixed_component_canonical_I_v1",
        lambda_unit_I_squared=(2 * f) ** 2,
        matrix_element_prefactor=NEW_FACTOR,
        result_role="adopted_canonical_I_finite_N_leading_stress_estimate",
    )

# Replay the actual fresh N5-9 and current N12 amplitudes, including projected views.
views = []
for N in range(5, 10):
    path = ROOT / f"review/cov_n5_n9_20261012/evidence/new/N{N}/ope/ope_integer.csv"
    for source in read(path):
        row = dict(source, N=N, input_path=str(path), input_sha256=INPUTS[str(path)])
        value = float(row["finite_N_estimate"])
        stress = row["channel"] == "phi_phi_stress"
        row["value_source_convention"] = value
        row["value_canonical_I_release"] = value * (2 if stress else 1)
        row["conversion_multiplier"] = 2 if stress else 1
        row["normalization_id"] = "SO5_fixed_component_canonical_I_v1" if stress else "unchanged_source_channel_convention"
        if stress:
            close(float(row["factor"]), OLD_FACTOR)
            ratio = abs(float(row["signed_amplitude_arbitrary_state_phase"])) / float(row["phi_normalization"])
            close(value, OLD_FACTOR * ratio)
            close(row["value_canonical_I_release"], NEW_FACTOR * ratio)
            if row["basis"] == "raw":
                close(row["value_canonical_I_release"], float(leading[N - 5]["lambda_unit_I"]))
        row["interpretation"] = "finite_N_matrix_element_estimate; primary_identity_not_changed"
        views.append(row)

n12 = ROOT / "analysis/n12_deeper_20261012/source/results/full_post"
for name in ["ope_raw.csv", "ope_projected_scalar_raw_spin2.csv", "ope_projected_all.csv"]:
    path = n12 / name
    for source in read(path):
        row = dict(source, N=12, input_path=str(path), input_sha256=INPUTS[str(path)])
        value = float(row["finite_N_estimate"])
        stress = row["channel"] == "phi_phi_stress"
        row.update(value_source_convention=value, value_canonical_I_release=value * (2 if stress else 1),
                   conversion_multiplier=2 if stress else 1,
                   normalization_id="SO5_fixed_component_canonical_I_v1" if stress else "unchanged_source_channel_convention",
                   interpretation="finite_N_matrix_element_estimate; primary_identity_not_changed")
        if stress:
            close(float(row["factor"]), OLD_FACTOR)
            ratio = abs(float(row["signed_amplitude_arbitrary_state_phase"])) / float(row["phi_normalization"])
            close(row["value_canonical_I_release"], NEW_FACTOR * ratio)
            close(row["value_canonical_I_release"], float(leading[-1]["lambda_unit_I"]))
        views.append(row)

archive = ROOT / ".agent-worktrees/ope-extrapolation-20260925/review/ope_extrapolation_20260925/input_points.csv"
for source in read(archive):
    if int(source["N"]) in (10, 11):
        value = float(source["value"])
        stress = source["channel"] == "phi_phi_stress"
        row = dict(source, input_path=str(archive), input_sha256=INPUTS[str(archive)],
                   value_source_convention=value, value_canonical_I_release=value * (2 if stress else 1),
                   conversion_multiplier=2 if stress else 1,
                   normalization_id="SO5_fixed_component_canonical_I_v1" if stress else "unchanged_source_channel_convention",
                   interpretation="historical_same_model_point; not_new_ED_or_OPE")
        if stress:
            close(row["value_canonical_I_release"], float(leading[int(source["N"]) - 5]["lambda_unit_I"]))
        views.append(row)

# N12 tower: conversion applies to the common spin-2 extraction estimator.
# Higher rows remain unidentified raw states, not newly certified primaries.
tower_path = ROOT / "analysis/n12_deeper_20261012/tables/OPE_towers.csv"
towers = read(tower_path)
spin2_count = 0
for row in towers:
    value = float(row["finite_N_magnitude"])
    spin2 = int(row["L"]) == 2 and abs(float(row["C2"])) < 1e-8
    row.update(value_source_convention=value, value_canonical_I_release=value * (2 if spin2 else 1),
               conversion_multiplier=2 if spin2 else 1,
               normalization_id="SO5_fixed_component_canonical_I_v1" if spin2 else "unchanged_source_channel_convention",
               coefficient_status="raw_spin2_estimator_identity_unresolved" if spin2 else row["identity_status"])
    if spin2:
        spin2_count += 1
        close(float(row["factor"]), OLD_FACTOR)
        ratio = abs(float(row["signed_amplitude_stored_gauge"])) / float(row["normalization"])
        close(row["value_canonical_I_release"], NEW_FACTOR * ratio)
assert spin2_count == 8

fits = []
for end in (11, 12):
    for start in (5, 6, 7, 8):
        points = [r for r in leading if start <= int(r["N"]) <= end]
        ns = np.array([int(r["N"]) for r in points], dtype=float)
        y = np.array([float(r["lambda_unit_I"]) for r in points])
        for model in ("linear_1N", "quadratic_1N", "linear_1sqrtN"):
            z = 1 / np.sqrt(ns) if model == "linear_1sqrtN" else 1 / ns
            A = np.column_stack([np.ones(len(ns)), z] + ([z * z] if model == "quadratic_1N" else []))
            if len(ns) <= A.shape[1]:
                continue
            beta = np.linalg.lstsq(A, y, rcond=None)[0]
            old_beta = np.linalg.lstsq(A, y / 2, rcond=None)[0]
            close(beta[0], 2 * old_beta[0])
            residual = A @ beta - y
            fits.append(dict(N_start=start, N_end=end, model=model, points=len(ns),
                             residual_dof=len(ns) - A.shape[1], lambda_unit_I_infinity=beta[0],
                             lambda_unit_I_squared_infinity=beta[0] ** 2,
                             slope=beta[1], quadratic_term=beta[2] if len(beta) == 3 else "",
                             rmse=float(np.sqrt(np.mean(residual ** 2))), condition_number=float(np.linalg.cond(A)),
                             source_f_H_infinity=old_beta[0], normalization_id="SO5_fixed_component_canonical_I_v1",
                             status="model_and_window_sensitivity_not_statistical_confidence"))

# The CT inferred via Ward identity must be invariant under a consistent convention change.
delta, f = .584, .121
close((3 * delta / (4 * f)) ** 2, (3 * delta / (2 * (2 * f))) ** 2)
for path, expected in INPUTS.items():
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest() == expected

write("stress_N5_N12_canonical_I.csv", leading)
write("OPE_existing_channels_canonical_I.csv", views)
write("N12_OPE_towers_canonical_I.csv", towers)
write("stress_infinity_fits_canonical_I.csv", fits)
write("input_manifest.csv", [dict(path=p, sha256=h) for p, h in INPUTS.items()])
summary = dict(status="passed_independent_angular_normalization_and_source_replay", release_date="2026-10-13 Asia/Shanghai",
               normalization_id="SO5_fixed_component_canonical_I_v1", source_factor=OLD_FACTOR, adopted_factor=NEW_FACTOR,
               multiplier=2, squared_multiplier=4, leading_rows=len(leading), existing_channel_rows=len(views),
               tower_rows=len(towers), spin2_tower_rows=spin2_count, fit_rows=len(fits),
               N12_lambda_unit_I=float(leading[-1]["lambda_unit_I"]),
               bootstrap_normalization_used=False, original_inputs_unchanged=True,
               spectral_values_and_state_identity_changed=False,
               scope="N5-9 fresh, N10-11 archived same model points, N12 Job3285; canonical-I own convention")
(BASE / "verification.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2), encoding="utf-8")
print(json.dumps(summary, ensure_ascii=False, indent=2))
