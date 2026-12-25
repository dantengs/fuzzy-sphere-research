#!/usr/bin/env python3
"""Independent SHA/phase/2x2 replay of the N11 integer singlet core."""

import csv
import hashlib
import json
import math
import os
from pathlib import Path

GSTAR = 0.9753477137817606
INPUT_L0 = "137ccad101e3e483dec8ee1f509b879e3699e3575d61364e49df887910cdeed1"
INPUT_L2 = "f8f9506b7a5cb7ba5311e3de2412ea68b8254b8e5db328f87c78efd6f3f98294"
INPUT_SEG = "1c502da9c71827746a4a3783976461554b0010bfabdd373b5dc812e5cecd8cb5"


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as stream:
        for part in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(part)
    return h.hexdigest()


def rows(path):
    with open(path, newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def main(core_root, output_root):
    core_root, output_root = map(Path, (core_root, output_root))
    if output_root.exists():
        raise RuntimeError("independent audit root exists")
    manifest = [line.split(None, 1) for line in
                (core_root / "SHA256SUMS").read_text().splitlines()]
    if len(manifest) != 2:
        raise RuntimeError("core manifest incomplete")
    for digest, name in manifest:
        if sha(core_root / name) != digest:
            raise RuntimeError(f"core SHA mismatch: {name}")
    raw = rows(core_root / "core_raw_candidate_responses.csv")
    cal_rows = rows(core_root / "core_singlet_calibration.csv")
    if len(raw) != 2 or len(cal_rows) != 1:
        raise RuntimeError("wrong core row count")
    cal = cal_rows[0]
    if [r["candidate"] for r in raw] != ["density_squared", "symplectic_pair_squared"]:
        raise RuntimeError("wrong candidate order")
    if int(cal["N"]) != 11 or abs(float(cal["g"]) - GSTAR) > 1e-14:
        raise RuntimeError("wrong N11 coupling")
    if cal["status"] != "finite_N11_singlet_core_tensor_pending_not_CFT_OPE":
        raise RuntimeError("core status not accepted")
    for core_key, raw_key, expected in (
        ("integer_L0_payload_sha", "integer_L0_sha", INPUT_L0),
        ("integer_L2_payload_sha", "integer_L2_sha", INPUT_L2),
        ("segment_payload_sha", "segment_sha", INPUT_SEG),
    ):
        if cal[core_key] != expected or any(row[raw_key] != expected for row in raw):
            raise RuntimeError(f"source provenance mismatch {core_key}")
    if [int(cal[key]) for key in ("vacuum_index", "S_index", "phi_index",
                                   "stress_index")] != [1, 5, 2, 2]:
        raise RuntimeError("state index identity mismatch")
    for key, expected in (("vacuum_parity", 1), ("S_parity", 1),
                          ("phi_parity", -1), ("stress_parity", 1)):
        if abs(float(cal[key]) - expected) > 1e-6:
            raise RuntimeError(f"parity gate failed {key}")
    if max(float(cal["max_target_H_residual"]),
           float(cal["max_target_C2_residual"])) > 1e-6:
        raise RuntimeError("state residual gate failed")

    raw_stress = [float(r["stress_raw"]) for r in raw]
    raw_s = [float(r["S_raw"]) for r in raw]
    p_stress = math.copysign(1.0, raw_stress[0])
    p_s = math.copysign(1.0, raw_s[0])
    a, b = [p_stress * x for x in raw_stress]
    c, d = [p_s * x for x in raw_s]
    determinant = a * d - b * c
    if abs(determinant) <= 1e-14:
        raise RuntimeError("singlet response singular")
    beta = (-b / determinant, a / determinant)
    action_norms = [float(r["action_norm"]) for r in raw]
    scaled = ([a / action_norms[0], b / action_norms[1]],
              [c / action_norms[0], d / action_norms[1]])
    unit_rows = [[x / math.hypot(*row) for x in row] for row in scaled]
    trace = sum(x * x for row in unit_rows for x in row)
    det = unit_rows[0][0] * unit_rows[1][1] - unit_rows[0][1] * unit_rows[1][0]
    discr = math.sqrt(max(trace * trace - 4 * det * det, 0.0))
    condition = math.sqrt((trace + discr) / (trace - discr))
    null = abs(a * beta[0] + b * beta[1]) / max(math.hypot(a, b) *
                                                math.hypot(*beta), 1e-30)
    aligned_zs = c * beta[0] + d * beta[1]
    raw_zs = raw_s[0] * beta[0] + raw_s[1] * beta[1]
    vacuum = sum(beta[i] * float(raw[i]["vacuum_expectation"]) for i in range(2))
    centered_s = sum(beta[i] * float(raw[i]["S_diagonal"]) for i in range(2)) - vacuum
    vvs = float(cal["phi_to_S_Gamma2"])
    zphi = float(cal["vacuum_to_phi_Gamma2"])
    if not (zphi > 0 and vvs > 0 and condition < 1e5 and null < 1e-8 and
            abs(aligned_zs - 1) < 1e-8 and abs(abs(raw_zs) - 1) < 1e-8):
        raise RuntimeError("N11 core normalization gate failed")
    errors = {
        "beta_rho": abs(beta[0] - float(cal["beta_rho"])),
        "beta_pair": abs(beta[1] - float(cal["beta_pair"])),
        "normalized_condition": abs(condition - float(cal["normalized_condition"])),
        "stress_null": abs(null - float(cal["stress_null_relative_residual"])),
        "Z_S_raw": abs(raw_zs - float(cal["Z_S_raw"])),
        "Z_S_aligned": abs(aligned_zs - float(cal["Z_S_aligned"])),
        "vacuum_expectation": abs(vacuum - float(cal["vacuum_expectation_Os"])),
        "centered_S": abs(centered_s - float(cal["S_diagonal_centered"])),
        "signed_SSS_raw": abs(centered_s / raw_zs - float(cal["signed_SSS_raw"])),
        "signed_SSS_aligned": abs(centered_s / aligned_zs - float(cal["signed_SSS_aligned"])),
        "signed_phi_phi_S": abs(vvs / zphi - float(cal["signed_phi_phi_S_raw"])),
    }
    if max(errors.values()) > 1e-8:
        raise RuntimeError(f"independent core replay failed: {errors}")
    data = {
        "status": "validated_N11_integer_singlet_core_finite_N_proxy_tensor_pending",
        "N": 11, "g": GSTAR, "radius_squared": 11,
        "beta": beta, "normalized_condition": condition,
        "stress_null_relative_residual": null,
        "raw_Z_S": raw_zs, "aligned_Z_S": aligned_zs,
        "signed_phi_phi_S_raw": vvs / zphi,
        "signed_phi_phi_S_aligned": -(vvs / zphi),
        "vacuum_expectation_Os": vacuum,
        "centered_Os_S": centered_s,
        "signed_SSS_raw_Gamma2_anchored": centered_s / raw_zs,
        "signed_SSS_response_aligned": centered_s / aligned_zs,
        "max_independent_replay_absolute_error": max(errors.values()),
        "replay_errors": errors,
        "N11_half_TF_dependency": "pending verified half L0 eigencheckpoint",
        "interpretation": "Finite-N matrix-free local singlet response; no N11 K-primary or continuum OPE certification.",
        "input_sha256": {name: sha(core_root / name) for _, name in manifest},
    }
    output_root.mkdir(parents=True)
    output = output_root / "n11_singlet_core_independent_audit.json"
    temp = output_root / f".pending-{os.getpid()}.json"
    try:
        temp.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n",
                        encoding="utf-8")
        os.replace(temp, output)
    finally:
        temp.unlink(missing_ok=True)
    digest = sha(output)
    (output_root / "SHA256SUMS").write_text(
        f"{digest}  n11_singlet_core_independent_audit.json\n", encoding="utf-8")
    print(json.dumps({"status": data["status"], "beta": beta,
                      "signed_SSS_raw": data["signed_SSS_raw_Gamma2_anchored"],
                      "max_replay_error": max(errors.values()),
                      "sha256": digest}, indent=2))


if __name__ == "__main__":
    import sys
    if len(sys.argv) != 3:
        raise SystemExit("usage: verify_n11_singlet_core.py CORE_ROOT NEW_OUTPUT_ROOT")
    main(*sys.argv[1:])
