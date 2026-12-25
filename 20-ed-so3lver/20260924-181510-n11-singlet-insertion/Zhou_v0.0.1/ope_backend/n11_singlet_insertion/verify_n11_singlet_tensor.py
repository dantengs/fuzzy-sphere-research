#!/usr/bin/env python3
"""Independent SHA/phase/F-G replay for the N11 STT diagonal continuation."""

import csv
import hashlib
import json
import math
import os
from pathlib import Path

GSTAR = 0.9753477137817606
INTEGER_L0_SHA = "137ccad101e3e483dec8ee1f509b879e3699e3575d61364e49df887910cdeed1"
HALF_SEG_SHA = "35ad002388c5affa7dbeff436a355f9d81dbe1393c4220a00253976684045d14"
HALF_L0_SHA = "daa8f4059ea21f1a002666523a331c210ad4184db11f14e33eb8c41ab6a807d6"
PARITY_SHA = "11e3c3b29843a64209ae8a89001b90938ae1d4b374154e26e8601d3b5195b546"


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as stream:
        for part in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(part)
    return h.hexdigest()


def rows(path):
    with open(path, newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def verify_manifest(root, expected_names):
    entries = [line.split(None, 1) for line in
               (root / "SHA256SUMS").read_text().splitlines()]
    if {name.strip() for _, name in entries} != set(expected_names):
        raise RuntimeError(f"manifest file set mismatch: {root}")
    for digest, name in entries:
        if sha(root / name.strip()) != digest:
            raise RuntimeError(f"manifest SHA mismatch: {root / name.strip()}")


def main(core_root, tensor_root, output_root):
    core_root, tensor_root, output_root = map(Path, (core_root, tensor_root,
                                                    output_root))
    if output_root.exists():
        raise RuntimeError("independent tensor audit root already exists")
    verify_manifest(core_root, ("core_raw_candidate_responses.csv",
                                "core_singlet_calibration.csv"))
    verify_manifest(tensor_root, ("tensor_raw_candidate_diagonals.csv",
                                  "tensor_STT_calibration.csv"))
    core = rows(core_root / "core_singlet_calibration.csv")
    core_raw = rows(core_root / "core_raw_candidate_responses.csv")
    tensor = rows(tensor_root / "tensor_STT_calibration.csv")
    tensor_raw = rows(tensor_root / "tensor_raw_candidate_diagonals.csv")
    if len(core) != 1 or len(tensor) != 1 or len(core_raw) != 2 or len(tensor_raw) != 2:
        raise RuntimeError("row count mismatch")
    core, tensor = core[0], tensor[0]
    if core["status"] != "finite_N11_singlet_core_tensor_pending_not_CFT_OPE":
        raise RuntimeError("core status mismatch")
    if tensor["status"] != "finite_N11_STT_FG_diagonal_consistent_not_CFT_OPE":
        raise RuntimeError("tensor status mismatch")
    for row in (core, tensor):
        if int(row["N"]) != 11 or abs(float(row["g"]) - GSTAR) > 1e-14:
            raise RuntimeError("N11 tuned point mismatch")
    if [r["candidate"] for r in tensor_raw] != ["density_squared", "symplectic_pair_squared"]:
        raise RuntimeError("candidate order mismatch")
    for row in tensor_raw:
        if (row["integer_L0_sha"] != INTEGER_L0_SHA or
            row["half_L0_sha"] != HALF_L0_SHA or
            row["half_segment_sha"] != HALF_SEG_SHA or
            row["half_role_parity_sha"] != PARITY_SHA):
            raise RuntimeError("tensor input source identity mismatch")
        if (abs(float(row["T_F_C2"]) - 5) > 1e-4 or
            abs(float(row["T_G_C2"]) - 5) > 1e-4 or
            abs(float(row["T_F_raw_segment_exchange"]) + 1) > 1e-6 or
            abs(float(row["T_F_four_flavor_X"]) - 1) > 1e-6 or
            abs(float(row["T_G_raw_segment_exchange"]) - 1) > 1e-6):
            raise RuntimeError("N11 tensor C2/raw/physical parity gate failed")
        if max(float(row["T_F_H_residual"]),float(row["T_G_H_residual"]),
               float(row["T_F_C2_residual"]),float(row["T_G_C2_residual"])) > 1e-6:
            raise RuntimeError("N11 tensor eigenstate residual gate failed")
    beta = [float(core["beta_rho"]), float(core["beta_pair"])]
    v0 = [float(row["vacuum_expectation"]) for row in core_raw]
    diag_f = [float(row["T_F_diagonal"]) for row in tensor_raw]
    diag_g = [float(row["T_G_diagonal"]) for row in tensor_raw]
    vacuum = sum(beta[i] * v0[i] for i in range(2))
    centered_f = sum(beta[i] * diag_f[i] for i in range(2)) - vacuum
    centered_g = sum(beta[i] * diag_g[i] for i in range(2)) - vacuum
    zraw = float(core["Z_S_raw"])
    zaligned = float(core["Z_S_aligned"])
    errors = {
        "beta_rho": abs(beta[0] - float(tensor["beta_rho"])),
        "beta_pair": abs(beta[1] - float(tensor["beta_pair"])),
        "vacuum": abs(vacuum - float(tensor["vacuum_expectation_Os"])),
        "TF_centered": abs(centered_f - float(tensor["T_F_diagonal_centered"])),
        "TG_centered": abs(centered_g - float(tensor["T_G_diagonal_centered"])),
        "FG_split": abs(abs(centered_f - centered_g) - float(tensor["FG_split"])),
        "TF_raw_signed": abs(centered_f / zraw - float(tensor["signed_STT_TF_raw"])),
        "TG_raw_signed": abs(centered_g / zraw - float(tensor["signed_STT_TG_raw"])),
        "TF_aligned_signed": abs(centered_f / zaligned - float(tensor["signed_STT_TF_aligned"])),
        "TG_aligned_signed": abs(centered_g / zaligned - float(tensor["signed_STT_TG_aligned"])),
    }
    if not (abs(zraw + 1) < 1e-8 and abs(zaligned - 1) < 1e-8 and
            abs(centered_f - centered_g) < 1e-7 and max(errors.values()) < 1e-8):
        raise RuntimeError(f"independent N11 tensor replay failed: {errors}")
    data = {
        "status": "validated_N11_finite_N_STT_FG_diagonal_proxy_continuum_not_certified",
        "N": 11, "g": GSTAR, "radius_squared": 11,
        "beta": beta, "vacuum_expectation_Os": vacuum,
        "T_F_diagonal_centered": centered_f,
        "T_G_diagonal_centered": centered_g,
        "STT_FG_split": abs(centered_f - centered_g),
        "Z_S_raw_Gamma2_anchored": zraw,
        "Z_S_response_aligned": zaligned,
        "signed_STT_TF_raw_Gamma2_anchored": centered_f / zraw,
        "signed_STT_TG_raw_Gamma2_anchored": centered_g / zraw,
        "signed_STT_TF_response_aligned": centered_f / zaligned,
        "signed_STT_TG_response_aligned": centered_g / zaligned,
        "signed_phi_phi_S_raw_Gamma2_anchored": float(core["signed_phi_phi_S_raw"]),
        "signed_phi_phi_S_response_aligned": -float(core["signed_phi_phi_S_raw"]),
        "T_F_raw_segment_exchange": -1,
        "T_F_four_flavor_X": 1,
        "T_G_raw_segment_exchange": 1,
        "half_role_parity_sha256": PARITY_SHA,
        "max_independent_replay_absolute_error": max(errors.values()),
        "replay_errors": errors,
        "interpretation": "Finite-N O_S tensor diagonal proxy from saved eigenstates; SO5 14 F/G components agree, but N11 K-primary and continuum OPE gates have not been performed.",
        "input_sha256": {
            "core_raw": sha(core_root / "core_raw_candidate_responses.csv"),
            "core_calibration": sha(core_root / "core_singlet_calibration.csv"),
            "tensor_raw": sha(tensor_root / "tensor_raw_candidate_diagonals.csv"),
            "tensor_calibration": sha(tensor_root / "tensor_STT_calibration.csv"),
        },
    }
    output_root.mkdir(parents=True)
    output = output_root / "n11_singlet_tensor_independent_audit.json"
    temporary = output_root / f".pending-{os.getpid()}.json"
    try:
        temporary.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n",
                             encoding="utf-8")
        os.replace(temporary, output)
    finally:
        temporary.unlink(missing_ok=True)
    digest = sha(output)
    (output_root / "SHA256SUMS").write_text(
        f"{digest}  n11_singlet_tensor_independent_audit.json\n",
        encoding="utf-8")
    print(json.dumps({"status": data["status"], "STT_raw": centered_f / zraw,
                      "STT_aligned": centered_f / zaligned,
                      "FG_split": abs(centered_f - centered_g),
                      "max_replay_error": max(errors.values()),
                      "sha256": digest}, indent=2))


if __name__ == "__main__":
    import sys
    if len(sys.argv) != 4:
        raise SystemExit("usage: verify_n11_singlet_tensor.py CORE_ROOT TENSOR_ROOT NEW_OUTPUT_ROOT")
    main(*sys.argv[1:])
