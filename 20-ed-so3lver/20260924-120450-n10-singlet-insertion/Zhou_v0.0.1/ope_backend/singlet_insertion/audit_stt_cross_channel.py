#!/usr/bin/env python3
"""Independent same-phase finite-N STT comparison of O_S and Q_T insertions."""

import csv
import hashlib
import json
import os
from pathlib import Path

SINGLET_SHA = "7d6450eabdc8382f2f89e6197849d97dc69633ebb5ddf32d1e4ae95bd56da962"
TENSOR_SHA = "ba87e317d8f5eadc7d70358ab7f6fb50babda74629c03edf1957150a3e3f06b5"
RAW_RESPONSE_SHA = "8b43c8b8ad4294cde926cbc7c8ac8edf38a6255d53ca454147c351071914e85a"
INTEGER_L0_SHA = "09b96524a33ca7d8dc97e833995d41289ef4cb2732981a23dfc5bd44d452a023"
HALF_L0_SHA = "1f861c590b26cb9ec8251bef546fde5a372375f284c29e3f5ea6d7fd43f88c65"


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def one_csv(path):
    with open(path, newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 1:
        raise RuntimeError(f"expected one row in {path}")
    return rows[0]


def main(singlet_path, raw_path, tensor_path, historical_path, outroot):
    singlet_path, raw_path, tensor_path, historical_path, outroot = map(
        Path, (singlet_path, raw_path, tensor_path, historical_path, outroot))
    for path, expected in ((singlet_path, SINGLET_SHA), (raw_path, RAW_RESPONSE_SHA),
                           (tensor_path, TENSOR_SHA)):
        if sha(path) != expected:
            raise RuntimeError(f"input SHA mismatch {path}")
    if outroot.exists():
        raise RuntimeError("audit output root already exists")
    singlet = json.loads(singlet_path.read_text(encoding="utf-8"))
    raw = one_csv(raw_path)
    tensor = one_csv(tensor_path)
    if singlet["status"] != "corrected_finite_N_Zhou_proxy_continuum_not_certified":
        raise RuntimeError("wrong singlet status")
    if int(tensor["N"]) != 10 or float(tensor["g"]) != 0.9437 or float(tensor["radius_squared"]) != 10:
        raise RuntimeError("tensor model/radius mismatch")
    if singlet["N"] != 10 or singlet["g"] != 0.9437 or singlet["observable_radius_squared"] != 10:
        raise RuntimeError("singlet model/radius mismatch")
    if tensor["integer_state_sha"] != INTEGER_L0_SHA or tensor["half_state_sha"] != HALF_L0_SHA:
        raise RuntimeError("tensor leg checkpoint mismatch")
    if abs(float(tensor["phi_S_raw_anchor"]) - float(raw["VVS_signed"])) > 1e-12:
        raise RuntimeError("Γ² VVS phase anchor mismatch")
    if float(raw["VVS_signed"]) <= 0 or singlet["raw_S_overlap_Zs"] >= 0:
        raise RuntimeError("raw S phase convention mismatch")
    if float(tensor["Z_TF"]) <= 0 or float(tensor["Z_TG"]) <= 0:
        raise RuntimeError("tensor vacuum-overlap gauge not positive")
    if max(float(tensor[key]) for key in ("FG_norm_tie", "forward_backward_error",
                                             "TTT_trace_spread", "STT_cross_FG_spread")) > 1e-8:
        raise RuntimeError("tensor F/G or conjugacy gate failed")
    if abs(float(tensor["Z_TG_raw"]) + float(tensor["Z_TG"])) > 1e-12:
        raise RuntimeError("T_G raw-to-positive phase tie not recorded")
    if abs(float(tensor["STT_cross_F_Sraw"]) - float(tensor["STT_cross_F_Saligned"])) > 1e-12:
        raise RuntimeError("Sraw/Saligned differ despite positive Γ² VVS pivot")

    os_raw_tf = float(singlet["corrected_finite_N_STT_TF_proxy_raw_gamma2_anchored_S_convention"])
    os_raw_tg = float(singlet["corrected_finite_N_STT_TG_proxy_raw_gamma2_anchored_S_convention"])
    qt_f = float(tensor["STT_cross_F_Sraw"])
    qt_g = float(tensor["STT_cross_G_Sraw"])
    if abs(os_raw_tf - os_raw_tg) > 1e-8 or abs(qt_f - qt_g) > 1e-8:
        raise RuntimeError("F/G component gate failed")
    os_mean = (os_raw_tf + os_raw_tg) / 2
    qt_mean = (qt_f + qt_g) / 2
    symmetric_relative = 2 * abs(os_mean - qt_mean) / (abs(os_mean) + abs(qt_mean))
    with open(historical_path, newline="", encoding="utf-8") as stream:
        old = [r for r in csv.DictReader(stream)
               if r["observable_id"] == "lambda_STT" and
               r["estimator_id"] == "OT_cross_permutation"]
    if len(old) != 1 or abs(float(old[0]["value"]) - qt_mean) > 1e-10:
        raise RuntimeError("new Zhou Q_T cross does not replay historical direct value")
    data = {
        "status": "finite_N_STT_same_convention_comparison_continuum_not_certified",
        "N": 10, "g": 0.9437, "radius_squared": 10,
        "same_integer_L0_payload_sha256": INTEGER_L0_SHA,
        "same_half_L0_payload_sha256": HALF_L0_SHA,
        "same_S_phase_rule": "Both routes use the saved S state with Γ² vacuum-to-phi and phi-to-S amplitudes positive; compare Sraw columns directly.",
        "gamma2_phi_to_S_singlet": float(raw["VVS_signed"]),
        "gamma2_phi_to_S_tensor": float(tensor["phi_S_raw_anchor"]),
        "singlet_Os_Z_S_raw": singlet["raw_S_overlap_Zs"],
        "singlet_Os_signed_STT_TF_raw": os_raw_tf,
        "singlet_Os_signed_STT_TG_raw": os_raw_tg,
        "tensor_QT_signed_STT_F_raw": qt_f,
        "tensor_QT_signed_STT_G_raw": qt_g,
        "tensor_FG_vacuum_overlap_tie": float(tensor["FG_norm_tie"]),
        "tensor_forward_backward_error": float(tensor["forward_backward_error"]),
        "tensor_FG_STT_spread": float(tensor["STT_cross_FG_spread"]),
        "historical_QT_cross": float(old[0]["value"]),
        "symmetric_relative_gap": symmetric_relative,
        "symmetric_relative_gap_percent": symmetric_relative * 100,
        "finite_N_gap_interpretation": "Observed after both N10 values were known; no finite-N gap acceptance threshold was preregistered.",
        "formal_continuum_15pct_gate": "NOT_TESTED_NO_MULTIPLE_N_EXTRAPOLATION",
        "supersedes_exploratory_receipt": "n10_stt_cross_audit used a post-hoc 2% diagnostic threshold and must not be treated as a preregistered PASS gate.",
        "interpretation": (
            "The two independent local insertion routes have an observed "
            "1.8008715% symmetric gap at N=10 after their signed S, radius "
            "and tensor F/G conventions are matched. The gap was inspected "
            "before any threshold was chosen, so no finite-N pass is claimed. "
            "The formal 15% continuum extrapolation gate has not been tested; "
            "neither result is a certified CFT OPE coefficient."
        ),
        "input_sha256": {str(p): sha(p) for p in
                         (singlet_path, raw_path, tensor_path, historical_path)},
    }
    outroot.mkdir(parents=True)
    output = outroot / "n10_stt_cross_channel_audit.json"
    temporary = outroot / f".pending-{os.getpid()}.json"
    try:
        temporary.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n",
                             encoding="utf-8")
        os.replace(temporary, output)
    finally:
        temporary.unlink(missing_ok=True)
    output_sha = sha(output)
    (outroot / "SHA256SUMS").write_text(
        f"{output_sha}  n10_stt_cross_channel_audit.json\n", encoding="utf-8")
    print(json.dumps({"status": data["status"], "O_S_STT_raw": os_mean,
                      "Q_T_STT_raw": qt_mean,
                      "symmetric_relative_gap_percent": symmetric_relative * 100,
                      "sha256": output_sha}, indent=2))


if __name__ == "__main__":
    import sys
    if len(sys.argv) != 6:
        raise SystemExit("usage: audit_stt_cross_channel.py singlet.json singlet_response.csv tensor.csv historical_proxy.csv NEW_OUTPUT_ROOT")
    main(*sys.argv[1:])
