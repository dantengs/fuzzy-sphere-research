#!/usr/bin/env python3
"""Independent raw-only reassessment after the rank-two red_q defect audit."""

import csv
import hashlib
import json
import math
import os
from pathlib import Path

OLD_SSS = 4.950466272919158
OLD_STT = 1.8844512213315738
OLD_PROXY = (-0.8506014983432985, 5.010881175481741)


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def rows(path):
    with open(path, newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def isolated(raw):
    stress = [float(r["stress_raw"]) for r in raw]
    s = [float(r["singlet_raw"]) for r in raw]
    ps = math.copysign(1.0, stress[0])
    pS = math.copysign(1.0, s[0])
    a, b = [ps * x for x in stress]
    c, d = [pS * x for x in s]
    det = a * d - b * c
    if abs(det) <= 1e-14:
        raise RuntimeError("singlet response is singular")
    beta = (-b / det, a / det)
    stress_null = abs(a * beta[0] + b * beta[1]) / max(
        math.hypot(a, b) * math.hypot(*beta), 1e-30)
    unit = c * beta[0] + d * beta[1]
    vacuum = sum(beta[i] * float(raw[i]["vacuum_expectation"]) for i in range(2))
    sss = sum(beta[i] * float(raw[i]["S_diagonal"]) for i in range(2)) - vacuum
    tf = sum(beta[i] * float(raw[i]["T_F_diagonal"]) for i in range(2)) - vacuum
    tg = sum(beta[i] * float(raw[i]["T_G_diagonal"]) for i in range(2)) - vacuum
    return beta, stress_null, unit, vacuum, sss, tf, tg


def main(raw_path, response_path, gate_path, historical_path, proxy_path, outroot):
    raw_path, response_path, gate_path, historical_path, proxy_path, outroot = map(
        Path, (raw_path, response_path, gate_path, historical_path, proxy_path, outroot))
    if outroot.exists():
        raise RuntimeError("corrected result root already exists")
    raw, response, gate, historical = (rows(p) for p in
                                       (raw_path, response_path, gate_path, historical_path))
    proxies = rows(proxy_path)
    cross_hits = [r for r in proxies if r["observable_id"] == "lambda_STT"
                  and r["estimator_id"] == "OT_cross_permutation"]
    if len(cross_hits) != 1:
        raise RuntimeError("historical Q_T cross diagnostic missing or duplicated")
    historical_cross = float(cross_hits[0]["value"])
    if len(raw) != 2 or len(response) != 1 or len(historical) != 2:
        raise RuntimeError("unexpected response row count")
    if {r["candidate"] for r in raw} != {"density_squared", "symplectic_pair_squared"}:
        raise RuntimeError("candidate identity mismatch")
    raw.sort(key=lambda r: (r["candidate"] != "density_squared", r["candidate"]))
    historical.sort(key=lambda r: (r["candidate"] != "density_squared", r["candidate"]))
    for i in range(2):
        historical_s = float(historical[i]["singlet_amp"].split()[0])
        if abs(float(raw[i]["singlet_raw"]) - historical_s) > 1e-10:
            raise RuntimeError("scalar S response no longer matches historical source")
        proxy = ((float(raw[i]["S_diagonal"]) -
                  float(raw[i]["vacuum_expectation"])) /
                 float(raw[i]["singlet_raw"]))
        if abs(proxy - OLD_PROXY[i]) > 1e-8:
            raise RuntimeError("candidate scalar diagonal proxy mismatch")

    safe = [r for r in gate if r["part"].endswith("_full_redq0")]
    old_default = [r for r in gate if r["part"].endswith("_full_default_redq1")]
    if len(safe) != 6 or len(old_default) != 6:
        raise RuntimeError("N4/N6 full rank-two oracle incomplete")
    max_safe_error = max(abs(float(r["difference"])) for r in safe)
    max_default_error = max(abs(float(r["difference"])) for r in old_default)
    if max_safe_error > 1e-10 or max_default_error < 1e-6:
        raise RuntimeError("rank-two red_q provenance gate failed")
    pair_ids = {(r["N"], r["stress_energy"], r["part"].split("_full")[0]) for r in safe}
    if len(pair_ids) != 6 or {r["N"] for r in safe} != {"4", "6"}:
        raise RuntimeError("rank-two low-N coverage gate failed")

    beta, null, unit, vacuum, sss, tf, tg = isolated(raw)
    raw_s_response = [float(r["singlet_raw"]) for r in raw]
    raw_zs = sum(beta[i] * raw_s_response[i] for i in range(2))
    response_s_phase = math.copysign(1.0, raw_s_response[0])
    aligned_s_response = [response_s_phase * x for x in raw_s_response]
    vvs_raw = (float(response[0]["VVS_signed"]) /
               float(response[0]["vacuum_to_phi"]))
    old_calc = response[0]
    action_norms = [float(r["action_norm"]) for r in raw]
    stress_aligned = [math.copysign(1.0, float(raw[0]["stress_raw"])) *
                      float(r["stress_raw"]) for r in raw]
    scaled_rows = ([stress_aligned[i] / action_norms[i] for i in range(2)],
                   [aligned_s_response[i] / action_norms[i] for i in range(2)])
    normalized = [[value / math.hypot(*line) for value in line]
                  for line in scaled_rows]
    trace_ata = sum(x * x for line in normalized for x in line)
    determinant = normalized[0][0] * normalized[1][1] - normalized[0][1] * normalized[1][0]
    discr = math.sqrt(max(trace_ata * trace_ata - 4 * determinant * determinant, 0.0))
    condition = math.sqrt((trace_ata + discr) / (trace_ata - discr))
    max_replay_error = max(
        abs(condition - float(old_calc["normalized_condition"])),
        abs(beta[0] - float(old_calc["beta_rho"])),
        abs(beta[1] - float(old_calc["beta_pair"])),
        abs(sss - float(old_calc["SSS_centered"])),
        abs(tf - float(old_calc["STT_TF_centered"])),
        abs(tg - float(old_calc["STT_TG_centered"])),
    )
    if not (condition < 1e5 and null < 1e-8 and abs(unit - 1) < 1e-8
            and abs(raw_zs + 1) < 1e-8 and abs(tf - tg) < 1e-8
            and float(old_calc["candidate_rescaling_replay_error"]) < 1e-8
            and max_replay_error < 1e-8):
        raise RuntimeError("corrected finite-N response gate failed")
    source_hashes = {str(p): sha(p) for p in (raw_path, response_path, gate_path,
                                               historical_path, proxy_path)}
    data = {
        "status": "corrected_finite_N_Zhou_proxy_continuum_not_certified",
        "N": 10, "g": 0.9437,
        "observable_radius_squared": 10,
        "operator_candidates": [r["candidate"] for r in raw],
        "response_raw_stress": [float(r["stress_raw"]) for r in raw],
        "response_raw_S": [float(r["singlet_raw"]) for r in raw],
        "response_S_phase_to_positive_first_candidate": response_s_phase,
        "response_aligned_S": aligned_s_response,
        "raw_S_overlap_Zs": raw_zs,
        "aligned_S_overlap_Zs": unit,
        "state_phase_pivot": "phi00 is aligned by positive vacuum-to-phi Γ² density; S is aligned by positive phi-to-S Γ² density. The 2x2 response calibration then independently aligns the common S-response row to a positive first candidate without changing the saved S state.",
        "signed_phi_phi_S_raw_gamma2_anchored_state": vvs_raw,
        "signed_phi_phi_S_phase_aligned_S_state": response_s_phase * vvs_raw,
        "action_norms": [float(r["action_norm"]) for r in raw],
        "beta": list(beta),
        "normalized_condition": condition,
        "stress_null_relative_residual": null,
        "unit_S_overlap": unit,
        "vacuum_expectation_Os": vacuum,
        "candidate_vacuum_expectations": [float(r["vacuum_expectation"]) for r in raw],
        "candidate_S_diagonals": [float(r["S_diagonal"]) for r in raw],
        "candidate_TF_diagonals": [float(r["T_F_diagonal"]) for r in raw],
        "candidate_TG_diagonals": [float(r["T_G_diagonal"]) for r in raw],
        "vacuum_subtracted_Os_diagonal_S": sss,
        "vacuum_subtracted_Os_diagonal_TF": tf,
        "vacuum_subtracted_Os_diagonal_TG": tg,
        "corrected_finite_N_SSS_proxy_response_aligned_convention": sss / unit,
        "corrected_finite_N_STT_TF_proxy_response_aligned_convention": tf / unit,
        "corrected_finite_N_STT_TG_proxy_response_aligned_convention": tg / unit,
        "corrected_finite_N_SSS_proxy_raw_gamma2_anchored_S_convention": sss / raw_zs,
        "corrected_finite_N_STT_TF_proxy_raw_gamma2_anchored_S_convention": tf / raw_zs,
        "corrected_finite_N_STT_TG_proxy_raw_gamma2_anchored_S_convention": tg / raw_zs,
        "STT_FG_split": abs(tf - tg),
        "historical_default_redq1_beta": [float(r["beta"]) for r in historical],
        "historical_default_redq1_SSS": OLD_SSS,
        "historical_default_redq1_STT": OLD_STT,
        "historical_QT_cross_nominal_value": historical_cross,
        "historical_QT_cross_vs_corrected_raw_signed_STT_relative_gap": abs(
            tf / raw_zs - historical_cross) / max(abs(historical_cross), 1e-30),
        "QT_cross_same_convention_gate": "PENDING_INDEPENDENT_ZHOU_QT_ACTION_AND_PHASE_VERIFICATION",
        "N4_N6_full_redq0_max_absolute_error": max_safe_error,
        "N4_N6_legacy_default_redq1_max_absolute_error": max_default_error,
        "independent_python_replay_max_absolute_error": max_replay_error,
        "source_file_sha256": source_hashes,
        "interpretation": (
            "Finite-N diagnostic of a stress-null insertion. Centered diagonals are listed separately from signed three-point ratios. The actual signed overlap with the Γ²-anchored S state is raw_S_overlap_Zs=-1; dividing by it flips SSS/STT relative to the positive-response-row convention. Flipping S to the response-aligned state also flips the signed phi-phi-S anchor. "
            "The historical N10 B20 use of default red_q=1 violates the pinned "
            "Operator contract, while red_q=0 agrees with the Zhou reduced "
            "action at N4/N6. Historical continuum and STT cross-channel "
            "checks remain unresolved; these values are not CFT OPE coefficients."
        ),
    }
    outroot.mkdir(parents=True)
    output = outroot / "corrected_finiteN_singlet_proxy.json"
    temp = outroot / f".pending-{os.getpid()}.json"
    try:
        temp.write_text(json.dumps(data, ensure_ascii=False, sort_keys=True,
                                   indent=2) + "\n", encoding="utf-8")
        os.replace(temp, output)
    finally:
        temp.unlink(missing_ok=True)
    digest = sha(output)
    manifest = outroot / "SHA256SUMS"
    manifest.write_text(digest + "  corrected_finiteN_singlet_proxy.json\n", encoding="utf-8")
    print(json.dumps({"status": data["status"], "centered_Os_S": sss,
                      "centered_Os_TF": tf, "centered_Os_TG": tg,
                      "Zs_raw": raw_zs, "Zs_response_aligned": unit,
                      "signed_SSS_raw": sss / raw_zs,
                      "signed_STT_raw": tf / raw_zs,
                      "signed_SSS_response_aligned": sss / unit,
                      "signed_STT_response_aligned": tf / unit,
                      "beta": beta,
                      "N4_N6_redq0_max_error": max_safe_error,
                      "N4_N6_default_redq1_max_error": max_default_error,
                      "historical_QT_cross_nominal": historical_cross,
                      "QT_cross_relative_gap_nominal": data["historical_QT_cross_vs_corrected_raw_signed_STT_relative_gap"],
                      "QT_cross_gate": data["QT_cross_same_convention_gate"],
                      "sha256": digest}, indent=2))


if __name__ == "__main__":
    import sys
    if len(sys.argv) != 7:
        raise SystemExit("usage: reassess_corrected_singlet.py raw.csv response.csv rank2_gate.csv historical_singlet.csv historical_proxy.csv new_output_root")
    main(*sys.argv[1:])
