"""Audit physical identity evidence and fit sensitivity for all common levels."""
from __future__ import annotations

import csv
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

from extrapolate import HERE, IN, OUT, REP_C2, read_csv, write_csv


def linear(ns, ys, power=1.0):
    x = np.array([n ** (-power) for n in ns])
    a = np.stack([np.ones(len(ns)), x], axis=1)
    coeff = np.linalg.lstsq(a, np.asarray(ys), rcond=None)[0]
    residuals = np.asarray(ys) - a @ coeff
    return coeff, float(np.sqrt(np.mean(residuals ** 2)))


def main():
    comparisons = list(csv.DictReader((OUT / "comparison.csv").open()))
    levels = list(csv.DictReader((OUT / "channel_levels.csv").open()))
    inventory = read_csv("v4_level_inventory.csv")
    membership = read_csv("v4_trajectory_membership.csv")
    parity = read_csv("n11_integer_parity.csv")
    members_by_id = {r["level_id"]: r for r in membership}
    inventory_by_id = {r["level_id"]: r for r in inventory}
    inv10 = defaultdict(list)
    for r in inventory:
        if r["nm"] == "10" and int(r["spin"]) <= 2:
            inv10[(REP_C2[r["so5_rep"]], int(r["spin"]))].append(r)
    level_by_key = defaultdict(dict)
    for r in levels:
        level_by_key[r["key"]][int(r["n"])] = r
    out = []
    for row in comparisons:
        key = row["key"]
        c2, L = int(row["c2"]), int(row["L"])
        ld = level_by_key[key]
        track_by_n = {}
        k_by_n = {}
        parity_by_n = {}
        for n in range(6, 11):
            ids = ld[n]["source_ids"].split(";") if n <= 9 else []
            if n == 10:
                e10 = float(ld[10]["energy"])
                ids = [r["level_id"] for r in inv10[c2, L]
                       if abs(float(r["energy"]) - e10) < 1e-8]
            tracks = {members_by_id[i]["track_id"] for i in ids if i in members_by_id}
            track_by_n[n] = tracks
            k_by_n[n] = {members_by_id[i]["kk_classification"] for i in ids if i in members_by_id}
            parity_by_n[n] = {inventory_by_id[i]["parity"] for i in ids if i in inventory_by_id}
        common = set.intersection(*track_by_n.values()) if all(track_by_n.values()) else set()
        unique_track = next(iter(common)) if len(common) == 1 and all(len(v) == 1 for v in track_by_n.values()) else ""
        old_parities = set.union(*parity_by_n.values()) if all(parity_by_n.values()) else set()
        parity11 = {"+" if float(r["exchange_expectation"]) > 0 else "-"
                    for r in parity if int(r["L"]) == L and
                    round(float(r["C2"])) == c2 and
                    abs(float(r["energy"]) - float(ld[11]["energy"])) < 1e-8 and
                    float(r["exchange_residual"]) < 1e-8}
        parity11_value = next(iter(parity11)) if len(parity11) == 1 else "unmeasured"
        symmetry_match = bool(unique_track) and len(old_parities) == 1 and parity11 == old_parities
        k5 = bool(unique_track) and all(v == {"K_primary_subspace_supported"} for v in k_by_n.values())
        ns10 = list(range(6, 11))
        ns11 = list(range(6, 12))
        ds = {n: float(ld[n]["delta"]) for n in ns11}
        oldcoef, oldrmse = linear(ns10, [ds[n] for n in ns10])
        newcoef, newrmse = linear(ns11, [ds[n] for n in ns11])
        sqrtcoef, sqrtrmse = linear(ns11, [ds[n] for n in ns11], .5)
        latecoef, laterr = linear(list(range(8, 12)), [ds[n] for n in range(8, 12)])
        loo = [linear([n for n in ns11 if n != omit],
                      [ds[n] for n in ns11 if n != omit])[0][0] for omit in ns11]
        pred11 = oldcoef[0] + oldcoef[1] / 11
        pred_err = ds[11] - pred11
        model_diff = float(newcoef[0] - sqrtcoef[0])
        late_shift = float(latecoef[0] - newcoef[0])
        loo_spread = max(abs(float(v - newcoef[0])) for v in loo)
        min_gap = min(float(ld[n]["same_channel_gap_E"] or "inf") for n in ns11)
        inv_n_low = float(row["inv_n_family_envelope_Nle11_low"])
        inv_n_high = float(row["inv_n_family_envelope_Nle11_high"])
        inv_n_width = inv_n_high - inv_n_low
        sqrt_intercepts = []
        for start in (6, 7, 8):
            ns = [n for n in ns11 if n >= start]
            sqrt_intercepts.append(float(linear(ns, [ds[n] for n in ns], .5)[0][0]))
            for omitted in ns:
                nsloo = [n for n in ns if n != omitted]
                if len(nsloo) >= 3:
                    sqrt_intercepts.append(float(linear(nsloo, [ds[n] for n in nsloo], .5)[0][0]))
        cross_low = min(inv_n_low, *sqrt_intercepts)
        cross_high = max(inv_n_high, *sqrt_intercepts)
        cross_width = cross_high - cross_low
        assert cross_width + 1e-12 >= abs(model_diff)
        # Tier criteria are descriptive gates on the measured sensitivity,
        # never statistical confidence levels or wavefunction identities.
        is_anchor = key in ("C2=0|L=0|r=001", "C2=3|L=1|r=001", "C2=0|L=2|r=001")
        if is_anchor:
            tier = "calibration_anchor_not_independent"
        elif symmetry_match and k5 and abs(pred_err) <= .02 and abs(model_diff) <= .05 and cross_width <= .10:
            tier = "A_symmetry_supported_narrow"
        elif symmetry_match and k5 and abs(pred_err) <= .03 and abs(model_diff) <= .20 and cross_width <= .20:
            tier = "B_symmetry_supported_model_sensitive"
        elif symmetry_match:
            tier = "C_symmetry_supported_unstable_fit"
        else:
            tier = "order_statistic_only_no_N11_parity_or_track_identity"
        reason = []
        if not unique_track:
            reason.append("no_single_N6to10_exact_sector_track")
        if parity11_value == "unmeasured":
            reason.append("N11_physical_parity_unmeasured")
        elif not symmetry_match:
            reason.append("N11_parity_or_old_track_mismatch")
        if not k5:
            reason.append("N6to10_K_primary_not_uniformly_supported")
        if cross_width > .1:
            reason.append("cross_model_window_LOO_width_gt_0p1")
        if abs(model_diff) > .05:
            reason.append("1_over_N_vs_1_over_sqrtN_shift_gt_0p05")
        if abs(pred_err) > .02:
            reason.append("N11_old_fit_prediction_error_gt_0p02")
        if is_anchor:
            reason.append("calibration_anchor_not_independent")
        out.append({"key": key, "tier": tier, "reason": ";".join(reason),
                    "v4_exact_sector_track": unique_track,
                    "v4_parity": next(iter(old_parities)) if len(old_parities) == 1 else "mixed_or_unknown",
                    "N11_physical_parity": parity11_value,
                    "N6to10_K_primary_supported": k5,
                    "delta_N11": ds[11], "pred_N11_from_Nle10_1_over_N": pred11,
                    "N11_prediction_error": pred_err, "Nle10_linear_intercept": oldcoef[0],
                    "Nle11_linear_intercept": newcoef[0], "N11_intercept_shift": newcoef[0] - oldcoef[0],
                    "Nle11_sqrt_intercept": sqrtcoef[0], "linear_minus_sqrt_intercept": model_diff,
                    "Nle10_linear_rmse": oldrmse, "Nle11_linear_rmse": newrmse,
                    "Nle11_sqrt_rmse": sqrtrmse, "N8to11_linear_intercept": latecoef[0],
                    "late_window_intercept_shift": late_shift,
                    "full_linear_LOO_max_shift": loo_spread,
                    "inv_n_family_envelope_low": inv_n_low,
                    "inv_n_family_envelope_high": inv_n_high,
                    "inv_n_family_envelope_width": inv_n_width,
                    "cross_model_envelope_low": cross_low,
                    "cross_model_envelope_high": cross_high,
                    "cross_model_envelope_width": cross_width,
                    "min_same_channel_gap_E": min_gap})
    fields = list(out[0])
    write_csv("identity_and_sensitivity.csv", out, fields)
    # Compact, predeclared width threshold audit on the whole 88-row set.
    widths = (.05, .10, .20, .50)
    thresholds = []
    for w in widths:
        thresholds.append({"envelope_width_cutoff": w,
                           "all_common_order_statistics": sum(float(r["cross_model_envelope_width"]) <= w for r in out),
                           "N11_parity_and_old_track_matched": sum(float(r["cross_model_envelope_width"]) <= w and r["N11_physical_parity"] != "unmeasured" and bool(r["v4_exact_sector_track"]) and r["v4_parity"] == r["N11_physical_parity"] for r in out),
                           "same_plus_N6to10_K_primary": sum(float(r["cross_model_envelope_width"]) <= w and r["N6to10_K_primary_supported"] == True and r["N11_physical_parity"] != "unmeasured" and bool(r["v4_exact_sector_track"]) and r["v4_parity"] == r["N11_physical_parity"] for r in out)})
    write_csv("threshold_sensitivity.csv", thresholds,
              ["envelope_width_cutoff", "all_common_order_statistics", "N11_parity_and_old_track_matched", "same_plus_N6to10_K_primary"])
    # Disposition of every 2026-09-07 v4 five-size fitted exact-sector track.
    old_summary = read_csv("v4_continuum_summary.csv")
    by_track = defaultdict(list)
    for r in membership:
        by_track[r["track_id"]].append(r)
    n10_audit = list(csv.DictReader((OUT / "n10_rank_audit.csv").open()))
    by_channel_audit = defaultdict(list)
    for r in n10_audit:
        by_channel_audit[int(r["c2"]), int(r["L"])].append(r)
    assessment_by_key = {r["key"]: r for r in out}
    excluded = {r["key"]: r["reason"] for r in csv.DictReader((OUT / "excluded.csv").open())}
    track_disposition = []
    for track in old_summary:
        tid = track["track_id"]
        c2 = REP_C2[track["so5_rep"]]
        L = int(track["spin"])
        n10members = [r for r in by_track[tid] if r["nm"] == "10"]
        if L > 2:
            key, status, why = "", "not_comparable", "N10_N11_frozen_spectra_only_L0to2"
        elif not n10members:
            key, status, why = "", "not_comparable", "v4_track_has_no_N10_member"
        else:
            e10 = float(inventory_by_id[n10members[0]["level_id"]]["energy"])
            matches = [r for r in by_channel_audit[c2, L]
                       if r["v4_E"] and abs(float(r["v4_E"]) - e10) < 1e-8]
            if len(matches) != 1:
                key, status, why = "", "not_comparable", "N10_v4_energy_not_unique_in_C2_L_or_missing"
            else:
                key = f"C2={c2}|L={L}|r={int(matches[0]['ordinal']):03d}"
                if key in assessment_by_key:
                    a = assessment_by_key[key]
                    if a["v4_exact_sector_track"] == tid and a["N11_physical_parity"] == a["v4_parity"]:
                        status, why = "symmetry_supported", a["tier"]
                    elif a["v4_exact_sector_track"] == tid:
                        status, why = "order_statistic_only", "N11_physical_parity_unmeasured_or_mismatch"
                    else:
                        status, why = "order_statistic_only", "pooled_C2_L_order_not_single_v4_exact_sector_track"
                else:
                    status, why = "not_comparable", excluded.get(key, "not_in_common_complete_window")
        track_disposition.append({"v4_track_id": tid, "c2": c2, "L": L,
                                  "parity": track["parity"], "mapped_order_key": key,
                                  "status": status, "reason": why})
    assert len(track_disposition) == 207
    write_csv("v4_track_disposition.csv", track_disposition,
              ["v4_track_id", "c2", "L", "parity", "mapped_order_key", "status", "reason"])
    # Separate N5 sensitivity exists only for five named core levels; it
    # cannot be used to extend the 88-row full-spectrum inventory.
    n5_snapshot = read_csv("n5_n10_core_input_snapshot.csv")
    assert [int(r["nm"]) for r in n5_snapshot] == list(range(5, 11))
    core_map = {"phi": ("C2=2|L=0|r=001", "delta_phi"),
                "S": ("C2=0|L=0|r=002", "delta_s"),
                "T14": ("C2=5|L=0|r=001", "delta_t"),
                "J_anchor": ("C2=3|L=1|r=001", "delta_j"),
                "stress_anchor": ("C2=0|L=2|r=001", "delta_stress")}
    n5_rows = []
    for name, (key, column) in core_map.items():
        snap = {int(r["nm"]): float(r[column]) for r in n5_snapshot}
        ds = {n: float(level_by_key[key][n]["delta"]) for n in range(6, 12)}
        assert max(abs(snap[n] - ds[n]) for n in range(6, 11)) < 1e-9
        ds[5] = snap[5]
        c510, _ = linear(list(range(5, 11)), [ds[n] for n in range(5, 11)])
        c511, _ = linear(list(range(5, 12)), [ds[n] for n in range(5, 12)])
        c611, _ = linear(list(range(6, 12)), [ds[n] for n in range(6, 12)])
        csqrt, _ = linear(list(range(5, 12)), [ds[n] for n in range(5, 12)], .5)
        n5_rows.append({"candidate": name, "key": key, "g5_rounded": .86429,
                        "delta_N5": ds[5], "delta_N11": ds[11],
                        "linear_inf_N5to10": c510[0],
                        "linear_inf_N5to11": c511[0],
                        "linear_inf_N6to11": c611[0],
                        "N5_inclusion_shift": c511[0] - c611[0],
                        "N11_error_from_N5to10_prediction": ds[11] - (c510[0] + c510[1] / 11),
                        "linear_minus_sqrt_intercept_N5to11": c511[0] - csqrt[0],
                        "identity_scope": "named_core_only_conditional_N5_rounded_coupling"})
    write_csv("n5_core_sensitivity.csv", n5_rows, list(n5_rows[0]))
    summary = {"tiers": {t: sum(r["tier"] == t for r in out) for t in sorted(set(r["tier"] for r in out))},
               "parity_supported_rows": sum(r["N11_physical_parity"] != "unmeasured" for r in out),
               "v4_track_dispositions": {s: sum(r["status"] == s for r in track_disposition)
                                         for s in ("symmetry_supported", "order_statistic_only", "not_comparable")}}
    (OUT / "identity_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
