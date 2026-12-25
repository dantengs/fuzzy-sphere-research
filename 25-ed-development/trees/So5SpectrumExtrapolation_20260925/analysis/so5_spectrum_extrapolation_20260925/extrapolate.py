"""Reproducible SO(5) low-energy order-statistic extrapolation.

No Hamiltonian diagonalization is performed. N6–10 use the validated
September v4 inventory; N10 and N11 use corrected frozen raw spectra.
The observable is the k-th distinct energy in a (rounded C2,L) channel,
NOT a claim that its eigenvector is the same operator at different N.
"""
from __future__ import annotations

import csv
import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
IN = HERE / "inputs"
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)

REP_C2 = {"1": 0, "5": 2, "10": 3, "14": 5, "35": 6,
          "35prime": 8, "30": 9, "81": 10, "C2=12": 12,
          "55": 14, "C2=15": 15, "91": 20}
G = {6: .8617, 7: .8717, 8: .8904, 9: .9150,
     10: .9437, 11: .9753477137817606}
EPS = 1e-8


def read_csv(name, delim=","):
    with (IN / name).open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter=delim))


def write_csv(name, rows, fields):
    with (OUT / name).open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


def group_distinct(rows):
    """Collapse symmetry copies with identical E; preserve separate levels."""
    grouped = defaultdict(list)
    for r in rows:
        grouped[(r["n"], r["c2"], r["L"])].append(r)
    out = {}
    for key, rs in grouped.items():
        rs.sort(key=lambda z: z["E"])
        bins = []
        for r in rs:
            if not bins or abs(r["E"] - bins[-1][0]["E"]) > EPS:
                bins.append([r])
            else:
                bins[-1].append(r)
        out[key] = [{"E": sum(q["E"] for q in b) / len(b),
                     "copies": len(b), "source_ids": ";".join(q["id"] for q in b),
                     "parities": ";".join(sorted({q.get("parity", "?") for q in b}))}
                    for b in bins]
    return out


def fit(ns, ys, degree):
    x = np.array([1 / n for n in ns], dtype=float)
    a = np.stack([x ** j for j in range(degree + 1)], axis=1)
    coef, _, rank, singular = np.linalg.lstsq(a, np.array(ys), rcond=None)
    residual = np.array(ys) - a @ coef
    return {"intercept": float(coef[0]), "coef_1n": float(coef[1]),
            "coef_1n2": float(coef[2]) if degree == 2 else "",
            "rss": float(residual @ residual),
            "rmse": float(np.sqrt(np.mean(residual ** 2))),
            "max_abs_residual": float(np.max(np.abs(residual))),
            "condition_number": float(singular[0] / singular[-1]),
            "rank": int(rank), "dof": len(ns) - degree - 1}


def main():
    inventory = read_csv("v4_level_inventory.csv")
    assert json.loads((IN / "v4_validation.json").read_text())["status"] == "PASS"
    assert len(inventory) == 4284
    old = []
    for r in inventory:
        if int(r["spin"]) > 2:
            continue
        old.append({"n": int(r["nm"]), "c2": REP_C2[r["so5_rep"]],
                    "L": int(r["spin"]), "E": float(r["energy"]),
                    "delta": float(r["delta"]), "id": r["level_id"],
                    "parity": r["parity"]})
    old_g = group_distinct(old)

    raw = []
    safe_e = {}
    for n, name in [(10, "n10_corrected_raw.tsv"), (11, "n11_gstar_raw.tsv")]:
        source = read_csv(name, "\t")
        expected = 610 if n == 10 else 739
        assert len(source) == expected
        blocks = defaultdict(list)
        for i, r in enumerate(source):
            c2f = float(r["C2_expectation"])
            c2 = round(c2f)
            assert abs(c2f - c2) < 1e-5
            assert float(r["H_residual"]) < 1e-6
            assert float(r["C2_residual"]) < 1e-6
            b = (int(r["sA"]), int(r["sB"]), int(r["L"]))
            blocks[b].append(float(r["energy"]))
            raw.append({"n": n, "c2": c2, "L": b[2],
                        "E": float(r["energy"]), "id": f"N{n}:row{i+1}",
                        "parity": "?"})
        assert len(blocks) == 18
        safe_e[n] = min(max(e) for e in blocks.values())
    new_g = group_distinct(raw)

    # E0 and J are the independently accepted calibration anchors.
    anchors = {10: (13.317396353877918, 16.565310379798554),
               11: (13.907015245143073, 17.094447525264314)}
    alpha = {n: 2 / (ej - e0) for n, (e0, ej) in anchors.items()}

    # The N10 old and corrected lists must agree rank by rank, not merely
    # contain some similar energies. Stop each channel at its first mismatch.
    n10_match = []
    n10_prefix = {}
    all10 = set(k[1:] for k in old_g if k[0] == 10) | set(k[1:] for k in new_g if k[0] == 10)
    for c2, L in sorted(all10):
        a, b = old_g.get((10, c2, L), []), new_g.get((10, c2, L), [])
        prefix = 0
        for i in range(max(len(a), len(b))):
            ea = a[i]["E"] if i < len(a) else None
            eb = b[i]["E"] if i < len(b) else None
            diff = abs(ea - eb) if ea is not None and eb is not None else None
            ok = diff is not None and diff < EPS and eb < safe_e[10] - EPS
            if i == prefix and ok:
                prefix += 1
            n10_match.append({"c2": c2, "L": L, "ordinal": i + 1,
                              "v4_E": ea, "corrected_E": eb,
                              "abs_difference": diff, "rank_prefix_valid": ok and i < prefix,
                              "v4_parities": a[i]["parities"] if i < len(a) else "",
                              "corrected_copies": b[i]["copies"] if i < len(b) else ""})
        n10_prefix[c2, L] = prefix
    write_csv("n10_rank_audit.csv", n10_match,
              ["c2", "L", "ordinal", "v4_E", "corrected_E", "abs_difference",
               "rank_prefix_valid", "v4_parities", "corrected_copies"])

    # Candidate inventory is exhaustive under stated observability gates.
    levels = []
    fits = []
    comparisons = []
    exclusions = []
    channels = sorted(set(k[1:] for k in old_g) | set(k[1:] for k in new_g))
    for c2, L in channels:
        max_rank = max([len(v) for k, v in old_g.items() if k[1:] == (c2, L)] +
                       [len(v) for k, v in new_g.items() if k[1:] == (c2, L)] + [0])
        for rank in range(1, max_rank + 1):
            key = f"C2={c2}|L={L}|r={rank:03d}"
            xs = {}
            fail = []
            if rank > n10_prefix.get((c2, L), 0):
                fail.append("N10_old_corrected_rank_mismatch_or_window")
            for n in range(6, 12):
                g = new_g if n >= 10 else old_g
                vals = g.get((n, c2, L), [])
                if rank > len(vals):
                    fail.append(f"N{n}_rank_absent")
                    continue
                v = vals[rank - 1]
                d = ((v["E"] - anchors[n][0]) * alpha[n]) if n >= 10 else None
                if n <= 9:
                    # v4 inventory contains the validated per-level deltas.
                    ids = v["source_ids"].split(";")
                    ds = [o["delta"] for o in old if o["id"] in ids]
                    assert ds
                    d = sum(ds) / len(ds)
                if n >= 10 and v["E"] >= safe_e[n] - EPS:
                    fail.append(f"N{n}_above_complete_18_block_window")
                if d > 5.5 + EPS:
                    fail.append(f"N{n}_above_v4_analysis_delta_5p5")
                neighbors = [abs(v["E"] - q["E"]) for j, q in enumerate(vals) if j != rank - 1]
                gap_e = min(neighbors) if neighbors else float("inf")
                if gap_e < .02:
                    fail.append(f"N{n}_nearby_same_channel_level")
                xs[n] = (d, v, gap_e)
                levels.append({"key": key, "n": n, "g": G[n], "c2": c2, "L": L,
                               "ordinal": rank, "energy": v["E"], "delta": d,
                               "same_channel_gap_E": gap_e if np.isfinite(gap_e) else "",
                               "symmetry_copies": v["copies"],
                               "v4_parities": v["parities"] if n <= 10 else "unmeasured",
                               "source_ids": v["source_ids"]})
            if len(xs) != 6:
                fail.append("fewer_than_six_sizes")
            if fail:
                exclusions.append({"key": key, "reason": ";".join(dict.fromkeys(fail))})
                continue
            fitsets = {}
            for top in (10, 11):
                nsfull = list(range(6, top + 1))
                ysfull = [xs[n][0] for n in nsfull]
                variants = []
                for start, degree in ((6, 1), (7, 1), (8, 1), (6, 2), (7, 2), (8, 2)):
                    ns = [n for n in nsfull if n >= start]
                    if len(ns) < degree + 2:
                        continue
                    ys = [xs[n][0] for n in ns]
                    result = fit(ns, ys, degree)
                    variant = f"degree{degree}_N{start}to{top}"
                    variants.append((variant, result["intercept"]))
                    fits.append({"key": key, "top_n": top, "variant": variant,
                                 "model": "a+b/N" if degree == 1 else "a+b/N+c/N²",
                                 "sizes": ";".join(map(str, ns)), "n_points": len(ns), **result})
                    # Leave-one-out is a sensitivity diagnostic, not an error bar.
                    for drop in ns:
                        nsloo = [n for n in ns if n != drop]
                        if len(nsloo) < degree + 2:
                            continue
                        yloo = [xs[n][0] for n in nsloo]
                        loofit = fit(nsloo, yloo, degree)
                        variants.append((variant + f"_omit{drop}", loofit["intercept"]))
                full_linear = next(v for k, v in variants if k == f"degree1_N6to{top}")
                envelope = [v for _, v in variants]
                fitsets[top] = (full_linear, min(envelope), max(envelope),
                                max(abs(v - full_linear) for _, v in variants))
            f10, lo10, hi10, s10 = fitsets[10]
            f11, lo11, hi11, s11 = fitsets[11]
            width = hi11 - lo11
            flags = []
            if width > .5:
                flags.append("broad_model_window_LOO_envelope_gt_0p5")
            if abs(f11 - f10) > .25:
                flags.append("N11_shift_gt_0p25")
            if key in ("C2=0|L=0|r=001", "C2=3|L=1|r=001", "C2=0|L=2|r=001"):
                flags.append("ground_or_calibration_anchor")
            comparisons.append({"key": key, "c2": c2, "L": L, "ordinal": rank,
                                "delta_N10": xs[10][0], "delta_N11": xs[11][0],
                                "linear_inf_Nle10": f10, "linear_inf_Nle11": f11,
                                "linear_shift": f11 - f10,
                                "inv_n_family_envelope_Nle10_low": lo10,
                                "inv_n_family_envelope_Nle10_high": hi10,
                                "inv_n_family_envelope_Nle11_low": lo11,
                                "inv_n_family_envelope_Nle11_high": hi11,
                                "max_LOO_model_window_shift_Nle10": s10,
                                "max_LOO_model_window_shift_Nle11": s11,
                                "status": "diagnostic_only" if flags else "order_statistic_stable",
                                "flags": ";".join(flags)})
    write_csv("channel_levels.csv", levels,
              ["key", "n", "g", "c2", "L", "ordinal", "energy", "delta",
               "same_channel_gap_E", "symmetry_copies", "v4_parities", "source_ids"])
    write_csv("fit_variants.csv", fits,
              ["key", "top_n", "variant", "model", "sizes", "n_points", "intercept",
               "coef_1n", "coef_1n2", "rss", "rmse", "max_abs_residual",
               "condition_number", "rank", "dof"])
    write_csv("comparison.csv", comparisons,
              ["key", "c2", "L", "ordinal", "delta_N10", "delta_N11",
               "linear_inf_Nle10", "linear_inf_Nle11", "linear_shift",
               "inv_n_family_envelope_Nle10_low", "inv_n_family_envelope_Nle10_high",
               "inv_n_family_envelope_Nle11_low", "inv_n_family_envelope_Nle11_high",
               "max_LOO_model_window_shift_Nle10", "max_LOO_model_window_shift_Nle11",
               "status", "flags"])
    write_csv("excluded.csv", exclusions, ["key", "reason"])
    manifest = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(IN.iterdir())}
    (OUT / "input_sha256.json").write_text(json.dumps(manifest, indent=2) + "\n")
    summary = {"safe_energy_ceiling_strict": safe_e,
               "n10_rank_prefix_levels": sum(n10_prefix.values()),
               "n10_channel_count_with_prefix": sum(v > 0 for v in n10_prefix.values()),
               "six_size_comparisons": len(comparisons),
               "order_statistics_without_width_gt_0p5_or_anchor_flag": sum(r["status"] == "order_statistic_stable" for r in comparisons),
               "diagnostic_only": sum(r["status"] == "diagnostic_only" for r in comparisons),
               "excluded_candidate_orders": len(exclusions),
               "fit_variant_rows": len(fits),
               "calibration_alpha": alpha}
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
