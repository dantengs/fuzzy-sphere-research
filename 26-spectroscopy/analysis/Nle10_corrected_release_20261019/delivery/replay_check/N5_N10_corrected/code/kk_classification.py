"""Audit finite-N primary support from hash-bound KK projection exports.

Only exact (N, sector, L, raw_index) joins are used.  Energy is a validation
check, never the matching rule.  Output support is a finite saved-window KK
diagnostic, not a conformal-family or cross-N eigenvector certificate.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import statistics
import tomllib
from collections import Counter, defaultdict
from pathlib import Path
from spectrum import PAPER_EVIDENCE_FIELDS, paper_evidence_fields


THRESHOLDS = (0.05, 0.1, 0.25, 0.5)
COMMON_NS = tuple(range(5, 11))
WEIGHT_GATE = 0.9
SIGMA_E_GATE = 0.05
PURE_SIGMA_E = 1e-8
EVIDENCE_SCOPE = "finite_saved_window_KK_primary_candidate_not_CFT_certificate"
TRACK_SCOPE = "fixed_C2_L_verified_raw_parity_rank_hypothesis_not_cross_N_wavefunction_identity"


def read_csv(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def save_csv(path, rows, fields=()):
    rows = list(rows)
    fields = list(dict.fromkeys(list(fields) + [key for row in rows for key in row]))
    with Path(path).open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fields)
        writer.writeheader()
        writer.writerows([{key: clean(row.get(key, "")) for key in fields} for row in rows])


def clean(value):
    if isinstance(value, float) and not math.isfinite(value):
        return ""
    return value


def number(value, default=math.nan):
    try:
        result = float(value)
        return result if math.isfinite(result) else default
    except (TypeError, ValueError):
        return default


def integer(value):
    result = number(value)
    if not math.isfinite(result) or abs(result - round(result)) > 1e-7:
        raise ValueError(f"Expected integer, got {value!r}")
    return int(round(result))


def truth(value):
    return str(value).lower() in ("true", "1", "yes")


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def raw_key(row, field="raw_index"):
    return integer(row["N"]), row["sector"], integer(row["L"]), integer(row[field])


def mode_key(row, field="mode"):
    return (integer(row["N"]), row["sector"], integer(row["L"]),
            integer(row["C2"]), round(number(row["threshold"]), 12), integer(row[field]))


def validate_close(a, b, label, atol=1e-10, rtol=1e-10):
    a, b = number(a), number(b)
    if not (math.isfinite(a) and math.isfinite(b) and abs(a-b) <= max(atol, rtol*max(1.,abs(a),abs(b)))):
        raise ValueError(f"{label} mismatch: {a!r} versus {b!r}")


def unique_index(rows, key, description):
    result = {}
    for row in rows:
        value = key(row)
        if value in result:
            raise ValueError(f"Duplicate {description}: {value}")
        result[value] = row
    return result


def load_calibrations(spectrum_dir, raw, manifest, calibration_root=None):
    """Use the physical alpha and E0 in the released per-N ope3.toml."""
    base = (Path(calibration_root).resolve() if calibration_root is not None else
            spectrum_dir.parents[2] / "inputs" / "physics")
    calibration_csv = spectrum_dir / "calibration.csv"
    exported = {integer(row["N"]): row for row in read_csv(calibration_csv)} if calibration_csv.exists() else {}
    if calibration_csv.exists():
        manifest.append(calibration_csv)
    result = {}
    for n in sorted({integer(row["N"]) for row in raw}):
        path = base / f"N{n}" / "ope3.toml"
        if path.exists():
            config = tomllib.loads(path.read_text(encoding="utf-8-sig"))
            alpha, e0 = number(config["alpha"]), number(config["E0"])
            manifest.append(path)
            origin = str(path)
        elif n in exported:
            alpha = number(exported[n]["alpha_current"])
            e0 = number(exported[n]["vacuum_energy"])
            origin = str(calibration_csv)
        else:
            rows = [row for row in raw if integer(row["N"]) == n]
            e0 = min(number(row["energy"]) for row in rows)
            scales = [number(row["Delta"])/(number(row["energy"])-e0)
                      for row in rows if number(row["Delta"]) > 0.1]
            alpha = statistics.median(scales)
            origin = "validated_Delta_over_energy_minus_vacuum_fallback"
        if not math.isfinite(alpha) or alpha <= 0 or not math.isfinite(e0):
            raise ValueError(f"Invalid physical calibration N{n}")
        if n in exported:
            validate_close(alpha, exported[n]["alpha_current"], f"N{n} alpha", 1e-12)
            validate_close(e0, exported[n]["vacuum_energy"], f"N{n} E0", 1e-12)
        residual = max(abs(alpha*(number(row["energy"])-e0)-number(row["Delta"]))
                       for row in raw if integer(row["N"]) == n)
        if residual > 1e-8:
            raise ValueError(f"N{n} physical Delta normalization mismatch {residual}")
        result[n] = dict(N=n, alpha=alpha, E0=e0,
                         normalization_max_difference=residual, source=origin)
    return result


def kk_parameters(config=None):
    config = config or {}
    result = dict(default_threshold=float(config.get("kk_threshold", config.get("default_threshold", .25))),
                  weight_gate=float(config.get("kk_weight_gate", config.get("dominant_weight_gate", WEIGHT_GATE))),
                  sigmaE_gate=float(config.get("kk_sigmaE_gate", SIGMA_E_GATE)),
                  pure_sigmaE=float(config.get("kk_pure_sigmaE", PURE_SIGMA_E)),
                  thresholds=tuple(float(x) for x in config.get("kk_thresholds", THRESHOLDS)))
    if not 0 < result["weight_gate"] <= 1 or result["default_threshold"] not in result["thresholds"]:
        raise ValueError("Invalid KK diagnostic parameters")
    if (not result["thresholds"] or len(set(result["thresholds"]))!=len(result["thresholds"])
        or not all(math.isfinite(t) and t>=0 for t in result["thresholds"])
        or not 0<=result["pure_sigmaE"]<=result["sigmaE_gate"]):
        raise ValueError("Invalid KK thresholds or energy-spread gates")
    return result


def classify(row, config=None):
    parameters = kk_parameters(config)
    weight_gate = parameters["weight_gate"]
    if not truth(row.get("raw_quality_pass", True)):
        return "raw_quality_gate_failed"
    if not row["guarded"]:
        return "raw_source_not_guarded"
    if row["missing_L"]:
        return "missing_lowering_L"
    if not row["mode_exists"]:
        return "no_saved_lowK_mode"
    if not all(math.isfinite(row[field]) for field in
               ("lowK_weight", "best_mode_weight", "best_mode_sigmaE", "best_mode_K2")):
        return "nonfinite_KK_diagnostic"
    if row["lowK_weight"] < weight_gate:
        return "lowK_subspace_weight_below_0p9"
    if row["best_mode_weight"] < weight_gate:
        return "lowK_overlap_distributed_across_modes"
    if not row["mode_raw_dominance_confirmed"]:
        return "mode_dominant_raw_index_mismatch"
    if row["best_mode_K2"] > row["threshold"] + 1e-6:
        return "projected_K2_above_threshold"
    if row["best_mode_sigmaE"] > parameters["sigmaE_gate"]:
        return "strong_lowK_support_with_energy_mixing"
    if row["best_mode_sigmaE"] <= parameters["pure_sigmaE"]:
        return "guarded_nearly_pure_lowK_candidate"
    return "guarded_mixed_lowK_candidate"


def strongest(rows):
    """One physical level can occur in several weight sectors; count it once."""
    def score(row):
        return (row.get("finite_N_primary_candidate", False),
                row.get("strong_primary_support", False),
                row.get("strong_lowK_subspace_support", False),
                row.get("guarded", False), not bool(row.get("missing_L", "")),
                number(row.get("best_mode_weight"), -1),
                -number(row.get("best_mode_sigmaE"), math.inf),
                number(row.get("lowK_weight"), -1))
    return max(rows, key=score) if rows else None


def category(row):
    if truth(row.get("is_calibration_anchor")):
        return "vacuum_or_calibration_anchor"
    if "generic_paper_exists" not in row:
        return "original_paper_existence_unverified"
    if truth(row.get("generic_paper_exists")) and not truth(row.get("paper_transfer_authorized")):
        return "paper_entry_exists_identity_unresolved"
    if row.get("paper_PD") == "P":
        return "published_P_supported"
    if row.get("paper_PD") == "D":
        return "published_D_KK_conflict_diagnostic"
    if truth(row.get("generic_paper_exists")):
        return "paper_blank_primary_candidate"
    return "outside_paper_primary_candidate"


def projected_energy_fields(alpha, e0, energy, sigma_energy, raw_delta):
    """Energy spread is a finite-N variance in Delta units, never err_main."""
    alpha, e0, energy, sigma_energy, raw_delta = map(number,(alpha,e0,energy,sigma_energy,raw_delta))
    if not math.isfinite(alpha) or alpha<=0 or not math.isfinite(e0):
        raise ValueError("Invalid physical energy calibration")
    if math.isfinite(sigma_energy) and sigma_energy<0:
        raise ValueError("Negative energy spread")
    projected_delta=alpha*(energy-e0)
    return dict(projected_Delta=projected_delta,sigma_Delta=alpha*sigma_energy,
                projected_minus_raw_Delta=projected_delta-raw_delta,
                sigma_Delta_interpretation="finite_N_energy_spread_not_fit_error",
                sigma_Delta_included_in_err_main=False)


def compact(row):
    fields = ("N", "operator_key", "track_id", "C2", "rep", "L", "P", "rank",
              *PAPER_EVIDENCE_FIELDS, "candidate_category", "raw_state_id", "sector",
              "raw_index", "raw_Delta", "projected_Delta", "sigma_Delta",
              "projected_minus_raw_Delta", "best_mode_sigmaE", "raw_K2", "lowK_weight",
              "best_mode", "best_mode_weight", "best_mode_K2", "threshold", "guarded",
              "status", "missing_L", "support_status", "strong_primary_support",
              "strong_lowK_subspace_support", "finite_N_primary_candidate", "passes_legacy_sigmaE_gate",
              "inside_release_window", "physical_parity", "projected_mode_P", "projected_mode_P_expectation",
              "mode_parity_binding_verified",
              "numerically_stable", "linear_window_stable", "common_N5_10",
              "irrep_unambiguous", "projection_sha", "source_sha", "evidence_scope")
    fields += ("sigma_Delta_interpretation", "sigma_Delta_included_in_err_main")
    return {field: row.get(field, "") for field in fields}


def build_candidates(kk_root, spectrum_dir, out, config=None):
    """Reusable entry point; config may set a physical calibration_root path."""
    config = config or {}
    parameters = kk_parameters(config)
    thresholds, default_threshold, weight_gate = parameters["thresholds"], parameters["default_threshold"], parameters["weight_gate"]
    delta_max, max_l = float(config.get("delta_max", 6.6)), int(config.get("max_L", 4))
    kk_root, spectrum_dir, out = map(lambda p: Path(p).resolve(), (kk_root, spectrum_dir, out))
    if (kk_root / "inputs").is_dir() and not list(kk_root.glob("N*/raw_kk_diagnostics.csv")):
        kk_root = kk_root / "inputs"
    out.mkdir(parents=True, exist_ok=True)
    raw_path, paper_path = (spectrum_dir / name for name in ("raw_state_catalog.csv", "paper_identity_audit.csv"))
    raw, paper = read_csv(raw_path), read_csv(paper_path)
    paper_by_track = unique_index([p for p in paper if p.get("N10_track_id")],
                                  lambda p:p["N10_track_id"], "original paper inventory track")
    manifest = [raw_path, paper_path]
    raw_lookup = unique_index(raw, lambda row: raw_key(row, "index"), "raw catalog exact key")
    raw_by_track_n = defaultdict(list)
    for row in raw:
        raw_by_track_n[(row["track_id"], integer(row["N"]))].append(row)
    catalog_path = spectrum_dir / "catalog.csv"
    catalog = {row["track_id"]: row for row in read_csv(catalog_path)} if catalog_path.exists() else {}
    if catalog_path.exists():
        manifest.append(catalog_path)
    calibrations = load_calibrations(spectrum_dir, raw, manifest, config.get("calibration_root"))
    ns = sorted(calibrations)
    physical_root = (Path(config["calibration_root"]).resolve() if config.get("calibration_root") is not None else
                     spectrum_dir.parents[2] / "inputs" / "physics")
    projected_parity = {}
    for n in ns:
        path = physical_root / f"N{n}" / "parity_kk.csv"
        if not path.exists():
            continue
        manifest.append(path)
        for parity in read_csv(path):
            parity.update(N=n, sector=f"s{integer(parity['sA'])}_s{integer(parity['sB'])}")
            key = mode_key(parity)
            if key in projected_parity:
                raise ValueError(f"Duplicate projected parity mode {key}")
            projected_parity[key] = parity
    projected, diagnostics = [], []
    for n in ns:
        folder = kk_root / f"N{n}"
        for name, target in (("projected_modes.csv", projected), ("raw_kk_diagnostics.csv", diagnostics)):
            path = folder / name
            target.extend(read_csv(path))
            manifest.append(path)
        receipt = folder / "export_manifest.toml"
        if receipt.exists():
            manifest.append(receipt)
    mode_lookup = unique_index(projected, mode_key, "projected mode")
    parity_modes_validated = 0
    for key, mode in mode_lookup.items():
        parity = projected_parity.get(key)
        if not parity:
            continue
        for field in ("energy", "sigmaE", "K2"):
            validate_close(mode[field], parity[field], f"all-mode physical parity binding {key} {field}")
        if integer(parity["P"]) not in (-1, 1) or abs(number(parity["P_expectation"])-integer(parity["P"])) > 1e-6:
            raise ValueError(f"Projected physical parity is unresolved {key}")
        parity_modes_validated += 1
    unique_index(diagnostics, lambda row: raw_key(row)+(round(number(row["threshold"]), 12),), "raw diagnostic")
    audit, unmatched = [], []
    for source in diagnostics:
        key = raw_key(source)
        state = raw_lookup.get(key)
        if state is None:
            unmatched.append(dict(source, join_status="exact_raw_key_absent_from_catalog"))
            continue
        validate_close(source["raw_energy"], state["energy"], f"raw energy {key}", 1e-8, 0.)
        validate_close(source["C2"], state["C2"], f"raw C2 {key}", 1e-5, 0.)
        n, _, _, index = key
        calibration = calibrations[n]
        row = dict(state)
        row.update(paper_evidence_fields(paper_by_track.get(state["track_id"])))
        for field in ("irrep_unambiguous", "rank", "rep"):
            row[field] = catalog.get(state["track_id"], {}).get(field, "")
        row.update(N=n, L=integer(source["L"]), C2=integer(source["C2"]),
                   raw_index=index, raw_energy=number(state["energy"]), raw_Delta=number(state["Delta"]),
                   threshold=round(number(source["threshold"]), 12), guarded=truth(source["guarded"]),
                   status=source["status"], missing_L=source["missing_L"],
                   raw_K2=number(source["raw_K2"]), lowK_weight=number(source["lowK_weight"]),
                   best_mode=integer(source["best_mode"]), best_mode_weight=number(source["best_mode_weight"]),
                   best_mode_energy=number(source["best_mode_energy"]),
                   best_mode_sigmaE=number(source["best_mode_sigmaE"]),
                   best_mode_K2=number(source["best_mode_K2"]), alpha=calibration["alpha"], E0=calibration["E0"],
                   projection_sha=source["projection_sha"], source_sha=source["source_sha"],
                   evidence_scope=EVIDENCE_SCOPE)
        row["inside_release_window"] = row["raw_Delta"] <= delta_max + 1e-12 and row["L"] <= max_l
        row["physical_parity"] = integer(state["P"])
        row["projected_mode_P"] = ""
        row["projected_mode_P_expectation"] = ""
        row["mode_parity_binding_verified"] = False
        mode = mode_lookup.get(mode_key(source, "best_mode")) if row["best_mode"] else None
        row["mode_exists"] = mode is not None
        row["mode_raw_dominance_confirmed"] = bool(mode and integer(mode["dominant_raw_index"]) == index)
        if mode:
            for source_name, mode_name in (("best_mode_energy", "energy"), ("best_mode_sigmaE", "sigmaE"),
                                           ("best_mode_K2", "K2")):
                validate_close(source[source_name], mode[mode_name], f"mode {mode_key(mode)} {mode_name}")
            if mode["projection_sha"] != source["projection_sha"] or mode["source_sha"] != source["source_sha"]:
                raise ValueError(f"Mode/raw hash binding mismatch {key}")
            if row["best_mode_weight"] >= weight_gate:
                if not row["mode_raw_dominance_confirmed"]:
                    raise ValueError(f"A >=.9 raw coefficient must be the mode's dominant raw index {key}")
                validate_close(row["best_mode_weight"], mode["dominant_weight"], f"mode weight {key}", 1e-10)
            if row["best_mode_weight"] > row["lowK_weight"] + 1e-8:
                raise ValueError(f"Single mode weight exceeds low-K subspace weight {key}")
            parity = projected_parity.get(mode_key(mode))
            if parity:
                for field in ("energy", "sigmaE", "K2"):
                    validate_close(mode[field], parity[field], f"physical parity mode binding {mode_key(mode)} {field}")
                row["projected_mode_P"] = integer(parity["P"])
                row["projected_mode_P_expectation"] = number(parity["P_expectation"])
                row["mode_parity_binding_verified"] = (row["projected_mode_P"] in (-1, 1) and
                    abs(row["projected_mode_P_expectation"]-row["projected_mode_P"]) <= 1e-6)
                if row["best_mode_weight"] >= weight_gate and (not row["mode_parity_binding_verified"] or
                    row["projected_mode_P"] != row["physical_parity"]):
                    raise ValueError(f"Dominant projected mode/raw physical parity mismatch {key}")
        row.update(projected_energy_fields(row["alpha"],row["E0"],row["best_mode_energy"],row["best_mode_sigmaE"],row["raw_Delta"]))
        row["support_status"] = classify(row, config)
        row["strong_primary_support"] = row["support_status"].startswith("guarded_")
        row["strong_lowK_subspace_support"] = (row["guarded"] and not row["missing_L"]
            and truth(row.get("raw_quality_pass", True)) and math.isfinite(row["lowK_weight"])
            and row["lowK_weight"] >= weight_gate)
        row["finite_N_primary_candidate"] = (row["strong_primary_support"] or
            row["support_status"] == "strong_lowK_support_with_energy_mixing")
        row["passes_legacy_sigmaE_gate"] = (math.isfinite(row["best_mode_sigmaE"])
            and row["best_mode_sigmaE"] <= parameters["sigmaE_gate"])
        row["candidate_category"] = category(row)
        row["cross_N_scope"] = TRACK_SCOPE
        audit.append(row)
    # An export can contain states outside an intentionally smaller catalog.
    # Such states are explicitly unlinked and never assigned by nearest energy.
    save_csv(out / "unmatched_export_raw_keys.csv", unmatched,
             ("N", "sector", "L", "C2", "raw_index", "raw_energy", "threshold", "join_status"))
    save_csv(out / "raw_exact_index_audit.csv", audit)
    best_by_level = defaultdict(list)
    for row in audit:
        best_by_level[(row["N"], row["track_id"], row["threshold"])].append(row)
    selected = [strongest(rows) for _, rows in sorted(best_by_level.items())]
    saved_thresholds={row["threshold"] for row in selected}
    if not set(thresholds).issubset(saved_thresholds):
        raise ValueError(f"Configured KK thresholds are not all saved: {set(thresholds)-saved_thresholds}")
    selected_lookup = {(row["N"], row["track_id"], row["threshold"]): row for row in selected}
    default = [row for row in selected if row["threshold"] == default_threshold]
    strong = [row for row in default if row["strong_primary_support"]]
    candidates = [row for row in default if row["finite_N_primary_candidate"]]
    new = [row for row in candidates if row["candidate_category"] in
           ("paper_blank_primary_candidate", "outside_paper_primary_candidate")]
    main_candidates = [row for row in candidates if row["inside_release_window"]]
    main_strong = [row for row in strong if row["inside_release_window"]]
    main_new = [row for row in new if row["inside_release_window"]]
    save_csv(out / "physical_level_threshold_audit.csv", (compact(row) for row in selected))
    save_csv(out / "finite_N_primary_support.csv", (compact(row) for row in main_candidates))
    save_csv(out / "finite_N_primary_support_all_raw_supplement.csv", (compact(row) for row in candidates))
    save_csv(out / "legacy_sigmaE_resolved_support.csv", (compact(row) for row in main_strong))
    save_csv(out / "strong_lowK_subspace_support.csv", (compact(row) for row in default if row["strong_lowK_subspace_support"] and row["inside_release_window"]))
    save_csv(out / "mixed_lowK_candidates.csv", (compact(row) for row in main_candidates if not row["passes_legacy_sigmaE_gate"]))
    save_csv(out / "new_primary_candidates.csv", (compact(row) for row in main_new))
    save_csv(out / "new_primary_candidates_all_raw_supplement.csv", (compact(row) for row in new))
    save_csv(out / "paper_D_conflicts.csv", (compact(row) for row in main_candidates if row["paper_PD"] == "D"))

    blank_rows = [row for row in paper if not row["paper_PD"] and number(row["paper_Delta"]) > 0]
    if len(paper) == 129 and len(blank_rows) != 29:
        raise ValueError(f"Expected 29 nonvacuum paper blanks, got {len(blank_rows)}")
    paper_audit = []
    for p in paper:
        for n in ns:
            selected_row = selected_lookup.get((n, p["N10_track_id"], default_threshold))
            raw_available = raw_by_track_n.get((p["N10_track_id"], n), [])
            status = (selected_row["support_status"] if selected_row else
                      "no_exact_KK_source_saved" if raw_available else "no_raw_state_saved")
            record = dict(p)
            record.update(paper_evidence_fields(p))
            record.update(compact(selected_row) if selected_row else {})
            record.update(N=n, raw_state_available=bool(raw_available),
                          exact_join_track_id=p["N10_track_id"], support_status=status,
                          strong_primary_support=bool(selected_row and selected_row["strong_primary_support"]),
                          strong_lowK_subspace_support=bool(selected_row and selected_row["strong_lowK_subspace_support"]),
                          finite_N_primary_candidate=bool(selected_row and selected_row["finite_N_primary_candidate"]))
            paper_audit.append(record)
    save_csv(out / "paper_all_rows_all_N.csv", paper_audit)
    blank_ids = {row["paper_id"] for row in blank_rows}
    blank_audit = [row for row in paper_audit if row["original_paper_id"] in blank_ids]
    save_csv(out / "paper_29_nonvac_blank_rows_all_N.csv", blank_audit)

    threshold_summary = []
    for n in ns:
        for threshold in thresholds:
            values = [row for row in selected if row["N"] == n and row["threshold"] == threshold]
            supported = [row for row in values if row["strong_primary_support"]]
            finite_candidates = [row for row in values if row["finite_N_primary_candidate"]]
            main_support = [row for row in supported if row["inside_release_window"]]
            main_finite = [row for row in finite_candidates if row["inside_release_window"]]
            cats = Counter(row["candidate_category"] for row in main_finite)
            threshold_summary.append(dict(N=n, threshold=threshold, physical_levels_diagnosed=len(values),
                guarded_levels=sum(row["guarded"] and row["inside_release_window"] for row in values), supported_levels=len(main_support),
                strong_lowK_subspace_support=sum(row["strong_lowK_subspace_support"] and row["inside_release_window"] for row in values),
                finite_N_primary_candidates=len(main_finite),
                strong_lowK_support_with_energy_mixing=sum(not row["passes_legacy_sigmaE_gate"] for row in main_finite),
                all_raw_finite_N_primary_candidates=len(finite_candidates),
                supported_mixed=sum(row["support_status"] == "guarded_mixed_lowK_candidate" for row in main_support),
                paper_blank_primary_candidates=cats["paper_blank_primary_candidate"],
                outside_paper_primary_candidates=cats["outside_paper_primary_candidate"],
                paper_entry_exists_identity_unresolved=cats["paper_entry_exists_identity_unresolved"],
                published_P_supported=cats["published_P_supported"],
                published_D_conflicts=cats["published_D_KK_conflict_diagnostic"],
                vacuum_or_calibration_anchors=cats["vacuum_or_calibration_anchor"]))
    save_csv(out / "support_counts_per_N_threshold.csv", threshold_summary)

    tracks = defaultdict(list)
    for row in default:
        tracks[row["track_id"]].append(row)
    cross_n, sensitivity = [], []
    for tid, values in sorted(tracks.items()):
        values.sort(key=lambda row: row["N"])
        source = values[-1]
        supported = [row for row in values if row["finite_N_primary_candidate"]]
        supporting_ns = sorted(row["N"] for row in supported if row["inside_release_window"])
        all_raw_ns = sorted(row["N"] for row in supported)
        legacy_ns = sorted(row["N"] for row in values if row["strong_primary_support"] and row["inside_release_window"])
        subspace_ns = sorted(row["N"] for row in values if row["strong_lowK_subspace_support"] and row["inside_release_window"])
        row = {key: source.get(key, "") for key in
               ("operator_key", "track_id", "C2", "rep", "L", "P", "rank", *PAPER_EVIDENCE_FIELDS,
                "candidate_category", "irrep_unambiguous", "numerically_stable", "linear_window_stable", "common_N5_10")}
        row.update(supporting_Ns=";".join(map(str, supporting_ns)), support_N_count=len(supporting_ns),
                   legacy_sigma_gate_supporting_Ns=";".join(map(str, legacy_ns)),
                   all_raw_supporting_Ns=";".join(map(str, all_raw_ns)),
                   all_raw_support_N_count=len(all_raw_ns),
                   lowK_subspace_supporting_Ns=";".join(map(str, subspace_ns)),
                   common_strong_N5_10=all(n in supporting_ns for n in COMMON_NS),
                   common_strong_N6_10=all(n in supporting_ns for n in COMMON_NS[1:]),
                   common_legacy_sigma_gate_N5_10=all(n in legacy_ns for n in COMMON_NS),
                   cross_N_scope=TRACK_SCOPE, evidence_scope=EVIDENCE_SCOPE)
        for n in ns:
            value = selected_lookup.get((n, tid, default_threshold))
            for target, field in (("raw_Delta", "raw_Delta"), ("projected_Delta", "projected_Delta"),
                                  ("sigma_Delta", "sigma_Delta"), ("sigmaE", "best_mode_sigmaE"),
                                  ("mode_weight", "best_mode_weight"), ("lowK_weight", "lowK_weight"),
                                  ("raw_K2", "raw_K2"), ("mode_K2", "best_mode_K2"),
                                  ("Delta_shift", "projected_minus_raw_Delta"), ("status", "support_status"),
                                  ("sector", "sector")):
                row[f"N{n}_{target}"] = value.get(field, "") if value else ""
        cross_n.append(row)
        for n in ns:
            base = selected_lookup.get((n, tid, default_threshold))
            if not base:
                continue
            vals = [selected_lookup.get((n, tid, threshold)) for threshold in thresholds]
            vals = [value for value in vals if value]
            good = [value for value in vals if value["finite_N_primary_candidate"]]
            sr = dict(N=n, operator_key=source["operator_key"], track_id=tid,
                      paper_id=source["paper_id"], paper_PD=source["paper_PD"],
                      candidate_category=source["candidate_category"],
                      supported_thresholds=";".join(str(value["threshold"]) for value in good),
                      all_four_thresholds_supported=len(good) == len(thresholds),
                      all_configured_thresholds_supported=len(good) == len(thresholds),
                      default_supported=base["finite_N_primary_candidate"],
                      inside_release_window=base["inside_release_window"],
                      default_legacy_sigmaE_gate_supported=base["strong_primary_support"],
                      projected_Delta_threshold_range=(max(value["projected_Delta"] for value in good)-
                                                       min(value["projected_Delta"] for value in good)) if good else "",
                      threshold_scope="same_exact_raw_rank_track;best_guarded_sector_can_differ")
            sr.update({field:source.get(field, "") for field in PAPER_EVIDENCE_FIELDS})
            for value in vals:
                suffix = str(value["threshold"]).replace(".", "p")
                for field in ("finite_N_primary_candidate", "strong_primary_support", "strong_lowK_subspace_support", "support_status", "raw_K2", "lowK_weight", "best_mode_weight",
                              "best_mode_sigmaE", "sigma_Delta", "projected_Delta", "best_mode_K2", "sector"):
                    sr[f"t{suffix}_{field}"] = value[field]
            sensitivity.append(sr)
    save_csv(out / "cross_N_support.csv", cross_n)
    save_csv(out / "new_primary_cross_N.csv", [row for row in cross_n if row["support_N_count"] and row["candidate_category"] in
                                             ("paper_blank_primary_candidate", "outside_paper_primary_candidate")])
    save_csv(out / "threshold_sensitivity.csv", sensitivity)
    robust_by_track = []
    sensitivity_groups = defaultdict(list)
    for row in sensitivity:
        sensitivity_groups[row["track_id"]].append(row)
    for tid, rows in sorted(sensitivity_groups.items()):
        source = rows[0]
        robust = [row for row in rows if row["all_four_thresholds_supported"] and row["inside_release_window"]]
        robust_ns = sorted(row["N"] for row in robust)
        changes = [row["projected_Delta_threshold_range"] for row in robust]
        robust_by_track.append(dict(operator_key=source["operator_key"], track_id=tid,
            paper_id=source["paper_id"], paper_PD=source["paper_PD"], candidate_category=source["candidate_category"],
            all_four_thresholds_supported_Ns=";".join(map(str, robust_ns)),
            robust_all_thresholds_all_N5_10=all(n in robust_ns for n in COMMON_NS),
            max_projected_Delta_threshold_range=max(changes) if changes else "",
            threshold_scope="best_guarded_sector_for_same_exact_raw_track_can_differ"))
        robust_by_track[-1].update({field:source.get(field, "") for field in PAPER_EVIDENCE_FIELDS})
    save_csv(out / "threshold_robustness_by_track.csv", robust_by_track)
    stable_unassigned = {tid for tid, row in catalog.items()
                         if truth(row.get("numerically_stable")) and truth(row.get("common_all_requested_N"))
                         and not truth(row.get("identity_supported"))}
    save_csv(out / "five_stable_unassigned_diagnostics.csv", (compact(row) for row in selected if row["track_id"] in stable_unassigned))
    save_csv(out / "five_stable_unassigned_cross_N.csv", [row for row in cross_n if row["track_id"] in stable_unassigned])
    save_csv(out / "five_stable_unassigned_N10.csv", (compact(row) for row in default if row["track_id"] in stable_unassigned and row["N"] == 10))
    save_csv(out / "paper_blank_candidates_N10.csv", (compact(row) for row in main_new if row["N"] == 10 and row["paper_id"]))
    save_csv(out / "calibration.csv", calibrations.values())
    save_csv(out / "source_manifest.csv", [dict(path=str(path), sha256=sha(path)) for path in sorted(set(manifest))])
    common_new = [row for row in cross_n if row["common_strong_N5_10"] and row["candidate_category"] in
                  ("paper_blank_primary_candidate", "outside_paper_primary_candidate")]
    summary = dict(
        evidence_scope=EVIDENCE_SCOPE, cross_N_scope=TRACK_SCOPE, requested_thresholds=thresholds,
        release_window=dict(raw_Delta_max=delta_max, max_L=max_l, boundary="inclusive;per_N_raw_Delta"),
        main_count_scope="inside_release_window;all_raw_supplements_saved_separately",
        default_threshold=default_threshold, dominant_weight_gate=weight_gate, sigmaE_gate_raw_energy=parameters["sigmaE_gate"],
        sigmaE_gate_physical=parameters["sigmaE_gate"], sigmaE_gate_physical_legacy_alias_is_raw_energy=True,
        CFT_PD_certified=False,
        paper_existence_identity_unresolved_counts_by_N={str(n): sum(row["N"] == n and row["candidate_category"] == "paper_entry_exists_identity_unresolved" for row in main_candidates) for n in ns},
        finite_N_primary_candidate_definition=f"guarded,no_missing_L,lowK_weight>={weight_gate},dominant_mode_weight>={weight_gate};energy_spread_reported_separately",
        strong_primary_support_column="legacy_sigmaE<=.05_subset;not_the_only_positive_primary_evidence",
        sigma_Delta_definition="alpha*sigmaE; alpha and E0 validated against physical per-N ope3.toml",
        source_matching="exact_N_sector_L_raw_index;energy_and_C2_validated_only",
        partial_source_coverage_policy="accept_exact_guarded_raw_source_if_no_missing_lowering_L",
        descendant_policy="large_K2_or_failed_primary_gate_does_not_assign_D",
        raw_catalog_rows=len(raw), diagnostic_rows=len(diagnostics), exact_joined_rows=len(audit),
        unmatched_export_rows=len(unmatched), projected_modes=len(projected),
        projected_modes_physical_parity_binding_verified=parity_modes_validated,
        unique_physical_default_supported=len(main_strong), new_candidate_N_rows=len(main_new),
        supported_counts_by_N={str(n): sum(row["N"] == n for row in main_strong) for n in ns},
        legacy_sigma_gate_supported_counts_by_N={str(n): sum(row["N"] == n for row in main_strong) for n in ns},
        finite_N_primary_candidate_counts_by_N={str(n): sum(row["N"] == n for row in main_candidates) for n in ns},
        strong_lowK_subspace_support_counts_by_N={str(n): sum(row["N"] == n and row["strong_lowK_subspace_support"] and row["inside_release_window"] for row in default) for n in ns},
        new_candidate_counts_by_N={str(n): sum(row["N"] == n for row in main_new) for n in ns},
        all_raw_finite_N_primary_candidate_counts_by_N={str(n): sum(row["N"] == n for row in candidates) for n in ns},
        all_raw_new_candidate_counts_by_N={str(n): sum(row["N"] == n for row in new) for n in ns},
        paper_nonvac_blank_count=len(blank_rows),
        paper_blank_default_supported_by_N={str(n): sum(row["N"] == n and row["finite_N_primary_candidate"] for row in blank_audit) for n in ns},
        paper_blank_legacy_sigma_gate_supported_by_N={str(n): sum(row["N"] == n and row["strong_primary_support"] for row in blank_audit) for n in ns},
        paper_blank_candidate_tracks=[dict(operator_key=row["operator_key"], paper_id=row["paper_id"], supporting_Ns=row["supporting_Ns"])
                                      for row in cross_n if row["candidate_category"] == "paper_blank_primary_candidate" and row["support_N_count"]],
        paper_D_conflict_counts_by_N={str(n): sum(row["N"] == n and row["paper_PD"] == "D" for row in main_candidates) for n in ns},
        common_strong_N5_10_all=sum(row["common_strong_N5_10"] for row in cross_n),
        common_strong_N5_10_new_candidate_tracks=[dict(operator_key=row["operator_key"], paper_id=row["paper_id"],
            irrep_unambiguous=row["irrep_unambiguous"], supporting_Ns=row["supporting_Ns"]) for row in common_new],
        five_stable_unassigned_count=len(stable_unassigned),
        five_stable_unassigned_strong_rows=sum(row["track_id"] in stable_unassigned for row in strong),
        five_stable_unassigned_finite_N_primary_candidates=sum(row["track_id"] in stable_unassigned for row in candidates),
        no_mathematically_certified_new_CFT_operators=True,
        interpretation=[
            "The strict released pure-coincidence table is not a negative test of mixed low-K primary support.",
            "Dominance >=.9 is a finite-N diagnostic gate, not a universal theorem; energy mixing is reported as a separate axis.",
            "The legacy raw-energy sigmaE<=.05 subset is energy resolved; failure of this arbitrary cutoff is not negative primary evidence.",
            "Every candidate is tied to a saved source raw index and a projection/source SHA.",
            "Sector copies are deduplicated by the released physical raw track, with the strongest guarded copy reported.",
            "Paper P/D is preserved; a paper D with KK support is a conflict to investigate, not an overwritten identity.",
            "C2-ambiguous rows retain ambiguous representation labels; a full irrep or new conformal family is not inferred.",
            "Threshold persistence tests the saved projection cutoff; it does not establish convergence of the K generator or cross-N state identity.",
        ])
    (out / "summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2, allow_nan=False), encoding="utf-8")
    lines = ["Finite-N KK primary candidate audit", "",
        f"Exact raw-index joins: {len(audit)}; unmatched: {len(unmatched)}.",
        f"Physical projected-mode parity bindings validated: {parity_modes_validated}/{len(projected)}.",
        f"Main window: raw Delta <= {delta_max}, L <= {max_l}; threshold .25.",
        "A finite-N candidate has guarded source coverage, no missing lowering L, lowK weight >= .9 and a dominant mode weight >= .9.",
        "Physical energy spread is reported separately; sigmaE > .05 does not negate primary support.",
        "Cross-N labels are fixed C2,L,P,raw-energy-rank hypotheses. No new CFT operator is mathematically certified.", "",
        "N | finite-N candidates | paper blank candidates | legacy sigmaE<=.05 subset"]
    for n in ns:
        lines.append(f"{n} | {summary['finite_N_primary_candidate_counts_by_N'][str(n)]} | "
                     f"{summary['paper_blank_default_supported_by_N'][str(n)]} | "
                     f"{summary['legacy_sigma_gate_supported_counts_by_N'][str(n)]}")
    lines.extend(["", "Five previously stable-unassigned tracks, N10:",
                  "operator | support Ns | raw Delta | projected Delta | sigmaDelta | lowK weight | mode weight | mode K2 | status"])
    cross_lookup = {row["track_id"]: row for row in cross_n}
    for row in default:
        if row["N"] == 10 and row["track_id"] in stable_unassigned:
            lines.append(f"{row['operator_key']} | {cross_lookup[row['track_id']]['supporting_Ns']} | "
                         f"{row['raw_Delta']:.9f} | {row['projected_Delta']:.9f} | {row['sigma_Delta']:.9f} | "
                         f"{row['lowK_weight']:.9f} | {row['best_mode_weight']:.9f} | {row['best_mode_K2']:.9g} | {row['support_status']}")
    lines.extend(["", "Paper blank candidates with all four thresholds supported at every N5..10:"])
    for row in robust_by_track:
        if row["candidate_category"] == "paper_blank_primary_candidate" and row["robust_all_thresholds_all_N5_10"]:
            lines.append(f"{row['operator_key']} ({row['paper_id']}), maximum projected-Delta cutoff range "
                         f"{row['max_projected_Delta_threshold_range']:.9g}")
    lines.extend(["", "Paper P/D labels remain unchanged. Saved paper-D conflicts are diagnostics requiring separate family checks.",
                  "All-raw supplement files include levels beyond the main release window and must not be counted as main-window candidates."])
    (out / "candidate_report.txt").write_text("\n".join(lines)+"\n", encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=True, indent=2, allow_nan=False))
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--kk-root", type=Path, required=True)
    parser.add_argument("--spectrum-dir", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--calibration-root", type=Path)
    args = parser.parse_args()
    build_candidates(args.kk_root, args.spectrum_dir, args.out,
                     {"calibration_root": args.calibration_root} if args.calibration_root else None)


if __name__ == "__main__":
    main()
