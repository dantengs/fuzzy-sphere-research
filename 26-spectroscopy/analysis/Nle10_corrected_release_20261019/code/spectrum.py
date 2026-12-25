"""Rebuild parity-aware raw-spectrum tracks from accepted finite-size inputs.

Input energies are never replaced by KK projected-mode energies.  A track is an
energy-order hypothesis inside a fixed (C2, L, physical parity) channel, not a
cross-size wavefunction identity.  This module only reads accepted inputs.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import tomllib
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np


REP_C2 = {"1": 0, "5": 2, "10": 3, "14": 5, "35": 6,
          "35prime": 8, "30": 9, "81": 10, "C2=12": 12,
          "55": 14, "C2=15": 15, "91": 20}
CORE = {(0, 0, 1, 1): "identity", (0, 0, 1, 2): "S",
        (0, 0, -1, 1): "S_minus_raw_rank1", (0, 0, 1, 3): "S_even_raw_rank3",
        (2, 0, -1, 1): "phi", (5, 0, 1, 1): "T",
        (3, 1, 1, 1): "J", (0, 2, 1, 1): "stress"}
MODELS = ("linear_1overN", "quadratic_1overN", "linear_1overSqrtN")
PAPER_EVIDENCE_FIELDS = (
    "generic_paper_exists", "original_paper_id", "original_paper_rep_printed",
    "original_paper_PD", "paper_transfer_authorized", "paper_existence_matching_status",
    "paper_id", "paper_PD", "PD_label", "PD_certification_status",
    "CFT_PD_certified", "CFT_primary_certified", "CFT_descendant_certified",
    "conformal_family_identity_certified", "CFT_certification_status")


def _truth(value):
    return str(value).lower() in ("true", "1", "yes")


def paper_evidence_fields(paper=None):
    """Preserve original-paper existence without authorizing a P/D transfer.

    Compatibility columns paper_id/paper_PD contain only authorized transfers.
    The original_* columns describe the inventory entry even for ambiguous C2.
    Neither a publication transfer nor a finite-N candidate certifies a CFT state.
    """
    paper = {} if paper is None else dict(paper)
    original_id = paper.get("original_paper_id", paper.get("paper_id", ""))
    original_pd = paper.get("original_paper_PD", paper.get("paper_PD", ""))
    exists = bool(original_id) or _truth(paper.get("generic_paper_exists", False))
    authorized = exists and _truth(paper.get("paper_transfer_authorized", paper.get("transfer_authorized", False)))
    if authorized and original_pd in ("P", "D"):
        status = "published_N10_label_transferred_conditional_rank_track_not_CFT_certification"
    elif exists and not authorized:
        status = "unknown_original_paper_exists_identity_transfer_unresolved"
    elif exists:
        status = "unknown_original_paper_PD_blank"
    else:
        status = "unknown_no_original_paper_entry"
    return dict(generic_paper_exists=exists, original_paper_id=original_id if exists else "",
                original_paper_rep_printed=paper.get("original_paper_rep_printed", paper.get("paper_rep_printed", paper.get("rep", ""))) if exists else "",
                original_paper_PD=original_pd if exists else "", paper_transfer_authorized=authorized,
                paper_existence_matching_status=paper.get("paper_existence_matching_status", paper.get("matching_basis", "no_original_paper_entry")) if exists else "no_original_paper_entry",
                paper_id=original_id if authorized else "", paper_PD=original_pd if authorized else "",
                PD_label=original_pd if authorized and original_pd in ("P", "D") else "unknown",
                PD_certification_status=status, CFT_PD_certified=False,
                CFT_primary_certified=False, CFT_descendant_certified=False,
                conformal_family_identity_certified=False,
                CFT_certification_status="not_certified_finite_N_rank_track")


def explicit_PD_fields(row):
    """Read published evidence from a generated row; never infer unknown P/D.
    Older inputs lacking original_* fields retain a conservative compatibility
    interpretation only when an explicit published paper_id is present.
    """
    if "generic_paper_exists" in row or "paper_transfer_authorized" in row:
        return paper_evidence_fields(row)
    p = dict(row)
    p["transfer_authorized"] = bool(p.get("paper_id"))
    return paper_evidence_fields(p)


def parity_aware_name(c2, ell, parity, rank):
    """A raw energy-order shorthand, never a KK-mode or CFT-prime identity."""
    return CORE.get((int(c2), int(ell), int(parity), int(rank)),
                    _operator_key(int(c2), int(ell), int(parity), int(rank)))


def extrapolate_delta(values, config):
    """Shared fit policy in dimension units, kept separate from energy spread."""
    from fit_policy import extrapolate_policy
    result = extrapolate_policy(values, config)
    result.update(error_unit="Delta", model_diff_unit="Delta", route_diff="",
                  route_diff_status="not_applicable", route_diff_included_in_err_main=False,
                  sigma_Delta_included_in_err_main=False)
    return result


def _read(path: Path, delimiter=","):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))


def _save(path: Path, rows, default_fields=()):
    fields = list(dict.fromkeys([*default_fields, *(key for row in rows for key in row)]))
    with path.open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def _irrep_candidates(c2: int):
    # B2[a;b], vector=[1;0], spinor=[0;1].  Restrict to tensor irreps
    # (even b) appropriate to the accepted integer SU(2)xSU(2) blocks.
    candidates = []
    bound = int(math.sqrt(max(0, 4*c2))) + 2
    for a in range(bound + 1):
        for b in range(0, bound + 1, 2):
            if 2*a*a + 2*a*b + b*b + 6*a + 4*b == 4*c2:
                dim = (a+1)*(b+1)*(a+b+2)*(2*a+b+3)//6
                candidates.append(f"B2[{a};{b}]_dim{dim}")
    return candidates


def _rep(c2):
    candidates = _irrep_candidates(c2)
    # A familiar dimension is not a representation label when C2 is ambiguous.
    if len(candidates) == 1:
        return next((rep for rep, value in REP_C2.items() if value == c2),
                    candidates[0])
    return f"C2={c2}_ambiguous"


def _track_id(c2, ell, parity, rank):
    return f"C2={c2}|L={ell}|P={parity:+d}|r={rank:03d}"


def _operator_key(c2, ell, parity, rank):
    return f"{_rep(c2)}|L{ell}|P{parity:+d}|r{rank}"


def _fit(ns, values, model):
    n = np.asarray(ns, dtype=float)
    y = np.asarray(values, dtype=float)
    x = n**(-.5 if model == "linear_1overSqrtN" else -1.)
    columns = [np.ones(len(n)), x]
    if model == "quadratic_1overN":
        columns.append(x*x)
    design = np.column_stack(columns)
    parameters, _, rank, singular = np.linalg.lstsq(design, y, rcond=None)
    dof = len(n) - len(parameters)
    if rank != len(parameters) or dof < 1 or not np.isfinite(parameters).all():
        raise ValueError(f"Unidentifiable fit: model={model}, N={ns}")
    residual = y - design @ parameters
    rss = float(residual @ residual)
    covariance = (rss/dof) * np.linalg.inv(design.T @ design)
    return dict(intercept=float(parameters[0]), coef1=float(parameters[1]),
                coef2=float(parameters[2]) if len(parameters) == 3 else "",
                intercept_SE=float(math.sqrt(max(0., covariance[0, 0]))),
                n_points=len(n), dof=dof, rss=rss,
                rmse=float(math.sqrt(rss/len(n))),
                max_residual=float(np.max(np.abs(residual))),
                condition_number=float(singular[0]/singular[-1]))


def _match_candidates(rows, energy, c2, energy_tol):
    """Exact numerical coincidence in an already fixed subgroup block."""
    return [row for row in rows
            if row["C2"] == c2 and abs(row["energy"]-energy) <= energy_tol]


def _load_size(folder: Path, n: int, energy_tol: float, casimir_tol: float,
               quality_tolerances: dict):
    raw_path, parity_path = folder/"spectrum.tsv", folder/"parity.csv"
    raw = _read(raw_path, "\t")
    parity = [row for row in _read(parity_path) if row["window"] == "block"]
    config = tomllib.loads((folder/"coverage_run.toml").read_text(encoding="utf-8-sig"))
    if int(config["run"]["N"]) != n:
        raise ValueError(f"N mismatch in {folder}")
    parity_blocks = defaultdict(list)
    for line, row in enumerate(_read(parity_path), 1):
        if row["window"] != "block":
            continue
        copy = dict(row)
        copy["source_row"] = line
        parity_blocks[(int(row["sA"]), int(row["sB"]), int(row["L"]),
                       int(row["X"]))].append(copy)
    if len(parity) != len(raw):
        raise ValueError(f"{folder}: block-parity and raw-spectrum row counts differ")
    states = []
    used_parity = set()
    for line, row in enumerate(raw, 1):
        sa, sb, ell, exchange = (int(row[key]) for key in ("sA", "sB", "L", "X"))
        energy, c2_raw = float(row["energy"]), float(row["C2"])
        c2 = round(c2_raw)
        if abs(c2-c2_raw) > casimir_tol:
            raise ValueError(f"{folder}: noninteger Casimir at raw row {line}: {c2_raw}")
        matches = [p for p in parity_blocks[(sa, sb, ell, exchange)]
                   if abs(float(p["energy"])-energy) <= energy_tol
                   and abs(float(p["C2"])-c2) <= casimir_tol]
        if len(matches) != 1:
            raise ValueError(f"{folder}: parity join is not unique at raw row {line}")
        p = matches[0]
        if p["source_row"] in used_parity:
            raise ValueError(f"{folder}: reused parity row {p['source_row']}")
        used_parity.add(p["source_row"])
        physical_parity = int(p["P"])
        if physical_parity not in (-1, 1):
            raise ValueError(f"{folder}: physical parity is unresolved at row {line}")
        sid = f"N{n}:s{sa}_s{sb}:L{ell}:raw_i{int(p['index'])}:X{exchange:+d}"
        q = dict(N=n, g=float(config["run"]["g"]), raw_state_id=sid,
                 raw_spectrum_row=line, raw_source=f"N{n}:spectrum.tsv:row{line}",
                 parity_source=f"N{n}:parity.csv:row{p['source_row']}",
                 sector=f"s{sa}_s{sb}", sA=sa, sB=sb, L=ell, X=exchange,
                 raw_index=int(p["index"]), index=int(p["index"]),
                 parity_index=int(p["index"]), energy=energy, C2=c2,
                 C2_expectation=c2_raw, C2_rounding_error=abs(c2-c2_raw),
                 C2_res=float(row["C2_res"]), H_res=float(row["H_res"]),
                 P=physical_parity, P_raw=float(p["P_raw"]),
                 parity_res=float(p["residual"]),
                 parity_Delta=float(p["Delta"]),
                 converged=int(row["converged"]), sector_dim=int(row["sector_dim"]))
        q["raw_quality_pass"] = (
            q["H_res"] <= quality_tolerances["H_res"] and
            q["C2_res"] <= quality_tolerances["C2_res"] and
            q["parity_res"] <= quality_tolerances["parity_res"] and
            abs(abs(q["P_raw"])-1) <= quality_tolerances["P_expectation_error"])
        states.append(q)
    vacuum = min((r for r in states if (r["C2"], r["L"], r["P"]) == (0, 0, 1)),
                 key=lambda r: r["energy"])
    current = min((r for r in states if (r["C2"], r["L"], r["P"]) == (3, 1, 1)),
                  key=lambda r: r["energy"])
    alpha = 2/(current["energy"]-vacuum["energy"])
    for row in states:
        row["Delta"] = alpha*(row["energy"]-vacuum["energy"])
        row["Delta_normalization_difference"] = row["Delta"]-row["parity_Delta"]
    max_delta_error = max(abs(row["Delta_normalization_difference"]) for row in states)
    if max_delta_error > 1e-7:
        raise ValueError(f"{folder}: raw and accepted parity Delta disagree by {max_delta_error}")
    stress = min((r for r in states if (r["C2"], r["L"], r["P"]) == (0, 2, 1)),
                 key=lambda r: r["energy"])
    blocks = defaultdict(list)
    for row in states:
        blocks[(row["sA"], row["sB"], row["L"], row["X"])].append(row)
    frontiers = []
    for key, members in sorted(blocks.items()):
        dim = {r["sector_dim"] for r in members}
        if len(dim) != 1:
            raise ValueError(f"{folder}: inconsistent sector dimensions in {key}")
        complete = len(members) == next(iter(dim))
        frontiers.append(dict(N=n, sA=key[0], sB=key[1], L=key[2], X=key[3],
                              saved_count=len(members), sector_dim=next(iter(dim)),
                              entire_finite_block_saved=complete,
                              highest_saved_Delta=max(r["Delta"] for r in members),
                              highest_saved_energy=max(r["energy"] for r in members)))
    return states, frontiers, dict(
        N=n, g=float(config["run"]["g"]), raw_count=len(states),
        parity_block_count=len(parity), vacuum_energy=vacuum["energy"],
        current_energy=current["energy"], alpha_current=alpha,
        current_Delta=2., stress_Delta=stress["Delta"],
        stress_minus_3=stress["Delta"]-3,
        normalization_max_difference=max_delta_error,
        raw_quality_failure_count=sum(not r["raw_quality_pass"] for r in states),
        max_H_res=max(r["H_res"] for r in states),
        max_C2_res=max(r["C2_res"] for r in states),
        max_parity_res=max(r["parity_res"] for r in states),
        stress_interpretation="tuned_g_anchor_not_an_independent_exact_identity_test")


def _deduplicate(states, energy_tol):
    channels = defaultdict(list)
    for row in states:
        channels[(row["N"], row["C2"], row["L"], row["P"])].append(row)
    levels = []
    for (n, c2, ell, parity), rows in sorted(channels.items()):
        clusters = []
        for row in sorted(rows, key=lambda r: r["energy"]):
            if not clusters or row["energy"]-clusters[-1][0]["energy"] > energy_tol:
                clusters.append([row])
            else:
                clusters[-1].append(row)
        for rank, cluster in enumerate(clusters, 1):
            representative = min(cluster, key=lambda r: (r["sA"], r["sB"], r["raw_index"]))
            multiplicities = Counter((r["sA"], r["sB"]) for r in cluster)
            unresolved = max(multiplicities.values()) > 1
            tid = _track_id(c2, ell, parity, rank)
            reps = _irrep_candidates(c2)
            level = dict(N=n, g=representative["g"], track_id=tid,
                         level_id=f"N{n}|{tid}", C2=c2, L=ell, P=parity, rank=rank,
                         rep=_rep(c2), irrep_candidates="|".join(reps),
                         irrep_unambiguous=len(reps) == 1,
                         operator_key=_operator_key(c2, ell, parity, rank),
                         energy=representative["energy"], Delta=representative["Delta"],
                         canonical_raw_state_id=representative["raw_state_id"],
                         canonical_sector=representative["sector"],
                         canonical_raw_index=representative["raw_index"],
                         source_ids=";".join(r["raw_state_id"] for r in cluster),
                         source_rows=";".join(r["raw_source"] for r in cluster),
                         copies=len(cluster),
                         dedup_energy_spread=max(r["energy"] for r in cluster)-min(r["energy"] for r in cluster),
                         unresolved_same_block_degeneracy=unresolved,
                         raw_quality_pass=all(r["raw_quality_pass"] for r in cluster),
                         max_H_res=max(r["H_res"] for r in cluster),
                         max_C2_res=max(r["C2_res"] for r in cluster),
                         max_parity_res=max(r["parity_res"] for r in cluster),
                         identity_semantics="same_C2_L_trueP_energy_rank_not_cross_N_wavefunction_tracking")
            for raw in cluster:
                raw["track_id"] = tid
                raw["level_id"] = level["level_id"]
                raw["unresolved_same_block_degeneracy"] = unresolved
            levels.append(level)
    return levels


def _paper_matches(paper_dir, levels, rounding_tol):
    paper_path = paper_dir / "table_vi_paper_inventory.csv"
    if not paper_path.exists():
        alternative = paper_dir / "spectrum_coverage/table_vi_paper_inventory.csv"
        if alternative.exists():
            paper_path = alternative
        else:
            raise FileNotFoundError(paper_path)
    lookup = {(r["C2"], r["L"], r["P"], r["rank"]): r
              for r in levels if r["N"] == 10}
    matches = []
    by_track = {}
    for paper in _read(paper_path):
        c2 = REP_C2[paper["rep"]]
        key = c2, int(paper["paper_L"]), 1 if paper["paper_parity"] == "+" else -1, int(paper["paper_sector_energy_rank"])
        state = lookup.get(key)
        difference = state["Delta"]-float(paper["paper_Delta"]) if state else None
        agrees = bool(state and abs(difference) <= rounding_tol)
        unique = bool(state and state["irrep_unambiguous"] and not state["unresolved_same_block_degeneracy"])
        row = dict(paper)
        row.update(C2=c2, N10_track_id=state["track_id"] if state else "",
                   N10_level_id=state["level_id"] if state else "",
                   N10_Delta=state["Delta"] if state else "",
                   N10_paper_Delta_difference=difference if difference is not None else "",
                   N10_rounding_agrees=agrees, N10_irrep_unique=unique,
                   transfer_authorized=agrees and unique,
                   matching_basis="same_C2_L_verifiedP_raw_energy_rank_plus_printed_three_decimal_check")
        evidence = paper_evidence_fields(row)
        row.update({key: value for key, value in evidence.items() if key not in ("paper_id", "paper_PD")})
        row["paper_existence_matching_status"] = (
            "same_C2_L_P_rank_and_printed_rounding_match" if agrees else
            "same_C2_L_P_rank_but_printed_rounding_disagrees" if state else "no_N10_track_saved")
        matches.append(row)
        # Preserve generic existence even when irrep/rounding blocks transfer.
        if state:
            if state["track_id"] in by_track:
                raise ValueError(f"Two paper entries map to the same current state: {state['track_id']}")
            by_track[state["track_id"]] = row
    return matches, by_track, paper_path


def _kk_links(inputs_root, ns, states, energy_tol, sigma_tol, casimir_tol):
    blocks = defaultdict(list)
    for raw in states:
        blocks[(raw["N"], raw["sA"], raw["sB"], raw["L"])].append(raw)
    links = []
    for n in ns:
        folder = inputs_root/f"N{n}"
        coverage = {(int(r["sA"]), int(r["sB"]), int(r["L"]), int(r["C2"]), float(r["threshold"])): r
                    for r in _read(folder/"kk_channel_coverage.csv")}
        projected = {(r["pair"], int(r["L"]), int(r["C2"]), int(r["mode"]), float(r["threshold"])): r
                     for r in _read(folder/"kk_projected_states.csv")}
        for line, r in enumerate(_read(folder/"parity_kk.csv"), 1):
            sa, sb, ell, c2, mode = (int(r[k]) for k in ("sA", "sB", "L", "C2", "mode"))
            threshold, energy, sigma = float(r["threshold"]), float(r["energy"]), float(r["sigmaE"])
            parity = int(r["P"])
            sector = f"s{sa}_s{sb}"
            cov = coverage.get((sa, sb, ell, c2, threshold), {})
            proj = projected.get((sector, ell, c2, mode, threshold))
            if not proj or abs(float(proj["energy"])-energy) > energy_tol:
                raise ValueError(f"N{n}: KK projected and parity catalogs do not agree at row {line}")
            parity_ok = parity in (-1, 1) and abs(float(r["P_expectation"])-parity) <= 1e-6
            possible = _match_candidates(blocks[(n, sa, sb, ell)], energy, c2, energy_tol)
            possible = [raw for raw in possible if raw["P"] == parity]
            raw = possible[0] if len(possible) == 1 else None
            if sigma > sigma_tol:
                status = "unlinked_projected_energy_mixture"
            elif not parity_ok:
                status = "unlinked_projected_parity_unresolved"
            elif not raw:
                status = "unlinked_no_unique_same_block_exact_energy_state"
            elif raw["unresolved_same_block_degeneracy"]:
                status = "unlinked_raw_same_block_multiplicity_unresolved"
            else:
                status = "exact_pure_mode_raw_coincidence"
            linked = status == "exact_pure_mode_raw_coincidence"
            links.append(dict(N=n, sector=sector, sA=sa, sB=sb, L=ell, C2=c2, mode=mode,
                              label=f"kk_C2_{c2}_m{mode}", threshold=threshold, P=parity,
                              projected_energy=energy, projected_Delta=float(r["Delta"]),
                              sigmaE=sigma, K2=float(r["K2"]),
                              P_expectation=float(r["P_expectation"]),
                              kk_coverage_status=cov.get("status", "missing_coverage_record"),
                              kk_source_ids=cov.get("source_ids", ""),
                              kk_excluded_ids=cov.get("excluded_ids", ""),
                              kk_missing_L=cov.get("missing_L", ""),
                              irrep_types=cov.get("SO5_irrep_types", ""),
                              kk_source=f"N{n}:parity_kk.csv:row{line}",
                              raw_track_id=raw["track_id"] if linked else "",
                              raw_state_id=raw["raw_state_id"] if linked else "",
                              raw_energy=raw["energy"] if linked else "",
                              raw_Delta=raw["Delta"] if linked else "",
                              energy_link_difference=energy-raw["energy"] if linked else "",
                              link_status=status,
                              evidence_scope="finite_saved_K_action_diagnostic_not_conformal_family_certificate"))
    return links


def build_spectrum(inputs_root: Path, paper_dir: Path, out_dir: Path,
                   ns=tuple(range(5, 11)), fit_ns=tuple(range(6, 11)),
                   reference_windows=None, spectrum_delta_max=6.6,
                   paper_reference_max=5.5, stability_width=0.1,
                   energy_tol=1e-8, casimir_tol=1e-5, kk_sigma_tol=1e-8,
                   paper_rounding_tol=0.000500001, kk_threshold=0.25,
                   max_L=None, quality_tolerances=None):
    """Write reusable raw-spectrum, identity, exact-KK and fit audit tables.

    Main error = hypot(intercept SE, maximum reference-window linear shift).
    It is a fit/window diagnostic, not a statistical confidence interval.
    Model envelopes are separately reported and used for the width criterion.
    ns/fit_ns/windows are explicit so the same code accepts additional sizes.
    """
    inputs_root, paper_dir, out_dir = map(Path, (inputs_root, paper_dir, out_dir))
    out_dir.mkdir(parents=True, exist_ok=True)
    ns, fit_ns = tuple(sorted(set(map(int, ns)))), tuple(sorted(set(map(int, fit_ns))))
    if not set(fit_ns).issubset(ns) or len(fit_ns) < 4:
        raise ValueError("fit_ns must contain at least four sizes present in ns")
    if reference_windows is None:
        reference_windows = (tuple(range(5, 10)), tuple(range(7, 11)))
    reference_windows = tuple(tuple(sorted(set(map(int, w)))) for w in reference_windows)
    quality_tolerances = {"H_res": 1e-8, "C2_res": 1e-5,
                          "parity_res": 1e-6, "P_expectation_error": 1e-6,
                          **(quality_tolerances or {})}
    states, frontiers, calibrations = [], [], []
    for n in ns:
        raw, frontier, calibration = _load_size(inputs_root/f"N{n}", n, energy_tol,
                                               casimir_tol, quality_tolerances)
        states.extend(raw)
        frontiers.extend(frontier)
        calibrations.append(calibration)
    levels = _deduplicate(states, energy_tol)
    paper_matches, paper_by_track, paper_path = _paper_matches(paper_dir, levels, paper_rounding_tol)
    kk = _kk_links(inputs_root, ns, states, energy_tol, kk_sigma_tol, casimir_tol)
    by_track = defaultdict(dict)
    for row in levels:
        by_track[row["track_id"]][row["N"]] = row
    kk_by_track = defaultdict(list)
    for row in kk:
        if row["raw_track_id"] and abs(row["threshold"]-kk_threshold) <= 1e-12:
            kk_by_track[row["raw_track_id"]].append(row)
    fits, catalog = [], []
    for tid, points in sorted(by_track.items()):
        representative = points[max(points)]
        good_ns = {n for n, r in points.items()
                   if r["Delta"] <= spectrum_delta_max+1e-10 and r["raw_quality_pass"]
                   and not r["unresolved_same_block_degeneracy"]
                   and (max_L is None or r["L"] <= max_L)}
        common = set(ns).issubset(good_ns)
        common_fit = set(fit_ns).issubset(good_ns)
        core = CORE.get((representative["C2"], representative["L"], representative["P"], representative["rank"]), "")
        anchor = core in ("identity", "J", "stress")
        paper = paper_by_track.get(tid, {})
        evidence = paper_evidence_fields(paper)
        pd = evidence["paper_PD"]
        unique_irrep = representative["irrep_unambiguous"]
        identity_supported = bool(unique_irrep and (pd in ("P", "D") or anchor))
        if anchor:
            identity_status = "vacuum_or_current_or_tuned_stress_anchor"
        elif pd == "P":
            identity_status = "published_N10_primary_conditional_cross_N_rank_track"
        elif pd == "D":
            identity_status = "published_N10_descendant_conditional_cross_N_rank_track"
        elif paper and not evidence["paper_transfer_authorized"]:
            identity_status = "original_paper_exists_identity_transfer_unresolved"
        elif paper:
            identity_status = "paper_PD_blank_kept_unassigned"
        elif not unique_irrep:
            identity_status = "C2_ambiguous_irrep_unassigned"
        else:
            identity_status = "unassigned_raw_order_track"
        pure_kk_ns = sorted({r["N"] for r in kk_by_track[tid]})
        complete_kk_ns = sorted({r["N"] for r in kk_by_track[tid]
                                if r["kk_coverage_status"] == "finite_saved_window_complete_K_action"})
        row = dict(track_id=tid, operator_key=representative["operator_key"],
                   core_name=core, canonical_operator_name=representative["operator_key"],
                   parity_aware_name=parity_aware_name(representative["C2"], representative["L"], representative["P"], representative["rank"]),
                   name_basis="raw_rep_L_physical_parity_energy_rank_not_KK_mode",
                   C2=representative["C2"], rep=representative["rep"],
                   L=representative["L"], P=representative["P"], rank=representative["rank"],
                   irrep_candidates=representative["irrep_candidates"], irrep_unambiguous=unique_irrep,
                   sizes_present=";".join(map(str, sorted(points))),
                   sizes_inside_analysis_cut=";".join(map(str, sorted(good_ns))),
                   common_all_requested_N=common, common_fit_N=common_fit,
                   common_N5_10=set(range(5, 11)).issubset(good_ns),
                   common_N6_10=set(range(6, 11)).issubset(good_ns),
                   min_Delta=min(p["Delta"] for p in points.values()),
                   max_Delta=max(p["Delta"] for p in points.values()),
                   is_calibration_anchor=anchor,
                   **evidence,
                   paper_Delta=paper.get("paper_Delta", ""),
                   paper_N10_rounding_agrees=_truth(paper.get("N10_rounding_agrees", False)),
                   identity_status=identity_status, identity_supported=identity_supported,
                   conformal_family_parent="",
                   conformal_family_connection="published_PD_only_no_new_generator_connection_certified",
                   KK_threshold=kk_threshold,
                   KK_exact_pure_coincidence_sizes=";".join(map(str, pure_kk_ns)),
                   KK_complete_saved_action_sizes=";".join(map(str, complete_kk_ns)),
                   KK_exact_pure_all_requested_N=set(ns).issubset(pure_kk_ns),
                   KK_complete_saved_action_all_requested_N=set(ns).issubset(complete_kk_ns),
                   numerically_stable=False, linear_window_stable=False,
                   stable_identity_supported=False, stable_strict_main=False,
                   stable_supplement_only=False,
                   fit_quantity="raw_spectrum_Delta", error_unit="Delta", model_diff_unit="Delta",
                   model_diff="", quadratic_model_shift="", sqrt_model_shift="",
                   same_main_quadratic_intercept="", same_main_quadratic_SE="",
                   same_main_sqrt_intercept="", same_main_sqrt_SE="",
                   route_diff="", route_diff_status="not_applicable",
                   route_diff_included_in_err_main=False, sigma_Delta_included_in_err_main=False,
                   matching_scope="fixed_C2_L_physical_parity_raw_energy_rank_hypothesis_no_wavefunction_tracking")
        for n in ns:
            row[f"Delta_N{n}"] = points[n]["Delta"] if n in points else ""
            row[f"raw_state_ids_N{n}"] = points[n]["source_ids"] if n in points else ""
        if common_fit:
            windows = [("main", fit_ns)]
            for i, window in enumerate(reference_windows, 1):
                actual = tuple(n for n in window if n in good_ns)
                if len(actual) >= 4:
                    windows.append((f"reference_{i}", actual))
            if len(ns) >= 4 and common and ns not in [w for _, w in windows]:
                windows.append(("all_requested_N", ns))
            fitted = []
            for name, window in windows:
                for model in MODELS:
                    result = _fit(window, [points[n]["Delta"] for n in window], model)
                    result.update(track_id=tid, window=name, model=model,
                                  sizes=";".join(map(str, window)), **evidence,
                                  fit_quantity="raw_spectrum_Delta", error_unit="Delta",
                                  route_diff="", route_diff_status="not_applicable")
                    fits.append(result)
                    fitted.append(result)
            main = next(f for f in fitted if f["window"] == "main" and f["model"] == MODELS[0])
            refs = [f for f in fitted if f["window"].startswith("reference_") and f["model"] == MODELS[0]]
            shift = max((abs(f["intercept"]-main["intercept"]) for f in refs), default=None)
            linear_values = [f["intercept"] for f in fitted if f["model"] == MODELS[0]]
            inv_values = [f["intercept"] for f in fitted if f["model"] != MODELS[2]]
            all_values = [f["intercept"] for f in fitted]
            quad = next(f for f in fitted if f["window"] == "main" and f["model"] == MODELS[1])
            sqrt = next(f for f in fitted if f["window"] == "main" and f["model"] == MODELS[2])
            width = max(all_values)-min(all_values)
            numerical = width <= stability_width+1e-12
            row.update(Delta_infinity=main["intercept"], intercept_SE=main["intercept_SE"],
                       max_reference_linear_window_shift=shift,
                       err_main=math.hypot(main["intercept_SE"], shift) if shift is not None else "",
                       reference_linear_windows_count=len(refs),
                       main_model=MODELS[0], main_sizes=";".join(map(str, fit_ns)),
                       main_rmse=main["rmse"], main_dof=main["dof"],
                       quadratic_intercept=quad["intercept"],
                       quadratic_minus_main=quad["intercept"]-main["intercept"],
                       sqrt_intercept=sqrt["intercept"],
                       sqrt_minus_main=sqrt["intercept"]-main["intercept"],
                       linear_envelope_low=min(linear_values), linear_envelope_high=max(linear_values),
                       linear_envelope_width=max(linear_values)-min(linear_values),
                       inverseN_model_envelope_low=min(inv_values), inverseN_model_envelope_high=max(inv_values),
                       inverseN_model_envelope_width=max(inv_values)-min(inv_values),
                       model_window_envelope_low=min(all_values),
                       model_window_envelope_high=max(all_values), model_window_envelope_width=width,
                       numerically_stable=numerical,
                       linear_window_stable=max(linear_values)-min(linear_values) <= stability_width+1e-12,
                       stable_identity_supported=numerical and identity_supported,
                       stable_strict_main=numerical and identity_supported and common,
                       stable_supplement_only=numerical and identity_supported and not common,
                       uncertainty_interpretation="hypot_fit_SE_reference_linear_window_shift_not_statistical_CI")
            policy = extrapolate_delta({n: points[n]["Delta"] for n in good_ns},
                dict(sizes=list(ns), main_sizes=list(fit_ns),
                     window_sizes=[list(w) for w in reference_windows]))
            policy_intercept = policy.pop("lambda_3j_inf", None)
            if policy_intercept is not None and math.isfinite(float(policy_intercept)) and abs(float(policy_intercept)-main["intercept"]) > 1e-10*max(1.,abs(main["intercept"])):
                raise ValueError(f"Raw-spectrum shared fit policy disagrees for {tid}")
            row.update(policy)
        else:
            row["exclusion_reason"] = ";".join(f"N{n}_absent_outside_cut_or_failed_quality_or_degeneracy" for n in fit_ns if n not in good_ns)
        row["paper_identified_reference_subset"] = bool(common and identity_supported and paper
            and max(points[n]["Delta"] for n in ns) <= paper_reference_max+1e-10)
        catalog.append(row)
    catalog_lookup = {row["track_id"]: row for row in catalog}
    shared_fields = ("common_all_requested_N", "common_fit_N", "common_N5_10", "common_N6_10",
                     "numerically_stable", "linear_window_stable", "identity_status", "identity_supported",
                     "is_calibration_anchor", "stable_strict_main", "core_name", "canonical_operator_name",
                     "parity_aware_name", "name_basis", *PAPER_EVIDENCE_FIELDS)
    for row in levels:
        item = catalog_lookup[row["track_id"]]
        row.update({key: item[key] for key in shared_fields})
    for row in states:
        item = catalog_lookup[row["track_id"]]
        row["operator_key"] = item["operator_key"]
        row.update({key: item[key] for key in shared_fields})
    for row in kk:
        item = catalog_lookup.get(row["raw_track_id"])
        row["operator_key"] = item["operator_key"] if item else ""
        row.update({key: item[key] if item else "" for key in shared_fields})
        if not item:
            row.update(paper_evidence_fields())
        row["sigma_Delta"] = next(c["alpha_current"] for c in calibrations if c["N"] == row["N"])*row["sigmaE"]
        row["sigma_Delta_interpretation"] = "finite_N_energy_spread_not_fit_error"
        row["conformal_family_connection"] = "no_generator_family_connection_certified"
    tables = {
        "raw_states.csv": states, "raw_state_catalog.csv": states,
        "spectra_all.csv": levels, "catalog.csv": catalog,
        "spectra_common_N5_10.csv": [r for r in levels if r["common_N5_10"]],
        "spectra_common_N6_10.csv": [r for r in levels if r["common_N6_10"]],
        "common_tracks.csv": [r for r in catalog if r["common_all_requested_N"]],
        "common_tracks_supplement.csv": [r for r in catalog if r["common_fit_N"] and not r["common_all_requested_N"]],
        "stable.csv": [r for r in catalog if r["stable_strict_main"]],
        "stable_numerical.csv": [r for r in catalog if r["common_all_requested_N"] and r["numerically_stable"]],
        "stable_supplement.csv": [r for r in catalog if r["stable_supplement_only"]],
        "linear_window_stable.csv": [r for r in catalog if r["common_all_requested_N"] and r["linear_window_stable"]],
        "core_spectrum.csv": [r for r in catalog if r["core_name"]],
        "paper_identified_reference.csv": [r for r in catalog if r["paper_identified_reference_subset"]],
        "paper_identity_audit.csv": paper_matches, "kk_to_spectrum.csv": kk,
        "fit_variants.csv": fits, "calibration.csv": calibrations,
        "saved_block_frontiers.csv": frontiers,
    }
    for name, rows in tables.items():
        _save(out_dir/name, rows, ("track_id",) if not rows else ())
    manifest = []
    for n in ns:
        for name in ("spectrum.tsv", "parity.csv", "parity_kk.csv", "kk_channel_coverage.csv", "kk_projected_states.csv", "coverage_run.toml"):
            path = inputs_root/f"N{n}"/name
            manifest.append(dict(input=str(path.resolve()), bytes=path.stat().st_size,
                                 sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
    manifest.append(dict(input=str(paper_path.resolve()), bytes=paper_path.stat().st_size,
                         sha256=hashlib.sha256(paper_path.read_bytes()).hexdigest()))
    _save(out_dir/"spectrum_input_manifest.csv", manifest)
    strict = [r for r in catalog if r["common_all_requested_N"]]
    stable = tables["stable.csv"]
    summary = dict(status="completed", requested_N=list(ns), fit_N=list(fit_ns),
                   reference_windows=[list(w) for w in reference_windows],
                   spectrum_delta_max=spectrum_delta_max, paper_reference_max=paper_reference_max,
                   max_L=max_L, stability_width=stability_width, energy_tol=energy_tol,
                   kk_sigma_tol=kk_sigma_tol, kk_threshold=kk_threshold,
                   raw_rows=len(states), deduplicated_levels=len(levels), trajectories=len(catalog),
                   common_strict_tracks=len(strict), common_fit_tracks=sum(r["common_fit_N"] for r in catalog),
                   common_supplement_only_tracks=len(tables["common_tracks_supplement.csv"]),
                   stable_numerical_strict=len(tables["stable_numerical.csv"]),
                   stable_identity_supported_strict=len(stable),
                   stable_independent_identity_supported_strict=sum(not r["is_calibration_anchor"] for r in stable),
                   stable_primary_strict=sum(r["paper_PD"] == "P" and not r["is_calibration_anchor"] for r in stable),
                   stable_descendant_strict=sum(r["paper_PD"] == "D" for r in stable),
                   stable_unassigned_strict=sum(not r["identity_supported"] for r in tables["stable_numerical.csv"]),
                   stable_numerical_above_paper_reference_cut=sum(r["max_Delta"] > paper_reference_max+1e-10 for r in tables["stable_numerical.csv"]),
                   stable_supplement_only=len(tables["stable_supplement.csv"]),
                   linear_window_stable_strict=len(tables["linear_window_stable.csv"]),
                   paper_rows=len(paper_matches),
                   paper_N10_rounding_agrees=sum(r["N10_rounding_agrees"] for r in paper_matches),
                   paper_PD_transferred=sum(r["transfer_authorized"] and r["paper_PD"] in ("P", "D") for r in paper_matches),
                   paper_C2_ambiguity_blocked=sum(r["N10_rounding_agrees"] and not r["N10_irrep_unique"] for r in paper_matches),
                   generic_paper_entries_preserved=sum(r["generic_paper_exists"] for r in catalog),
                   generic_paper_identity_unresolved=sum(r["generic_paper_exists"] and not r["paper_transfer_authorized"] for r in catalog),
                   CFT_PD_certified=False,
                   kk_projected_modes=len(kk),
                   kk_exact_raw_links=sum(r["link_status"] == "exact_pure_mode_raw_coincidence" for r in kk),
                   kk_link_status_counts=dict(Counter(r["link_status"] for r in kk)),
                   core_spectrum=tables["core_spectrum.csv"],
                   normalization=calibrations,
                   model_error="err_main=hypot(intercept_SE,max_reference_linear_window_intercept_shift)",
                   model_stability="full_linear_quadratic_sqrt_window_intercept_envelope_width<=threshold",
                   interpretation=[
                       "Common means saved parity-aware energy-order intersection, not proven cross-N eigenstate identity.",
                       "Published P/D transfers require current N10 same-sector raw rank and printed Delta agreement; ambiguous Casimir irreps are blocked.",
                       "Blank paper P/D remains unassigned. No new primary or conformal-family identity is certified by KK or level spacing alone.",
                       "Mixed KK modes are not matched to raw energy neighbours. Pure links require same subgroup/C2/L/P and tight numerical E agreement.",
                       "The main SE/window diagnostic and model envelopes are not statistical confidence intervals.",
                       "Current normalizes Delta=2; stress near 3 is a tuned-g anchor and is excluded from independent counts.",
                       "All raw levels are retained; spectrum_delta_max only controls common/fit membership."])
    (out_dir/"spectrum_summary.json").write_text(json.dumps(summary, ensure_ascii=False, indent=2, allow_nan=False), encoding="utf-8")
    return summary


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs-root", required=True, type=Path)
    parser.add_argument("--paper-dir", required=True, type=Path)
    parser.add_argument("--out-dir", required=True, type=Path)
    parser.add_argument("--spectrum-delta-max", type=float, default=6.6)
    parser.add_argument("--stability-width", type=float, default=.1)
    args = parser.parse_args()
    print(json.dumps(build_spectrum(args.inputs_root, args.paper_dir, args.out_dir,
                                  spectrum_delta_max=args.spectrum_delta_max,
                                  stability_width=args.stability_width), ensure_ascii=False, indent=2))
