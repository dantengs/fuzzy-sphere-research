"""N<=11 raw-spectrum screening from frozen v0.3.4 inputs; no fitting.

Adapted from publication_v2/raw_tracking.py. Four independent continuation
schemes are forward/reverse x 1/N and 1/sqrt(N), within (C2,L,P). A line through
the last two adjacent sizes predicts raw Delta; one-point startup is constant.
Exact rectangular Hungarian assignment permits dummy deaths and free births.
Every accepted edge has residual <0.3 and exact forbidden-edge alternative gap
>0.05 in all four schemes. Core N=7..11 must agree on every physical raw ID.

Energy/QN continuation is evidence for a reproducible level trajectory, not a
proof of the same operator. Frozen primary modes and raw energy levels are
separate objects. All reported spectrum values are raw Delta. P/D assignments
are KK-supported labels conditional on copied classification and frozen track
mapping, not exact conformal identifications or forced integer energy gaps.

Run: python raw_stable_tracking.py [--source FROZEN_DIR] [--output JSON_PATH]
Dependencies: numpy, pandas. No cluster access, new diagonalization or fitting.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

CORE = (7, 8, 9, 10, 11)
SIZES = (5, 6, 7, 8, 9, 10, 11)
MAX_JUMP = 0.3
MIN_ALTERNATIVE_GAP = 0.05
MIN_WEIGHT = 0.9


def _present(value: Any) -> bool:
    return value is not None and not pd.isna(value) and str(value) != ""


def _true(value: Any) -> bool:
    return str(value).lower() in ("true", "1", "1.0")


def _finite_ge(value: Any, bound: float) -> bool:
    return _present(value) and np.isfinite(float(value)) and float(value) >= bound


def _assignment(cost: np.ndarray) -> tuple[dict[int, int], float]:
    """Exact rectangular Hungarian shortest-augmenting-path assignment.

    There are always at least as many columns as rows because every row gets
    a dummy. This avoids a SciPy runtime requirement for the frozen analysis.
    """
    nr, nc = cost.shape
    if nr > nc:
        raise ValueError("assignment needs at least one column per row")
    u, v = np.zeros(nr + 1), np.zeros(nc + 1)
    p, way = np.zeros(nc + 1, dtype=int), np.zeros(nc + 1, dtype=int)
    for i in range(1, nr + 1):
        p[0] = i
        j0 = 0
        distance = np.full(nc + 1, np.inf)
        used = np.zeros(nc + 1, dtype=bool)
        while True:
            used[j0] = True
            i0 = p[j0]
            delta, j1 = np.inf, 0
            for j in range(1, nc + 1):
                if used[j]:
                    continue
                reduced = cost[i0 - 1, j - 1] - u[i0] - v[j]
                if reduced < distance[j]:
                    distance[j], way[j] = reduced, j0
                if distance[j] < delta:
                    delta, j1 = distance[j], j
            for j in range(nc + 1):
                if used[j]:
                    u[p[j]] += delta
                    v[j] -= delta
                else:
                    distance[j] -= delta
            j0 = j1
            if p[j0] == 0:
                break
        while True:
            j1 = way[j0]
            p[j0] = p[j1]
            j0 = j1
            if j0 == 0:
                break
    assignment = {int(p[j] - 1): j - 1 for j in range(1, nc + 1) if p[j] != 0}
    return assignment, float(sum(cost[i, j] for i, j in assignment.items()))


def _continue_sector(
    by_size: dict[int, list[dict]], reverse: bool, power: float
) -> tuple[list[dict], list[dict]]:
    order = tuple(reversed(SIZES)) if reverse else SIZES
    paths: list[dict] = []
    active: list[dict] = []
    diagnostics = []
    for n in order:
        targets = sorted(by_size.get(n, []), key=lambda r: (r["Delta"], r["phys_level_key"]))
        nt = len(targets)
        matched_targets = set()
        new_active = []
        if active:
            predictions = []
            for path in active:
                history = list(path["points"].items())
                n1, r1 = history[-1]
                pred = float(r1["Delta"])
                if len(history) > 1:
                    n0, r0 = history[-2]
                    x0, x1, x = n0 ** (-power), n1 ** (-power), n ** (-power)
                    pred += (float(r1["Delta"]) - float(r0["Delta"])) * (x - x1) / (x1 - x0)
                predictions.append(pred)
            real_cost = np.abs(np.array(predictions)[:, None] - np.array([r["Delta"] for r in targets])[None, :])
            # A rectangular matrix charges a dying path MAX_JUMP. Unused real
            # columns are free births; there is one dummy per source path.
            cost = np.full((len(active), nt + len(active)), MAX_JUMP, dtype=float)
            cost[:, :nt] = np.where(real_cost < MAX_JUMP, real_cost, 1e6)
            assignment, optimum = _assignment(cost)
            for i, path in enumerate(active):
                j = assignment[i]
                if j >= nt or real_cost[i, j] >= MAX_JUMP:
                    continue
                previous_n = next(reversed(path["points"]))
                edge = {
                    "from_N": int(previous_n), "to_N": n,
                    "from_id": path["points"][previous_n]["phys_level_key"],
                    "to_id": targets[j]["phys_level_key"],
                    "cost": float(real_cost[i, j]),
                    "alternative_gap": None,
                }
                alternative = cost.copy()
                alternative[i, j] = 1e6
                _, alternative_total = _assignment(alternative)
                edge["alternative_gap"] = max(0.0, alternative_total - optimum)
                diagnostics.append(edge)
                path["edges"].append(edge)
                path["points"][n] = targets[j]
                matched_targets.add(j)
                new_active.append(path)
        for j, row in enumerate(targets):
            if j not in matched_targets:
                path = {"points": {n: row}, "edges": []}
                paths.append(path)
                new_active.append(path)
        active = new_active
    return paths, diagnostics


def _copy_evidence(
    row: dict, copies: list[dict], primary_by_id: dict[str, dict],
    primary_tracks_by_id: dict[str, dict], modes_by_id: dict[str, list[dict]],
) -> dict:
    """Separate raw-label evidence from continuous-energy matching."""
    flags = []
    primary_track_ids = set(primary_tracks_by_id)
    classes = {str(c["cls"]) for c in copies}
    class_ok = bool(copies) and classes == {str(row["cls"])} and _true(row["copy_class_consistent"])
    expected_count = int(row["n_copies"])
    if len(copies) != expected_count:
        flags.append("copy_count_conflict")
        class_ok = False
    if not class_ok:
        flags.append("copy_class_conflict")
    epsilon = max((abs(float(c["Delta"]) - float(row["Delta"])) for c in copies), default=float("nan"))
    # Also expose pairwise spread: epsilon is the maximum copy-to-copy
    # discrepancy, a bound that does not depend on the chosen representative.
    if copies:
        epsilon = float(np.ptp([float(c["Delta"]) for c in copies]))
    mode_id = row.get("primary_mode_phys_id")
    primary = primary_by_id.get(str(mode_id), {}) if _present(mode_id) else {}
    raw_primary_track = str(row["primary_track"]) if _present(row.get("primary_track")) else None
    primary_identity_ok = (
        raw_primary_track in primary_track_ids
        and primary.get("track_id") == raw_primary_track
        and int(primary.get("N", -1)) == int(row["N"])
    )
    modes = modes_by_id.get(str(mode_id), []) if _present(mode_id) else []
    kappa_ok = bool(modes) and all(_true(m.get("stable_kappa_x3")) for m in modes)
    p_weight_ok = all(
        _finite_ge(c.get("w_primary_thr_lo"), MIN_WEIGHT)
        and _finite_ge(c.get("w_primary_thr_hi"), MIN_WEIGHT)
        for c in [row, *copies]
    )
    p_ok = (row["cls"] == "primary" and class_ok and primary_identity_ok
            and p_weight_ok and kappa_ok)
    if row["cls"] == "primary":
        if not primary_identity_ok:
            flags.append("primary_track_unresolved")
        if not p_weight_ok:
            flags.append("primary_threshold_sensitive")
        if not kappa_ok:
            flags.append("kappa_sensitive")
    families = []
    descendant_identity_ok = bool(copies)
    descendant_weight_ok = True
    descendant_parent_proof_ok = bool(copies)
    parent_proofs = []
    for c in [row, *copies]:
        parent = primary_by_id.get(str(c.get("parent_phys_id")), {})
        level = c.get("parent_level")
        parent_track = parent.get("track_id")
        if (c["cls"] != "descendant" or parent_track not in primary_track_ids
                or int(parent.get("N", -1)) != int(row["N"])
                or not _present(level) or float(level) < 1 or not float(level).is_integer()):
            descendant_identity_ok = False
        else:
            families.append((str(parent_track), int(level)))
        if not _finite_ge(c.get("parent_weight"), MIN_WEIGHT):
            descendant_weight_ok = False
        parent_modes = modes_by_id.get(str(c.get("parent_phys_id")), [])
        frozen_parent_track = primary_tracks_by_id.get(str(parent_track), {})
        track_unambiguous = (bool(frozen_parent_track)
                             and _present(frozen_parent_track.get("any_ambiguous"))
                             and not _true(frozen_parent_track["any_ambiguous"]))
        parent_in_window = (_true(parent.get("in_window")) and bool(parent_modes)
                            and all(_true(m.get("in_window")) for m in parent_modes))
        parent_kappa_stable = (_true(parent.get("stable_kappa_x3")) and bool(parent_modes)
                               and all(_true(m.get("stable_kappa_x3")) for m in parent_modes))
        proof_ok = track_unambiguous and parent_in_window and parent_kappa_stable
        descendant_parent_proof_ok = descendant_parent_proof_ok and proof_ok
        parent_proofs.append({
            "parent_phys_id": str(c.get("parent_phys_id")) if _present(c.get("parent_phys_id")) else None,
            "parent_track": str(parent_track) if _present(parent_track) else None,
            "track_unambiguous": bool(track_unambiguous),
            "in_window": bool(parent_in_window),
            "kappa_stable": bool(parent_kappa_stable),
            "parent_weight": float(c["parent_weight"]) if _present(c.get("parent_weight")) else None,
            "mode_copies_checked": len(parent_modes), "passes": bool(proof_ok),
        })
    family = families[0] if families and len(set(families)) == 1 else None
    d_ok = (row["cls"] == "descendant" and class_ok and descendant_identity_ok
            and descendant_weight_ok and descendant_parent_proof_ok and family is not None)
    if d_ok and _present(row.get("parent_track")) and row["parent_track"] != family[0]:
        d_ok = False
        flags.append("frozen_parent_track_conflict")
    if row["cls"] == "descendant" and not d_ok:
        flags.append("D_family_uncertain")
        if not descendant_weight_ok:
            flags.append("parent_weight_low")
        if not descendant_identity_ok or family is None:
            flags.append("parent_copy_family_unresolved_or_conflicting")
        if not descendant_parent_proof_ok:
            flags.append("parent_primary_proof_uncertain")
    label = "P" if p_ok else "D" if d_ok else "M" if row["cls"] == "mixed_primary_descendant" else "D?" if "descendant" in row["cls"] else "?"
    return {
        "P": bool(p_ok), "D": bool(d_ok), "primary_track": raw_primary_track,
        "family": family if d_ok else None, "label": label,
        "copy_consistent": bool(class_ok and (descendant_identity_ok and family is not None if row["cls"] == "descendant" else True)),
        "eps": epsilon, "flags": flags,
        "mode_id": str(mode_id) if _present(mode_id) else None,
        "mode_Delta": float(primary["Delta"]) if primary else None,
        "mode_kappa_stable": bool(kappa_ok),
        "parent_proof": parent_proofs if row["cls"] == "descendant" else [],
        "parent_proof_passes": bool(descendant_parent_proof_ok) if row["cls"] == "descendant" else None,
    }


def _classify(points: dict[int, dict], evidence: dict[int, dict], ns: tuple[int, ...] | list[int]) -> tuple[str, str, str | None, tuple | None]:
    ev = [evidence[n] for n in ns]
    if all(e["P"] for e in ev) and len({e["primary_track"] for e in ev}) == 1:
        return "P", "stable_primary", ev[0]["primary_track"], None
    if all(e["D"] for e in ev) and len({e["family"] for e in ev}) == 1:
        return "D", "single_D_family", None, ev[0]["family"]
    classes = {points[n]["cls"] for n in ns}
    if not all(e["copy_consistent"] for e in ev):
        subtype = "copy_conflict"
    elif any("kappa_sensitive" in e["flags"] for e in ev):
        subtype = "kappa_sensitive"
    elif len(classes) > 1:
        subtype = "P_D_changing" if classes <= {"primary", "descendant"} else "classification_changing"
    elif classes == {"mixed_primary_descendant"}:
        subtype = "mixed"
    elif classes == {"descendant_parent_unresolved"}:
        subtype = "D_parent_unresolved"
    elif classes == {"descendant"}:
        subtype = "D_family_uncertain"
    elif classes == {"primary"}:
        subtype = "primary_threshold_or_identity_uncertain"
    elif classes == {"nonprimary_no_family_coverage"}:
        subtype = "nonprimary_no_family_coverage"
    elif classes == {"nonprimary_partial_family_coverage"}:
        subtype = "nonprimary_partial_family_coverage"
    else:
        subtype = "unresolved"
    return "U", subtype, None, None


INPUT_NAMES = ("raw_levels_classified.csv", "raw_levels_all_copies.csv",
               "primaries_per_N.csv", "primary_modes_all_copies.csv", "primary_tracks.csv")
DEFAULT_SOURCE = Path(r"E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline\results\blind_v0.3.4_20261023")
SCHEMES = (("forward_1/N", False, 1.0), ("forward_1/sqrtN", False, 0.5),
           ("reverse_1/N", True, 1.0), ("reverse_1/sqrtN", True, 0.5))


def _clean(value: Any) -> Any:
    """Use JSON null, never NaN, for absent source evidence."""
    if isinstance(value, dict):
        return {str(k): _clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_clean(v) for v in value]
    if isinstance(value, np.generic):
        value = value.item()
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def build_catalogue(source: Path = DEFAULT_SOURCE) -> tuple[list[dict], dict]:
    """Return tracks and audit without fitting or writing any source files.

    ``Ns`` and ``values`` contain only the semantic-supported suffix.
    ``points`` also retains agreed earlier display-only points with explicit
    support flags. ``energy_supported_Ns`` ignores semantic class but still
    demands identical raw IDs and >0.05 edge gaps under all four schemes.
    """
    import hashlib

    source = Path(source)
    fingerprints = {name: hashlib.sha256((source / name).read_bytes()).hexdigest() for name in INPUT_NAMES}
    frames = {name: pd.read_csv(source / name) for name in INPUT_NAMES}
    raw = frames[INPUT_NAMES[0]]
    raw = raw[raw.N.isin(SIZES)].copy()
    if raw.phys_level_key.duplicated().any() or not np.isfinite(raw.Delta.to_numpy(dtype=float)).all():
        raise ValueError("raw physical IDs must be unique and raw Delta finite")
    primary_frame = frames[INPUT_NAMES[2]]
    if primary_frame.phys_id.duplicated().any():
        raise ValueError("primary physical IDs must be unique")
    primary_by_id = {r["phys_id"]: r for r in primary_frame.to_dict("records")}
    tracks_by_id = {str(r["track_id"]): r for r in frames[INPUT_NAMES[4]].to_dict("records")}
    copies_by_id, modes_by_id = defaultdict(list), defaultdict(list)
    for row in frames[INPUT_NAMES[1]].to_dict("records"):
        copies_by_id[row["phys_level_key"]].append(row)
    for row in frames[INPUT_NAMES[3]].to_dict("records"):
        modes_by_id[row["phys_id"]].append(row)
    rows = raw.to_dict("records")
    evidence_by_id = {r["phys_level_key"]: _copy_evidence(
        r, copies_by_id[r["phys_level_key"]], primary_by_id, tracks_by_id, modes_by_id) for r in rows}
    sectors = defaultdict(lambda: defaultdict(list))
    for row in rows:
        sectors[(int(row["C2"]), int(row["L"]), int(row["P"]))][int(row["N"])].append(row)

    def point_payload(row: dict, evidence: dict, semantic: bool, energy: bool) -> dict:
        mode_id = row.get("primary_mode_phys_id")
        mode = primary_by_id.get(str(mode_id), {}) if _present(mode_id) else {}
        track = tracks_by_id.get(str(mode.get("track_id")), {})
        copies = copies_by_id[row["phys_level_key"]]
        failures = list(evidence["flags"])
        if row["cls"] in ("nonprimary_no_family_coverage", "nonprimary_partial_family_coverage"):
            failures.append(str(row["cls"]))
        if row["cls"] == "mixed_primary_descendant":
            failures.append("mixed_primary_descendant_not_a_single_PD_assignment")
        parent = primary_by_id.get(str(row.get("parent_phys_id")), {})
        parent_id = row.get("parent_phys_id")
        parent_modes = modes_by_id.get(str(parent_id), []) if _present(parent_id) else []
        threshold_checks = {
            "raw_w_primary_thr_lo": row.get("w_primary_thr_lo"),
            "raw_w_primary_thr_hi": row.get("w_primary_thr_hi"),
            "raw_and_copies_primary_thresholds_ge_0_9": all(
                _finite_ge(c.get("w_primary_thr_lo"), MIN_WEIGHT)
                and _finite_ge(c.get("w_primary_thr_hi"), MIN_WEIGHT) for c in [row, *copies]),
            "raw_and_copies_parent_weight_ge_0_9": all(
                _finite_ge(c.get("parent_weight"), MIN_WEIGHT) for c in [row, *copies]),
        }
        return {
            "N": int(row["N"]), "phys_level_key": row["phys_level_key"],
            "raw_Delta": float(row["Delta"]), "raw_energy": float(row["energy"]),
            "raw_classification": str(row["cls"]), "short_label": evidence["label"],
            "semantic_supported": semantic, "energy_supported": energy,
            "display_only": not semantic, "semantic_failure_reasons": failures,
            "raw_source": row, "raw_copies": copies,
            "copy_evidence": {"expected_copies": int(row["n_copies"]), "actual_copies": len(copies),
                              "consistent": evidence["copy_consistent"],
                              "class_consistent": _true(row["copy_class_consistent"]),
                              "max_pairwise_raw_Delta_discrepancy": evidence["eps"]},
            "threshold_evidence": threshold_checks,
            "primary_evidence": {
                "accepted_as_P": evidence["P"], "frozen_primary_track": evidence["primary_track"],
                "frozen_primary_blind_name": row.get("primary_blind_name"),
                "mode_phys_id": evidence["mode_id"],
                "mode_Delta_separate_from_raw": evidence["mode_Delta"],
                "kappa_stable_all_mode_copies": evidence["mode_kappa_stable"],
                "frozen_track_any_ambiguous": track.get("any_ambiguous"),
                "mode_source": mode, "mode_copies": modes_by_id.get(str(mode_id), []),
            },
            "parent_evidence": {
                "accepted_as_D": evidence["D"], "family": evidence["family"],
                "frozen_parent_track": row.get("parent_track"),
                "frozen_parent_blind_name": row.get("parent_blind_name"),
                "parent_mode_phys_id": parent_id, "parent_level": row.get("parent_level"),
                "parent_weight": row.get("parent_weight"), "proofs": evidence["parent_proof"],
                "strict_parent_proof_passes": evidence["parent_proof_passes"],
                "parent_mode_source": parent, "parent_mode_copies": parent_modes,
                "raw_minus_parent_mode_Delta": (float(row["Delta"]) - float(parent["Delta"])) if parent else None,
                "integer_gap_imposed": False,
            },
        }

    records, exclusions, diagnostics = [], [], []
    for sector, by_size in sorted(sectors.items()):
        runs = []
        for scheme, reverse, power in SCHEMES:
            paths, edges = _continue_sector(by_size, reverse, power)
            runs.append({p["points"][SIZES[-1]]["phys_level_key"]: p for p in paths if SIZES[-1] in p["points"]})
            diagnostics.extend(dict(e, scheme=scheme, sector=list(sector)) for e in edges)
        for terminal in sorted(by_size.get(SIZES[-1], []), key=lambda r: (r["Delta"], r["phys_level_key"])):
            paths = [run[terminal["phys_level_key"]] for run in runs]
            signatures = [tuple(p["points"].get(n, {}).get("phys_level_key") for n in CORE) for p in paths]
            reason = "incomplete_core" if any(None in s for s in signatures) else "scheme_or_direction_disagreement" if len(set(signatures)) != 1 else None
            core_edges = [dict(e, scheme=scheme[0]) for scheme, p in zip(SCHEMES, paths)
                          for e in p["edges"] if e["from_N"] in CORE and e["to_N"] in CORE]
            if reason is None:
                if len(core_edges) != len(SCHEMES) * (len(CORE) - 1):
                    raise AssertionError("all four schemes need every core edge")
                if min(e["alternative_gap"] for e in core_edges) <= MIN_ALTERNATIVE_GAP:
                    reason = "ambiguous_energy"
            if reason:
                exclusions.append({"raw_id_N11": terminal["phys_level_key"], "reason": reason,
                                   "terminal_raw_source": terminal,
                                   "core_signatures_by_scheme": {s[0]: sig for s, sig in zip(SCHEMES, signatures)},
                                   "available_core_edge_proofs": core_edges,
                                   "terminal_classification_evidence": evidence_by_id[terminal["phys_level_key"]]})
                continue
            display_ns = list(CORE)
            earlier_status = {}
            for n in reversed(SIZES[:SIZES.index(CORE[0])]):
                ids = [p["points"].get(n, {}).get("phys_level_key") for p in paths]
                agrees = None not in ids and len(set(ids)) == 1
                earlier_status[n] = {"four_scheme_ids": {s[0]: key for s, key in zip(SCHEMES, ids)},
                                     "four_scheme_identity_agrees": agrees}
            for n in reversed(SIZES[:SIZES.index(CORE[0])]):
                if not earlier_status[n]["four_scheme_identity_agrees"]:
                    break
                display_ns.insert(0, n)
            points = {n: paths[0]["points"][n] for n in display_ns}
            evidence = {n: evidence_by_id[points[n]["phys_level_key"]] for n in display_ns}
            category, subtype, primary_track, family = _classify(points, evidence, CORE)
            edges = [dict(e, scheme=scheme[0]) for scheme, p in zip(SCHEMES, paths)
                     for e in p["edges"] if e["from_N"] in display_ns and e["to_N"] in display_ns]
            pair_gaps = {}
            for n in display_ns[:-1]:
                pair = [e for e in edges if {e["from_N"], e["to_N"]} == {n, n + 1}]
                if len(pair) != len(SCHEMES):
                    raise AssertionError("every agreed adjacent edge needs four schemes")
                pair_gaps[n] = min(e["alternative_gap"] for e in pair)
            energy_ns, semantic_ns = list(CORE), list(CORE)
            for n in reversed(SIZES[:SIZES.index(CORE[0])]):
                if n not in points or pair_gaps[n] <= MIN_ALTERNATIVE_GAP:
                    break
                energy_ns.insert(0, n)
            for n in reversed(SIZES[:SIZES.index(CORE[0])]):
                if n not in energy_ns or _classify(points, evidence, [n, *semantic_ns]) != (category, subtype, primary_track, family):
                    break
                semantic_ns.insert(0, n)
            flags = sorted({f for n in display_ns for f in evidence[n]["flags"]})
            if any(n not in semantic_ns for n in display_ns):
                flags.append("earlier_points_display_only")
            if len(display_ns) < len(SIZES):
                flags.append("earlier_identity_unstable_or_missing")
            if any(pair_gaps[n] <= MIN_ALTERNATIVE_GAP for n in pair_gaps if n < CORE[0]):
                flags.append("earlier_energy_ambiguous_display_only")
            if category == "U":
                flags.append("PD_unresolved_not_a_confirmed_operator")
            rep_ambiguous = any("{" in str(points[n]["rep"]) or "|" in str(points[n]["rep"]) for n in display_ns)
            if rep_ambiguous:
                flags.append("SO5_rep_not_unique_from_C2")
            payloads = {n: point_payload(points[n], evidence[n], n in semantic_ns, n in energy_ns) for n in display_ns}
            for n in display_ns:
                if n not in semantic_ns:
                    if n not in energy_ns:
                        payloads[n]["semantic_failure_reasons"].append("outside_global_gap_supported_energy_suffix")
                    if _classify(points, evidence, [n, *CORE]) != (category, subtype, primary_track, family):
                        payloads[n]["semantic_failure_reasons"].append("earlier_semantic_class_or_track_differs_from_core")
                    if n in energy_ns and n not in semantic_ns and not payloads[n]["semantic_failure_reasons"]:
                        payloads[n]["semantic_failure_reasons"].append("outside_consecutive_semantic_supported_suffix")
            semantic_edges = [e for e in edges if e["from_N"] in semantic_ns and e["to_N"] in semantic_ns]
            observed_primary_tracks = {n: evidence[n]["primary_track"] for n in display_ns}
            joinable_primary = category == "P" and len({observed_primary_tracks[n] for n in semantic_ns}) == 1
            if category == "P" and not joinable_primary:
                flags.append("primary_frozen_track_changes_do_not_join_OPE")
            primary_name = (tracks_by_id.get(str(primary_track), {}).get("blind_name") if primary_track else None)
            parent_name = (tracks_by_id.get(str(family[0]), {}).get("blind_name") if family else None)
            record = {
                "C2": sector[0], "rep": str(terminal["rep"]), "L": sector[1], "P": sector[2],
                "rep_ambiguous": rep_ambiguous, "category": category, "subtype": subtype,
                "identity_grade": "KK_supported_primary_trajectory" if category == "P" else "KK_supported_descendant_family_trajectory" if category == "D" else "energy_QN_level_trajectory_PD_unresolved",
                "strict_same_operator_proven": False,
                "identity_limitations": ["four_scheme_energy_QN_continuation_is_not_same_operator_proof",
                                         "no_cross_N_wavefunction_or_operator_overlap_was_used"],
                "Ns": semantic_ns, "semantic_supported_Ns": semantic_ns,
                "energy_supported_Ns": energy_ns, "display_Ns": display_ns, "classification_Ns": list(CORE),
                "values": {n: float(points[n]["Delta"]) for n in semantic_ns},
                "raw_ids": {n: points[n]["phys_level_key"] for n in semantic_ns},
                "eps": {n: evidence[n]["eps"] for n in semantic_ns},
                "labels": {n: evidence[n]["label"] for n in semantic_ns},
                "points": payloads, "earlier_identity_status": earlier_status,
                "primary_track": primary_track, "primary_blind_name": primary_name,
                "primary_track_by_N": observed_primary_tracks,
                "primary_track_constant_on_usable_Ns": joinable_primary,
                "primary_OPE_join_allowed": joinable_primary,
                "parent_track": family[0] if family else None, "parent_level": family[1] if family else None,
                "parent_blind_name": parent_name,
                "strict_D_parent_proof_all_usable": all(evidence[n]["parent_proof_passes"] for n in semantic_ns) if category == "D" else None,
                "copy_consistent": all(evidence[n]["copy_consistent"] for n in semantic_ns),
                "copy_consistent_display": all(evidence[n]["copy_consistent"] for n in display_ns),
                "flags": flags, "match_max_cost": max(e["cost"] for e in semantic_edges),
                "minimum_core_alternative_gap": min(e["alternative_gap"] for e in core_edges),
                "minimum_usable_alternative_gap": min(e["alternative_gap"] for e in semantic_edges),
                "edge_minimum_alternative_gaps": {f"{n}-{n + 1}": gap for n, gap in pair_gaps.items()},
                "edge_proofs": edges,
                "coverage": {"identity_agrees_5_11": list(SIZES) == display_ns,
                             "identity_agrees_6_11": all(n in display_ns for n in SIZES[1:]),
                             "energy_supported_5_11": list(SIZES) == energy_ns,
                             "energy_supported_6_11": all(n in energy_ns for n in SIZES[1:]),
                             "semantic_supported_5_11": list(SIZES) == semantic_ns,
                             "semantic_supported_6_11": all(n in semantic_ns for n in SIZES[1:])},
            }
            records.append(record)
    records.sort(key=lambda r: (r["C2"], r["L"], r["P"], r["values"][SIZES[-1]], r["raw_ids"][SIZES[-1]]))
    for i, record in enumerate(records, 1):
        record["id"] = f"S{i:04d}"
    unchanged = fingerprints == {name: hashlib.sha256((source / name).read_bytes()).hexdigest() for name in INPUT_NAMES}
    validation = {
        "frozen_input_hashes_unchanged": unchanged,
        "all_records_five_core_points": all(all(n in r["Ns"] for n in CORE) for r in records),
        "all_usable_edges_global_gap_gt_0_05": all(r["minimum_usable_alternative_gap"] > MIN_ALTERNATIVE_GAP for r in records),
        "all_usable_matches_residual_lt_0_3": all(r["match_max_cost"] < MAX_JUMP for r in records),
        "all_D_parent_proofs_pass_at_each_usable_N": all(r["strict_D_parent_proof_all_usable"] for r in records if r["category"] == "D"),
        "all_P_frozen_tracks_constant_for_OPE_join": all(r["primary_OPE_join_allowed"] for r in records if r["category"] == "P"),
        "N11_terminal_partition_complete": len(records) + len(exclusions) == int((raw.N == SIZES[-1]).sum()),
        "no_strict_same_operator_claims": all(not r["strict_same_operator_proven"] for r in records),
    }
    if not all(validation.values()):
        raise AssertionError(validation)
    audit = {
        "source": str(source.resolve()), "input_rows": {name: len(frame) for name, frame in frames.items()},
        "input_sha256": fingerprints, "parameters": {
            "sizes": list(SIZES), "core": list(CORE), "schemes": [s[0] for s in SCHEMES],
            "max_match_residual_exclusive": MAX_JUMP, "min_global_alternative_gap_exclusive": MIN_ALTERNATIVE_GAP,
            "primary_and_parent_weight_minimum": MIN_WEIGHT,
            "assignment": "exact rectangular Hungarian, dummy death cost 0.3, free births",
            "alternative_gap": "exact global total-cost increase after forbidding that edge, conditional on predicted histories",
            "grouping": ["C2", "L", "P"], "semantic_matching_used": False,
            "classification_sizes": list(CORE), "integer_energy_gap_imposed": False, "fitting_performed": False,
        },
        "raw_rows_per_N": {int(n): int(count) for n, count in raw.groupby("N").size().items()},
        "catalogue_count": len(records), "category_counts": dict(Counter(r["category"] for r in records)),
        "subtype_counts": dict(Counter(r["subtype"] for r in records)),
        "usable_suffix_counts": dict(Counter(";".join(map(str, r["Ns"])) for r in records)),
        "coverage_counts": {key: sum(r["coverage"][key] for r in records) for key in records[0]["coverage"]} if records else {},
        "rep_ambiguous_count": sum(r["rep_ambiguous"] for r in records),
        "exclusion_counts": dict(Counter(e["reason"] for e in exclusions)), "exclusions": exclusions,
        "all_edge_diagnostics": diagnostics, "validation": validation,
    }
    return _clean(records), _clean(audit)


def main() -> None:
    import argparse
    import json
    from datetime import datetime, timezone

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=DEFAULT_SOURCE)
    parser.add_argument("--output", type=Path, default=Path(__file__).with_name("raw_stable_catalogue.json"))
    args = parser.parse_args()
    records, audit = build_catalogue(args.source)
    payload = {"schema_version": "raw_stable_spectrum_v0.3.4_1",
               "generated_utc": datetime.now(timezone.utc).isoformat(),
               "description": "N5..11 raw-level trajectories stable on N7..11 under four energy/QN schemes; P/D labels are stronger KK evidence, U remains PD unresolved; no fitting",
               "main_table_contract": "Use records[].Ns and values only. Earlier points outside Ns are display-only evidence. Frozen primary modes are separate from raw levels.",
               "audit": audit, "records": records}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(payload, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({"output": str(args.output.resolve()), "catalogue_count": len(records),
                      "category_counts": audit["category_counts"], "coverage_counts": audit["coverage_counts"],
                      "validation": audit["validation"]}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()


