"""Conservative, bounded continuation of the frozen *raw* spectrum.

``build_catalogue(source)`` only reads the five frozen CSV inputs.  Energies in
the returned records are raw Delta, never the primary-mode eigenvalues.  The
continuation is deliberately independent of primary/descendant labels.

A catalogue row must have the identical N=7,8,9,10 physical IDs in forward and
reverse continuation using both 1/N and 1/sqrt(N) prediction.  The predictor is
the line through the last two available consecutive points (one-point startup
uses the last energy).  Hungarian assignment permits deaths and free births;
an edge with residual >= 0.3 cannot be selected.  Every edge admitted to the
fit must survive a global forbidden-edge alternative by total-cost gap > 0.05.
These gaps are assignment diagnostics conditional on that scheme's history,
not statistical uncertainty estimates or proof of adiabatic identity.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

CORE = (7, 8, 9, 10)
SIZES = (5, 6, 7, 8, 9, 10)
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
    else:
        subtype = "unresolved"
    return "U", subtype, None, None


def build_catalogue(source: Path) -> tuple[list[dict], dict]:
    """Return serializable raw-spectrum rows and an explicit exclusion audit.

    ``Ns``/``values`` are agreed raw identities available for display.
    ``classification_Ns`` is always [7,8,9,10]. ``Ns_fit`` additionally admits
    earlier points only while the same P identity / D family / U subtype holds
    and each additional edge's exact global gap exceeds 0.05 in all schemes.
    Fitting code must use ``Ns_fit`` rather than silently fitting every point.
    ``raw_ids`` and per-size labels make finite-N class changes inspectable.
    """
    source = Path(source)
    filenames = ("raw_levels_classified.csv", "raw_levels_all_copies.csv", "primaries_per_N.csv", "primary_modes_all_copies.csv", "primary_tracks.csv")
    frames = {name: pd.read_csv(source / name) for name in filenames}
    raw = frames[filenames[0]]
    raw = raw[raw.N.isin(SIZES)].copy()
    if raw.phys_level_key.duplicated().any():
        raise ValueError("raw physical IDs must be unique")
    if not np.isfinite(raw.Delta.to_numpy(dtype=float)).all():
        raise ValueError("raw Delta must be finite")
    primary_frame = frames[filenames[2]]
    if primary_frame.phys_id.duplicated().any():
        raise ValueError("frozen primary physical IDs must be unique")
    primary_by_id = {r["phys_id"]: r for r in primary_frame.to_dict("records")}
    primary_tracks_by_id = {str(r["track_id"]): r for r in frames[filenames[4]].to_dict("records")}
    copies_by_id = defaultdict(list)
    for row in frames[filenames[1]].to_dict("records"):
        copies_by_id[row["phys_level_key"]].append(row)
    modes_by_id = defaultdict(list)
    for row in frames[filenames[3]].to_dict("records"):
        modes_by_id[row["phys_id"]].append(row)
    rows = raw.to_dict("records")
    evidence_by_id = {
        r["phys_level_key"]: _copy_evidence(r, copies_by_id[r["phys_level_key"]], primary_by_id, primary_tracks_by_id, modes_by_id)
        for r in rows
    }
    sectors = defaultdict(lambda: defaultdict(list))
    for row in rows:
        sectors[(int(row["C2"]), int(row["L"]), int(row["P"]))][int(row["N"])].append(row)
    records = []
    exclusions = []
    all_diagnostics = []
    schemes = (("forward_1/N", False, 1.0), ("forward_1/sqrtN", False, 0.5),
               ("reverse_1/N", True, 1.0), ("reverse_1/sqrtN", True, 0.5))
    for sector, by_size in sorted(sectors.items()):
        runs = []
        for scheme, reverse, power in schemes:
            paths, diagnostics = _continue_sector(by_size, reverse, power)
            terminal = {p["points"][10]["phys_level_key"]: p for p in paths if 10 in p["points"]}
            runs.append(terminal)
            all_diagnostics.extend(dict(d, scheme=scheme, sector=list(sector)) for d in diagnostics)
        for terminal_row in sorted(by_size.get(10, []), key=lambda r: (r["Delta"], r["phys_level_key"])):
            terminal_id = terminal_row["phys_level_key"]
            paths = [run[terminal_id] for run in runs]
            signatures = [tuple(path["points"].get(n, {}).get("phys_level_key") for n in CORE) for path in paths]
            if any(None in signature for signature in signatures):
                exclusions.append({"raw_id_N10": terminal_id, "reason": "incomplete_core", "signatures": signatures})
                continue
            if len(set(signatures)) != 1:
                exclusions.append({"raw_id_N10": terminal_id, "reason": "scheme_or_direction_disagreement", "signatures": signatures})
                continue
            core_edges = [e for p in paths for e in p["edges"] if e["from_N"] in CORE and e["to_N"] in CORE]
            gaps = [e["alternative_gap"] for e in core_edges]
            if len(gaps) != 12:
                raise AssertionError("a four-point path must have three core edges per scheme")
            if min(gaps) <= MIN_ALTERNATIVE_GAP:
                exclusions.append({"raw_id_N10": terminal_id, "reason": "ambiguous_energy", "minimum_alternative_gap": float(min(gaps))})
                continue
            ns = list(CORE)
            # A point is displayable only when all four full paths agree on it.
            # Requiring a consecutive suffix prevents an unsupported bridge.
            for n in (6, 5):
                ids = [p["points"].get(n, {}).get("phys_level_key") for p in paths]
                if None in ids or len(set(ids)) != 1:
                    break
                ns.insert(0, n)
            points = {n: paths[0]["points"][n] for n in ns}
            evidence = {n: evidence_by_id[points[n]["phys_level_key"]] for n in ns}
            category, subtype, primary_track, family = _classify(points, evidence, CORE)
            all_edges = [dict(e, scheme=scheme[0]) for scheme, p in zip(schemes, paths)
                         for e in p["edges"] if e["from_N"] in ns and e["to_N"] in ns]
            gaps_by_pair = {}
            for n in ns[:-1]:
                pair_gaps = [e["alternative_gap"] for e in all_edges
                             if {e["from_N"], e["to_N"]} == {n, n + 1}]
                if len(pair_gaps) != 4:
                    raise AssertionError("each retained edge needs four scheme diagnostics")
                gaps_by_pair[n] = float(min(pair_gaps))
            fit_ns = list(CORE)
            for n in (6, 5):
                if n not in points:
                    break
                if _classify(points, evidence, [n, *fit_ns]) != (category, subtype, primary_track, family):
                    break
                if gaps_by_pair[n] <= MIN_ALTERNATIVE_GAP:
                    break
                fit_ns.insert(0, n)
            flags = sorted({f for n in ns for f in evidence[n]["flags"]})
            if any(_classify(points, evidence, [n, *CORE]) != (category, subtype, primary_track, family)
                   for n in ns if n not in CORE):
                flags.append("earlier_classification_differs")
            if any(gap <= MIN_ALTERNATIVE_GAP for n, gap in gaps_by_pair.items() if n < CORE[0]):
                flags.append("earlier_energy_ambiguous_display_only")
            if len(ns) < 6:
                flags.append("earlier_identity_unstable_or_missing")
            if category == "U":
                flags.append("unresolved_classification")
            fit_edges = [e for e in all_edges if e["from_N"] in fit_ns and e["to_N"] in fit_ns]
            record = {
                "C2": sector[0], "rep": str(terminal_row["rep"]), "L": sector[1], "P": sector[2],
                "category": category, "subtype": subtype, "Ns": ns, "Ns_fit": fit_ns,
                "classification_Ns": list(CORE),
                "values": {n: float(points[n]["Delta"]) for n in ns},
                "eps": {n: evidence[n]["eps"] for n in ns},
                "raw_ids": {n: points[n]["phys_level_key"] for n in ns},
                "labels": {n: evidence[n]["label"] for n in ns},
                "raw_classes": {n: str(points[n]["cls"]) for n in ns},
                "primary_track": primary_track,
                "parent_track": family[0] if family else None,
                "parent_level": family[1] if family else None,
                "copy_consistent": all(evidence[n]["copy_consistent"] for n in fit_ns),
                "copy_consistent_display": all(evidence[n]["copy_consistent"] for n in ns),
                "flags": flags,
                "match_max_cost": max(e["cost"] for e in all_edges),
                "core_match_max_cost": max(e["cost"] for e in core_edges),
                "minimum_alternative_gap": float(min(gaps)),
                "fit_minimum_alternative_gap": min(e["alternative_gap"] for e in fit_edges),
                "edge_minimum_alternative_gaps": {f"{n}-{n + 1}": gap for n, gap in gaps_by_pair.items()},
                "fit_edge_proofs": fit_edges,
                "parent_proofs": {n: evidence[n]["parent_proof"] for n in ns},
                "parent_proof_passes": {n: evidence[n]["parent_proof_passes"] for n in ns},
                "strict_D_parent_proof_all_fit": (all(evidence[n]["parent_proof_passes"] for n in fit_ns)
                                                   if category == "D" else None),
                "mode_ids": {n: evidence[n]["mode_id"] for n in ns},
                "mode_values": {n: evidence[n]["mode_Delta"] for n in ns},
                "mode_kappa_stable": {n: evidence[n]["mode_kappa_stable"] for n in ns},
            }
            records.append(record)
    records.sort(key=lambda r: (r["C2"], r["L"], r["P"], r["values"][10], r["raw_ids"][10]))
    for i, record in enumerate(records, 1):
        record["id"] = f"S{i:04d}"
    audit = {
        "source": str(source.resolve()), "inputs": {name: int(len(frame)) for name, frame in frames.items()},
        "parameters": {"sizes": list(SIZES), "classification_sizes": list(CORE), "max_jump": MAX_JUMP,
                       "minimum_alternative_gap": MIN_ALTERNATIVE_GAP, "minimum_weight": MIN_WEIGHT,
                       "schemes": [s[0] for s in schemes], "semantic_matching": False,
                       "assignment": "rectangular Hungarian; dummy death=0.3; free births",
                       "ambiguity": "exact global forbidden-edge total-cost gap conditional on predicted histories",
                       "D_parent_proof": "frozen track any_ambiguous=False; representative and all parent-mode copies in_window and stable_kappa_x3 at each fit N",
                       "eps": "maximum pairwise raw-copy Delta discrepancy"},
        "raw_levels_N10": int((raw.N == 10).sum()), "catalogue_count": len(records),
        "category_counts": dict(Counter(r["category"] for r in records)),
        "subtype_counts": dict(Counter(r["subtype"] for r in records)),
        "exclusion_counts": dict(Counter(e["reason"] for e in exclusions)),
        "exclusions": exclusions,
        "core_edge_diagnostics": [d for d in all_diagnostics if d["from_N"] in CORE and d["to_N"] in CORE],
        "all_edge_diagnostics": all_diagnostics,
        "earlier_energy_ambiguous_display_tracks": sum("earlier_energy_ambiguous_display_only" in r["flags"] for r in records),
        "validation": {"all_records_four_scheme_identical_core": True,
                       "all_records_global_alternative_gap_gt_0_05": all(r["minimum_alternative_gap"] > MIN_ALTERNATIVE_GAP for r in records),
                       "all_records_at_least_four_fit_points": all(len(r["Ns_fit"]) >= 4 for r in records),
                       "all_fit_edges_global_alternative_gap_gt_0_05": all(r["fit_minimum_alternative_gap"] > MIN_ALTERNATIVE_GAP for r in records),
                       "all_D_parent_proofs_pass_at_every_fit_N": all(r["strict_D_parent_proof_all_fit"] for r in records if r["category"] == "D"),
                       "all_P_D_fit_copies_consistent": all(r["copy_consistent"] for r in records if r["category"] in ("P", "D")),
                       "terminal_partition_complete": len(records) + len(exclusions) == int((raw.N == 10).sum())},
    }
    return records, audit
