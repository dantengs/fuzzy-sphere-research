"""Independent per-copy N12 raw-weight gate replay; no KK solve or fitting.

The manual scalar classifier is checked against an isolated AST of the live
v0.3.5 source decision tree. Physical aggregation is the exact isolated source
AST from blindpd/run.py: class priority then descending primary weight selects
one complete row, while the distinct copy classes are retained. No numerical
paper/reference labels or OPE values are inputs to this check.

Run with the bundled Python, numpy and pandas. Optional --compare-run090 and
--compare-run085 compare later KK pipeline runs without modifying those runs.
"""
from __future__ import annotations

import argparse
import ast
from collections import Counter
from copy import deepcopy
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

DEFAULT_PACKAGE = Path(r"E:\CodeXFiles\fuzzy sphere计算优化\analysis\N12_Lle3_preliminary_20261025")
DEFAULT_CODE = Path(r"E:\CodeXFiles\fuzzy sphere计算优化\analysis\blind_pd_pipeline\blindpd")
GATES = (0.90, 0.85)


def clean(value: Any) -> Any:
    if isinstance(value, dict):
        return {str(k): clean(v) for k, v in value.items()}
    if isinstance(value, (tuple, list)):
        return [clean(v) for v in value]
    if isinstance(value, np.generic):
        value = value.item()
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def present(value: Any) -> bool:
    return value is not None and not pd.isna(value)


def classify_copy(row: dict, wcut: float) -> str:
    """Manual independent replay, preserving source branch priority and >=."""
    g = bool(row["guarded"])
    wP, wD = float(row["w_primary"]), float(row["w_descendant"])
    if g and wP >= wcut:
        return "primary"
    if wD >= wcut:
        return "descendant"
    if not g:
        return "unclassifiable_not_KK_source" if not present(row["block_index"]) else "unclassifiable_unguarded"
    if wP <= 1 - wcut:
        return "nonprimary_no_family_coverage" if wD <= 0.3 else "nonprimary_partial_family_coverage"
    return "mixed_primary_descendant"


def load_source_rules(code: Path):
    spectrum_text = (code / "spectrum.py").read_text(encoding="utf-8")
    run_text = (code / "run.py").read_text(encoding="utf-8")
    spectrum_ast, run_ast = ast.parse(spectrum_text), ast.parse(run_text)
    decisions = [n for n in ast.walk(spectrum_ast) if isinstance(n, ast.If)
                 and ast.unparse(n.test) == "g and wP >= wcut"]
    if len(decisions) != 1:
        raise ValueError("source classifier decision tree not uniquely recognized")
    decision = decisions[0]
    classify_function = ast.FunctionDef(
        name="source_classifier", args=ast.arguments(posonlyargs=[], args=[ast.arg(arg=x) for x in ("g", "wP", "wD", "ib", "wcut")],
                                                     vararg=None, kwonlyargs=[], kw_defaults=[], kwarg=None, defaults=[]),
        body=[deepcopy(decision), ast.Return(value=ast.Name(id="cls", ctx=ast.Load()))], decorator_list=[])
    cls_order = None
    for n in run_ast.body:
        if isinstance(n, ast.Assign) and any(isinstance(t, ast.Name) and t.id == "CLS_ORDER" for t in n.targets):
            cls_order = ast.literal_eval(n.value)
    main = next(n for n in run_ast.body if isinstance(n, ast.FunctionDef) and n.name == "main")
    start = next(i for i, n in enumerate(main.body) if ast.unparse(n).startswith("raw['_r'] ="))
    end = next(i for i, n in enumerate(main.body[start:], start) if ast.unparse(n).startswith("raw_phys['gate_band'] ="))
    aggregation_nodes = deepcopy(main.body[start:end + 1])
    aggregate_function = ast.FunctionDef(
        name="source_aggregate", args=ast.arguments(posonlyargs=[], args=[ast.arg(arg="raw")], vararg=None,
                                                    kwonlyargs=[], kw_defaults=[], kwarg=None, defaults=[]),
        body=aggregation_nodes + [ast.Return(value=ast.Name(id="raw_phys", ctx=ast.Load()))], decorator_list=[])
    namespace = {"pd": pd, "np": np, "CLS_ORDER": cls_order}
    module = ast.fix_missing_locations(ast.Module(body=[classify_function, aggregate_function], type_ignores=[]))
    exec(compile(module, "<isolated-source-classifier-and-aggregation>", "exec"), namespace)
    return namespace["source_classifier"], namespace["source_aggregate"], {
        "classification_decision_tree": ast.unparse(decision), "CLS_ORDER": cls_order,
        "physical_aggregation": "\n".join(ast.unparse(n) for n in aggregation_nodes),
        "source_lines": {"spectrum_classifier": decision.lineno,
                         "run_aggregation_start": main.body[start].lineno,
                         "run_aggregation_end": main.body[end].lineno},
    }


def family(row: dict, primary_info: dict) -> dict | None:
    if row["cls"] != "descendant":
        return None
    parent_id = row.get("parent_phys_id")
    primary = primary_info.get(str(parent_id), {}) if present(parent_id) else {}
    return {"parent_pid": row.get("parent_pid"), "parent_phys_id": parent_id,
            "parent_level": row.get("parent_level"), "parent_weight": row.get("parent_weight"),
            "parent_track": primary.get("track_id"), "parent_blind_name": primary.get("blind_name")}


def compare_pipeline(path: Path, expected_copies: pd.DataFrame, expected_phys: pd.DataFrame) -> dict:
    """Optional comparison against later main-line KK replay outputs."""
    actual_copies = pd.read_csv(path / "raw_levels_all_copies.csv")
    actual_phys = pd.read_csv(path / "raw_levels_classified.csv")
    actual_copies, actual_phys = actual_copies[actual_copies.N == 12], actual_phys[actual_phys.N == 12]
    key = ["phys_level_key", "block", "L", "basis", "basis_index"]
    comparison = {}
    for name, expected, actual, join in (("copies", expected_copies, actual_copies, key),
                                         ("physical", expected_phys, actual_phys, ["phys_level_key"])):
        if expected.duplicated(join).any() or actual.duplicated(join).any():
            raise ValueError(f"non-unique comparison keys in {name}")
        e, a = expected.set_index(join), actual.set_index(join)
        common = e.index.intersection(a.index)
        mismatches = []
        for idx in common:
            er, ar = e.loc[idx], a.loc[idx]
            changes = {}
            for column in ("cls", "parent_phys_id", "parent_level", "guarded", "w_primary", "w_descendant", "parent_weight", "classes", "copy_class_consistent"):
                if column not in er or column not in ar:
                    continue
                x, y = er[column], ar[column]
                both_missing = not present(x) and not present(y)
                equal = both_missing or (present(x) and present(y) and (abs(float(x) - float(y)) <= 1e-11 if isinstance(x, (float, np.floating)) and isinstance(y, (float, np.floating)) else x == y))
                if not equal:
                    changes[column] = {"independent": x, "pipeline": y}
            if changes:
                mismatches.append({"key": idx if isinstance(idx, tuple) else [idx], "changes": changes})
        comparison[name] = {"independent_rows": len(e), "pipeline_rows": len(a),
                            "missing_in_pipeline": e.index.difference(a.index).tolist(),
                            "extra_in_pipeline": a.index.difference(e.index).tolist(), "mismatches": mismatches}
    return clean({"run": str(path.resolve()), "comparison": comparison,
                  "matches": all(not x["missing_in_pipeline"] and not x["extra_in_pipeline"] and not x["mismatches"] for x in comparison.values())})


def build_check(package: Path, code: Path, comparison_paths: dict[float, Path] | None = None) -> dict:
    results = package / "03_blind_results_dev_env"
    input_names = ("N12_raw_levels_all_copies.csv", "N12_raw_levels_classified.csv",
                   "N12_primary_modes_all_copies.csv", "N12_primaries_per_N.csv", "blind_v6.json", "gates_N12.json")
    paths = [results / n for n in input_names] + [code / n for n in ("spectrum.py", "run.py", "__init__.py")]
    hashes = {str(p.resolve()): sha(p) for p in paths}
    source_classifier, aggregate, rules = load_source_rules(code)
    raw = pd.read_csv(results / input_names[0])
    baseline = pd.read_csv(results / input_names[1])
    modes = pd.read_csv(results / input_names[2])
    prim = pd.read_csv(results / input_names[3])
    original_cfg = json.loads((results / "blind_v6.json").read_text(encoding="utf-8"))
    original_gates = json.loads((results / "gates_N12.json").read_text(encoding="utf-8"))
    if set(raw.N) != {12}:
        raise ValueError("input must contain N12 only")
    if modes.duplicated(["N", "pid"]).any():
        raise ValueError("parent pid to primary physical ID must be unique")
    pid_map = {(int(r.N), int(r.pid)): r.phys_id for r in modes.itertuples()}
    primary_info = {r["phys_id"]: r for r in prim.to_dict("records")}
    source_equivalence_checks = 0
    replay_copies, replay_phys, reports = {}, {}, {}
    for gate in GATES:
        cfg = deepcopy(original_cfg)
        cfg["raw_class_weight"], cfg["raw_class_rule"]["gate"] = gate, gate
        cfg_roundtrip = deepcopy(cfg)
        cfg_roundtrip["raw_class_weight"] = original_cfg["raw_class_weight"]
        cfg_roundtrip["raw_class_rule"]["gate"] = original_cfg["raw_class_rule"]["gate"]
        if cfg_roundtrip != original_cfg:
            raise AssertionError("only the two raw weight-gate fields may change")
        rw = raw.copy()
        rw["cls"] = [classify_copy(row, gate) for row in rw.to_dict("records")]
        for row in raw.to_dict("records"):
            ib = int(row["block_index"]) - 1 if present(row["block_index"]) else -1
            assert classify_copy(row, gate) == source_classifier(bool(row["guarded"]), row["w_primary"], row["w_descendant"], ib, gate)
            source_equivalence_checks += 1
        rw["parent_phys_id"] = [pid_map.get((int(n), int(p))) if present(p) else None for n, p in zip(rw.N, rw.parent_pid)]
        rw.loc[~rw.cls.eq("descendant"), "parent_phys_id"] = None
        physical_keys = [f"N{n}:C{c}:L{l}:P{p:+d}:{e:.7f}" for n, c, l, p, e in zip(rw.N, rw.C2, rw.L, rw.P, rw.energy)]
        if physical_keys != rw.phys_level_key.tolist():
            raise AssertionError("saved physical keys differ from source raw-energy keys")
        rp = aggregate(rw.copy())
        replay_copies[gate], replay_phys[gate] = rw, rp
        class_conflicts = rp[~rp.copy_class_consistent].to_dict("records")
        family_conflicts = []
        for physical_id, g in rw.groupby("phys_level_key"):
            dg = g[g.cls.eq("descendant")]
            families = set((str(r.parent_phys_id), int(r.parent_level)) for r in dg.itertuples() if present(r.parent_level))
            if len(families) > 1:
                family_conflicts.append({"phys_level_key": physical_id, "descendant_families": sorted(families)})
        reports[str(gate)] = {
            "config": cfg, "raw_copy_rows": len(rw), "physical_rows": len(rp),
            "copy_class_counts": rw.cls.value_counts().to_dict(), "physical_class_counts": rp.cls.value_counts().to_dict(),
            "copy_class_conflicts": class_conflicts, "descendant_copy_family_conflicts": family_conflicts,
            "guarded_false_rows": int((~rw.guarded).sum()),
            "descendant_best_parent_weight_below_gate": int((rw.cls.eq("descendant") & rw.parent_weight.lt(gate)).sum()),
            "copies": rw.to_dict("records"),
            "physical_levels": [dict(row, accepted_descendant_family=family(row, primary_info)) for row in rp.to_dict("records")],
        }
    # Exact >=, branch ordering, complementary threshold, and fixed 0.3 cases.
    synthetic_checks = 0
    for gate in GATES:
        for g in (True, False):
            for block_index in (1, None):
                for wP in (0.0, 1 - gate, np.nextafter(1 - gate, np.inf), gate, np.nextafter(gate, -np.inf), 1.0):
                    for wD in (0.0, 0.3, np.nextafter(0.3, np.inf), gate, np.nextafter(gate, -np.inf), 1.0):
                        row = dict(guarded=g, block_index=block_index, w_primary=wP, w_descendant=wD)
                        ib = 0 if block_index else -1
                        assert classify_copy(row, gate) == source_classifier(g, wP, wD, ib, gate)
                        synthetic_checks += 1
        assert classify_copy(dict(guarded=True, block_index=1, w_primary=gate, w_descendant=gate), gate) == "primary"
        assert classify_copy(dict(guarded=False, block_index=1, w_primary=1.0, w_descendant=gate), gate) == "descendant"
    # Multi-copy synthetic counterexamples exercise source aggregation even
    # though this N12 package happens to contain one copy per physical level.
    synthetic_copies = pd.DataFrame([
        dict(phys_level_key="priority_switch", copy="D_copy", guarded=True, block_index=1, w_primary=0.10, w_descendant=0.91),
        dict(phys_level_key="priority_switch", copy="P_copy", guarded=True, block_index=1, w_primary=0.86, w_descendant=0.10),
        dict(phys_level_key="conflict_resolves", copy="P_high", guarded=True, block_index=1, w_primary=0.91, w_descendant=0.02),
        dict(phys_level_key="conflict_resolves", copy="P_low", guarded=True, block_index=1, w_primary=0.86, w_descendant=0.02),
    ])
    synthetic_aggregates = {}
    for gate in GATES:
        sx = synthetic_copies.copy()
        sx["cls"] = [classify_copy(row, gate) for row in sx.to_dict("records")]
        synthetic_aggregates[gate] = aggregate(sx).set_index("phys_level_key")
    assert synthetic_aggregates[0.90].loc["priority_switch", "copy"] == "D_copy"
    assert synthetic_aggregates[0.85].loc["priority_switch", "copy"] == "P_copy"
    assert not bool(synthetic_aggregates[0.90].loc["conflict_resolves", "copy_class_consistent"])
    assert bool(synthetic_aggregates[0.85].loc["conflict_resolves", "copy_class_consistent"])
    old, new = replay_phys[0.90].set_index("phys_level_key"), replay_phys[0.85].set_index("phys_level_key")
    if not old.index.equals(new.index):
        new = new.reindex(old.index)
    transitions, family_changes = [], []
    for key in old.index:
        a, b = old.loc[key].to_dict(), new.loc[key].to_dict()
        a["phys_level_key"] = b["phys_level_key"] = key
        fa, fb = family(a, primary_info), family(b, primary_info)
        if a["cls"] != b["cls"]:
            transitions.append({"phys_level_key": key, "from": a["cls"], "to": b["cls"],
                                "raw_Delta": a["Delta"], "C2": a["C2"], "L": a["L"], "P": a["P"],
                                "block": a["block"], "guarded": a["guarded"],
                                "w_primary": a["w_primary"], "w_descendant": a["w_descendant"],
                                "parent_weight": a["parent_weight"], "family_090": fa, "family_085": fb})
        if clean(fa) != clean(fb):
            family_changes.append({"phys_level_key": key, "family_090": fa, "family_085": fb,
                                   "change": "newly_visible_descendant_assignment" if fa is None and fb else "changed_accepted_family"})
    base_index = baseline.set_index("phys_level_key")
    baseline_mismatch = []
    for key in old.index:
        for column in ("cls", "classes", "copy_class_consistent", "parent_phys_id", "parent_level", "n_copies", "block", "basis_index"):
            x, y = old.loc[key, column], base_index.loc[key, column]
            if clean(x) != clean(y):
                baseline_mismatch.append({"phys_level_key": key, "column": column, "replay": x, "package": y})
    initial_unguarded = old[old.cls.eq("unclassifiable_unguarded")]
    initial_keys = set(initial_unguarded.index)
    unguarded_rows = [{"phys_level_key": k, "class_090": old.loc[k, "cls"], "class_085": new.loc[k, "cls"],
                       "guarded": old.loc[k, "guarded"], "raw_Delta": old.loc[k, "Delta"],
                       "w_descendant": old.loc[k, "w_descendant"]} for k in sorted(initial_keys)]
    same_old_d = [k for k in old.index if old.loc[k, "cls"] == new.loc[k, "cls"] == "descendant"]
    copy_transitions = []
    c90, c85 = replay_copies[0.90], replay_copies[0.85]
    for row90, row85 in zip(c90.to_dict("records"), c85.to_dict("records")):
        if row90["cls"] != row85["cls"]:
            copy_transitions.append({"phys_level_key": row90["phys_level_key"], "block": row90["block"],
                                     "basis": row90["basis"], "basis_index": row90["basis_index"],
                                     "from": row90["cls"], "to": row85["cls"],
                                     "family_090": family(row90, primary_info), "family_085": family(row85, primary_info)})
    source_unchanged = all(sha(Path(p)) == h for p, h in hashes.items())
    check = {
        "schema_version": "N12_independent_dual_raw_gate_1", "generated_utc": datetime.now(timezone.utc).isoformat(),
        "scope": "N12 copied raw weights replayed at raw-class gates .90/.85; no KK rerun, fit, remote action, or paper-label input",
        "input_and_source_sha256": hashes, "source_rules": rules,
        "kappa_threshold_unchanged": original_gates["kappa_threshold"],
        "interpretation": {
            "gate_is_raw_weight_not_kappa": True,
            "two_synchronized_config_paths": ["raw_class_weight", "raw_class_rule.gate"],
            "parent_weight_is_not_an_additional_classification_gate": True,
            "descendant_means_total_family_span_weight_passes": True,
            "best_parent_family_unchanged_numerically": True,
            "physical_aggregation_is_priority_not_majority_vote": True,
        },
        "results": reports,
        "transition_counts": dict(Counter(f"{x['from']} -> {x['to']}" for x in transitions)),
        "transitions": transitions, "accepted_parent_family_changes": family_changes,
        "copy_transition_counts": dict(Counter(f"{x['from']} -> {x['to']}" for x in copy_transitions)),
        "copy_transitions": copy_transitions,
        "already_descendant_parent_family_changes": [x for x in family_changes if x["phys_level_key"] in same_old_d],
        "initial_18_unclassifiable_unguarded": {
            "count_090": len(initial_keys), "all_same_rows_retained_at_085": initial_keys <= set(new.index),
            "same_unclassifiable_labels_retained": all(new.loc[k, "cls"] == "unclassifiable_unguarded" for k in initial_keys),
            "labels_at_085": dict(Counter(new.loc[k, "cls"] for k in initial_keys)), "rows": unguarded_rows,
            "all_guarded_false_rows_090": int((~old.guarded).sum()), "all_guarded_false_rows_085": int((~new.guarded).sum()),
        },
        "baseline_090_package_mismatches": baseline_mismatch,
        "validation": {"sources_and_inputs_unchanged": source_unchanged,
                       "manual_classifier_matches_source_on_every_copy_both_gates": source_equivalence_checks == 2 * len(raw),
                       "boundary_priority_cases_match_source": synthetic_checks > 0,
                       "synthetic_copy_priority_switch_and_conflict_resolution_pass": True,
                       "baseline_090_reproduces_package": not baseline_mismatch,
                       "264_physical_levels_retained_both_gates": len(old) == len(new) == 264,
                       "same_physical_ID_set_both_gates": set(old.index) == set(new.index),
                       "same_all_guarded_false_rows": set(old[~old.guarded].index) == set(new[~new.guarded].index)},
        "validation_case_counts": {"actual_copy_decisions": source_equivalence_checks,
                                   "synthetic_boundary_priority_decisions": synthetic_checks,
                                   "synthetic_multi_copy_physical_groups": 2},
        "pipeline_comparisons": {},
    }
    for gate, path in (comparison_paths or {}).items():
        check["pipeline_comparisons"][str(gate)] = compare_pipeline(path, replay_copies[gate], replay_phys[gate])
    if not all(check["validation"].values()):
        raise AssertionError(check["validation"])
    return clean(check)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package", type=Path, default=DEFAULT_PACKAGE)
    parser.add_argument("--code", type=Path, default=DEFAULT_CODE)
    parser.add_argument("--output", type=Path, default=Path(__file__).with_name("independent_threshold_check.json"))
    parser.add_argument("--compare-run090", type=Path)
    parser.add_argument("--compare-run085", type=Path)
    args = parser.parse_args()
    comparisons = {gate: path for gate, path in ((0.90, args.compare_run090), (0.85, args.compare_run085)) if path}
    check = build_check(args.package, args.code, comparisons)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(check, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({"output": str(args.output.resolve()),
                      "physical_class_counts": {gate: r["physical_class_counts"] for gate, r in check["results"].items()},
                      "transition_counts": check["transition_counts"],
                      "initial_unguarded_labels_085": check["initial_18_unclassifiable_unguarded"]["labels_at_085"],
                      "validation": check["validation"]}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
