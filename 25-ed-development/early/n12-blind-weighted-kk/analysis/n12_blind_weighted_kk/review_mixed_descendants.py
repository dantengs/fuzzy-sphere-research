"""Reproduce the post-freeze N12 descendant comparison."""

import argparse
import importlib
import json
from pathlib import Path
import sys
from types import ModuleType

import numpy as np
import pandas as pd

import run
from diagnose_transitions import stress_scale


def replace_once(text, before, after):
    if text.count(before) != 1:
        raise ValueError(f"Frozen source no longer matches patch point: {before}")
    return text.replace(before, after)


def load_variant(base, text, suffix):
    """Load a derived module in memory while keeping the original snapshot read-only."""
    module = ModuleType(base.__name__ + "_" + suffix)
    module.__package__ = "blindpd"
    module.__file__ = base.__file__
    exec(compile(text, base.__file__, "exec"), module.__dict__)
    return module


def weighted_modules(kk, spectrum):
    kcode = Path(kk.__file__).read_text(encoding="utf-8")
    kcode = replace_once(
        kcode,
        'if not (E[i] < e["frontier"] - e["atol"]):',
        'if not (E[i] < e["frontier"] - e["atol"] '
        'and sd.delta(E[i]) + 1.25 < sd.delta(e["frontier"]) '
        'and 1e-8 < sd.delta(E[i]) <= 6.25 and abs(P[i]) == 1):',
    )
    kcode = replace_once(
        kcode, "K = Mc * low",
        'gap = sd.alpha * (e["tE"][ti][:, None] - E[guarded][None, :])\n'
        '                K = Mc * (1 - gap) / 2 * (abs(gap) > sd.alpha * e["atol"])',
    )
    scode = replace_once(
        Path(spectrum.__file__).read_text(encoding="utf-8"),
        'Rr = e["M"] * (e["tE"][:, None] > e["sE"][None, :] + e["atol"])',
        "Rr = raising(e, sd.alpha)",
    )
    return load_variant(kk, kcode, "weighted"), load_variant(spectrum, scode, "raising")


def raise_map(edge, alpha, style):
    gap = edge["tE"][:, None] - edge["sE"]
    if style == "hard":
        return edge["M"] * (gap > edge["atol"])
    active = abs(gap) > edge["atol"]
    if style == "upward_weighted":
        active &= gap > 0
    return edge["M"] * ((1 + alpha * gap) / 2) * active


def read_subjects(old_run, weighted_states, all_covered):
    levels = pd.read_csv(old_run / "levels_reviewed.csv")
    raw = pd.read_csv(old_run / "resolve/S3_raw_copies_resolved.csv")
    if not all_covered:
        levels = levels[levels.reviewed_class == "mixed_primary_descendant"]
    old = raw.merge(levels[["phys_level_key", "reviewed_class"]], on="phys_level_key", validate="one_to_one")
    old["key"] = old.block + "_L" + old.L.astype(str)
    states = pd.read_csv(weighted_states).assign(key=lambda table: table.block)
    known = old.merge(
        states, left_on=["key", "basis_index"], right_on=["key", "raw_index"],
        suffixes=("_old", ""), validate="one_to_one",
    )
    known = known[known.status == "eligible"] if all_covered else known[known.support == "low"]
    if len(known) != (110 if all_covered else 14):
        raise ValueError("The subject count differs from the expected selection")
    np.testing.assert_allclose(known.Delta, known.delta, atol=1e-10, rtol=0)
    return known.set_index(["block_old", "L_old", "basis_index"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original_root", type=Path, help="Directory of the 2026-10-28 N12 blind analysis")
    parser.add_argument("output", type=Path, help="Output CSV. The SHA receipt is written beside it.")
    parser.add_argument("--lock", type=Path, default=run.ROOT / "freeze_v2.json")
    parser.add_argument("--all-covered", action="store_true", help="Compare all 110 covered states")
    args = parser.parse_args()
    root = args.original_root.resolve()
    snapshot = root / "source_snapshot"
    inputs = root / "inputs"
    original = root / "results/gate090"
    weighted_states = run.ROOT / "results/states.csv"
    weighted_receipt = run.ROOT / "results/receipt.json"
    frozen_results = json.loads(weighted_receipt.read_text(encoding="utf-8"))
    if run.sha(weighted_states) != frozen_results["outputs"]["states.csv"]:
        raise ValueError("Weighted states do not match their receipt")
    blocks, _, parity, alpha, e0 = run.load(inputs, args.lock)
    fixed = stress_scale(blocks, parity, e0)
    subjects = read_subjects(original, weighted_states, args.all_covered)
    sys.path.insert(0, str(snapshot))
    io = importlib.import_module("blindpd.io")
    kk = importlib.import_module("blindpd.kk")
    spectrum = importlib.import_module("blindpd.spectrum")
    weighted_kk, families = weighted_modules(kk, spectrum)
    sd = io.SizeData(str(inputs / "kk/N12"), str(inputs / "physics/N12"), 12)
    parity_path = inputs / "physics/N12/parity.csv"
    parity_table = pd.read_csv(parity_path)
    config_path = root / "config/gate090.json"
    threshold_path = root / "threshold_from_raw.json"
    config = json.loads(config_path.read_text(encoding="utf-8"))
    rule_path = snapshot / "config/descendant_span_v1.json"
    config["descendant_span"]["rule_config"] = str(rule_path)
    old_kappa = json.loads(threshold_path.read_text(encoding="utf-8"))["threshold"]
    columns = ["w_primary", "w_descendant", "cls", "parent_pid", "parent_level",
               "parent_weight", "Delta", "rep", "P", "C2"]
    if args.all_covered:
        columns.append("w_primary_clean")

    diagnostics = {}

    def execute(tag, scale, lower, raising, kappa):
        sd.alpha = scale
        families.block_kk = lower
        families.raising = lambda edge, alpha: raise_map(edge, alpha, raising)
        modes, rows, _, gates, _ = families.analyse_size(sd, config, kappa, parity_table)
        result = pd.DataFrame(rows).set_index(["block", "L", "basis_index"]).loc[subjects.index, columns].copy()
        result.index = result.index.set_names(["block", "L", "basis_index"])
        parents = pd.DataFrame(modes).set_index("pid")
        result["parent_Delta"] = result.parent_pid.map(parents.Delta)
        result["parent_L"] = result.parent_pid.map(parents.L)
        diagnostics[tag] = {
            "max_sector_leak": gates["max_sector_leak"],
            "descendant_count": int((result.cls == "descendant").sum()),
        }
        if gates["max_sector_leak"] > 1e-7:
            raise ValueError(f"Descendant images leak across symmetry sectors in {tag}")
        return result

    baseline = execute("original_replay", alpha, kk.block_kk, "hard", old_kappa)
    full = execute("fully_weighted", fixed, weighted_kk.block_kk, "weighted", run.CUTS[1])
    up = execute("upward_only", fixed, weighted_kk.block_kk, "upward_weighted", run.CUTS[1])
    hard = execute("hard_raising_same_parents", fixed, weighted_kk.block_kk, "hard", run.CUTS[1])
    for col in ("w_primary", "w_descendant"):
        np.testing.assert_allclose(baseline[col], subjects[col], rtol=0, atol=1e-8)
    np.testing.assert_allclose(full.w_primary, subjects["weighted_weight_0.03"], rtol=0, atol=2e-5)

    comparison = full.rename(columns={"w_descendant": "weighted_wD", "cls": "weighted_cls"})
    comparison["original_wD"] = baseline.w_descendant
    comparison["upward_only_wD"] = up.w_descendant
    comparison["upward_only_cls"] = up.cls
    comparison["hard_raise_wD"] = hard.w_descendant
    comparison["hard_raise_cls"] = hard.cls
    if args.all_covered:
        comparison["original_class"] = subjects.reviewed_class
        comparison["original_wP"] = baseline.w_primary
    comparison.to_csv(args.output, encoding="utf-8", lineterminator="\n")
    provenance = [Path(__file__).resolve(), Path(kk.__file__), Path(spectrum.__file__),
                  Path(io.__file__), snapshot / "blindpd/descspan.py",
                  snapshot / "blindpd/so5.py", config_path, rule_path, threshold_path,
                  original / "levels_reviewed.csv", original / "resolve/S3_raw_copies_resolved.csv",
                  weighted_states, weighted_receipt, args.lock.resolve()]
    receipt = {
        "scope": ("post-freeze comparison of all covered states" if args.all_covered
                  else "post-freeze comparison using original labels solely to select 14 subjects"),
        "stress_anchor": ["s0_s0_L2", 2],
        "stress_delta": 3.0,
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "input_sha256": {str(path): run.sha(path) for path in provenance},
        "checks": diagnostics,
        "csv_sha256": run.sha(args.output),
    }
    args.output.with_suffix(".receipt.json").write_text(
        json.dumps(receipt, indent=2, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n",
    )


if __name__ == "__main__":
    main()
