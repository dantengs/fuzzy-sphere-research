"""Post-freeze summary of v3 results and consistency check against the v2 weighted run (no P/D labels)."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

import run

V2 = run.ROOT.parent / "n12_blind_weighted_kk" / "results"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=run.ROOT / "results")
    args = parser.parse_args()
    receipt = json.loads((args.results / "receipt.json").read_text(encoding="utf-8"))
    for name, digest in receipt["outputs"].items():
        if run.sha(args.results / name) != digest:
            raise ValueError(f"{name} differs from its receipt")
    st = pd.read_csv(args.results / "states.csv")
    el = st[st.status == "eligible"]
    cuts = receipt["cuts"]
    out = dict(status=st.status.value_counts().to_dict(), eligible_by_L=el.L.value_counts().sort_index().to_dict(),
               support=el.support.value_counts().to_dict())
    out["supported_counts"] = {c: {m: int((el[f"{m}_weight_{c}"] >= run.GATE).sum()) for m in run.METHODS}
                               for c in cuts}
    sens = el[el.support == "sensitive"]
    out["sensitive_axis"] = dict(cut_only=int((sens.cut_flip & ~sens.method_flip).sum()),
                                 method_only=int((~sens.cut_flip & sens.method_flip).sum()),
                                 both=int((sens.cut_flip & sens.method_flip).sum()))
    out["paper_window_central_differs_from_switch_0.50"] = int(el["paper_window_central_differs_from_switch_0.50"].sum())
    comm = {}
    for m in run.CLASSIFY:
        r = el[f"{m}_comm_minus_delta"].abs()
        rob = el[el.support == "robust"][f"{m}_comm_minus_delta"].abs()
        comm[m] = dict(median=float(r.median()), p90=float(r.quantile(.9)), robust_median=float(rob.median()))
    for col in ("paper_window_comm_minus_delta_saved", "paper_window_comm_minus_delta_lower_bound"):
        comm[col] = dict(median=float(el[col].abs().median()), negative=int((el[col] < 0).sum()))
    out["commutator_abs_residual"] = comm
    sec = pd.read_csv(args.results / "sectors.csv")
    out["sector_flags_central"] = {c: int(sec[c].sum()) for c in sec.columns if c.endswith("_central_flag")}
    out["max_sector_leakage"] = float(sec.leakage.max())
    out["max_cross_c2_relative"] = float(sec.cross_c2_relative.max())

    # v2 consistency: diagonal K^2 does not depend on the source set, so common states must agree
    v2 = pd.read_csv(V2 / "states.csv")
    v2 = v2[v2.status == "eligible"]
    both = el.merge(v2, on=["block", "raw_index"], suffixes=("", "_v2"), validate="one_to_one")
    out["v2_common_states"] = len(both)
    out["v2_max_abs_diff"] = dict(
        hard_k2=float((both.hard_k2 - both.hard_k2_v2).abs().max()),
        paper_window_k2=float((both.paper_window_k2 - both.weighted_k2).abs().max()),
        paper_window_comm=float((both.paper_window_comm_minus_delta_saved
                                 - both.weighted_saved_comm_minus_delta).abs().max()),
        hard_comm_vs_v2_full_norm=float((both.hard_comm_minus_delta - both.hard_full_norm_comm_minus_delta).abs().max()),
    )
    out["v2_support_to_v3_support"] = {
        old: {new: int(n) for new, n in row.items() if n}
        for old, row in pd.crosstab(both.support_v2, both.support).to_dict(orient="index").items()}
    common = el.set_index(["block", "raw_index"]).index.isin(both.set_index(["block", "raw_index"]).index)
    out["v3_only_states_support"] = el[~common].support.value_counts().to_dict()
    picks = [("s0_s1_L2", 11), ("s0_s1_L3", 2), ("s0_s1_L3", 4), ("s0_s2_L2", 6)]
    out["v2_crossing_states"] = [
        {k: (round(float(r[k]), 4) if isinstance(r[k], (float, np.floating)) else r[k]) for k in
         ("block", "raw_index", "delta", "support", "cut_flip", "method_flip",
          "hard_weight_central", "switch_0.25_weight_central", "switch_0.50_weight_central",
          "paper_window_weight_central")}
        for _, r in el.set_index(["block", "raw_index"], drop=False).loc[picks].iterrows()]
    path = args.results / "summary.json"
    path.write_text(json.dumps(out, indent=2, ensure_ascii=False, default=int) + "\n", encoding="utf-8", newline="\n")
    print(path.read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
