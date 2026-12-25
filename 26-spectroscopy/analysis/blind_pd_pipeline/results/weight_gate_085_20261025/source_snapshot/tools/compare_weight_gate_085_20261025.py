"""Auditable tables for the isolated weight-gate sensitivity run."""
from pathlib import Path
import hashlib
import importlib.util
import json
import sys
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
BR = ROOT / "results/weight_gate_085_20261025"
OLD = ROOT / "results/blind_v0.3.4_20261023"
BASE, NEW = BR / "baseline_090", BR / "blind_085"
OUT = BR / "comparison"
STABLE = Path(r"E:\CodeXFiles\fuzzy sphere计算事务\Nle11_stable_spectrum_OPE_20261023")


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def save(name, data):
    (OUT / name).write_text(json.dumps(data, ensure_ascii=False, indent=2, default=str) + "\n", encoding="utf-8")


def verify(folder):
    m = json.loads((folder / "MANIFEST.json").read_text())
    assert all(sha(folder / n) == h for n, h in m["outputs"].items()), folder
    return m


def pair(a, b, filename, keys):
    x, y = pd.read_csv(a / filename), pd.read_csv(b / filename)
    z = x.merge(y, on=keys, suffixes=("_090", "_085"), validate="one_to_one", how="outer", indicator=True)
    assert (z._merge == "both").all(), filename
    return x, y, z.drop(columns="_merge")


def main():
    OUT.mkdir(exist_ok=True)
    mans = [verify(p) for p in (OLD, BASE, NEW)]
    assert mans[0]["code"] == mans[1]["code"] == mans[2]["code"]
    assert mans[0]["input_files_sha256"] == mans[1]["input_files_sha256"] == mans[2]["input_files_sha256"]
    summary = {"frozen_manifests_verified": True, "same_code_and_input_hashes": True}
    # Control for the changed Python/NumPy/Pandas environment.
    _, _, ctrl = pair(OLD, BASE, "raw_levels_classified.csv", ["phys_level_key"])
    ck = ["source", "route", "rank", "X_track", "Z_track"]
    _, _, oc = pair(OLD, BASE, "ope_curves.csv", ck)
    vcols = [c[:-4] for c in oc if c.startswith("lambda_iso_N") and c.endswith("_090")]
    summary["runtime_control"] = {
        "old_runtime": {k: mans[0][k] for k in ("python", "numpy", "pandas")},
        "new_runtime": {k: mans[1][k] for k in ("python", "numpy", "pandas")},
        "physical_raw_rows": len(ctrl), "class_changes": int((ctrl.cls_090 != ctrl.cls_085).sum()),
        "max_primary_weight_difference": float(abs(ctrl.w_primary_090 - ctrl.w_primary_085).max()),
        "ope_curve_count": len(oc),
        "max_ope_value_difference": float(max(abs(oc[c+"_090"] - oc[c+"_085"]).max() for c in vcols)),
        "max_ope_fit_intercept_difference": float(abs(oc.iso_intercept_090 - oc.iso_intercept_085).max()),
    }
    assert summary["runtime_control"]["class_changes"] == 0
    assert summary["runtime_control"]["max_ope_value_difference"] < 1e-9
    invariant = []
    for n in mans[1]["outputs"]:
        invariant.append({"file": n, "byte_identical_090_085": sha(BASE/n) == sha(NEW/n)})
    pd.DataFrame(invariant).to_csv(OUT / "output_file_comparison.csv", index=False)
    summary["identical_outputs"] = [r["file"] for r in invariant if r["byte_identical_090_085"]]
    for filename in ("primary_tracks.csv", "ope_curves.csv", "primary_modes_all_copies.csv", "family_spans.csv"):
        assert filename in summary["identical_outputs"], filename
    a, b, m = pair(BASE, NEW, "raw_levels_classified.csv", ["phys_level_key"])
    changed = m[m.cls_090 != m.cls_085].copy()
    cols = ["phys_level_key", *[f"{c}_{s}" for c in ("N", "rep", "L", "P", "Delta", "block", "basis_index", "cls", "w_primary", "w_descendant", "parent_weight", "parent_blind_name", "parent_level", "copy_class_consistent") for s in ("090", "085")]]
    changed[cols].to_csv(OUT / "changed_levels.csv", index=False)
    pd.crosstab(m.cls_090, m.cls_085).to_csv(OUT / "classification_transition_matrix.csv")
    flips = changed[(changed.cls_090 == "descendant") & (changed.cls_085 == "primary")]
    flips[cols].to_csv(OUT / "descendant_to_primary.csv", index=False)
    rows = []
    for n in sorted(a.N.unique()):
        for c in sorted(set(a.cls) | set(b.cls)):
            na, nb = int(((a.N == n) & (a.cls == c)).sum()), int(((b.N == n) & (b.cls == c)).sum())
            rows.append({"N": n, "class": c, "count_090": na, "count_085": nb, "difference": nb-na})
    pd.DataFrame(rows).to_csv(OUT / "class_counts_per_N.csv", index=False)
    summary["changed_levels"] = len(changed)
    summary["changed_per_N"] = {int(n): int(v) for n, v in changed.groupby("N_085").size().items()}
    summary["transitions"] = [{"from": c, "to": d, "count": len(g)} for (c,d),g in changed.groupby(["cls_090", "cls_085"])]
    summary["direct_D_to_P"] = len(flips)
    summary["raw_counts"] = {gate: df.groupby(["N", "cls"]).size().unstack(fill_value=0).to_dict("index") for gate,df in (("090",a),("085",b))}
    for gate, df in (("090",a),("085",b)):
        gateval = {"090": .9, "085": .85}[gate]
        df[(df.w_primary >= gateval) & (df.w_descendant >= gateval)].to_csv(OUT / f"both_high_selected_{gate}.csv", index=False)
    # Trace every copy of the four direct flips, including different selected representatives.
    ca = pd.read_csv(BASE / "raw_levels_all_copies.csv")
    cb = pd.read_csv(NEW / "raw_levels_all_copies.csv")
    ca[ca.phys_level_key.isin(flips.phys_level_key)].to_csv(OUT / "direct_flip_copies_090.csv", index=False)
    cb[cb.phys_level_key.isin(flips.phys_level_key)].to_csv(OUT / "direct_flip_copies_085.csv", index=False)
    copykeys = ["N", "block", "L", "basis", "basis_index"]
    for filename, keys in (("raw_levels_all_copies.csv", copykeys), ("stageB_raw_levels.csv", ["sector", *copykeys])):
        x,y,z = pair(BASE,NEW,filename,keys)
        cc = z[z.cls_090 != z.cls_085]
        cc.to_csv(OUT / ("changed_" + filename), index=False)
        summary[filename] = {"rows": len(z), "changed_classes": len(cc)}
    ug = ROOT / "results/blind_v0.3.4_20261023_unblind"
    ua, ub, um = pair(ug, BR / "unblind_085", "tableVI_comparison_N10.csv", ["paper_id"])
    um[um.our_class_090 != um.our_class_085].to_csv(OUT / "tableVI_changed.csv", index=False)
    summary["paper_tableVI"] = {"090": ua.agreement.value_counts().to_dict(), "085": ub.agreement.value_counts().to_dict()}
    g0,g1 = [json.loads((p / "gates.json").read_text()) for p in (BASE,NEW)]
    summary["gates"] = {s: {k:g[k] for k in ("kappa_threshold", "raw_copy_class_inconsistent", "cross_sector_class_agreement", "ope_regression")} for s,g in (("090",g0),("085",g1))}
    save("SUMMARY.json", summary)
    print(json.dumps(summary, ensure_ascii=False, indent=2))


def screening():
    OUT.mkdir(exist_ok=True)
    source = STABLE / "raw_stable_tracking.py"
    spec = importlib.util.spec_from_file_location("stable_threshold_sensitivity", source)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    all_records = {}
    for label, path, gate in (("090",BASE,.9),("085",NEW,.85)):
        mod.MIN_WEIGHT = gate
        records, audit = mod.build_catalogue(path)
        folder = BR / ("stable_" + label)
        folder.mkdir(exist_ok=True)
        (folder / "raw_stable_catalogue.json").write_text(json.dumps({"audit":audit,"records":records}, ensure_ascii=False, indent=1), encoding="utf-8")
        all_records[label] = records
        print(label, audit["category_counts"], flush=True)
    # Join by terminal physical raw state, never by ordinal catalogue IDs.
    def terminal(r):
        return r["raw_ids"]["11"] if "11" in r["raw_ids"] else r["raw_ids"][11]
    old = {terminal(r): r for r in all_records["090"]}
    new = {terminal(r): r for r in all_records["085"]}
    assert set(old) == set(new)
    rows = []
    for key,a in old.items():
        b = new[key]
        rows.append({"terminal_raw_id":key,"rep":b["rep"],"L":b["L"],"P":b["P"],
                     "Delta_N11":b["values"].get("11", b["values"].get(11)),
                     "category_090":a["category"],"category_085":b["category"],
                     "subtype_090":a["subtype"],"subtype_085":b["subtype"],
                     "Ns_090":str(a["Ns"]),"Ns_085":str(b["Ns"]),
                     "primary_name":b["primary_blind_name"],"parent_name":b["parent_blind_name"],
                     "parent_level":b["parent_level"],"rep_ambiguous":b["rep_ambiguous"]})
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "stable_spectrum_comparison.csv", index=False)
    df[(df.category_090 != df.category_085) | (df.Ns_090 != df.Ns_085)].to_csv(OUT / "stable_spectrum_changed.csv", index=False)
    answer = {"engine":str(source),"engine_sha256":sha(source),"changed_only_MIN_WEIGHT": [0.9,0.85],
              "counts":{k:pd.Series([r["category"] for r in v]).value_counts().to_dict() for k,v in all_records.items()},
              "strong_unique_rep_counts":{k:sum(r["category"] in ("P","D") and not r["rep_ambiguous"] for r in v) for k,v in all_records.items()},
              "category_changes":int((df.category_090 != df.category_085).sum()),
              "note":"This is a downstream screening sensitivity check. Tracking gap, kappa stability, copy consistency and parent proof rules are unchanged. No new extrapolation is inferred from a larger sample."}
    save("STABLE_SUMMARY.json", answer)
    print(json.dumps(answer,ensure_ascii=False,indent=2))


def ope_screening():
    """Replay the existing candidate evidence against each newly frozen run."""
    import copy
    def module(name, path):
        spec = importlib.util.spec_from_file_location(name, path)
        m = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(m)
        return m
    templates = json.loads((STABLE / "ope_identity_candidates.json").read_text(encoding="utf-8"))
    result = {}
    for label, src in (("090",BASE),("085",NEW)):
        folder = BR / ("stable_" + label)
        aud = module("identity_audit_"+label, STABLE / "audit_primary_identity.py")
        aud.ROOT, aud.SRC = folder, src
        aud.run()
        data = copy.deepcopy(templates)
        tables = {name:pd.read_csv(src/name,low_memory=False) for name in
                  ("ope_rows_integer_exact.csv","ope_rows_stageB_exact.csv","ope_rows_half_production.csv")}
        original_tables = {name:pd.read_csv(OLD/name,low_memory=False) for name in tables}
        identity_keys = ["N","sector","insertion","rank","X_phys_id","Z_phys_id","X_label"]
        def canonical(value):
            return str(value).replace(":-0.000000", ":0.000000")
        def signature(row):
            return tuple(canonical(row[k]) for k in identity_keys)
        live_rows = {}
        for name, df in tables.items():
            if all(k in df for k in identity_keys):
                assert not df.duplicated(identity_keys).any()
                live_rows[name] = {signature(row):(i,row) for i,row in df.iterrows()}
        curves = pd.read_csv(src/"ope_curves.csv")
        primary_rows = pd.read_csv(src/"primaries_per_N.csv")
        primary_lookup = {canonical(r.phys_id):r for r in primary_rows.itertuples()}
        cdict = {(r.source,r.route,int(r.rank),r.X_track,r.Z_track):r for r in curves.itertuples()}
        replayed = 0
        for c in data["curves"]:
            current = cdict[(c["source"],c["route"],int(c["rank"]),c["X_track"],c["Z_track"])]
            for p in c["points"]:
                value = float(getattr(current, f"lambda_iso_N{p['N']}"))
                assert abs(value-float(p["lambda_iso"])) < 1e-9
                p["lambda_iso"] = value
                for statekey in ("X_state", "Z_state", "insertion_state"):
                    state = p[statekey]
                    live_state = primary_lookup[canonical(state["phys_id"])]
                    for key in state:
                        if hasattr(live_state,key):
                            v = getattr(live_state,key)
                            state[key] = None if pd.isna(v) else v
                remapped_ids = {}
                for r in p["source_rows"]:
                    name,row = r["row_id"].split(":")
                    original = original_tables[name].iloc[int(row)-2]
                    idx,live = live_rows[name][signature(original)]
                    remapped_ids[r["row_id"]] = f"{name}:{idx+2}"
                    assert int(live.N) == p["N"]
                    for key in ("sector", "X_phys_id", "Z_phys_id", "namespace"):
                        if key in r and r[key] is not None:
                            assert canonical(live[key]) == canonical(r[key]), (name,row,key)
                    assert abs(float(live.lambda_blind)-float(r["lambda_blind"])) < 1e-9
                    for key in set(r) & set(live.index):
                        r[key] = None if pd.isna(live[key]) else live[key].item() if isinstance(live[key],np.generic) else live[key]
                    r["row_id"] = f"{name}:{idx+2}"
                    replayed += 1
                p["selected_row_id"] = remapped_ids[p["selected_row_id"]]
                p["equivalent_value_row_ids"] = [remapped_ids.get(r,r) for r in p["equivalent_value_row_ids"]]
        data["source_run"] = str(src)
        (folder/"ope_identity_candidates.json").write_text(json.dumps(data,ensure_ascii=False,indent=1),encoding="utf-8")
        prep = module("prepare_stable_"+label, STABLE / "prepare_stable_tables.py")
        prep.ROOT = folder
        cat = json.loads((folder/"raw_stable_catalogue.json").read_text(encoding="utf-8"))
        headers,strong,uncertain,spectral = prep.spectrum_tables(cat)
        pd.DataFrame(strong,columns=headers).to_csv(folder/"stable_PD_spectrum.csv",index=False,encoding="utf-8-sig")
        pd.DataFrame(uncertain,columns=headers).to_csv(folder/"uncertain_spectrum.csv",index=False,encoding="utf-8-sig")
        oh,rows,full = prep.ope_tables(cat)
        pd.DataFrame(rows,columns=oh).to_csv(folder/"stable_OPE.csv",index=False,encoding="utf-8-sig")
        result[label] = {"source_rows_replayed":replayed,"stable_OPE_count":len(rows),"summary":full["summary"],
                         "recent_decreasing_step_spectra":sum(r["strong_PD"] and not r["control"] and r["tail_behavior"]=="三步差分幅度缩小" for r in spectral)}
        print(label, "stable OPE",len(rows),flush=True)
    x,y = [json.loads((BR/f"stable_{k}/ope_behavior.json").read_text(encoding="utf-8")) for k in ("090","085")]
    oldkeys = {r["physical_route_key"] for r in x["accepted"]}
    newkeys = {r["physical_route_key"] for r in y["accepted"]}
    result["added_physical_OPE_channels"] = sorted(newkeys-oldkeys)
    result["removed_physical_OPE_channels"] = sorted(oldkeys-newkeys)
    result["engine_sha256"] = {p.name:sha(p) for p in (STABLE/"prepare_stable_tables.py",STABLE/"audit_primary_identity.py",STABLE/"ope_identity_candidates.json")}
    save("STABLE_OPE_SUMMARY.json", result)
    print(json.dumps(result,ensure_ascii=False,indent=2))


if __name__ == "__main__":
    if len(sys.argv)>1 and sys.argv[1]=="screening":
        screening()
    elif len(sys.argv)>1 and sys.argv[1]=="ope_screening":
        ope_screening()
    else:
        main()
