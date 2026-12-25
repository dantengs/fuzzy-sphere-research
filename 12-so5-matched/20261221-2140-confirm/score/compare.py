"""Sealed spectral rows only. Neither fit parameters nor simulation data are read by the scoring logic."""
import csv
import json
import math
from pathlib import Path
import sys

from ed_gate import evaluate

# Locked paths relative to the campaign. No directory search and no preferred-method selection.
SOURCES = (
    ("baseline", "ed01/pred", "mc01/blind/mc.json"),
    ("fit02", "fit02/pred", "fit02/diagnose/mc.json"),
    ("routeC", "routeC/exact-43107/predictions", "routeC/mc-43173/predictions/mc.json"),
    ("routeA", "routeA/e1/pred", None),
)
CHANNELS = {"S":"gap", "J":"gap", "ratio":"ratio"}


def require(condition):
    if not condition:
        raise ValueError("inconsistent sealed inputs")


def read(file):
    return json.loads(Path(file).read_text())


def number(value):
    if value is not None:
        require(type(value) in (float, int) and math.isfinite(value))
    return value


def exact_fields(file):
    # The registered extractor exposes gap/ratio only for an accepted fit.
    src = read(file)
    out = {}
    for name, k in CHANNELS.items():
        value = number(src[name][k])
        require(value is None or value > 0)
        out[name] = {k: value, "accepted": value is not None}
    return out


def mc_fields(src, name):
    out = dict(candidate=None, se=None, fit_accepted=None, fit_reasons=None,
               cov_S_J=None, cov_2S_J=None, early_drift_se=None, late_drift_se=None,
               early_drift_upper=None, late_drift_upper=None)
    if src is None:
        return out
    x, k = src[name], CHANNELS[name]
    stats = x["mc"]
    why = x["reasons"]
    require(isinstance(why,list) and all(isinstance(s,str) for s in why))
    require(x["accepted"] is (not why))
    out.update(candidate=number(x["candidate_"+k]), se=number(stats[k+"_se"]),
               fit_accepted=x["accepted"], fit_reasons=why)
    if name == "ratio":
        for field in ("cov_S_J", "cov_2S_J"):
            out[field] = number(stats.get(field))
    else:
        for w in ("early","late"):
            out[w+"_drift_se"] = number(stats.get("relative_drift_se",{}).get(w))
            out[w+"_drift_upper"] = number(stats.get("drift_upper",{}).get(w))
    return out


def p06(target, ref, mc, limits):
    """Original p06/compare/match.py:spectra reporting and rejection order."""
    value, se = mc["candidate"], mc["se"]
    reasons = list(mc["fit_reasons"])
    z = rel = None
    if value is None or value <= 0 or se is None or se <= 0:
        reasons.append("invalid_estimate")
    else:
        z = (value-ref[2])/se
        rel = value/target-1
        if abs(z) > limits["max_z_vs_matched_extraction"]:
            reasons.append("matched_discrepancy")
        if abs(rel) > limits["gap_and_ratio_max_relative_error_vs_spectrum"]:
            reasons.append("accuracy")
        if se > value*limits["max_relative_jackknife_error"]:
            reasons.append("precision")
    return dict(truth=target, exact_8=ref[0], exact_12=ref[1], step_8=ref[2],
                candidate=value, se=se, z=number(z), relative=number(rel),
                accepted=not reasons, reasons=reasons)


def score_method(method, folder, mc_path, truth, plan, reference="ED", scope="old_mc_diagnostic"):
    """One published prediction set and a supplied reference in S,J,Delta convention."""
    predictions = {k: exact_fields(Path(folder)/(k+".json")) for k in "abc"}
    exact = evaluate(plan["exact_gate"], truth, predictions)
    model = read(mc_path) if mc_path is not None else None
    require(model is None or exact["passed"])
    rows, legacy = [], {}
    for name, k in CHANNELS.items():
        target = number(truth["Delta" if name=="ratio" else name])
        require(target > 0)
        ref = [predictions[s][name][k] for s in "abc"]
        keys = [s+"_"+name+"_"+field for s in "abc" for field in ("shape","accuracy")]
        keys.extend([name+"_depth",name+"_step"])
        failures = [key for key in keys if not exact["checks"][key]]
        mc = mc_fields(model,name)
        report = dict(truth=target,exact_8=ref[0],exact_12=ref[1],step_8=ref[2],
                      candidate=None,se=None,z=None,relative=None,accepted=None,reasons=None)
        if model is not None:
            report = p06(target, ref, mc, plan["mc_gate"])
            legacy[name] = report
        row = dict(method=method,channel=name,reference=reference,scope=scope if model else "exact_only",
                   exact_gate=exact["passed"],exact_channel=not failures,exact_reasons=failures,
                   **report)
        row.update(mc)
        eg, mg = plan["exact_gate"], plan["mc_gate"]
        row.update(exact_limit=eg["relative_vs_eigenvalue"],depth_limit=eg["relative_depth"],
                   step_limit=eg["relative_step"],z_limit=mg["max_z_vs_matched_extraction"],
                   accuracy_limit=mg["gap_and_ratio_max_relative_error_vs_spectrum"],
                   precision_limit=mg["max_relative_jackknife_error"])
        row["relative_se"] = (number(mc["se"]/mc["candidate"]) if report["z"] is not None else None)
        for key in ("reasons","fit_reasons","exact_reasons"):
            if row[key] is not None:
                row[key] = json.dumps(row[key],separators=(",",":"))
        rows.append(row)
    return rows, legacy


def main(output):
    plan = read("p03/plan.json")
    raw = read("ed01/continuum/truth.json")
    truth = {k:number(raw[k]) for k in ("S","J","Delta")}
    rows = []
    for method, folder, mc in SOURCES:
        scored, legacy = score_method(method, folder, mc, truth, plan)
        if method == "baseline":
            require(legacy == read("results01/energies.json"))
        rows.extend(scored)
    require(len(rows)==12)
    with (output/"spectra.csv").open("x",newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__=="__main__":
    main(Path(sys.argv[1]))
