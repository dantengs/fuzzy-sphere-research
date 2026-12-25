"""Score the frozen proposal on the one shared, measured historical g only."""
import argparse
import csv
import io
import json
from pathlib import Path

from deploy import CASES, FOLDER, confirm_gate, digest, need, replay, review
from predict import (ORDER, PROPOSAL, TOL, VERSIONS, evaluate, frozen, public, rows,
                     warm_evidence)


def errors(actual, model):
    """Actual minus model. Distinguish interpolation error from replacement at fixed g."""
    need(actual["g"] == model["g"], "different coordinates")
    err = {k: actual[k]-model[k] for k in
           ("F", "dF", "R", "dR", "gap_J", "Delta_T", "Delta_S", "dDelta_S")}
    for field, check in (("energy", "F"), ("slope", "dF")):
        d = err[field] = {k: actual[field][k]-model[field][k] for k in ORDER}
        need(abs(err[check]-(d["vacuum"]+2*d["stress"]-3*d["current"])) < 1.e-12,
             "wrong channel combination")
    return err


def margin(row):
    d, f, r = row["gap_J"], row["F"], row["R"]
    lo, hi = (-TOL*d-f)/2, (TOL*d-f)/2
    accepted = abs(r) <= TOL
    need((lo <= 0. <= hi) == accepted, "inconsistent tolerance test")
    return dict(accepted=accepted, R_slack=TOL-abs(r), T_energy_shift_interval=[lo, hi],
                T_energy_slack=min(-lo, hi), abs_R=abs(r))


def contrasts(variants):
    out = {}
    for x, y in (("spin", "ab"), ("ab", "cold"), ("spin", "cold")):
        a, b = variants[x]["actual"], variants[y]["actual"]
        delta = errors(a, b)
        need(delta["Delta_S"] == delta["dDelta_S"] == delta["gap_J"] == 0.
             and all(delta[field][key] == 0. for field in ("energy", "slope")
                     for key in ("vacuum", "current", "S")), "not T-only")
        need(abs(delta["R"]-2*delta["energy"]["stress"]/a["gap_J"]) < 1.e-12,
             "wrong replacement coefficient")
        ra, rb = abs(a["R"]), abs(b["R"])
        out[x+"_minus_"+y] = dict(delta, cutoff_interval_lower_inclusive=min(ra, rb),
                                   cutoff_interval_upper_exclusive=max(ra, rb),
                                   acceptance_changes_at_fixed_tolerance=(ra <= TOL) != (rb <= TOL))
    return out


def score(p, case, receipt):
    need(receipt["revision"]["g"] == case["g"], "wrong g")
    for method in review.METHODS:
        exp = p["warm"]["lo"][method]
        need(receipt[method]["parent"] == exp["parent"] and receipt[method]["cap"] == exp["M"],
             "different holdout start")
    files = {}
    levels = public("confirm", case["g"], files)
    actual = rows(levels, receipt)
    actual["repeat_hi"] = actual["final"]
    output = {}
    for level, methods in p["curves"].items():
        values = output[level] = {}
        for method, curve in methods.items():
            point = actual[level][method]
            model = evaluate(curve["rows"], case["g"])
            trial = values[method] = dict(actual=point, expected=model, **margin(point),
                                          interpolation_error=errors(point, model))
            if curve["eligible"]:
                trial.update(predicted_root=curve["root"], predicted_Delta_S=curve["predicted"]["Delta_S"],
                             predicted_root_minus_common=curve["root"]-case["g"])
            else:
                trial["root_failure"] = curve["reason"]
    primary = output["final"]
    for level, methods in output.items():
        for method, trial in methods.items():
            baseline = primary[method]
            trial["cutoff_minus_final"] = errors(trial["actual"], baseline["actual"])
            if "predicted_root" in trial and "predicted_root" in baseline:
                trial["root_minus_final"] = trial["predicted_root"]-baseline["predicted_root"]
    changes = contrasts(primary)
    for key, delta in changes.items():
        a, b = [primary[k] for k in key.split("_minus_")]
        if "predicted_root" in a and "predicted_root" in b:
            delta["predicted_root"] = a["predicted_root"]-b["predicted_root"]
            delta["predicted_Delta_S"] = a["predicted_Delta_S"]-b["predicted_Delta_S"]
        delta["linear_root_scale_at_common_g"] = -delta["F"]/b["actual"]["dF"]
    return dict(N=10, g=case["g"], match_tolerance=TOL, proposal_sha256=digest(PROPOSAL),
                dmrg_sha256=files, heldout=warm_evidence(receipt), levels=output,
                fixed_point_changes=changes)


def measure_records():
    entries = [replay(FOLDER/"gate6-44771.tar.gz", "n6"),
               review.review(review.PROOFS/"transfer8-a-44753.tar.gz", repo=True),
               replay(FOLDER/"low10-44772.tar.gz", "lo")]
    for high in ("transfer10-a-44754.tar.gz", "transfer10-b-44759.tar.gz"):
        entries.append(review.review(review.PROOFS/high, repo=True))
    return entries


def table(rows):
    first, *others = rows
    buf = io.StringIO(newline="")
    writer = csv.DictWriter(buf, list(first), lineterminator="\n")
    writer.writeheader()
    writer.writerows([first, *others])
    return buf.getvalue().encode()


def report(data):
    for level, methods in data["levels"].items():
        for m, r in methods.items():
            a, diff = r["actual"], r["interpolation_error"]
            yield dict(case=level, variant=m, common_g=data["g"], measured_T=a["energy"]["stress"],
                       slope_T=a["slope"]["stress"], R=a["R"], dR=a["dR"], accepted=r["accepted"],
                       Delta_S=a["Delta_S"], dDelta_S=a["dDelta_S"], T_energy_slack=r["T_energy_slack"],
                       estimated_g=r.get("predicted_root"), estimated_Delta_S=r.get("predicted_Delta_S"),
                       unavailable=r.get("root_failure", ""), actual_minus_interpolated_R=diff["R"],
                       actual_minus_interpolated_Delta_S=diff["Delta_S"],
                       actual_minus_interpolated_T=diff["energy"]["stress"],
                       actual_minus_interpolated_slope_T=diff["slope"]["stress"])


def run(receipt, write=False):
    need("confirm" in CASES, "holdout not registered")
    p = frozen()
    case = CASES["confirm"]
    confirm_gate("confirm", case)
    check = replay(receipt, "confirm")
    data = score(p, case, check)
    trials = measure_records()+[check]
    products = {"confirmation.json": (json.dumps(data, indent=1, allow_nan=False)+"\n").encode(),
                "quantities.csv": table(report(data)), "timing.csv": table(review.compact(trials))}
    for name, body in products.items():
        dest = FOLDER/name
        if write and not dest.exists():
            with dest.open("xb") as f:
                f.write(body)
        need(dest.read_bytes() == body, "different archived report "+name)
    print("observed common g", data["g"], "physics", check["tests"])
    for v in VERSIONS:
        q = data["levels"]["final"][v]
        print(v, "estimated g", q.get("predicted_root"), "observed R", q["actual"]["R"],
              "accepted", q["accepted"], "observed Delta_S", q["actual"]["Delta_S"])
    need(all(check["tests"].values()), "physical validation failed")
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    run(args.receipt, args.write)
