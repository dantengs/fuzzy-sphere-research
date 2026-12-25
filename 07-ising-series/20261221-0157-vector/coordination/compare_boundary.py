"""compare_boundary.py — CLEAN, prospective boundary-v1 source only. No execution authorized."""
import argparse
import hashlib
import importlib.util
import json
import math
import sys
import warnings
from fractions import Fraction
from pathlib import Path

import numpy as np
import scipy
from scipy.stats import poisson

MC_PIN = "a8d64d40633395c92c1ddf7126e63dffc735c584"
BASE_SHA256 = "101fab7bccb4049e18e8022d9f38e4efa0e6f44dd976c7f600b7d1225d0f15fc"
BASE_PATH = Path(__file__).resolve().with_name("compare_onegap.py")
STAGES = ("pilot", "warm", "middle", "long", "fine")
TRIALS = ("even", "odd")
M = 512


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_base():
    if len(MC_PIN) != 40 or any(c not in "0123456789abcdef" for c in MC_PIN):
        raise ValueError("boundary MC source pin missing or invalid")
    if digest(BASE_PATH) != BASE_SHA256:
        raise ValueError("approved base comparator SHA-256 mismatch")
    spec = importlib.util.spec_from_file_location("_series_base", BASE_PATH)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module.MC_PIN = MC_PIN
    return module


def require(ok, message):
    if not ok:
        raise ValueError(message)


def metadata(obj, expected):
    require(isinstance(obj, dict), "invalid metadata object")
    for key, value in expected.items():
        actual = obj.get(key)
        require(type(actual) is type(value) and actual == value,
                "metadata mismatch: " + key)


def read_summary(path, stage):
    beta, dt, discard, _ = B.SETTINGS[stage]
    doc = B.load_json(path)
    metadata(doc, dict(method="boundary-v1", stage=stage,
                       stream=301 + STAGES.index(stage), N=5, Ne=5,
                       h=3.160, V0=9.5, V1=2.0, beta=beta, dt=dt,
                       discard=discard, keep=M, rng="PCG64", numpy="2.0.2",
                       raw_moments="reduced", summary_Z_K="absolute",
                       columns=["index", "orders", "left", "right", "label", "D", "K"]))
    require(isinstance(doc.get("python"), str) and
            doc["python"].split()[:1] == ["3.9.25"], "MC Python version")
    B.number(doc["gap"])
    return B.clean(doc)


def trial_metadata(doc, trial):
    name = TRIALS[trial]
    info = doc[name]
    layers = int(doc["beta"] / doc["dt"])
    metadata(info, dict(parity=1 - 2 * trial, layers=layers,
                        seed=[20261221, doc["stream"], trial]))
    require(all(type(x) is int for x in info["seed"]), "invalid seed types")
    require(layers % 2 == 0 and layers * doc["dt"] == doc["beta"],
            "invalid midpoint mesh")
    h, t = info["H"], info["trial"]
    require(isinstance(h, list) and len(h) == 4 and
            all(isinstance(row, list) and len(row) == 4 for row in h),
            "invalid reduced Hamiltonian shape")
    require(isinstance(t, list) and len(t) == 4, "invalid trial shape")
    h = np.array([[B.number(x) for x in row] for row in h])
    t = np.array([B.number(x) for x in t])
    expected = np.sqrt([1.0, 5.0, 10.0, 0.0]) / 4
    if trial:
        expected *= np.array([5, 3, 1, 0]) / math.sqrt(5)
    require(np.array_equal(t, expected), "trial coefficients mismatch")
    require(np.array_equal(h, h.T), "asymmetric reduced Hamiltonian")
    a = float(np.max(np.diag(h)))
    g = a * np.eye(4) - h
    q0 = float(np.max(g.sum(axis=1)))
    require(bool(np.all(g >= 0)) and q0 > 0, "invalid positive transfer")
    b = info["block_power"]
    require(type(b) is int and b > 0 and (b & (b - 1)) == 0,
            "invalid block_power")
    # The mandatory independent locked verifier checks block power and rate.
    q = B.number(info["rate"])
    require(q > 0, "invalid block rate")
    factor = math.exp(doc["beta"] * (q - a))
    for key, expected in (("shift", a), ("absolute_prefactor", factor)):
        require(B.number(info[key]) == expected, key + " mismatch")
    for key in ("D_reduced", "K_reduced", "Z", "K", "E"):
        B.number(info[key])
    return info, layers, q, factor


def read_trial(path, discard, layers):
    d, k, orders, labels = [], [], [], []
    discarded = [0, 0, 0]
    with path.open(encoding="utf-8") as source:
        for i, line in enumerate(source):
            index = i - discard
            require(index < M, "extra draw")
            row = json.loads(line)
            require(isinstance(row, list) and len(row) == 7,
                    "invalid draw shape at " + str(index))
            j, counts, left, right, label, den, num = row
            require(type(label) is int and 0 <= label < 3,
                    "invalid boundary label at " + str(index))
            require(type(j) is int and j == index,
                    "missing, repeated or unordered draw " + str(index))
            require(isinstance(counts, list) and len(counts) == layers and
                    all(type(x) is int and x >= 0 for x in counts),
                    "invalid layer orders at " + str(index))
            require(type(left) is int and type(right) is int and
                    left == sum(counts[:layers // 2]) and
                    right == sum(counts[layers // 2:]),
                    "invalid half orders at " + str(index))
            den, num = B.number(den), B.number(num)
            require(den > 0, "nonpositive conditional denominator at " + str(index))
            if index < 0:
                discarded[label] += 1
            else:
                d.append(den)
                k.append(num)
                orders.append(left + right)
                labels.append(label)
    require(len(d) == M, "incomplete retained sequence")
    return d, k, orders, labels, discarded


def jackknife(d, k, block):
    # Exact arithmetic on the recorded binary64 inputs protects small contrasts.
    n = len(d)
    count = n // block
    ds, ks = sum(d), sum(k)
    require(ds > 0, "nonpositive full denominator")
    dd, ee = [], []
    for i in range(0, n, block):
        z = ds - sum(d[i:i + block])
        require(z > 0, "nonpositive deleted denominator")
        dd.append(z / (n - block))
        ee.append((ks - sum(k[i:i + block])) / z)

    def stats(center, deleted):
        mean = sum(deleted) / count
        variance = Fraction(count - 1, count) * sum(
            (x - mean) ** 2 for x in deleted)
        return dict(value=float(center), se=math.sqrt(float(variance)),
                    bias=float((count - 1) * (mean - center)),
                    max_delete=float(max(abs(x - center) for x in deleted)))

    return B.clean(dict(block=block, blocks=count,
                        denominator=stats(ds / n, dd),
                        energy=stats(ks / ds, ee),
                        min_delete_denominator=float(min(dd))))


def concentration(weights):
    total = sum(weights)
    if total == 0:
        return dict(ess=None, maximum_share=None)
    return dict(ess=float(total ** 2 / sum(x * x for x in weights)),
                maximum_share=float(max(weights) / total))


def trial_statistics(d, k, orders, beta, q, factor, info, labels, discarded):
    out = dict(iid_count=M, windows={}, checks={}, halves={}, errors=[])
    checks = out["checks"]
    dbar, kbar = math.fsum(d) / M, math.fsum(k) / M
    rebuilt = dict(D_reduced=dbar, K_reduced=kbar, Z=factor * dbar,
                   K=factor * kbar, E=kbar / dbar)
    out["reconstructed"] = rebuilt
    for key, value in rebuilt.items():
        if info[key] != value:
            out["errors"].append("summary mismatch: " + key)

    lo, hi = min(orders), max(orders)
    lower = float(poisson.cdf(lo - 1, beta * q))
    upper = float(poisson.sf(hi, beta * q))
    out["orders"] = dict(minimum=lo, maximum=hi, poisson_mean=beta * q,
                         below=lower, above=upper,
                         expected_below=M * lower, expected_above=M * upper)

    d = [Fraction.from_float(x) for x in d]
    k = [Fraction.from_float(x) for x in k]
    for name, start, stop, size in (("main", 0, M, 32), ("short", 0, M, 16),
                                    ("first", 0, 256, 32), ("last", 256, M, 32)):
        try:
            w = jackknife(d[start:stop], k[start:stop], size)
            out["windows"][name] = w
            checks[name + "_positive_energy_se"] = w["energy"]["se"] > 0
        except B.ERRORS as exc:
            out["windows"][name] = None
            out["errors"].append(name + ": " + str(exc))

    ds = sum(d)
    energy = sum(k) / ds
    y = [num - energy * den for den, num in zip(d, k)]
    squares = [x * x for x in y]
    iid_variance = sum(squares) * M / ((M - 1) * ds ** 2)
    iid = math.sqrt(float(iid_variance))
    out["iid_se"] = iid

    # Descriptive only. Reuse globally centered, exact retained influences.
    counts = [0, 0, 0]
    by_label = [Fraction(0) for _ in range(3)]
    weights_by_label = [Fraction(0) for _ in range(3)]
    signed_by_label = [Fraction(0) for _ in range(3)]
    for label, den, influence, square in zip(labels, d, y, squares):
        counts[label] += 1
        weights_by_label[label] += den
        signed_by_label[label] += influence
        by_label[label] += square
    total = sum(squares)
    shares = [float(x / total) if total else None for x in by_label]
    out["labels"] = dict(
        descriptive_only=True, label_order=[0, 1, 2],
        discarded_counts=discarded, retained_counts=counts,
        recorded_counts=[a + b for a, b in zip(discarded, counts)],
        count_j=counts,
        weight_share=[float(x / ds) for x in weights_by_label],
        influence_share_j=shares,
        signed_influence=[float(x / ds) for x in signed_by_label],
        influence_variance_contribution=[
            float(x * M / ((M - 1) * ds ** 2)) for x in by_label],
        influence_variance_share=shares)
    checks["positive_iid_se"] = iid > 0
    out["max_centered_contribution"] = float(max(map(abs, y)) / ds)
    for name, weights in (("weight", d), ("influence", squares)):
        c = concentration(weights)
        out[name] = c
        checks[name + "_ess"] = c["ess"] is not None and c["ess"] >= 64
        checks[name + "_share"] = (c["maximum_share"] is not None and
                                    c["maximum_share"] <= 1 / 8)

    main, short, first, last = (
        out["windows"][x] for x in ("main", "short", "first", "last"))
    if main is not None:
        e, z = main["energy"], main["denominator"]
        s = e["se"]
        checks["denominator_significance"] = z["value"] > 5 * z["se"]
        checks["bias"] = abs(e["bias"]) <= 0.5 * s
        checks["maximum_deletion"] = e["max_delete"] <= 2 * s
        for key, denominator in (("main_short_ratio",
                                   short["energy"]["se"] if short else None),
                                  ("main_iid_ratio", iid)):
            ratio = s / denominator if denominator else None
            out[key] = ratio
            checks[key] = ratio is not None and 0.5 <= ratio <= 2

    if first is not None and last is not None:
        for key in ("energy", "denominator"):
            x, ystat = first[key], last[key]
            # Form the signed contrast before rounding the two window means.
            if key == "energy":
                delta = sum(k[:256]) / sum(d[:256]) - sum(k[256:]) / sum(d[256:])
            else:
                delta = (sum(d[:256]) - sum(d[256:])) / 256
            test = B.screen(float(delta), math.hypot(x["se"], ystat["se"]))
            if test["se"] == 0:
                test["passed"] = delta == 0
            out["halves"][key] = test
            checks["halves_" + key] = test["passed"]

    out["errors"].extend(key for key, passed in checks.items() if not passed)
    out["passed"] = not out["errors"]
    return B.clean(out)


def reconstruct_mc(directory, stage, record):
    doc = read_summary(directory / "summary.json", stage)
    record["summary"] = doc
    mc = {}
    for trial, name in enumerate(TRIALS):
        try:
            info, layers, q, factor = trial_metadata(doc, trial)
            d, k, orders, labels, discarded = read_trial(
                directory / (name + ".jsonl"), doc["discard"], layers)
            stat = trial_statistics(d, k, orders, doc["beta"], q, factor, info,
                                    labels, discarded)
            record["trials"][name] = stat
            if not stat["passed"]:
                record["errors"].append(name + " diagnostics failed")
            main = stat["windows"]["main"]
            if main is not None:
                e = main["energy"]
                mc[name] = dict(value=e["value"], se=e["se"])
        except B.ERRORS as exc:
            record["trials"][name] = dict(passed=False, errors=[str(exc)])
            record["errors"].append(name + ": " + str(exc))

    if all(name in mc for name in TRIALS):
        mc["gap"] = dict(value=mc["odd"]["value"] - mc["even"]["value"],
                         se=math.hypot(mc["odd"]["se"], mc["even"]["se"]))
        rebuilt = record["trials"]
        gap = (rebuilt["odd"]["reconstructed"]["E"] -
               rebuilt["even"]["reconstructed"]["E"])
        if doc["gap"] != gap:
            record["errors"].append("summary gap mismatch")
            record["mc_metadata_valid"] = False
    return mc


def compare_stage(stage, root, doc, previous, refs):
    beta, dt, discard, key = B.SETTINGS[stage]
    att = doc["stages"].get(stage)
    access = B.flags(att, ("authorized", "mc_locked", "ed_locked",
                           "inputs_verified", "stage_metadata_verified",
                           "trial_metadata_verified"))
    if isinstance(att, dict):
        for field, value in dict(mc_pin=MC_PIN, ed_pin=B.ED_PIN, ed_beta=key,
                                 stage=stage, stream=301 + STAGES.index(stage),
                                 beta=beta, dt=dt, discard=discard, keep=M).items():
            if isinstance(att.get(field), bool) or att.get(field) != value:
                access.append("stage metadata mismatch: " + field)
    if access:
        record = B.blank_stage(stage, "UNVERIFIED_OR_UNAUTHORIZED_INPUTS")
        record["errors"].extend(access)
        record["passed"] = False
        return record

    record = B.blank_stage(stage)
    execution = B.flags(att, ("mc_clean_exit", "ed_clean_exit", "no_warnings"))
    record["errors"].extend(execution)
    record["mc_metadata_valid"] = True
    try:
        mc = reconstruct_mc(root / "mc" / stage, stage, record)
    except B.ERRORS as exc:
        mc = {}
        record["mc_metadata_valid"] = False
        record["errors"].append("MC: " + str(exc))

    if key not in refs:
        refs[key] = B.read_reference(root / "ed" / key / "reference.csv", key, refs)
    ed = refs[key]
    ref = ed["parsed"] if ed["valid"] else None
    if ref is None:
        record["errors"].extend("ED: " + e for e in ed["errors"])

    for name, row in record["rows"].items():
        try:
            m = mc.get(name)
            row["mc"] = m
            if m is None:
                row["errors"].append("missing or undefined MC estimate")
            if ref is None:
                row["errors"].append("missing or invalid ED reference")
            else:
                f, a = ref["finite"][name], ref["asymptotic"][name]
                row["finite_ed"], row["asymptotic_ed"] = f, a
                p = f["value"] - a["value"]
                u = f["uncertainty"] + a["uncertainty"]
                row["projection"] = B.clean(dict(delta=p, uncertainty=u,
                                                 allowance=abs(p) + u))
                if m is not None:
                    test = B.screen(m["value"] - f["value"], m["se"], f["uncertainty"])
                    row["finite_comparison"] = test
                    if not test["passed"]:
                        row["errors"].append("finite-beta compatibility failed")
                    row["asymptotic_comparison"] = B.clean(dict(
                        delta=m["value"] - a["value"], mc_se=m["se"],
                        ed_uncertainty=a["uncertainty"]))
                if name in TRIALS:
                    rebuilt = record["trials"][name].get("reconstructed")
                    if rebuilt is not None:
                        z = ref["norms"][TRIALS.index(name)]
                        row["normalization"] = B.clean(dict(
                            mc=rebuilt["Z"], ed=z, delta=rebuilt["Z"] - z,
                            descriptive_only=True))

            if previous is not None:
                old = previous["rows"][name]["mc"]
                if m is None or old is None:
                    row["errors"].append("undefined preceding-stage difference")
                else:
                    delta = m["value"] - old["value"]
                    se = math.hypot(m["se"], old["se"])
                    change = dict(previous=previous["stage"], delta=delta, se=se)
                    if stage in ("warm", "fine"):
                        change.update(B.screen(delta, se))
                        if not change["passed"]:
                            row["errors"].append("discard or grouping compatibility failed")
                    if stage == "fine":
                        change["sensitivity"] = abs(delta) + 4 * se
                    row["stage_difference"] = B.clean(change)
        except B.ERRORS as exc:
            row["errors"].append("undefined comparison: " + str(exc))
        row["errors"].extend(execution)
        if row["errors"]:
            record["errors"].append(name + ": " + ", ".join(row["errors"]))
    record["passed"] = not record["errors"]
    return B.clean(record)


def final_assessment(fine, chain_passed, att):
    invalid = "UNDEFINED_OR_INVALID_INPUT"
    result = dict(finite_setting_status=invalid, ed_status=invalid,
                  projected_status=invalid, projection_adequate=None,
                  step_compatible=None, finite_compatible=None,
                  projected_lower=None, projected_components=None,
                  discretization_allowance=0.0, observables={})
    for name, row in fine["rows"].items():
        m, a, p, d = (row[k] for k in ("mc", "asymptotic_ed",
                                        "projection", "stage_difference"))
        item = dict(projection_passed=None, projection_limit=None,
                    step_sensitivity=None, projected_agreement=None)
        result["observables"][name] = item
        if d is not None:
            item["step_sensitivity"] = d.get("sensitivity")
        if m is not None and p is not None:
            item["projection_limit"] = m["se"] + p["uncertainty"]
            item["projection_passed"] = abs(p["delta"]) <= item["projection_limit"]
            if a is not None:
                item["projected_agreement"] = B.screen(
                    m["value"] - a["value"], m["se"],
                    a["uncertainty"] + p["allowance"])

    gap = fine["rows"]["gap"]
    m, a, p = gap["mc"], gap["asymptotic_ed"], gap["projection"]
    valid_mc = (fine.get("mc_metadata_valid") is True and
                all(fine["trials"][k]["passed"] is True for k in TRIALS) and
                not B.flags(att, ("mc_clean_exit", "no_warnings")))
    if m is not None:
        result["finite_setting_lower"] = m["value"] - 4 * m["se"]
        result["finite_setting_status"] = B.positivity(
            result["finite_setting_lower"], valid_mc)
    if a is not None:
        result["ed_lower"] = a["value"] - a["uncertainty"]
        result["ed_status"] = B.positivity(
            result["ed_lower"], not B.flags(att, ("ed_clean_exit", "no_warnings")))
    if m is not None and p is not None:
        result["projected_components"] = dict(
            gap=m["value"], four_se=4 * m["se"], projection=p["allowance"],
            discretization=0.0)
        result["projected_lower"] = m["value"] - 4 * m["se"] - p["allowance"]

    items = list(result["observables"].values())
    proj = [v["projection_passed"] for v in items]
    if None not in proj:
        result["projection_adequate"] = all(proj)
    for field, source in (("step_compatible", "stage_difference"),
                          ("finite_compatible", "finite_comparison")):
        tests = [row[source] for row in fine["rows"].values()]
        if all(t is not None and "passed" in t for t in tests):
            result[field] = all(t["passed"] for t in tests)

    agreements = [v["projected_agreement"] for v in items]
    if not chain_passed:
        result["projected_status"] = "STAGE_FAILED_OR_INCOMPLETE"
    elif result["projection_adequate"] is not True:
        result["projected_status"] = "INSUFFICIENT_PROJECTION"
    elif result["ed_status"] != "POSITIVE":
        result["projected_status"] = "ED_POSITIVITY_NOT_ESTABLISHED"
    elif result["projected_lower"] is None or any(t is None for t in agreements):
        result["projected_status"] = invalid
    elif result["projected_lower"] <= 0:
        result["projected_status"] = "UNRESOLVED_NONZERO_GAP"
    elif not all(t["passed"] for t in agreements):
        result["projected_status"] = "PROJECTED_AGREEMENT_FAILED"
    else:
        result["projected_status"] = "RESOLVED_POSITIVE_MC_GAP"
    return B.clean(result)


def main():
    global B
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--through", required=True, choices=("precheck",) + STAGES)
    for name in ("inputs", "precheck", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    warnings.simplefilter("error")
    np.seterr(all="raise")
    args.out.mkdir(mode=0o700, exist_ok=False)
    status = dict(through=args.through, precheck_passed=False, stages={},
                  next_permission=None, decision="STOP_AND_DIAGNOSE",
                  final_assessment_available=False, automatic_escalation=False)
    limit = -1 if args.through == "precheck" else STAGES.index(args.through)
    table = dict(through=args.through, mc_pin=MC_PIN, base_sha256=BASE_SHA256,
                 precheck_errors=[], stages={}, references={}, final=None,
                 thresholds=dict(min_ess=64, maximum_share=1 / 8,
                     denominator_strict_se=5, energy_se_ratio=[0.5, 2],
                     iid_se_ratio=[0.5, 2], bias_se=0.5, maximum_deletion_se=2,
                     contrast_se=4, projection_fine_se=1,
                     positive_energy_se_all_windows=True,
                     positive_denominators=True, zero_se_requires_exact_zero=True),
                 limitations=[
                     "Observed concentration cannot exclude unseen influential orders.",
                     "Four-SE screens have no guaranteed marginal or simultaneous coverage.",
                     "ED uncertainties are conditional numerical estimates.",
                     "Grouping sensitivity is descriptive beyond its compatibility screen.",
                     "Finite-beta agreement does not establish adequate projection."])
    try:
        B = load_base()
    except Exception as exc:
        table["precheck_errors"].append(str(exc))
        for i, name in enumerate(STAGES):
            state = "BLOCKED_PREREQUISITE" if i <= limit else "NOT_YET_AUTHORIZED"
            status["stages"][name] = state
            table["stages"][name] = dict(state=state, passed=None)
        for filename, obj in (("comparison.json", table), ("status.json", status)):
            with (args.out / filename).open("x", encoding="utf-8") as out:
                json.dump(obj, out, allow_nan=False, indent=2, sort_keys=True)
                out.write("\n")
        return 1

    doc = {}
    try:
        sha = digest(Path(__file__))
        table.update(ed_pin=B.ED_PIN, contract=B.CONTRACT,
                     ed_schema_sha256=B.SCHEMA_SHA256, comparator_sha256=sha)
        require(sys.version_info[:3] == (3, 9, 25), "Python version")
        require(np.__version__ == "2.0.2" and scipy.__version__ == "1.13.1",
                "dependency versions")
        doc = B.load_json(args.precheck)
        table["precheck_errors"] = B.precheck(doc, sha)
        status["precheck_passed"] = not table["precheck_errors"]
    except B.ERRORS as exc:
        table["precheck_errors"].append(str(exc))

    proceed = status["precheck_passed"]
    previous = None
    for i, stage in enumerate(STAGES):
        if i > limit:
            record = B.blank_stage(stage, "NOT_YET_AUTHORIZED")
        elif not proceed:
            record = B.blank_stage(stage, "BLOCKED_PREREQUISITE")
        else:
            try:
                record = compare_stage(stage, args.inputs, doc, previous,
                                       table["references"])
            except B.ERRORS as exc:
                record = B.blank_stage(stage, "COMPARISON_ERROR")
                record["errors"].append(str(exc))
                record["passed"] = False
            record["state"] = "PASS" if record["passed"] else "FAIL"
            previous = record
            proceed = record["passed"]
        table["stages"][stage] = record
        status["stages"][stage] = record["state"]

    if limit == len(STAGES) - 1:
        try:
            attestations = doc.get("stages") if isinstance(doc, dict) else None
            att = attestations.get("fine", {}) if isinstance(attestations, dict) else {}
            table["final"] = final_assessment(table["stages"]["fine"], proceed, att)
            status["final_assessment_available"] = True
        except B.ERRORS as exc:
            table["final"] = dict(errors=[str(exc)],
                                  projected_status="UNDEFINED_OR_INVALID_INPUT")
            proceed = False

    if proceed:
        if limit < len(STAGES) - 1:
            status["next_permission"] = STAGES[limit + 1]
            status["decision"] = "ELIGIBLE_FOR_NEXT_STAGE_APPROVAL"
        else:
            status["decision"] = "FINAL_REPORT_ONLY"
    B.write_json(args.out / "comparison.json", table)
    B.write_json(args.out / "status.json", status)
    return 0 if proceed else 1


if __name__ == "__main__":
    sys.exit(main())
