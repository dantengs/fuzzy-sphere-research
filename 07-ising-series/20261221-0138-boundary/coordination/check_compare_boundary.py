"""check_compare_boundary.py -- synthetic comparator checks only."""
import copy
import hashlib
import importlib.util
import json
import math
import sys
import tempfile
import warnings
from fractions import Fraction
from pathlib import Path
from unittest.mock import patch

SHA = "3559fc72fb4f7c515ef0eed342420117f8f831162d1f40f8804a66d0873be02f"
MC = "a8d64d40633395c92c1ddf7126e63dffc735c584"
ED = "4b38d211788554bb598158ecfc089fcd439865bc"


def check(ok, message):
    if not ok:
        raise AssertionError(message)


def close(x, y):
    check(math.isclose(x, y, rel_tol=2e-13, abs_tol=2e-15),
          "synthetic arithmetic mismatch")


def rejects(fn, *args):
    try:
        fn(*args)
    except (ValueError, OSError):
        return
    raise AssertionError("invalid record accepted")


def load(path):
    check(path.is_absolute() and path.is_file(), "absolute source required")
    check(hashlib.sha256(path.read_bytes()).hexdigest() == SHA,
          "candidate digest mismatch")
    spec = importlib.util.spec_from_file_location("_candidate", path)
    c = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(c)
    c.B = c.load_base()
    check(c.MC_PIN == c.B.MC_PIN == MC and c.B.ED_PIN == ED, "pins")
    check(sys.version_info[:3] == (3, 9, 25), "Python version")
    check(c.np.__version__ == "2.0.2" and c.scipy.__version__ == "1.13.1",
          "dependency versions")
    c.np.seterr(all="raise")
    return c


def statistics(c):
    # Alternate block imbalances, with identical first and last halves.
    signs = []
    for b in range(16):
        a = 9 if b % 2 == 0 else 7
        signs.extend(([1] * a + [-1] * (16 - a)) * 2)
    d = [0.5] * 512
    k = [0.5 * (2 + x) for x in signs]
    orders = [i % 5 for i in range(512)]

    labels = [i % 3 for i in range(512)]
    discarded = [2, 3, 1]

    def evaluate(ds, ks, js=None):
        z = math.fsum(ds) / 512
        n = math.fsum(ks) / 512
        info = dict(D_reduced=z, K_reduced=n, Z=z, K=n, E=n / z)
        return c.trial_statistics(ds, ks, orders, 0.5, 2.0, 1.0, info,
                                  labels if js is None else js, discarded)

    s = evaluate(d, k)
    check(s["passed"], "balanced trial should pass")
    check(all(s["checks"].values()), "successful trial checks")
    close(s["weight"]["ess"], 512)
    close(s["influence"]["ess"], 512)
    close(s["iid_se"], 1 / math.sqrt(511))
    close(s["windows"]["main"]["energy"]["value"], 2)
    close(s["windows"]["main"]["energy"]["se"], 0.125 / math.sqrt(15))
    close(s["max_centered_contribution"], 1 / 512)
    close(s["orders"]["below"], 0)
    close(s["orders"]["above"],
          1 - math.exp(-1) * sum(1 / math.factorial(i) for i in range(5)))
    check(s["halves"]["denominator"]["passed"], "exact zero contrast")

    def check_labels(stat, ds, ks, js):
        obj = stat["labels"]
        check(obj["descriptive_only"] is True, "label diagnostics only")
        check(obj["label_order"] == [0, 1, 2], "label ordering")
        counts = [js.count(j) for j in range(3)]
        check(obj["retained_counts"] == counts, "retained label counts")
        check(obj["discarded_counts"] == discarded, "discarded label counts")
        check(obj["recorded_counts"] ==
              [a + b for a, b in zip(counts, discarded)],
              "combined label counts")
        check(sum(counts) == 512, "retained label total")

        den = [Fraction.from_float(v) for v in ds]
        num = [Fraction.from_float(v) for v in ks]
        total_d = sum(den)
        energy = sum(num) / total_d
        residual = [a - energy * b for a, b in zip(num, den)]
        total_y2 = sum(v * v for v in residual)

        for key in ("weight_share", "signed_influence",
                    "influence_variance_share",
                    "influence_variance_contribution"):
            check(len(obj[key]) == 3, "per-label field " + key)

        for j in range(3):
            ix = [i for i, label in enumerate(js) if label == j]
            dj = sum((den[i] for i in ix), Fraction(0))
            yj = sum((residual[i] for i in ix), Fraction(0))
            y2j = sum((residual[i] ** 2 for i in ix), Fraction(0))
            close(obj["weight_share"][j], float(dj / total_d))
            close(obj["signed_influence"][j], float(yj / total_d))
            close(obj["influence_variance_contribution"][j],
                  float(512 * y2j / (511 * total_d ** 2)))
            if total_y2:
                close(obj["influence_variance_share"][j],
                      float(y2j / total_y2))
            else:
                check(obj["influence_variance_share"][j] is None,
                      "undefined zero-influence share")

        close(math.fsum(obj["weight_share"]), 1)
        close(math.fsum(obj["signed_influence"]), 0)
        close(math.fsum(obj["influence_variance_contribution"]),
              stat["iid_se"] ** 2)
        if total_y2:
            close(math.fsum(obj["influence_variance_share"]), 1)

    check_labels(s, d, k, labels)
    empty = evaluate(d, k, [0] * 512)
    check(empty["passed"] and empty["checks"] == s["checks"],
          "empty labels do not introduce gates")
    check_labels(empty, d, k, [0] * 512)
    check(empty["labels"]["retained_counts"] == [512, 0, 0],
          "empty retained groups")
    close(empty["windows"]["main"]["energy"]["value"],
          s["windows"]["main"]["energy"]["value"])
    close(empty["iid_se"], s["iid_se"])

    # Unequal denominators independently exercise paired deletion.
    x = [Fraction(i % 7 + 1, 8) for i in range(512)]
    y = [v * (2 + signs[i]) for i, v in enumerate(x)]
    j = c.jackknife(x, y, 32)
    ratios = []
    means = []
    for i in range(0, 512, 32):
        xx = x[:i] + x[i + 32:]
        yy = y[:i] + y[i + 32:]
        ratios.append(sum(yy) / sum(xx))
        means.append(sum(xx) / len(xx))
    for name, v, center in (
            ("energy", ratios, sum(y) / sum(x)),
            ("denominator", means, sum(x) / len(x))):
        mean = sum(v) / len(v)
        obj = j[name]
        close(obj["value"], float(center))
        close(obj["bias"], float(15 * (mean - center)))
        close(obj["max_delete"], float(max(abs(a - center) for a in v)))
        close(obj["se"], math.sqrt(float(
            Fraction(15, 16) * sum((a - mean) ** 2 for a in v))))
    close(j["min_delete_denominator"], float(min(means)))

    dx = [float(v) for v in x]
    ky = [float(v) for v in y]
    grouped = [0 if signs[i] < 0 else 1 + (i % 2)
               for i in range(512)]
    unequal = evaluate(dx, ky, grouped)
    check_labels(unequal, dx, ky, grouped)
    check(unequal["labels"]["signed_influence"][0] < 0
          and unequal["labels"]["signed_influence"][1] > 0
          and unequal["labels"]["signed_influence"][2] > 0,
          "group influences retain their signs")
    close(unequal["windows"]["main"]["energy"]["value"],
          j["energy"]["value"])
    close(unequal["windows"]["main"]["energy"]["se"],
          j["energy"]["se"])

    bad = evaluate([1.0] + [1e-6] * 511, k)
    check(not bad["passed"] and not bad["checks"]["weight_ess"]
          and not bad["checks"]["weight_share"], "weight concentration")
    bad = evaluate(d, [1000.0] + k[1:])
    check(not bad["passed"] and not bad["checks"]["influence_ess"]
          and not bad["checks"]["influence_share"], "influence concentration")
    bad = evaluate(d, [1.0] * 512)
    check(not bad["passed"] and not bad["checks"]["positive_iid_se"]
          and not bad["checks"]["main_positive_energy_se"], "zero variance")
    check_labels(bad, d, [1.0] * 512, labels)
    check(bad["labels"]["influence_variance_share"] == [None] * 3,
          "zero variance has no defined influence shares")
    bad = evaluate([0.5] * 256 + [0.25] * 256, k)
    check(not bad["checks"]["halves_denominator"], "zero-SE unequal halves")

    for n, expected in ((63, False), (64, True)):
        obj = c.concentration([Fraction(1)] * n)
        check((obj["ess"] >= 64) == expected, "ESS boundary")
    close(c.concentration([Fraction(1)] * 8)["maximum_share"], 1 / 8)


def records(c, root):
    path = root / "synthetic.jsonl"
    rows = [[i, [0, 1, 2, 0], 1, 2, i % 3, 0.5, -0.25]
            for i in range(-2, 512)]

    def write(items):
        path.write_text("".join(json.dumps(r) + "\n" for r in items),
                        encoding="utf-8")

    write(rows)
    d, k, n, labels, discarded = c.read_trial(path, 2, 4)
    check(len(d) == len(k) == len(n) == len(labels) == 512
          and n == [3] * 512, "discard and retained accounting")
    check(d == [0.5] * 512 and k == [-0.25] * 512,
          "paired moments preserved")
    check(labels == [i % 3 for i in range(512)],
          "retained labels preserve order")
    check(discarded == [0, 1, 1], "discarded labels excluded")
    repeated = copy.deepcopy(rows)
    repeated[10] = repeated[9].copy()
    for items in (rows[:-1], rows[1:], rows + [rows[-1]],
                  rows[:10] + rows[11:], repeated):
        write(items)
        rejects(c.read_trial, path, 2, 4)

    for col, value in ((0, 99), (1, [0, True, 2, 0]),
                       (1, [0, -1, 2, 0]), (1, [0, 1, 2]),
                       (2, 9), (3, 9), (4, -1), (4, 3),
                       (4, True), (4, 1.0), (4, None),
                       (5, 0.0), (5, -1.0), (5, None),
                       (6, None), (6, float("nan"))):
        for slot in (0, 2):
            changed = copy.deepcopy(rows)
            changed[slot][col] = value
            write(changed)
            rejects(c.read_trial, path, 2, 4)

    for slot in (0, 2):
        changed = copy.deepcopy(rows)
        changed[slot][5:] = [None, None]
        write(changed)
        rejects(c.read_trial, path, 2, 4)
        changed = copy.deepcopy(rows)
        del changed[slot][4]
        write(changed)
        rejects(c.read_trial, path, 2, 4)

    changed = copy.deepcopy(rows)
    changed[2][6] = 0.0
    write(changed)
    check(c.read_trial(path, 2, 4)[1][0] == 0.0,
          "zero numerator is permissible")
    rejects(c.read_trial, root / "missing.jsonl", 2, 4)


def attestation(c, stage):
    beta, dt, discard, key = c.B.SETTINGS[stage]
    a = dict(stage=stage, stream=301 + c.STAGES.index(stage),
             beta=beta, dt=dt, discard=discard, keep=512,
             mc_pin=MC, ed_pin=ED, ed_beta=key)
    for name in ("authorized", "mc_locked", "ed_locked", "inputs_verified",
                 "stage_metadata_verified", "trial_metadata_verified",
                 "mc_clean_exit", "ed_clean_exit", "no_warnings"):
        a[name] = True
    return a


def stage_checks(c, root):
    # Synthetic scalar table only. Isolate the candidate's stage arithmetic.
    mc = {"even": dict(value=1.0, se=0.03),
          "odd": dict(value=3.0, se=0.04),
          "gap": dict(value=2.0, se=0.05)}
    finite = {"even": dict(value=1.0, uncertainty=0.01),
              "odd": dict(value=3.0, uncertainty=0.02),
              "gap": dict(value=2.0, uncertainty=0.03)}
    asym = {"even": dict(value=0.99, uncertainty=0.004),
            "odd": dict(value=2.98, uncertainty=0.006),
            "gap": dict(value=1.99, uncertainty=0.01)}
    ref = dict(valid=True, errors=[], parsed=dict(
        finite=finite, asymptotic=asym, norms=[1.0, 1.0]))
    doc = {"stages": {s: attestation(c, s) for s in c.STAGES}}

    def synthetic_mc(directory, stage, record):
        for name in c.TRIALS:
            record["trials"][name] = dict(
                passed=True, errors=[], reconstructed={"Z": 1.0})
        return copy.deepcopy(mc)

    with patch.object(c, "reconstruct_mc", side_effect=synthetic_mc):
        refs = {key: copy.deepcopy(ref) for key in ("0.5", "1", "2")}
        prev = None
        stages = {}
        for stage in c.STAGES:
            r = c.compare_stage(stage, root, doc, prev, refs)
            check(r["passed"], "synthetic prefix stage " + stage)
            stages[stage] = r
            prev = r
        fine = stages["fine"]
        gap = fine["rows"]["gap"]
        close(gap["projection"]["delta"], 0.01)
        close(gap["projection"]["uncertainty"], 0.04)
        close(gap["projection"]["allowance"], 0.05)
        close(gap["finite_comparison"]["limit"], 0.23)
        close(gap["stage_difference"]["se"], math.hypot(0.05, 0.05))
        close(gap["stage_difference"]["sensitivity"], 4 * math.hypot(0.05, 0.05))
        check("passed" not in stages["middle"]["rows"]["gap"]["stage_difference"],
              "middle difference is descriptive")

        a = doc["stages"]["fine"]
        result = c.final_assessment(fine, True, a)
        check(result["projected_status"] == "RESOLVED_POSITIVE_MC_GAP",
              "synthetic resolution")
        close(result["projected_lower"], 1.75)
        close(result["discretization_allowance"], 0)
        close(result["observables"]["gap"]["projection_limit"], 0.09)
        close(result["observables"]["gap"]["projected_agreement"]["limit"], 0.26)

        altered = copy.deepcopy(fine)
        altered["rows"]["even"]["projection"].update(delta=0.5, allowance=0.514)
        result = c.final_assessment(altered, True, a)
        check(result["projected_status"] == "INSUFFICIENT_PROJECTION"
              and result["finite_setting_status"] == "POSITIVE",
              "projection separated from finite positivity")

        altered = copy.deepcopy(fine)
        altered["rows"]["gap"]["mc"]["value"] = 0.1
        result = c.final_assessment(altered, True, a)
        check(result["finite_setting_status"] == "UNRESOLVED_NONZERO_GAP"
              and result["projected_status"] == "UNRESOLVED_NONZERO_GAP",
              "nonpositive lower limits")
        check(c.final_assessment(fine, False, a)["projected_status"]
              == "STAGE_FAILED_OR_INCOMPLETE", "failed chain")
        altered = copy.deepcopy(fine)
        altered["rows"]["gap"]["asymptotic_ed"]["uncertainty"] = 3.0
        check(c.final_assessment(altered, True, a)["projected_status"]
              == "ED_POSITIVITY_NOT_ESTABLISHED", "ED positivity")

        old = copy.deepcopy(stages["pilot"])
        old["rows"]["odd"]["mc"]["value"] += 1.0
        bad = c.compare_stage("warm", root, doc, old, refs)
        check(not bad["passed"], "warm difference gate")
        bad = c.compare_stage("fine", root, doc, old, refs)
        check(not bad["passed"], "fine difference gate")

        for field in ("authorized", "mc_locked", "ed_locked",
                      "inputs_verified", "stage_metadata_verified",
                      "trial_metadata_verified", "mc_clean_exit",
                      "ed_clean_exit", "no_warnings"):
            for missing in (False, True):
                changed = copy.deepcopy(doc)
                att = changed["stages"]["pilot"]
                if missing:
                    del att[field]
                else:
                    att[field] = False
                check(not c.compare_stage(
                    "pilot", root, changed, None, refs)["passed"],
                    "runtime evidence " + field)

        for field, value in (("stream", 201), ("keep", 511),
                             ("discard", 128), ("stage", "warm"),
                             ("mc_pin", "0" * 40), ("ed_pin", "0" * 40),
                             ("ed_beta", "1"), ("beta", 1.0),
                             ("dt", 0.0125)):
            changed = copy.deepcopy(doc)
            changed["stages"]["pilot"][field] = value
            check(not c.compare_stage(
                "pilot", root, changed, None, refs)["passed"],
                "incorrect boundary attestation " + field)

        changed = copy.deepcopy(doc)
        del changed["stages"]["pilot"]
        check(not c.compare_stage("pilot", root, changed, None, refs)["passed"],
              "missing stage attestation")

        broken = copy.deepcopy(refs)
        broken["0.5"] = dict(valid=False, parsed=None,
                             errors=["missing finite uncertainty"])
        check(not c.compare_stage("pilot", root, doc, None, broken)["passed"],
              "missing ED evidence")
        broken = copy.deepcopy(refs)
        broken["0.5"]["parsed"]["finite"]["odd"]["value"] += 1.0
        check(not c.compare_stage("pilot", root, doc, None, broken)["passed"],
              "finite compatibility")


def metadata_checks(c, root):
    # Synthetic algebra only. The independent verifier checks physical rates.
    path = root / "synthetic-summary.json"
    doc = dict(method="boundary-v1", stage="pilot", stream=301,
               N=5, Ne=5, h=3.160, V0=9.5, V1=2.0,
               beta=0.5, dt=0.025, discard=64, keep=512,
               rng="PCG64", numpy="2.0.2", python="3.9.25 synthetic",
               raw_moments="reduced", summary_Z_K="absolute",
               columns=["index", "orders", "left", "right",
                        "label", "D", "K"], gap=0.0)
    h = c.np.diag([0.0, 1.0, 1.0, 1.0]).tolist()
    for trial, name in enumerate(("even", "odd")):
        t = c.np.sqrt([1.0, 5.0, 10.0, 0.0]) / 4
        if trial:
            t *= c.np.array([5, 3, 1, 0]) / math.sqrt(5)
        doc[name] = dict(seed=[20261221, 301, trial],
                         parity=1 - 2 * trial, layers=20,
                         H=h, trial=t.tolist(), shift=1.0,
                         rate=1.0, block_power=1,
                         absolute_prefactor=1.0,
                         D_reduced=0.5, K_reduced=0.25,
                         Z=0.5, K=0.25, E=0.5)

    def write(obj):
        path.write_text(json.dumps(obj), encoding="utf-8")

    write(doc)
    parsed = c.read_summary(path, "pilot")
    for trial in (0, 1):
        info, layers, rate, factor = c.trial_metadata(parsed, trial)
        check(layers == 20 and rate == factor == 1.0
              and info["block_power"] == 1, "boundary metadata")

    for field, value in (("method", "series-v1"), ("stream", 201),
                         ("columns", ["index", "orders", "left",
                                      "right", "D", "K"]),
                         ("raw_moments", "absolute"), ("keep", 511)):
        changed = copy.deepcopy(doc)
        changed[field] = value
        write(changed)
        rejects(c.read_summary, path, "pilot")

    for field, value in (("block_power", 0), ("block_power", 3),
                         ("block_power", True), ("rate", 0.0),
                         ("shift", 2.0), ("absolute_prefactor", 2.0),
                         ("seed", [20261221, 201, 0])):
        changed = copy.deepcopy(doc)
        changed["even"][field] = value
        rejects(c.trial_metadata, changed, 0)

    changed = copy.deepcopy(doc)
    del changed["even"]["block_power"]
    try:
        c.trial_metadata(changed, 0)
    except (ValueError, KeyError):
        pass
    else:
        raise AssertionError("missing block_power accepted")

    d = [0.5] * 512
    k = [0.25] * 512
    info = dict(D_reduced=0.5, K_reduced=0.25,
                Z=1.0, K=0.5, E=0.5)
    for field in ("D_reduced", "K_reduced", "Z", "K", "E"):
        wrong = dict(info)
        wrong[field] += 1.0
        stat = c.trial_statistics(d, k, [1] * 512, 0.5, 1.0, 2.0,
                                  wrong, [0] * 512, [0, 0, 0])
        check(not stat["passed"]
              and "summary mismatch: " + field in stat["errors"],
              "incorrect summary normalization " + field)


def stopping(c, root):
    b = c.B
    doc = dict(schema="onegap-precheck-v1", mc_pin=MC, ed_pin=ED,
               contract=b.CONTRACT, ed_schema_sha256=b.SCHEMA_SHA256,
               comparator_sha256=SHA, source_reviews_passed=True,
               comparator_review_passed=True, inputs_locked=True,
               epyc9755_confirmed=True,
               mc_check=dict(clean_exit=True, all_tests_run=True,
                             no_skips=True, no_warnings=True, passed=True),
               ed_check=dict(clean_exit=True, no_warnings=True,
                             assembly_passed=True, trials_passed=True, passed=True),
               stages={"pilot": attestation(c, "pilot")})
    pre = root / "synthetic-precheck.json"
    pre.write_text(json.dumps(doc), encoding="utf-8")

    def run(through, name):
        out = root / name
        argv = [str(c.__file__), "--through", through, "--inputs", str(root),
                "--precheck", str(pre), "--out", str(out)]
        with patch.object(sys, "argv", argv):
            code = c.main()
        return code, b.load_json(out / "status.json"), b.load_json(
            out / "comparison.json")

    code, status, table = run("precheck", "precheck-out")
    check(code == 0 and status["next_permission"] == "pilot"
          and not status["automatic_escalation"], "precheck routing")
    check(all(x == "NOT_YET_AUTHORIZED" for x in status["stages"].values()),
          "precheck reads no physical stages")

    # Missing synthetic MC and ED records must stop the prefix.
    code, status, table = run("warm", "missing-out")
    check(code == 1 and status["decision"] == "STOP_AND_DIAGNOSE"
          and status["next_permission"] is None, "stop on absent inputs")
    check(status["stages"]["pilot"] == "FAIL"
          and status["stages"]["warm"] == "BLOCKED_PREREQUISITE"
          and status["stages"]["middle"] == "NOT_YET_AUTHORIZED",
          "prefix stopping and authorization")
    check(table["stages"]["pilot"]["errors"], "failure evidence retained")

    doc["mc_check"]["no_skips"] = False
    pre.write_text(json.dumps(doc), encoding="utf-8")
    code, status, table = run("pilot", "failed-precheck-out")
    check(code == 1 and not status["precheck_passed"]
          and status["stages"]["pilot"] == "BLOCKED_PREREQUISITE"
          and table["precheck_errors"], "failed preflight blocks sampling")


def main():
    check(len(sys.argv) == 2, "supply absolute comparator path")
    warnings.simplefilter("error")
    c = load(Path(sys.argv[1]))
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        statistics(c)
        records(c, root)
        metadata_checks(c, root)
        stage_checks(c, root)
        stopping(c, root)
    print("PASS synthetic comparator checks")


if __name__ == "__main__":
    main()
