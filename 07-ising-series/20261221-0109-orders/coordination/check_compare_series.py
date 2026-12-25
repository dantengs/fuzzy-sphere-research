"""check_compare_series.py -- synthetic comparator checks only."""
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

SHA = "a31cd7d2df320de8e8c26b30d2d0e554fe717128790b7c224615b6fa478b4025"
MC = "d8311c851ec21956dddc1d4365874070e36b5318"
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

    def evaluate(ds, ks):
        z = math.fsum(ds) / 512
        n = math.fsum(ks) / 512
        info = dict(D_reduced=z, K_reduced=n, Z=z, K=n, E=n / z)
        return c.trial_statistics(ds, ks, orders, 0.5, 2.0, 1.0, info)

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

    bad = evaluate([1.0] + [1e-6] * 511, k)
    check(not bad["passed"] and not bad["checks"]["weight_ess"]
          and not bad["checks"]["weight_share"], "weight concentration")
    bad = evaluate(d, [1000.0] + k[1:])
    check(not bad["passed"] and not bad["checks"]["influence_ess"]
          and not bad["checks"]["influence_share"], "influence concentration")
    bad = evaluate(d, [1.0] * 512)
    check(not bad["passed"] and not bad["checks"]["positive_iid_se"]
          and not bad["checks"]["main_positive_energy_se"], "zero variance")
    bad = evaluate([0.5] * 256 + [0.25] * 256, k)
    check(not bad["checks"]["halves_denominator"], "zero-SE unequal halves")

    for n, expected in ((63, False), (64, True)):
        obj = c.concentration([Fraction(1)] * n)
        check((obj["ess"] >= 64) == expected, "ESS boundary")
    close(c.concentration([Fraction(1)] * 8)["maximum_share"], 1 / 8)


def records(c, root):
    path = root / "synthetic.jsonl"
    rows = [[i, [0, 1, 2, 0], 1, 2, 0.5, -0.25]
            for i in range(-2, 512)]

    def write(items):
        path.write_text("".join(json.dumps(r) + "\n" for r in items),
                        encoding="utf-8")

    write(rows)
    d, k, n = c.read_trial(path, 2, 4)
    check(len(d) == len(k) == len(n) == 512 and n == [3] * 512,
          "discard and retained accounting")
    for items in (rows[:-1], rows[1:], rows + [rows[-1]],
                  rows[:10] + rows[11:]):
        write(items)
        rejects(c.read_trial, path, 2, 4)

    for col, value in ((0, 99), (1, [0, True, 2, 0]),
                       (1, [0, -1, 2, 0]), (2, 9), (3, 9),
                       (4, 0.0), (5, float("nan"))):
        changed = copy.deepcopy(rows)
        changed[0][col] = value
        write(changed)
        rejects(c.read_trial, path, 2, 4)

    rejects(c.read_trial, root / "missing.jsonl", 2, 4)


def attestation(c, stage):
    beta, dt, discard, key = c.B.SETTINGS[stage]
    a = dict(stage=stage, stream=201 + c.STAGES.index(stage),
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

        for field in ("authorized", "mc_clean_exit", "ed_clean_exit",
                      "no_warnings", "inputs_verified"):
            changed = copy.deepcopy(doc)
            changed["stages"]["pilot"][field] = False
            check(not c.compare_stage("pilot", root, changed, None, refs)["passed"],
                  "runtime evidence " + field)

        broken = copy.deepcopy(refs)
        broken["0.5"] = dict(valid=False, parsed=None,
                             errors=["missing finite uncertainty"])
        check(not c.compare_stage("pilot", root, doc, None, broken)["passed"],
              "missing ED evidence")
        broken = copy.deepcopy(refs)
        broken["0.5"]["parsed"]["finite"]["odd"]["value"] += 1.0
        check(not c.compare_stage("pilot", root, doc, None, broken)["passed"],
              "finite compatibility")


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
        stage_checks(c, root)
        stopping(c, root)
    print("PASS synthetic comparator checks")


if __name__ == "__main__":
    main()
