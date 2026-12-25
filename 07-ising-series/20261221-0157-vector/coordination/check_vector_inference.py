"""Blind synthetic checks for vector_inference.py. No physical inputs."""

import json
import math
from itertools import product

from vector_inference import evaluate


def run():
    def check(condition, label):
        if not condition:
            raise AssertionError(label)

    def near(actual, expected, label):
        check(math.isclose(actual, expected, rel_tol=2e-12,
                           abs_tol=2e-12), label)

    def inputs(g=-100.0, s=0.0, v=100.0, sg=3.0, ss=4.0, sv=5.0,
               ug=1.0, us=2.0, uv=3.0, shift=0.0):
        def item(x, se, u, offset=0.0):
            return {
                "mc": {"value": x, "se": se},
                "finite_ed": {"value": x, "uncertainty": u},
                "asymptotic_ed": {
                    "value": x - offset, "uncertainty": u
                },
            }

        return {
            "G": item(g, sg, ug),
            "S": item(s, ss, us),
            "V": item(v, sv, uv, shift),
            "A": item(s - g, math.hypot(ss, sg), us + ug),
        }

    def call(stage, data, previous=None, eligible=True):
        result = evaluate(stage, data, previous, eligible)
        json.dumps(result, allow_nan=False)
        check(type(result["passed"]) is bool, "stage boolean")
        check(set(result["rows"]) == set("GSVABR"), "row names")
        for row in result["rows"].values():
            check(all(k in row for k in (
                "mc", "finite_ed", "asymptotic_ed",
                "finite_comparison", "asymptotic_comparison",
                "projection", "stage_difference"
            )), "row fields")
        check(("final" in result) == (stage == "fine"), "final scope")
        return result

    def prefix(data):
        previous = None
        records = {}
        for stage in ("pilot", "warm", "middle", "long", "fine"):
            current = call(stage, data, previous)
            check(current["passed"], "prefix " + stage)
            records[stage] = current
            previous = current
        return records

    data = inputs()
    original = json.dumps(data, sort_keys=True)
    records = prefix(data)
    check(json.dumps(data, sort_keys=True) == original, "input mutation")
    pilot = records["pilot"]
    long = records["long"]
    fine = records["fine"]
    rows = fine["rows"]
    final = fine["final"]

    near(rows["B"]["mc"]["value"], 200.0, "signed B")
    near(rows["B"]["mc"]["se"], math.sqrt(34.0), "B SE")
    near(rows["B"]["finite_ed"]["uncertainty"], 4.0, "B ED sum")
    near(rows["R"]["mc"]["value"], 2.0, "ratio")
    near(rows["R"]["mc"]["se"], math.sqrt(98.0) / 100.0, "ratio SE")

    gradients = {
        "G": (1, 0, 0), "S": (0, 1, 0), "V": (0, 0, 1),
        "A": (-1, 1, 0), "B": (-1, 0, 1),
        "R": (0.01, -0.02, 0.01),
    }
    for i, gi in gradients.items():
        for j, gj in gradients.items():
            expected = sum(x * y * z for x, y, z in
                           zip(gi, gj, (9.0, 16.0, 25.0)))
            near(fine["covariance"][i][j], expected, "cov " + i + j)
            near(fine["stage_difference_covariance"][i][j],
                 2 * expected, "difference cov " + i + j)

    check(pilot["stage_difference_covariance"] is None, "pilot covariance")
    check(pilot["rows"]["R"]["stage_difference"] is None, "pilot delta")
    for stage in ("middle", "long"):
        check("passed" not in records[stage]["rows"]["R"]["stage_difference"],
              "descriptive stage change")

    fieller = fine["ratio"]["mc"]["fieller"]
    check(fieller["bounded"] and fieller["lower"] < 2 < fieller["upper"],
          "bounded Fieller")
    for endpoint in (fieller["lower"], fieller["upper"]):
        near((200 - endpoint * 100) ** 2,
             16 * (25 + 16 * endpoint ** 2 + 9 * (endpoint - 1) ** 2),
             "Fieller endpoint")

    corners = [(v - g) / (s - g)
               for g, s, v in product((-101.0, -99.0),
                                      (-2.0, 2.0), (97.0, 103.0))]
    for field in ("finite_ed", "asymptotic_ed"):
        diag = fine["ratio"][field]
        near(diag["lower"], min(corners), "ED minimum")
        near(diag["upper"], max(corners), "ED maximum")
        near(rows["R"][field]["uncertainty"],
             max(abs(x - 2) for x in corners), "ED displacement")

    resolved = "RESOLVED_POSITIVE_MC_GAP"
    for name in ("A", "B"):
        check(final["gaps"][name]["projected_status"] == resolved,
              "resolved " + name)
    near(final["gaps"]["A"]["projected_lower"], 100 - 20 - 6,
         "projected denominator")
    check(final["ratio"]["projected_status"] == "RESOLVED_POSITIVE_MC_RATIO",
          "resolved ratio")

    changed = inputs()
    changed["V"]["mc"]["value"] += 7.0
    signed = call("fine", changed, long)
    check(signed["passed"], "compatible signed step")
    row = signed["rows"]["V"]
    near(row["finite_comparison"]["delta"], 7.0, "finite residual")
    near(row["asymptotic_comparison"]["delta"], 7.0, "asymptotic residual")
    near(row["stage_difference"]["delta"], 7.0, "signed step")
    near(row["stage_difference"]["sensitivity"],
         7 + 4 * math.hypot(5, 5), "step sensitivity")

    low, high = inputs(), inputs()
    low["V"]["mc"]["value"] -= 19.0
    high["V"]["mc"]["value"] += 19.0
    low_pilot = call("pilot", low)
    check(low_pilot["passed"], "low pilot")
    warm = call("warm", high, low_pilot)
    check(not warm["passed"] and
          not warm["rows"]["V"]["stage_difference"]["passed"],
          "warm failure")
    low_long = call("long", low, records["middle"])
    check(low_long["passed"], "descriptive long change")
    step = call("fine", high, low_long)
    check(step["rows"]["V"]["finite_comparison"]["passed"] and
          not step["rows"]["V"]["stage_difference"]["passed"] and
          not step["passed"], "isolated step failure")
    check(step["final"]["gaps"]["B"]["projected_status"] != resolved,
          "step blocks projected gap")

    projected = prefix(inputs(shift=30.0))["fine"]
    check(projected["passed"], "projection separate from stage")
    near(projected["rows"]["V"]["projection"]["delta"], 30.0,
         "signed projection")
    near(projected["rows"]["V"]["projection"]["allowance"], 36.0,
         "projection allowance")
    check(projected["final"]["gaps"]["B"]["projected_status"] ==
          "INSUFFICIENT_PROJECTION", "projection failure")
    check(projected["final"]["gaps"]["A"]["projected_status"] == resolved,
          "unaffected scalar assessment")

    denied = call("fine", data, long, False)
    check(not denied["passed"] and not denied["final"]["eligible"],
          "ineligible stage")
    check(denied["final"]["ratio"]["projected_status"] ==
          "INSUFFICIENT_EVIDENCE", "ineligible ratio")
    check(not call("fine", data, records["middle"])["passed"],
          "wrong predecessor")
    check(not call("warm", data, None)["passed"], "missing predecessor")
    check(not call("middle", data, warm)["passed"], "failed predecessor")
    try:
        evaluate("pilot", data, None, 1)
    except ValueError:
        pass
    else:
        raise AssertionError("nonboolean eligibility")

    unstable = inputs(ss=30.0)
    blocked = call("fine", unstable, long)
    check(not blocked["passed"] and
          blocked["ratio"]["status"] == "UNRESOLVED_RATIO",
          "unresolved MC ratio")
    check(blocked["rows"]["R"]["mc"] is None and
          blocked["ratio"]["mc"]["fieller"] is None,
          "suppressed MC inference")
    check(blocked["covariance"]["R"]["B"] is None,
          "undefined ratio covariance")
    near(blocked["covariance"]["A"]["B"], 9.0, "retained covariance")
    check(blocked["final"]["gaps"]["B"]["projected_status"] == resolved,
          "retained independent gap")
    check(blocked["final"]["ratio"]["projected_status"] ==
          "UNRESOLVED_RATIO", "blocked final ratio")

    boundary = call("pilot", inputs(s=-80.0))
    check(not boundary["ratio"]["mc"]["separated"] and
          boundary["rows"]["R"]["mc"] is None, "strict MC separation")

    ed_bad = call("pilot", inputs(us=99.0))
    check(not ed_bad["passed"] and
          ed_bad["rows"]["R"]["finite_ed"] is None and
          ed_bad["rows"]["R"]["asymptotic_ed"] is None and
          ed_bad["rows"]["R"]["mc"] is not None, "strict ED separation")
    check(ed_bad["rows"]["B"]["passed"], "retained ED gap")

    negative = prefix(inputs(s=-200.0))["fine"]
    check(negative["ratio"]["status"] == "STABLE", "negative denominator")
    near(negative["rows"]["R"]["mc"]["value"], -2.0, "signed ratio")
    check(negative["final"]["gaps"]["A"]["projected_status"] != resolved,
          "negative gap")
    check("PROJECTED_DENOMINATOR_NOT_POSITIVE" in
          negative["final"]["ratio"]["blockers"], "denominator positivity")

    zero_limit = prefix(inputs(s=-79.0, ug=0.25, us=0.25))["fine"]
    gap = zero_limit["final"]["gaps"]["A"]
    near(gap["projected_lower"], 0.0, "zero projected limit")
    check(gap["finite_setting_status"] == "POSITIVE" and
          gap["projected_status"] == "UNRESOLVED_NONZERO_GAP",
          "strict projected positivity")
    check(zero_limit["final"]["ratio"]["projected_status"] !=
          "RESOLVED_POSITIVE_MC_RATIO", "zero denominator limit")
