"""Independent confirmation of the historical checks and the diagnostic basis."""
import json
from pathlib import Path
import sys

from gate import continuous

OUT = Path("pairanalysis/checked8")


def read(path):
    return json.loads(Path(path).read_text())


def save(name, value):
    with (OUT/name).open("x") as f:
        json.dump(value, f, indent=2, allow_nan=False)


def errors(x, ref):
    if x is None or ref is None:
        return dict(difference=None, relative=None)
    return dict(difference=x-ref, relative=x/ref-1 if ref != 0 else None)


def records(plan, truth, predictions, gate):
    checks = gate["checks"]
    rows = {}
    for name in plan["apply"]:
        field = "ratio" if name == "ratio" else "gap"
        ref = truth["Delta" if name == "ratio" else name]
        row = dict(reference=ref)
        for key in "ab":
            source = predictions[key][name]
            estimate = source[field]
            candidate = source["candidate_"+field]
            row[key] = dict(estimate=estimate, candidate=candidate,
                shape=checks[key+"_"+name+"_shape"], accuracy=checks[key+"_"+name+"_accuracy"],
                reasons=source["reasons"], error=errors(estimate,ref), candidate_error=errors(candidate,ref))
        row["depth"] = dict(passed=checks[name+"_depth"],
            error=errors(row["b"]["estimate"],row["a"]["estimate"]),
            candidate_error=errors(row["b"]["candidate"],row["a"]["candidate"]))
        rows[name] = row
    return rows


def run():
    plan = read("p03/plan.json")["exact_gate"]
    orig = read("rank8/ab_gate/review.json")
    raw = read("fuzz_sparse/r2/43224/start1.sealed.json")
    truth = {k:raw[k] for k in ("S","J","Delta")}
    gates, detail = {}, {}
    for basis in ("reference", "full"):
        pred = {k:read(f"pairanalysis/N8/{basis}/{k}.json") for k in "ab"}
        result = continuous(plan, truth, pred)
        if set(result["checks"]) != set(orig["checks"]) or len(result["checks"]) != 15:
            raise ValueError("gate fields")
        if any(type(v) is not bool for v in result["checks"].values()):
            raise ValueError("gate type")
        gates[basis] = result
        detail[basis] = records(plan, truth, pred, result)
    save("details.json", dict(registered_plan=plan, bases=detail))
    save("review.json", dict(diagnostic_only=True, gates=gates,
         reference_reproduced=gates["reference"] == orig))


if __name__=="__main__":
    try:
        run()
    except Exception as e:
        print("gate_error", type(e).__name__, file=sys.stderr)
        sys.exit(2)
