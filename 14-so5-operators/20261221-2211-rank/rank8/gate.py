"""Boolean-only exact checks. The first stage has no discrete prediction."""
import json
from pathlib import Path
import sys

from ed_gate import evaluate


def read(path):
    return json.loads(Path(path).read_text())


def continuous(plan, truth, pred):
    checks = {}
    for name in plan["apply"]:
        field = "ratio" if name == "ratio" else "gap"
        goal = truth["Delta" if name == "ratio" else name]
        vals = []
        for k in "ab":
            obj = pred[k][name]
            value = obj[field]
            vals.append(value)
            checks[f"{k}_{name}_shape"] = obj["accepted"]
            checks[f"{k}_{name}_accuracy"] = (
                value is not None and abs(value/goal-1) <= plan["relative_vs_eigenvalue"])
        checks[name+"_depth"] = (vals[1] is not None and vals[0] is not None
                                 and abs(vals[1]/vals[0]-1) <= plan["relative_depth"])
    return dict(passed=all(checks.values()), checks=checks)


def run(stage, target):
    plan = read("p03/plan.json")["exact_gate"]
    raw = read(target)
    truth = {k:raw[k] for k in ("S", "J", "Delta")}
    pred = {k:read("rank8/ab/pred/"+k+".json") for k in "ab"}
    if stage == "ab_gate":
        data = continuous(plan, truth, pred)
        count = 15
    elif stage == "abc_gate":
        previous = read("rank8/ab_gate/review.json")
        pred["c"] = read("rank8/c/pred/c.json")
        data = evaluate(plan, truth, pred)
        if not previous["passed"] or any(data["checks"][k] != v for k,v in previous["checks"].items()):
            raise ValueError("prior continuous checks changed")
        count = 24
    else:
        raise ValueError("unexpected gate")
    checks = data["checks"]
    if len(checks) != count or not all(type(v) is bool for v in checks.values()):
        raise ValueError("invalid gate shape")
    with (Path("rank8")/stage/"review.json").open("x") as f:
        json.dump(data, f, indent=2, allow_nan=False)


if __name__ == "__main__":
    run(*sys.argv[1:])
