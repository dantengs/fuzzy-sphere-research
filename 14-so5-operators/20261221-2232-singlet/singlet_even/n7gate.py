"""Run the frozen continuous gate in a process independent of either estimator."""
from pathlib import Path
import json
import sys

from gate import continuous


def read(path):
    return json.loads(Path(path).read_text())


def evaluate(target):
    plan = read("p03/plan.json")["exact_gate"]
    raw = read(target)
    truth = {k:raw[k] for k in ("S","J","Delta")}
    pred = {key:read(f"sameven/n7pred/pred/{key}.json") for key in "ab"}
    result = continuous(plan, truth, pred)
    if len(result["checks"]) != 15 or not all(type(v) is bool for v in result["checks"].values()):
        raise ValueError("invalid gate output")
    with Path("sameven/n7checked/review.json").open("x") as f:
        json.dump(result, f, indent=2, allow_nan=False)


if __name__=="__main__":
    try:
        evaluate(sys.argv[1])
    except Exception as exc:
        print("gate_error", type(exc).__name__, file=sys.stderr)
        sys.exit(2)
