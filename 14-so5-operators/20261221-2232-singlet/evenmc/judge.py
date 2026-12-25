"""The only target-reading stages. Load the locked FuzzifiED target, never a fit-derived energy."""
import hashlib
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from ed_gate import evaluate
from match import spectra

ROOT = Path("evenmc")
TARGET = Path("fuzz_sparse/r2/43224/start1.sealed.json")
PRED = {k:ROOT/"continuum/pred"/(k+".json") for k in "ab"}
PRED["c"] = ROOT/"c/c.json"


def read(path):
    return json.loads(Path(path).read_text())


def require(ok,why):
    if not ok:
        raise ValueError(why)


def save(path,obj):
    with path.open("x") as f:
        json.dump(obj,f,allow_nan=False,sort_keys=True,separators=(",",":"))


def gate():
    data = read(TARGET)
    truth = {k:data[k] for k in ("S","J","Delta")}
    preds = {k:read(v) for k,v in PRED.items()}
    result = evaluate(read("p03/plan.json")["exact_gate"],truth,preds)
    require(len(result["checks"])==24 and all(type(v) is bool for v in result["checks"].values()),
            "invalid p03 output")
    prior = read("pairanalysis/checked8/review.json")["gates"]["full"]
    require(prior["passed"] is True and len(prior["checks"])==15 and
            all(result["checks"][k]==v for k,v in prior["checks"].items()), "changed sealed a,b")
    save(ROOT/"gate/review.json", result)


def report():
    out = ROOT/"spectra"
    plan = read(ROOT/"mc/plan.json")
    # The original p06 file API expects these exact relative paths. Read-only
    # links keep target and predictions separate from the original MC tree.
    with TemporaryDirectory(dir=out) as tmp:
        view = Path(tmp)
        for d in ("continuum","pred","blind"):
            (view/d).mkdir()
        for k,source in PRED.items():
            (view/"pred"/(k+".json")).symlink_to(source.resolve(strict=True))
        (view/"continuum/truth.json").symlink_to(TARGET.resolve(strict=True))
        (view/"blind/mc.json").symlink_to((ROOT/"mc/pred/mc.json").resolve(strict=True))
        levels = spectra(plan,view,view,out)
    exact,raw = read(ROOT/"gate/review.json"),read(ROOT/"raw/review.json")
    require(raw["tests"]==986 and exact["passed"] is True and set(levels)=={"S","J","ratio"},
            "missing prerequisite")
    passed = raw["passed"] and all(r["accepted"] for r in levels.values())
    save(out/"review.json",dict(raw_passed=raw["passed"],exact_passed=True,
          channels={k:v["accepted"] for k,v in levels.items()},passed=passed))


if __name__=="__main__":
    try:
        bound = read("even_plan.json")["artifacts"][str(TARGET)]
        require(hashlib.sha256(TARGET.read_bytes()).hexdigest()==bound, "target digest")
        {"gate":gate,"spectra":report}[sys.argv[1]]()
    except Exception as exc:
        print("judge_failed",type(exc).__name__,file=sys.stderr)
        sys.exit(2)
