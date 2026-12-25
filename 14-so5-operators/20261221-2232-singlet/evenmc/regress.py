"""Existing N=5 data and manufactured zeros only. No target or sampler."""
import csv
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np
from curves import ROOT, read, save, require, continuum, merge, step, predict_c
from raw import evaluate
from sameven.analysis import shapes
import usage

OUT = ROOT/"test"
FRESH = Path("score/fresh01")


def rejected(fn):
    try:
        fn()
    except ValueError:
        return True
    return False


def manufactured(out):
    """Tiny compressed fixtures. Only the fixed shape and deliberate discrepancies matter."""
    for d in ("continuum","step","mc","raw"):
        (out/d).mkdir()
    small = {k:np.zeros(d) for k,d in shapes(5).items()}
    wide = {k:np.zeros(d) for k,d in shapes(8).items()}
    handoff = {"mirror":wide["conn"],"j":wide["j"]}
    good, _ = merge(8,wide,small,handoff)
    altered = dict(small,one=small["one"].copy())
    altered["one"][8,2] = 1.
    check = dict(reject_overlap=rejected(lambda:merge(8,wide,altered,handoff)),
                 reject_rank=rejected(lambda:merge(8,small,small,handoff)))
    for length in (200,300):
        np.savez_compressed(out/f"continuum/curve{length}.npz",**good)
    np.savez_compressed(out/"invalid.npz",**good,jm=np.ones((12,3)))
    check["reject_wrong_current"] = rejected(lambda:step(8,out/"invalid.npz",out/"step"))
    np.savez_compressed(out/"step/curve200.npz",**good,jm=np.zeros((12,3)))
    arrays = {k:np.zeros((65,)+s,complex) for k,s in shapes(8).items()}
    arrays["disc"] = np.zeros_like(arrays["two"])
    np.savez_compressed(out/"mc/thirds.npz",**{b+"_"+k:x for b in ("B1","B2","B3") for k,x in arrays.items()})
    trace = {k:np.zeros((64,288)+shapes(8)[k],np.float32) for k in ("one","late","two","j","energy")}
    np.savez_compressed(out/"mc/trace.npz",**trace,weight=np.ones((64,288)))
    # Exercise both parts, ordered V6,V6, energy and the scalar current.
    arrays["two"][0,1,3,3] = arrays["conn"][0,1,3,3] = 1.
    arrays["j"][0,4] = 1.j
    arrays["energy"][0] = -1.
    np.savez_compressed(out/"mc/combined.npz",**arrays)
    plan = read("p03/plan.json")
    plan["mc"].update(n=8,relatives=[0,2,4,6])
    gate = evaluate(plan,out,out/"mc",out/"raw")
    with (out/"raw/elements.csv").open(newline="") as f:
        flagged = {(r["channel"],r["part"]) for r in csv.DictReader(f) if r["flag"]=="True"}
    check["raw_family"] = gate["tests"]==986 and gate["n_flags"]==4 and not gate["passed"]
    check["ordered_flags"] = flagged=={("two_66","Re"),("conn_66","Re"),("J","Im"),("H","Re")}
    return check


def fixture():
    with TemporaryDirectory(dir=OUT) as tmp:
        checks = manufactured(Path(tmp))
    save(OUT/"synthetic.json", dict(synthetic=True, passed=all(checks.values()), checks=checks))
    require(all(checks.values()),"synthetic mismatch")


def n5():
    for d in ("continuum","step","c","raw"):
        (OUT/d).mkdir()
    continuum(5,OUT/"continuum",Path("pairdiag/r1/attempt-43245/main/mirror"),
              Path("ed01/continuum"), Path("pairanalysis/N5"))
    step(5,Path("ed01/step/curve200.npz"),OUT/"step")
    predict_c(5,OUT/"step/blind.npz",OUT/"c")
    pred = (OUT/"c/c.json").read_bytes() == Path("routeE/exact-43189/predictions/c.json").read_bytes()
    result = evaluate(read(FRESH/"plan.json"),OUT,FRESH/"aggregate",OUT/"raw")
    with (OUT/"raw/elements.csv").open(newline="") as f, (FRESH/"raw/elements.csv").open(newline="") as g:
        one, two = list(csv.DictReader(f)), list(csv.DictReader(g))
    equal = len(one)==len(two) and all(
        (abs(float(x[k])-float(y[k]))<=1.e-9 if k in ("ED_cont","ED_deep") else x[k]==y[k])
        for x,y in zip(one,two) for k in x)
    usage.root = FRESH
    resources = usage.report()
    checks = dict(step_bytes=pred, legacy_raw=result==read(FRESH/"raw/quality.json"),
                  every_component=equal, raw_family=result["tests"]==602,
                  resource_replay=resources==read("score/resource01/report.json"))
    save(OUT/"review.json", dict(replay=True, passed=all(checks.values()), checks=checks))


if __name__=="__main__":
    {"synthetic":fixture,"n5":n5}[sys.argv[1]]()
