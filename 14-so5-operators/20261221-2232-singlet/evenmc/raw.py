"""Run the unchanged p06 family test after checking the complete component layout."""
import csv
from pathlib import Path
import sys
import numpy as np

from curves import ROOT, require, read, save, arrays
from sameven.analysis import family_size, shapes, validate_family
from match import matrix


def evaluate(plan, ed, mc, out):
    n = plan["mc"]["n"]
    family = family_size(n)
    require((n,family) in ((5,602),(8,986)), "invalid raw family")
    require(plan["mc"]["relatives"] == list(range(0,n,2)), "wrong operator order")
    layout = shapes(n)
    layout["disc"] = layout["two"]
    with np.load(mc/"combined.npz",allow_pickle=False) as data:
        require(set(data.files)==set(layout) and validate_family(n,data)==family, "missing fields")
        require(data["disc"].shape==data["two"].shape and np.isfinite(data["disc"]).all(), "bad disc")
        require(np.allclose(data["conn"], data["two"]-data["disc"],rtol=1e-12,atol=1e-12),
                "connected subtraction")
    with np.load(mc/"thirds.npz",allow_pickle=False) as thirds:
        for b in ("B1","B2","B3"):
            for k,s in layout.items():
                x = thirds[b+"_"+k]
                require(x.shape==(65,)+s and np.isfinite(x).all(), "bad block")
    with np.load(mc/"trace.npz",allow_pickle=False) as trace:
        for k in ("one","late","two","j","energy","weight"):
            x = trace[k]
            require(x.shape==(64,288)+layout.get(k,()) and np.isfinite(x).all(), "trace layout")
        require(np.all(trace["weight"]>0), "invalid weight")
    for k in ("continuum/curve200.npz","continuum/curve300.npz","step/curve200.npz"):
        with np.load(ed/k,allow_pickle=False) as source:
            arrays(source,n)
    data = matrix(plan,ed,mc,out)
    with (out/"elements.csv").open(newline="") as stream:
        rows = [r for r in csv.DictReader(stream) if r["family"]=="True"]
    keyset = {(r["channel"],r["part"],r["tau"]) for r in rows}
    require(len(rows)==len(keyset)==data["tests"]==family, "incomplete raw components")
    require(sum(r["part"]=="Im" for r in rows)==family//2, "complex component count")
    save(out/"quality.json",data)
    save(out/"review.json",dict(tests=family,passed=data["passed"]))
    return data


if __name__=="__main__":
    evaluate(read(ROOT/"mc/plan.json"),ROOT,ROOT/"mc/aggregate",ROOT/"raw")
