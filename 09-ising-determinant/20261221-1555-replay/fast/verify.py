"""Compare two sealed MC reductions, including every deleted block subset.

Usage: python -I -B verify.py OLD_DIR NEW_DIR N, from a fresh output directory.
Neither input directory is modified. No exact or benchmark observations enter.
"""
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np


spec = importlib.util.spec_from_file_location("afdet_analysis", Path(__file__).with_name("analysis.py"))
reducer = importlib.util.module_from_spec(spec)
spec.loader.exec_module(reducer)
NROW = reducer.BLOCKS
SHAPE = (reducer.EDGES, 2, 4, 2, 2, 2, 2)
TOL = 1e-10


def require(condition):
    if not condition:
        raise ValueError("inconsistent replay inputs")


def compare_values(a, b, final_se=False):
    x, y = (np.asarray(t, dtype="<f8") for t in (a, b))
    require(x.shape == y.shape and x.size and np.isfinite(x).all() and np.isfinite(y).all())
    difference = np.abs(x-y)
    relative = difference/np.maximum(1., np.maximum(abs(x), abs(y)))
    ok = bool((relative <= TOL).all())
    if final_se:
        ok &= bool((difference <= 1e-12+1e-4*abs(x)).all())
    return dict(entries=int(x.size), bit_different=int(np.count_nonzero(x.view("<u8") != y.view("<u8"))),
                max_abs=float(np.max(difference)), max_scaled=float(np.max(relative)), passed=ok)


def walk(report, name, a, b):
    if isinstance(a, dict):
        require(isinstance(b, dict) and set(a) == set(b))
        for key in a:
            walk(report, name+"."+key, a[key], b[key])
    elif isinstance(a, list) and a and isinstance(a[0], dict):
        require(isinstance(b, list) and len(a) == len(b))
        for index, (x, y) in enumerate(zip(a, b)):
            walk(report, name+"."+str(index), x, y)
    elif isinstance(a, (str, bool)):
        require(a == b and type(a) is type(b))
    else:
        parts = name.split(".")
        is_se = len(parts) >= 4 and parts[-4] == "rows" and parts[-2] == "se"
        report[name] = compare_values(a, b, is_se)


def check_paths(old, new, n):
    expected = reducer.PATHS*16*n*n*16
    require(old.stat().st_size == new.stat().st_size == expected)
    with old.open("rb") as f, new.open("rb") as g:
        while True:
            data = f.read(4*1024*1024)
            require(data == g.read(len(data)))
            if not data:
                break
    return expected


def load(directory, n):
    def read(name):
        return json.loads((directory/name).read_text(encoding="utf-8"))

    meta = read("raw.bin.json")
    est = read("estimate.json")
    period = n*n//4+1
    required = dict(N=n, Ne=n, paths=reducer.PATHS, blocks=NROW, edges=reducer.EDGES,
                    width=reducer.PATHS//NROW, rotations=period**2*((period+1)//2),
                    h=reducer.H, V0=reducer.V0, V1=reducer.V1, dt=1/240,
                    matchings=reducer.MATCHINGS, seed=0xC149E32B603F7A85+n*0x1000000)
    for data in (meta, est, est["raw_metadata"]):
        require(all(data[k] == v for k, v in required.items()))
    require(est["valid"] is True and est["schema"] == "afdet-v1")
    require((directory/"raw.bin").stat().st_size == 8*int(np.prod(SHAPE)))
    raw = np.fromfile(directory/"raw.bin", dtype="<f8").reshape(SHAPE)
    require(np.isfinite(raw).all())
    return raw, est


def all_subsets(raw):
    raw = .5*(raw+raw.swapaxes(-1, -2))
    for t in range(2):
        pair = raw[:, t]
        for label, parts in (("fine", pair[:, 0]), ("coarse", pair[:, 3]),
                             ("extrapolated", reducer.extrapolate(pair))):
            roots, status = reducer.raw_estimates(parts.sum(axis=1), NROW)
            require(status["valid"])
            for key, value in roots.items():
                require(len(value) == 1+NROW+reducer.EDGES)
                for subset, group in (("full", value[:1]), ("single", value[1:NROW+1]),
                                      ("double", value[1+NROW:])):
                    yield f"beta{t}.{label}.{subset}.{key}", group
            corrected = {k: reducer.corrected(roots[k], NROW) for k in ("E0", "E1")}
            corrected["gap"] = corrected["E1"]-corrected["E0"]
            require(np.all(corrected["gap"] > 0))
            for key, value in corrected.items():
                require(len(value) == 1+NROW)
                yield f"beta{t}.{label}.corrected_point.{key}", value[:1]
                yield f"beta{t}.{label}.corrected_outer.{key}", value[1:]


def verify(old, new, n):
    require(old.resolve() != new.resolve())
    identical = check_paths(old/"raw.bin.paths", new/"raw.bin.paths", n)
    x, y = load(old, n), load(new, n)
    report = {"raw.bin": compare_values(x[0], y[0])}
    require(x[1]["covariance_order"] == y[1]["covariance_order"])
    for (ka, a), (kb, b) in zip(all_subsets(x[0]), all_subsets(y[0])):
        require(ka == kb)
        report[ka] = compare_values(a, b)
    for key in ("rows", "covariance"):
        walk(report, "summary."+key, x[1][key], y[1][key])
    # Verify both sealed summaries independently against their own raw tiles.
    for name, (raw, est) in (("old", x), ("new", y)):
        rows, cov, valid = reducer.reduce_samples(raw)
        require(valid)
        walk(report, name+".rows", est["rows"], reducer.serialize(rows))
        walk(report, name+".covariance", est["covariance"], cov)
    fails = [k for k, test in report.items() if not test["passed"]]
    return {"N": n, "path_bytes_identical": identical, "passed": not fails,
            "failed_fields": fails, "comparisons": report}


def selftest():
    reducer.selftest()
    x = np.zeros(SHAPE)
    x[:, :, :, 0, 0] = [[2., 1.], [1., 1.]]
    x[:, :, :, 0, 1] = [[4., 3.], [3., 3.]]
    count = 0
    for _, v in all_subsets(x):
        require(compare_values(v, v)["passed"])
        count += 1
    require(count == 2*3*(3*5+2*3))
    checks = {}
    walk(checks, "summary.rows.0.se", {"gap": 0.}, {"gap": 1e-11})
    require(not checks["summary.rows.0.se.gap"]["passed"])
    require(not compare_values(1., 1.+1e-8)["passed"])
    require(compare_values(0., -0.)["bit_different"] == 1)


if __name__ == "__main__":
    n = int(sys.argv[-1])
    require(n in (5, 6))
    if sys.argv[1:-1] == ["--check"]:
        selftest()
        sys.exit(0)
    first, second = map(Path, sys.argv[1:-1])
    require(Path.cwd().resolve() not in (first.resolve(), second.resolve()))
    with open("verification.json", "x", encoding="utf-8") as output:
        try:
            result = verify(first, second, n)
        except Exception:
            json.dump({"N": n, "passed": False, "invalid_input_or_reduction": True}, output)
            raise
        json.dump(result, output, indent=2, allow_nan=False)
    sys.exit(0 if result["passed"] else 2)
