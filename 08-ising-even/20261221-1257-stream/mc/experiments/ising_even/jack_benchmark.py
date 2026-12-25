"""Sealed timing audit after external access checks. Never generates samples.

python jack_benchmark.py /absolute/MCDIR /absolute/FRESH.json
One timed pass per implementation. Excludes imports, dlopen, I/O and checks.
"""
import hashlib
import json
import math
import os
from pathlib import Path
import sys
import time
import warnings

import numpy as np

import jack
import mc


def audit(src, out):
    if not src.is_absolute() or not out.is_absolute() or out.exists():
        raise ValueError("expected absolute input directory and fresh output")
    saved = json.loads((src/"summary.json").read_text(encoding="utf8"))
    raw = src/"raw.npz"
    with np.load(raw, allow_pickle=False) as d:
        n = int(d["N"])
        beta, restore = d["beta"], d["restore"]
        data = [d[key] for key in ("G", "K", "GB", "KB")]
    shape = (len(mc.BETA), mc.GROUPS, mc.PER_GROUP, 2, 2)
    if (n not in (6, 7) or saved["N"] != n or saved["method"] != "even-order-v3"
            or saved["seed"] != mc.SEED or saved["columns"] != mc.COLUMNS
            or not np.array_equal(beta, mc.BETA)
            or not np.array_equal(restore, np.exp(beta*(n*mc.H)))
            or any(x.shape != shape or x.dtype != np.float64 for x in data)):
        raise ValueError("incompatible sealed inputs")
    for array in data:
        array.flags.writeable = False
    batches = list(zip(beta, restore, *data))
    jack.kernel()

    def timed(fn):
        start = time.perf_counter()
        rows = [fn(*args) for args in batches]
        return rows, time.perf_counter()-start

    cpp, cpp_time = timed(jack.summarize)
    python, python_time = timed(mc.summarize)
    tolerances = {key: (2e-6 if "condition" in key else
                        2e-12 if key in ("G_abs", "K_abs") else 2e-9)
                  for key in python[0] if key != "status"}
    max_abs, max_scaled = {}, {}

    def matches(key, x, y):
        if x is None or y is None or key == "status":
            return x == y
        if isinstance(y, list):
            return isinstance(x, list) and len(x) == len(y) and all(
                [matches(key, a, b) for a, b in zip(x, y)])
        diff = abs(x-y)
        scaled = diff/(1+abs(y))
        if not math.isfinite(scaled):
            raise ArithmeticError("nonfinite summary")
        max_abs[key] = max(max_abs.get(key, 0.), diff)
        max_scaled[key] = max(max_scaled.get(key, 0.), scaled)
        return scaled <= tolerances[key]

    equivalent = cpp == saved["levels"]
    for new, old in zip(cpp, python):
        equivalent &= new.keys() == old.keys()
        for key in old.keys() & new.keys():
            equivalent &= matches(key, new[key], old[key])
    result = dict(N=n, raw_sha256=hashlib.sha256(raw.read_bytes()).hexdigest(),
                  groups=mc.GROUPS, per_group=mc.PER_GROUP, levels=len(batches),
                  python_seconds=python_time, cpp_seconds=cpp_time,
                  speedup=python_time/cpp_time, equivalent=equivalent,
                  max_abs=max_abs, max_scaled=max_scaled, tolerances=tolerances)
    with out.open("x", encoding="utf8") as f:
        json.dump(result, f, allow_nan=False, sort_keys=True)
        f.write("\n")
    return equivalent


if __name__ == "__main__":
    os.umask(0o077)
    warnings.simplefilter("error")
    np.seterr(all="raise")
    try:
        ok = audit(*map(Path, sys.argv[1:]))
    except Exception:
        sys.exit(2)
    sys.exit(0 if ok else 1)
