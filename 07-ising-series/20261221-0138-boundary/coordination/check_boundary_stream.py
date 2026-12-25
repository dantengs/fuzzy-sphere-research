"""CLEAN. Stream provenance only. No physics, estimators or reference inputs."""
import json
import math
import sys
from pathlib import Path

import numpy as np

STAGES = {
    "pilot": (301, .5, .025, 64, 512),
    "warm": (302, .5, .025, 128, 512),
    "middle": (303, 1., .025, 128, 512),
    "long": (304, 2., .025, 128, 512),
    "fine": (305, 2., .0125, 128, 512),
}
COLUMNS = ["index", "orders", "left", "right", "label", "D", "K"]


def require(condition):
    if not condition:
        raise ValueError("Stream provenance mismatch")


def replay(lines, seed, rate, dt, layers, discard, keep):
    require(type(rate) is float and math.isfinite(rate) and rate > 0)
    lam = rate*dt
    require(math.isfinite(lam) and lam >= sys.float_info.min)
    rng = np.random.Generator(np.random.PCG64(seed))
    it = iter(lines)
    for index in range(-discard, keep):
        row = json.loads(next(it))
        require(type(row) is list and len(row) == 7)
        i, orders, left, right, label, _, _ = row
        require(all(type(x) is int for x in (i, left, right, label)))
        require(i == index and type(orders) is list and len(orders) == layers)
        require(all(type(x) is int and x >= 0 for x in orders))
        expected = rng.poisson(lam, size=layers).tolist()
        expected_label = int(rng.integers(3))
        require(orders == expected and label == expected_label)
        require(left == sum(expected[:layers//2]))
        require(right == sum(expected[layers//2:]))
    require(next(it, None) is None)


def check(stage, root):
    require(stage in STAGES and root.is_absolute() and root.is_dir())
    stream, beta, dt, discard, keep = STAGES[stage]
    layers = int(beta/dt)
    s = json.loads((root/"summary.json").read_text(encoding="utf-8"))
    expected = dict(method="boundary-v1", stage=stage, stream=stream,
                    beta=beta, dt=dt, discard=discard, keep=keep,
                    rng="PCG64", columns=COLUMNS)
    for key, value in expected.items():
        require(type(s[key]) is type(value) and s[key] == value)
    require(s["numpy"] == np.__version__ == "2.0.2")
    require(sys.version_info[:3] == (3, 9, 25))
    require(s["python"].split()[0] == "3.9.25")
    for trial, name in enumerate(("even", "odd")):
        t = s[name]
        seed = [20261221, stream, trial]
        require(t["seed"] == seed and all(type(x) is int for x in t["seed"]))
        require(type(t["parity"]) is int and t["parity"] == 1-2*trial)
        require(type(t["layers"]) is int and t["layers"] == layers)
        with (root/(name+".jsonl")).open(encoding="utf-8") as f:
            replay(f, seed, t["rate"], dt, layers, discard, keep)


def selftest():
    seed, rate, dt, layers = [17, 23, 41], 1.25, .2, 4
    rng = np.random.Generator(np.random.PCG64(seed))
    rows = []
    for i in (-1, 0, 1):
        orders = rng.poisson(rate*dt, size=layers).tolist()
        label = int(rng.integers(3))
        rows.append([i, orders, sum(orders[:2]), sum(orders[2:]), label, 1., 0.])

    def verify(data):
        replay(map(json.dumps, data), seed, rate, dt, layers, 1, 2)

    verify(rows)
    for field in ("label", "orders", "missing", "extra"):
        bad = json.loads(json.dumps(rows))
        if field == "label":
            bad[0][4] = (bad[0][4]+1) % 3
        elif field == "orders":
            bad[1][1][0] += 1
            bad[1][2] += 1
        elif field == "missing":
            bad.pop()
        else:
            bad.append(bad[-1])
        try:
            verify(bad)
        except (ValueError, StopIteration):
            continue
        raise AssertionError("Corrupted stream accepted")


if __name__ == "__main__":
    if sys.argv[1:] == ["selftest"]:
        selftest()
    elif len(sys.argv) == 3:
        check(sys.argv[1], Path(sys.argv[2]))
    else:
        raise ValueError("Expected selftest or STAGE ABSOLUTE_MC_STAGE_PATH")
    print("Stream provenance passed")
