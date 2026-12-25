"""Recompute statistics, replay independent groups, and exercise rejected cases."""
import json
from pathlib import Path
import sys

import numpy as np

import analyse
import fields
from sample import PLAN, SOURCES, sha, stream, vmc_group
from states import Local, sampler


def negative():
    cfg = PLAN["fields"]
    x = np.ones((16, len(cfg["theta"]), 3, 5))
    x[..., 1] = 0
    x[:, 2, 1, 0] = -1
    a = analyse.slopes(x, fields.NAMES)
    for i in (2, 3):
        assert "NONPOSITIVE" in a[i]["gaps"]["J"]["flags"]
        assert a[i]["gaps"]["phi"]["value"] == 0
    assert "CONCENTRATION" in analyse.point(x[:4, 2, 2])["flags"]
    x[0, 0, 0, 1] = 1.e-6
    assert "IMAGINARY" in analyse.point(x[:, 0, 0])["flags"]
    assert "dqcp_v2.ed" not in sys.modules


def check(folder):
    meta = json.loads((folder/"complete.json").read_text())
    saved = json.loads((folder/"estimates.json").read_text())
    assert meta["plan"] == PLAN and meta["sources"] == {p.name: sha(p) for p in SOURCES}
    for entry in meta["runs"]:
        path = folder/entry["file"]
        assert sha(path) == entry["sha256"]
        with np.load(path, allow_pickle=False) as f:
            data, diag = f["data"], f["diag"]
        n, dt = entry["n"], entry["dt"]
        cfg = PLAN[entry["method"]]
        last = cfg["groups"]-1
        assert len(data) == last+1
        if dt == 0:
            test = vmc_group(Local(n, PLAN["g"]), *sampler(n), cfg, last)
            assert np.array_equal(test, data[last])
            assert analyse.vmc(data, n, entry["channels"]) == saved[path.stem]
        else:
            prop = fields.QuadratureStrang2(n, PLAN["g"], dt, backend="numba")
            rng = stream(cfg["seed"], n, round(dt*10000), last)
            test, d = fields.group(prop, cfg["theta"], cfg["walkers"], rng)
            assert np.array_equal(test, data[last]) and np.array_equal(d, diag[last])
            assert analyse.slopes(data, entry["channels"]) == saved[path.stem]["slopes"]
            # Direct leave-one-out calculation on the designated J window.
            def gap(rows):
                s = rows[:, 1:3, :2, 0].sum(axis=0)
                return np.log(s[0, 1]*s[1, 0]/(s[0, 0]*s[1, 1]))/.08
            delete = [gap(np.delete(data, k, axis=0)) for k in range(len(data))]
            v = saved[path.stem]["slopes"][2]["gaps"]["J"]
            assert abs(gap(data)-v["value"]) < 1.e-11
            assert abs(np.std(delete)*np.sqrt(last)-v["se"]) < 1.e-11
        print(path.name, "last group and estimates OK")
    assert "dqcp_v2.ed" not in sys.modules


if __name__ == "__main__":
    negative()
    check(Path(sys.argv[1]))
