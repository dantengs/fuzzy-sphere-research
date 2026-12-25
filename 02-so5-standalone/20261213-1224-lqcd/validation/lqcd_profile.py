"""Conditional PP1 full-window profiles. A diagnostic, never used for model selection.

Constrain the slowest transfer eigenvalue q to a uniform grid on (0,1],
including the limiting constant mode. Reoptimize other modes and overlaps.
Multiple local starts do not certify the global minimum. No confidence cutoff.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from frontend import archive, protocol
from frontend.lqcd_fit import EPS, I, J, OFF, NUMERICAL, STEP, metric, model, moments, starts
from frontend.lqcd_input import load_pp1
from frontend.physical_statistics import _clean
from .lqcd_gof import OLD


def profile(y, white, fitted, grid):
    k = len(fitted["energy"])
    lag = np.arange(len(y))
    unit = np.sqrt(np.maximum(abs(y[0, OFF]), np.max(abs(y), axis=0)[OFF]*np.sqrt(EPS)))
    scale = unit[I]*unit[J]
    target = y/scale
    a = white*np.tile(scale, len(y))
    best_free = np.r_[np.exp(-STEP*np.asarray(fitted["energy"])),
                      (fitted["overlap"]/unit).ravel()]
    initial = [best_free, *starts(target, lag, k)]
    result = []
    for q in grid:
        def fun(x):
            return a@(model(np.r_[q, x], lag)-target).ravel()

        def jac(x):
            return a@model(np.r_[q, x], lag, True)[:, 1:]

        lo = np.r_[np.full(k-1, EPS), np.full(3*k, -np.inf)]
        hi = np.r_[np.full(k-1, q), np.full(3*k, np.inf)]
        attempts = []
        for init in initial:
            try:
                opt = least_squares(fun, np.clip(init[1:], lo, hi), jac=jac,
                                    bounds=(lo, hi), x_scale="jac", max_nfev=600)
                attempts.append(dict(status=opt.status, loss=2*opt.cost,
                                     lowest_norm=np.linalg.norm(opt.x[k-1:k+2]*unit)))
            except NUMERICAL:
                attempts.append(dict(status=-1))
        valid = [m["loss"] for m in attempts if m["status"] > 0]
        result.append(dict(q=q, energy=-np.log(q)/STEP, attempts=attempts,
                           delta=min(valid)-fitted["loss"] if valid else None))
    return result


def run(pp1, old, dest):
    if archive.digest(old/"report.json") != OLD or (old/"COMPLETE").read_text() != OLD:
        raise ValueError("expected pinned PP1 analysis")
    info = protocol.load(old/"report.json")
    for key in ("lqcd_fit.py", "masked_spectrum.py", "lqcd_input.py"):
        if archive.digest(protocol.SOURCE/"frontend"/key) != info["runtime"]["frontend"][key]:
            raise ValueError("changed model or input code")

    def write(stage):
        results = {}
        grid = np.arange(1, 65)/64
        for n in (8, 12):
            name = f"n{n}_fits.json"
            if archive.digest(old/name) != info["files"][name]:
                raise ValueError("changed fits")
            initial = json.loads((old/name).read_bytes())[0]
            x, w = load_pp1(pp1, n)
            tr, cov = moments(x[:128], w[:128])
            hold = x[128:].sum(0)/w[128:].sum()
            for role, mu, factor in (("train", tr, 1.), ("long", hold, np.sqrt(2))):
                for k in (1, 2, 3):
                    fitted = initial[role]["models"][f"all.1.{k}"]
                    results[f"{n}.{role}.{k}"] = profile(mu[1:, I, J], metric(cov, .5)*factor,
                                                        fitted, grid)
                print(f"N={n} {role} profiled", flush=True)
        data = dict(old=OLD, diagnostic=True, code=archive.digest(__file__),
                    runtime=protocol.runtime(), cases=results)
        archive.write_json(stage/"profile.json", _clean(data))
        return archive.digest(stage/"profile.json")
    return protocol.publish(dest, write, pp1.resolve(), old.resolve())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("pp1", "old", "dest"):
        p.add_argument(name, type=Path)
    print(run(**vars(p.parse_args())))
