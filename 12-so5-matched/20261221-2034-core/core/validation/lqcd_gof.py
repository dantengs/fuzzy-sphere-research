"""Post hoc conditional fit check on PP1 only, with no model or window selection.

Recenter the ratio means separately under each already fitted null. The
training metric is external to the held data, so it remains fixed here.
This diagnostic cannot modify LQ1 inputs, weights, gates or error bars.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np

from frontend import archive, protocol
from frontend.lqcd_fit import STEP, I, J, fit, metric, moments
from frontend.lqcd_input import REPORT, load_pp1
from frontend.physical_statistics import _clean

SEED = 2026121303
DRAWS = 255
OLD = "52432c4ed6476a1a0510fcd628fbdd19fccee6563083aa96f15253a478ec12d8"


def shifts(c, w, counts):
    """Random part after changing each numerator to c_i + w_i (null - C)."""
    flat = c.reshape(len(w), -1)
    mu = flat.sum(axis=0)/w.sum()
    return ((counts@flat)/(counts@w)[:, None]-mu).reshape(len(counts), *c.shape[1:])


def tail(loss, scores):
    missing = sum(y is None for y in scores)
    hits = sum(y is not None and y >= loss for y in scores)
    n = len(scores)
    return dict(missing=missing, exceed=hits, lower=(1+hits)/(n+1),
                upper=(1+hits+missing)/(n+1))


def _block(task):
    null, white, k, noise = task
    out = []
    for d in noise:
        row = fit(null+d, white, k)
        out.append(dict(loss=row["loss"], warnings=row["warnings"],
                        status=[a["status"] for a in row["attempts"]]))
    return out


def check_size(n, old, pp1, pool):
    x, w = load_pp1(pp1, n)
    _, cov = moments(x[:128], w[:128])
    rng = np.random.default_rng(np.random.SeedSequence(SEED, spawn_key=(n,)))
    counts = rng.multinomial(256, np.full(256, 1/256), size=DRAWS)
    errors = shifts(x[128:, 1:, I, J], w[128:], counts)
    result = {}
    for lo in (1, 3, 5, 7, 9):
        sl = slice(6*(lo-1), None)
        white = metric(cov[sl, sl], .5)*np.sqrt(2)
        for k in (1, 2, 3):
            key = f"all.{lo}.{k}"
            model = old["long"]["models"][key]
            v = np.array(model["overlap"])
            decay = np.exp(-STEP*np.outer(np.arange(17-lo), model["energy"]))
            null = decay@(v[:, I]*v[:, J])
            tasks = [(null, white, k, e) for e in np.array_split(errors[:, lo-1:], 15)]
            draws = sum(pool.map(_block, tasks), [])
            scores = [a["loss"] for a in draws]
            result[key] = dict(q2=model["loss"], tail=tail(model["loss"], scores), draws=draws)
        print(f"N={n} start={lo} all three nulls checked", flush=True)
    return result


def run(pp1, old, dest, jobs):
    if archive.digest(old/"report.json") != OLD or (old/"COMPLETE").read_text() != OLD:
        raise ValueError("expected the original LQ1 PP1 results")
    info = json.loads((old/"report.json").read_bytes())
    if info["input"] != REPORT or info["depth"] is not None:
        raise ValueError("wrong analysis")
    source = protocol.SOURCE
    for key in ("lqcd_fit.py", "masked_spectrum.py", "lqcd_input.py"):
        if archive.digest(source/"frontend"/key) != info["runtime"]["frontend"][key]:
            raise ValueError("changed model or input code")

    def write(stage):
        record = dict(old=OLD, seed=SEED, draws=DRAWS, runtime=protocol.runtime(),
                      code=archive.digest(__file__), posthoc_conditional=True, sizes={})
        with ProcessPoolExecutor(max_workers=jobs) as pool:
            for n in (8, 12):
                name = f"n{n}_fits.json"
                if archive.digest(old/name) != info["files"][name]:
                    raise ValueError("changed fits")
                row = json.loads((old/name).read_bytes())[0]
                record["sizes"][str(n)] = check_size(n, row, pp1, pool)
        archive.atomic(stage/"gof.json", archive.canon(_clean(record))+b"\n")
        return archive.digest(stage/"gof.json")
    return protocol.publish(dest, write, pp1.resolve(), old.resolve())


if __name__ == "__main__":
    args = argparse.ArgumentParser(description=__doc__)
    for name in ("pp1", "old", "dest"):
        args.add_argument(name, type=Path)
    args.add_argument("--jobs", type=int, default=1)
    print(run(**vars(args.parse_args())))
