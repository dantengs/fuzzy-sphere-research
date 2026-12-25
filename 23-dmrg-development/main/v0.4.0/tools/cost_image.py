"""Read-only a11 last-sweep replay. Time two rectangular H images per input.

Run with cost_replay.py alongside this script, in p0-dev/a11/v0.4.0.
Only the original result enters the sweep. High-water RSS is cumulative
within this paired process, including both outputs during comparison.
"""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
from time import perf_counter, process_time

import numpy as np
from cost_replay import report
from native_gemm import Plan
from spin_dmrg import action, checkpoint, expand, sweep
from spin_dmrg.environment import partner


def native_image(model, k, L, R, cores, threads, stats):
    # Disjoint (0, p) and (1, q) labels embed a rectangular input -> output
    # map in the existing square Plan. No Hermitian completion is allowed.
    out = {q: np.zeros((2, n, R.dims[partner(q, model.N)])) for q, n in L.dims.items()}
    paths, sizes = [], {}
    budget = 64 << 20
    size = 0

    def flush():
        t = perf_counter()
        plan = Plan(sizes, paths, threads)
        stats["plan_s"] += perf_counter() - t
        stats["plans"] += 1
        stats["npaths"] += plan.npaths
        stats["max_panel_bytes"] = max(stats["max_panel_bytes"], size)
        stats["max_scratch_bytes"] = max(stats["max_scratch_bytes"], plan.stats["scratch_bytes"])
        x = np.zeros(plan.size)
        views = plan.unpack(x)
        for root in range(2):
            for (side, p), a in views.items():
                if side == 0:
                    a[:] = cores[p][root]
            t = perf_counter()
            y = plan.apply(x)
            stats["apply_s"] += perf_counter() - t
            for (side, q), a in plan.unpack(y).items():
                if side == 1:
                    out[q][root] += a
            del a, y
        stats["actual_threads"] = plan.stats["actual_threads"]
        paths.clear()
        sizes.clear()

    for q, p, l, r in action.paths(model, k, L, R, cores, rect=True):
        src, dst = (0, p), (1, q)
        # Limit retained factors and both flat vectors per plan. One path
        # is indivisible. Python metadata, scratch and final output are extra.
        cost = l.nbytes + r.nbytes
        extra = (0 if src in sizes else 2*cores[p][0].nbytes)
        extra += (0 if dst in sizes else 2*out[q][0].nbytes)
        if paths and (size + cost + extra > budget or len(paths) >= 8192):
            flush()
            size = 0
            extra = 2*(cores[p][0].nbytes + out[q][0].nbytes)
        size += cost + extra
        sizes[src], sizes[dst] = cores[p].shape[1:], out[q].shape[1:]
        paths.append((dst, src, l, r))
    if paths:
        flush()
    return out


def paired(run, reference, reverse):
    original = expand.image
    rows = []

    def compare(model, k, L, R, cores):
        meta = dict(plans=0, npaths=0, max_panel_bytes=0, max_scratch_bytes=0,
                    plan_s=0., apply_s=0.)
        row = dict(k=k, native=meta, peak_before_kib=sweep.peak())
        order = ("base", "plan") if len(rows) % 2 == int(reverse) else ("plan", "base")
        row["order"] = order
        for name in order:
            t, c = perf_counter(), process_time()
            if name == "base":
                base = original(model, k, L, R, cores)
            else:
                trial = native_image(model, k, L, R, cores, run.threads, meta)
            row[name+"_s"] = perf_counter() - t
            row[name+"_cpu_s"] = process_time() - c
            row["peak_after_"+name+"_kib"] = sweep.peak()
        if base.keys() != trial.keys():
            raise ArithmeticError("rectangular image sectors differ")
        err = np.zeros(2)
        for q, a in base.items():
            b = trial[q]
            if b.shape != a.shape or not np.allclose(b, a, rtol=1e-10, atol=2e-10):
                raise ArithmeticError(f"rectangular image mismatch at k={k}, q={q}")
            err = np.maximum(err, np.max(np.abs(a-b), axis=(1, 2)))
        row["max_abs"] = err.tolist()
        rows.append(row)
        report("image", **row)
        return base

    expand.image = compare
    try:
        actual = run.sweep(reference["cap"])["records"]
    finally:
        expand.image = original
    old = reference["records"]
    if ([(r["k"], r["size"]) for r in old] != [(r["k"], r["size"]) for r in actual]
            or [r["k"] for r in rows] != [r["k"] for r in old if 1 < r["k"] < run.N-1]):
        raise ArithmeticError("incomplete replay")
    delta = max(abs(a-b) for x, y in zip(old, actual) for a, b in zip(x["aux"], y["aux"]))
    worst = max(max(r["residual"]) for r in actual)
    if not (delta <= 1e-8 and worst <= 1e-9):
        raise ArithmeticError("replay changed the original trajectory")
    base, plan = (sum(r[name+"_s"] for r in rows) for name in ("base", "plan"))
    report("check", calls=len(rows), base_s=base, plan_s=plan, base_over_plan=base/plan,
           max_abs=np.max([r["max_abs"] for r in rows], axis=0).tolist(),
           peak_kib=sweep.peak(), max_aux_change=delta, max_local_residual=worst)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("N", type=int, choices=(6, 8, 10))
    p.add_argument("--reverse", action="store_true", help="swap timing order at every cut")
    args = p.parse_args()
    path = Path(f"k{args.N}")
    cfg = json.loads((path/"config.json").read_bytes())
    if (cfg["N"] != args.N or cfg["threads"] != int(os.environ["SLURM_CPUS_PER_TASK"])
            or cfg["source"] != sha256(Path("inputs.sha256").read_bytes()).hexdigest()):
        raise ValueError("need the recorded job's snapshot and threads")
    ref = {6: 44042, 8: 44045, 10: 44048}[args.N]
    n = json.loads((path/f"verified-{ref}.json").read_bytes())["sweeps"]
    report("start", config=cfg, generation=n-1, reverse=args.reverse,
           tool=sha256(Path(__file__).read_bytes()).hexdigest())
    history, state = checkpoint.restore(path/"checkpoints", cfg, n-1)
    doc = checkpoint._manifest(path/"checkpoints"/f"generation_{n:08d}", cfg)
    if doc["history"][:-1] != history:
        raise ValueError("wrong checkpoint history")
    run = sweep.Sweeps(args.N, cfg["g"], cfg["threads"], cfg["seed"], cfg["init"],
                       cfg["extra"], state=state, space=cfg["space"], strategy=cfg["strategy"],
                       filled=cfg["filled"], krylov=cfg["krylov"], tol=cfg["threshold"])
    del state
    paired(run, doc["history"][-1], args.reverse)


if __name__ == "__main__":
    main()
