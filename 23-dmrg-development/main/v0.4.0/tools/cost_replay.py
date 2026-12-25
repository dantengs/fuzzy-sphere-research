"""Read-only replay on p0-dev/a11. Record wall and CPU time, never save a state."""
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
import argparse
import json
import os
from time import perf_counter, process_time

import numpy as np
from native_gemm import Plan
from spin_dmrg import checkpoint, expand, fastenv, stream_verify, sweep, truncate, verify

times = defaultdict(Counter)


def report(label, **data):
    print(label, json.dumps(data, sort_keys=True, allow_nan=False), flush=True)


def hook(obj, name, label):
    target = getattr(obj, name)

    def record(*args, **kwargs):
        key = label(*args, **kwargs) if callable(label) else label
        t, c = perf_counter(), process_time()
        out = target(*args, **kwargs)
        wall, cpu = perf_counter()-t, process_time()-c
        row = times[key]
        row["wall"] += wall
        row["cpu"] += cpu
        row["calls"] += 1
        return out
    setattr(obj, name, record)


def profile_sweep(a, reference, detailed):
    prepare = sweep.prepare

    def layers(model, k, *args):
        plan, diag = prepare(model, k, *args)
        widths = Counter()
        for q, (m, n) in plan.sizes.items():
            widths[q[0]] += m*n
        assert sum(widths.values()) == plan.size
        report("shape", k=k, layers=widths, D=plan.size,
               diag_bytes=8*sum(w*w for w in widths.values()), flops=plan.flops)
        return plan, diag

    sweep.prepare = layers
    hook(sweep, "grow", lambda B, h, *args, **kw: "aux_grow" if h.penalty else "physical_grow")
    hook(expand, "grow", "rect_grow")
    hook(expand, "image", "image")
    hook(expand, "select", "expand_select")
    hook(sweep, "select", "select")
    hook(sweep.Block, "project", "project")
    hook(sweep, "transport", "transport")
    hook(sweep, "solve", "solve")
    hook(sweep, "prepare", "prepare")
    hook(Plan, "apply", "within_solve_apply")
    if detailed:
        hook(fastenv, "_project", "within_grow_project")
        hook(fastenv._Edge, "matrix", "within_grow_matrix")
        hook(truncate, "svd", "within_select_svd")
    run = a.sweep(reference["cap"])
    report("sweep", elapsed=run["elapsed"], peak_kib=sweep.peak(), times=times)
    old, new = reference["records"], run["records"]
    assert [(r["k"],r["size"]) for r in old] == [(r["k"],r["size"]) for r in new]
    delta = np.max(np.abs(np.array([r["aux"] for r in new])-np.array([r["aux"] for r in old])))
    worst = max(max(r["residual"]) for r in new)
    report("check", max_aux_change=float(delta), max_local_residual=worst,
           napply=sum(r["napply"] for r in new), old_napply=sum(r["napply"] for r in old))
    if not (delta <= 1e-8 and worst <= 1e-9):
        raise ArithmeticError("replay did not match recorded sweep")


def profile_verify(cfg, state, reference):
    rev, frames, x = state
    sites = sweep.end_sites(cfg["N"], frames, x, not rev)
    hook(verify, "paths", "paths")
    hook(verify.audit, "_columns", "parity_or_unstreamed")
    hook(verify.audit, "_raw_mpo", "mpo")
    hook(stream_verify, "_side", lambda *args: "right" if args[-1] else "left")
    hook(stream_verify, "_append", "append")
    hook(stream_verify, "_form", lambda *args: "within_append_R" if args[-1] else "within_append_L")
    columns = stream_verify.columns

    def traced(*args, **kwargs):
        before = {k:v.copy() for k,v in times.items()}
        result = columns(*args, **kwargs)
        report("column", delta={k:v-before.get(k, Counter()) for k,v in times.items()},
               peak_kib=sweep.peak())
        return result

    stream_verify.columns = traced
    t = perf_counter()
    rows = verify.verify(sites, cfg["g"], cfg["threads"], streamed=cfg["N"] >= 8)
    report("verify", elapsed=perf_counter()-t, peak_kib=sweep.peak(), times=times, rows=rows)
    assert len(reference["checks"]) == len(rows) == 2
    for old, new in zip(reference["checks"], rows):
        assert old.keys() == new.keys()
        np.testing.assert_allclose(list(old.values()), [new[k] for k in old], atol=1e-9, rtol=0)
    report("check", matched=True)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("N", type=int, choices=(6,8,10))
    p.add_argument("mode", choices=("sweep","detail","verify"))
    args = p.parse_args()
    path = Path(f"k{args.N}")
    cfg = json.loads((path/"config.json").read_bytes())
    if (cfg["N"] != args.N or cfg["threads"] != int(os.environ["SLURM_CPUS_PER_TASK"])
            or cfg["source"] != sha256(Path("inputs.sha256").read_bytes()).hexdigest()):
        raise ValueError("need the recorded job's snapshot and threads")
    ref = {6:44042, 8:44045, 10:44048}[args.N]
    verified = json.loads((path/f"verified-{ref}.json").read_bytes())
    n = verified["sweeps"]
    generation = n if args.mode=="verify" else n-1
    report("start", mode=args.mode, generation=generation, config=cfg,
           tool=sha256(Path(__file__).read_bytes()).hexdigest())
    history, state = checkpoint.restore(path/"checkpoints", cfg, generation)
    if args.mode=="verify":
        profile_verify(cfg, state, verified)
        return
    doc = checkpoint._manifest(path/"checkpoints"/f"generation_{n:08d}", cfg)
    assert doc["history"][:-1] == history
    run = sweep.Sweeps(args.N, cfg["g"], cfg["threads"], cfg["seed"], cfg["init"],
                       cfg["extra"], state=state, space=cfg["space"], strategy=cfg["strategy"],
                       filled=cfg["filled"], krylov=cfg["krylov"], tol=cfg["threshold"])
    profile_sweep(run, doc["history"][-1], args.mode=="detail")


if __name__ == "__main__":
    main()
