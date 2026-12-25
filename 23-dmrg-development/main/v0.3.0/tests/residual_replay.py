"""Replay the two final N=8 pair sweeps from a checked generation-2 copy.

The driver advances only by paired.sweep. The observer never sends its Ritz
vectors back. Sweep indices in files start at 0. Only the auxiliary operator
is diagonalized here. Full physical checks on both final states are separate.
"""
import csv
import json
import os
import re
import sys
from contextlib import contextmanager
from importlib.metadata import version
from pathlib import Path
from time import monotonic_ns

import numpy as np

from fsdmrg import paired
from local_eigs import action, validate
from perf_dav import trace_solver, trial
from perf_dav_report import LEVELS, totals, trace, validate as valid_pair
from local_eigs_report import digest


@contextmanager
def _native_log(path):
    """Capture block2's C++ iprint=2 rows, restoring the outer job's fd."""
    with path.open("xb") as log:
        sys.stdout.flush()
        saved = os.dup(1)
        try:
            os.dup2(log.fileno(), 1)
            yield
        finally:
            sys.stdout.flush()
            os.dup2(saved, 1)
            os.close(saved)


def _inspect(fn, h, x):
    # perf_dav.diagnose assumes an Olsen k=2 baseline. Use only its k=4
    # trial and compare to the actual k=4 native solution on this same bond.
    v = np.column_stack([w.data for w in h.ket])
    diag = np.array(h.diag.data, dtype=np.float64, order="C", copy=True)
    with action(h) as mv:
        q, r = np.linalg.qr(x.T, mode="reduced")
        if min(abs(np.diag(r))) < 1e-7:
            raise ValueError("rank loss in incoming pair")
        aq = np.column_stack([mv(z) for z in q.T])
        e, u = np.linalg.eigh(q.T @ aq)
        initial = np.linalg.norm(aq @ u - (q @ u)*e, axis=0)
        native = validate(mv, v)
        obs = trial(fn, mv, x, diag, "keep4", native["energy"])
    if not np.array_equal(v, np.column_stack([w.data for w in h.ket])):
        raise ValueError("live native roots changed during observation")
    return dict(initial=initial.tolist(), final=native["residual"], gram=native["gram"],
                energy=native["energy"], trials={"keep4": obs})


def _tail(items):
    """Joint stable crossing to the final check on the original strict path."""
    result = {}
    for tol in (1e-6, 1e-7, 1e-8):
        key = f"{tol:.0e}"
        diff = [t["total"] - t["hits"][2, LEVELS.index(tol), 1] for t in items]
        if not np.isfinite(diff).all():
            result[key] = None
            continue
        steps, secs, calls = np.sum(diff, axis=0)
        result[key] = dict(steps=int(steps), seconds=float(secs), matvecs=int(calls),
                           time_fraction=float(secs / sum(t["total"][1] for t in items)))
    return result


def run(d, ket, src, out):
    cfg = src["config"]
    if (version("block2") != "0.5.4" or src["freeze_id"] != "open-performance"
            or src["target"] != "pair" or src["sector"] != [0, 0, 0] or src["resumed"]
            or cfg["N"] != 8 or cfg["dims"] != [1024, 8192] or cfg["sweeps"] != 8
            or cfg["subspace"] != 16 or cfg["restart_keep"] != 4 or not cfg["keep_one"]
            or cfg["threshold"] != 1e-18 or cfg["threads"] != 32 or cfg["n_mkl_threads"] != 1
            or cfg["penalties"] != {"L2": 8., "C2": 8.} or src["seed"] != cfg["seed"]
            or ket.center != 0 or ket.dot != 2 or ket.n_sites != 16 or ket.nroots != 2
            or list(ket.weights) != [0.5, 0.5] or list(ket.info.targets) != [d.target]):
        raise ValueError("expected the open N=8 pair at the start of sweep 17")
    plan = list(paired.sweep_plan(cfg))
    if [(r["M"], r["noises"]) for r in src["records"]] != [(m,a) for m,a,_ in plan]:
        raise ValueError("parent schedule mismatch")
    m, noises, _ = plan[-1]
    builders = paired.op_builders(8, cfg["g"])
    op = builders["H"]()
    for key, value in cfg["penalties"].items():
        op = op + builders[key]().scaled(value)
    aux = paired.ab.build_mpo(d, op, name="aux")
    fn = trace_solver()
    records, items = [], []
    count, x, row = 0, None, None

    def event(name, level):
        nonlocal count, x, row
        solver = d._dmrg
        if name == "DMRG::sweep::iter.eff_ham":
            sweep, offset = divmod(count, 15)
            bond = int(solver.me.center)
            if (row is not None or bond != (14-offset if sweep else offset)
                    or solver.davidson_def_min_size != 4 or solver.davidson_def_max_size != 16):
                raise ValueError("unexpected replay order or restart setting")
            if 6 <= bond <= 8:
                h = solver.current_multi_eff_ham
                x = np.stack([w.data for w in h.ket])
                if x.shape != (2, h.diag.total_memory) or x.dtype != np.float64:
                    raise ValueError("unexpected local pair")
                row = dict(sweep=16+sweep, bond=bond, length=x.shape[1], start=monotonic_ns())
        elif name == "DMRG::sweep::iter.eff_ham.end":
            if row is not None:
                row["end"] = monotonic_ns()
                row.update(_inspect(fn, solver.current_multi_eff_ham, x))
                print(json.dumps(row, allow_nan=False), file=raw, flush=True)
                obs = row.pop("trials")["keep4"]
                item = trace(obs, "keep4", (row["sweep"], row["bond"]), row["initial"], writer)
                items.append(item)
                row.update(native_s=(row["end"]-row["start"])*1e-9, native_ok=valid_pair(row),
                           replay_final=obs["final"], replay=totals([item]), tail=_tail([item]))
                records.append(row)
                x, row = None, None
            count += 1

    with (out/"dav.jsonl").open("x") as raw, (out/"dav_decades.csv").open("x", newline="") as table:
        writer = csv.writer(table)
        writer.writerow(["sweep","bond","solver","target","threshold",
                         *(f"{p}_{k}" for p in ("first","first_delta","stable","stable_delta")
                           for k in ("steps","s","matvecs")), "stable_dE0","stable_dE1"])
        d.bw.b.Random.rand_seed(src["seed"] + 210)
        d.set_callback(event)
        try:
            with _native_log(out/"native.log"):
                solver = paired.sweep(d, ket, aux, cfg, m, noises)
        finally:
            d.set_callback(lambda name, level: None)
    if (count != 30 or row is not None or ket.center != 0 or
            [(r["sweep"],r["bond"]) for r in records] !=
            [(16,6),(16,7),(16,8),(17,8),(17,7),(17,6)]):
        raise ValueError("incomplete final-sweep observation")
    lines = re.findall(r"Site\s*=\s*(\d+)-.*?Ndav\s*=\s*(\d+).*?Error\s*=\s*(\S+)",
                       (out/"native.log").read_text())
    if [int(b) for b,_,_ in lines] != [*range(15), *range(14,-1,-1)]:
        raise ValueError("native log missing or out of order")
    for record, (_, ndav, dw) in zip(records, [line for line in lines if 6 <= int(line[0]) <= 8]):
        record.update(native_ndav=int(ndav), discarded=float(dw))
    energies = [list(e) for e in solver.energies]
    if np.shape(energies) != (2, 2):
        raise ValueError("missing native auxiliary energies")
    return dict(local_ok=all(r["native_ok"] and r["replay"]["passed"] and
                             0 < r["native_ndav"] < 4000 for r in records),
                aux_sweeps=energies, discarded=list(solver.discarded_weights),
                native_ndav=sum(r["native_ndav"] for r in records),
                native_s=sum(r["native_s"] for r in records),
                unequal_ndav=sum(r["native_ndav"] != r["replay"]["steps"] for r in records),
                replay=totals(items), tail=_tail(items), bonds=records,
                sha256={f:digest(out/f) for f in ("dav.jsonl","dav_decades.csv","native.log")},
                observer_sha256=digest(Path("dav.so")))
