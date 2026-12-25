"""Open N=7/8 pair diagnostics. Replays never supply data to a native sweep."""
import ctypes as ct
import json
import os
from contextlib import contextmanager
from importlib.metadata import version
from pathlib import Path
from time import monotonic_ns
from unittest.mock import patch

import numpy as np
from fsdmrg import paired
from local_eigs import action, validate

MV = ct.CFUNCTYPE(ct.c_int, ct.c_void_p, ct.c_void_p)
MODES = ("olsen", "keep4", "diagonal", "none")


def trace_solver():
    fn = ct.CDLL(str(Path("dav.so").resolve())).replay
    fn.argtypes = [ct.c_int, ct.c_void_p, ct.c_void_p, ct.c_int, MV, ct.c_void_p]
    fn.restype = ct.c_int
    return fn


def trial(fn, mv, x, diag, mode, energy):
    x = x.copy(order="C")  # two rows of contiguous data
    n = x.shape[1]
    raw = np.empty((4000, 8), dtype=np.float64)
    errors = []

    @MV
    def apply(a, b):
        try:
            src = np.ctypeslib.as_array((ct.c_double*n).from_address(a))
            dst = np.ctypeslib.as_array((ct.c_double*n).from_address(b))
            dst[:] = mv(src)
            return 0
        except Exception as exc:
            errors.append(exc)
            return 1

    start = monotonic_ns()
    count = fn(n, x.ctypes.data, diag.ctypes.data, MODES.index(mode), apply, raw.ctypes.data)
    elapsed = (monotonic_ns()-start)*1e-9
    if errors:
        raise errors[0]
    if not 2 <= count <= len(raw):
        raise ValueError(f"observer returned {count}")
    raw = raw[:count]
    check = validate(mv, x.T)
    diff = np.abs(raw[:,6:]-energy)
    return dict(rows=raw[:,:6].tolist(), elapsed=elapsed,
                ritz_err=diff.tolist(), final=check["residual"], gram=check["gram"],
                energy_err=float(np.max(np.abs(np.subtract(check["energy"],energy)))))


def diagnose(fn, h, x, row, n):
    # Reconstruct the initial two-dimensional Ritz space without choosing a root gauge.
    basis = np.column_stack([w.data for w in h.ket])
    diag = np.ascontiguousarray(h.diag.data, dtype=np.float64)
    with action(h) as mv:
        q, r = np.linalg.qr(x.T, mode="reduced")
        if min(abs(np.diag(r))) < 1e-7:
            raise ValueError("rank loss in incoming pair")
        aq = np.column_stack([mv(z) for z in q.T])
        energies, u = np.linalg.eigh(q.T @ aq)
        residual = np.linalg.norm(aq @ u - (q @ u)*energies, axis=0)
        native = validate(mv, basis)
        row.update(initial=residual.tolist(), final=native["residual"], gram=native["gram"],
                   initial_smin=float(np.linalg.svd(r, compute_uv=False)[-1]),
                   overlap_smin=float(np.linalg.svd(q.T @ basis, compute_uv=False)[-1]),
                   trials={})
        modes = ["olsen"]
        if abs(row["bond"]-n+1) <= 1 and row["sweep"] in (7,8,17):
            offset = (row["bond"]+row["sweep"]) % len(MODES)
            modes = MODES[offset:]+MODES[:offset]
        for mode in modes:
            row["trials"][mode] = trial(fn, mv, x, diag, mode, native["energy"])
    if not np.array_equal(basis, np.column_stack([w.data for w in h.ket])):
        raise ValueError("live pair modified by a replay")


@contextmanager
def observe(cfg, folder):
    n = cfg["N"]
    if (n not in (7,8) or version("block2") != "0.5.4" or cfg["threshold"] != 1e-18
            or cfg["subspace"] != 16 or cfg["threads"] != 32 or cfg["n_mkl_threads"] != 1
            or cfg["sweeps"] != 8 or "restart_keep" in cfg or not cfg["keep_one"]):
        raise ValueError("expected original open pair configuration")
    sockets = {int(Path(f"/sys/devices/system/cpu/cpu{c}/topology/physical_package_id").read_text())
               for c in os.sched_getaffinity(0)}
    if len(sockets) != 1:
        raise ValueError("requires a single physical socket")
    fn = trace_solver()
    original = paired.sweep
    count, row, x = 0, None, None

    def event(d, name):
        nonlocal count, row, x
        solver = d._dmrg
        if name == "DMRG::sweep::iter.eff_ham":
            sweep, offset = divmod(count, 2*n-1)
            bond = int(solver.me.center)
            if (row is not None or bond != (2*n-2-offset if sweep%2 else offset)
                    or solver.davidson_def_min_size != 2 or solver.davidson_def_max_size != 16):
                raise ValueError("unexpected sweep order or restart setting")
            h = solver.current_multi_eff_ham
            x = np.stack([w.data for w in h.ket])
            if x.shape != (2,h.diag.total_memory) or x.dtype != np.float64:
                raise ValueError("expected a real pair")
            row = dict(sweep=sweep, bond=bond, length=x.shape[1], start=monotonic_ns())
        elif name == "DMRG::sweep::iter.eff_ham.end":
            row["end"] = monotonic_ns()
            diagnose(fn, solver.current_multi_eff_ham, x, row, n)
            print(json.dumps(row, allow_nan=False), file=log, flush=True)
            baseline = row["trials"]["olsen"]
            if (max(row["final"]) > 1e-9 or row["gram"] > 1e-7
                    or max(baseline["final"]) > 1e-9 or baseline["gram"] > 1e-7
                    or baseline["energy_err"] > 1e-8 or len(baseline["rows"]) >= 4000
                    or not np.allclose(row["initial"],baseline["rows"][0][2:4],
                                       rtol=1e-7,atol=1e-10)):
                raise ValueError(f"baseline verification failed at step {count}")
            row, x = None, None
            count += 1

    def instrument(d, *args, **kwargs):
        d.set_callback(lambda name, level: event(d,name))
        return original(d, *args, **kwargs)

    with (folder/"dav.jsonl").open("x") as log, patch.object(paired, "sweep", instrument):
        yield
    if row is not None or count != (2*n-1)*18:
        raise ValueError("missing callbacks")
