"""Open SAny two-site experiment. The live H_eff never leaves its block2 callback."""
import json
import os
import struct
import subprocess
import sys
from contextlib import contextmanager
from importlib.metadata import version
from pathlib import Path
from time import perf_counter as now
from unittest.mock import patch

import block2
import numpy as np

from fsdmrg import paired
from perf_plan import cases
from perf_run import check, physical_cores, read


@contextmanager
def action(h, *, direct=False):
    """Mirror block2 0.5.4 EffectiveHamiltonian<MultiMPS>::precompute.

    The wheel cannot marshal wfn_infos. Use the bound h(...) to enqueue the
    same contraction. Tasked uses unallocated, zero-offset matrix descriptors
    here. Only seq(x, y, 1.) below receives actual vector storage.
    """
    seq = h.tf.opf.seq
    if seq.mode != block2.SeqTypes.Tasked or len(h.ket) != 2:
        raise ValueError("requires the serial two-root Tasked driver")
    if len(h.context_mask) or len(h.operator_quanta) != 1:
        raise ValueError("requires an unmasked scalar operator")
    n = h.diag.total_memory
    if any(v.total_memory != n for v in h.ket):
        raise ValueError("incompatible dimensions")
    desc = block2.sany.SparseMatrix()
    desc.info = h.ket[0].infos[0]
    if not desc.info.n or desc.info.block_shifts[0] != 0:
        raise ValueError("expected zero block offset")
    empty = desc[0]
    empty.m, empty.n = n, 1
    flops = seq.cumulative_nflop
    threads = block2.Global.threading
    saved = threads.seq_type

    def mv(x):
        # b2.Matrix needs writable storage, even for the input buffer.
        a = np.require(x, dtype=np.float64, requirements=["C", "W"]).reshape(n, 1)
        b = np.zeros_like(a)
        if direct:
            h(block2.Matrix(a), block2.Matrix(b), 0, 1., False)
        else:
            seq(block2.Matrix(a), block2.Matrix(b), 1.)
        return b.ravel()

    try:
        if direct:
            threads.seq_type = block2.SeqTypes.Nothing
            seq.mode = block2.SeqTypes.Nothing
        else:
            h(empty, empty, 0, 1., False)
        yield mv
    finally:
        seq.deallocate()
        seq.clear()
        if direct:
            seq.mode = block2.SeqTypes.Tasked
            threads.seq_type = saved
        seq.cumulative_nflop = flops


@contextmanager
def worker():
    with subprocess.Popen(["julia", "--startup-file=no", "--compiled-modules=existing",
                           "--threads=1", "tests/blocklanczos.jl"],
                          stdin=subprocess.PIPE, stdout=subprocess.PIPE) as p:
        try:
            if p.stdout.read(1) != b"R":
                raise RuntimeError("KrylovKit did not finish warmup")
            yield p
            p.stdin.write(struct.pack("=q", 0))
            p.stdin.flush()
            if p.wait() != 0:
                raise RuntimeError("worker exited abnormally")
        finally:
            if p.poll() is None:
                p.kill()


def lanczos(p, op, x, dim, tol):
    n = x.shape[0]
    p.stdin.write(struct.pack("=qqd", n, dim, tol))
    p.stdin.write(x.tobytes(order="F"))
    p.stdin.flush()
    while True:
        tag = p.stdout.read(1)
        if tag == b"D":
            count, cycles, ops, sec, e0, e1 = struct.unpack("=qqqddd", p.stdout.read(48))
            v = np.frombuffer(p.stdout.read(16*n), np.float64).reshape((n, 2), order="F")
            return [e0, e1], v, dict(converged=count, cycles=cycles, reported_ops=ops, worker_s=sec)
        if tag != b"M":
            raise RuntimeError(f"worker protocol error {tag!r}")
        y = op(np.frombuffer(p.stdout.read(8*n), np.float64))
        p.stdin.write(y.tobytes())
        p.stdin.flush()


def validate(op, v, e=None):
    av = np.column_stack([op(q) for q in v.T])
    if e is None:
        e = np.sum(v*av, axis=0) / np.sum(v*v, axis=0)
    residual = np.linalg.norm(av-v*np.asarray(e), axis=0)
    gram = np.max(np.abs(v.T @ v - np.eye(2)))
    return dict(energy=list(e), residual=residual.tolist(), gram=float(gram))


def trial(method, op, x, diag, p, dim, tol):
    calls = 0
    cost = 0.

    def counted(z):
        nonlocal calls, cost
        if calls >= 4000:
            raise ValueError("4000 applications without verified convergence")
        t = now()
        result = op(z)
        cost += now()-t
        calls += 1
        return result

    start = now()
    if method.startswith("dav"):
        v = [q.copy() for q in x.T]
        e, it = block2.IterativeMatrixFunctions.davidson(
            counted, diag, v, False, tol*tol, 0., 4100, 4000, 2, dim)
        v, extra = np.column_stack(v), dict(ndav=it)
    elif method == "block":
        e, v, extra = lanczos(p, counted, x, dim, tol)
    else:
        raise ValueError(method)
    elapsed = now()-start
    report = dict(**validate(op, v, list(e)), **extra,
                  seconds=elapsed, calls=calls, action_s=cost)
    return report, v


class Replay:
    def __init__(self, cfg, stream, pipe, mode):
        self.cfg, self.stream, self.pipe, self.mode = cfg, stream, pipe, mode
        self.bonds = 2*cfg["N"]-1
        self.index = 0
        self.tol = np.sqrt(cfg["threshold"])
        self.dim = cfg["subspace"]
        self.sizes = {"davidson": self.dim, "block": self.dim}
        if mode == "space":
            self.sizes.update({key: opts["subspace"] for key, opts in cases().items()
                               if key.startswith("dav")})

    def event(self, d, name):
        if name == "DMRG::sweep::iter.eff_ham":
            h = d._dmrg.current_multi_eff_ham
            self.x = np.column_stack([v.data for v in h.ket])
            self.diag = h.diag.data.copy()
            self.row = dict(index=self.index, sweep=self.index//self.bonds,
                            bond=int(d._dmrg.me.center), n=len(self.diag),
                            initial_smin=float(np.linalg.svd(self.x, compute_uv=False)[-1]))
            if self.mode == "seed":
                # Keep block2's native final convergence check and truncation.
                with action(h) as op:
                    r, v = trial("block", op, self.x, self.diag, self.pipe, self.dim, self.tol)
                self.row["block"] = r
                if not self.ok(r):
                    self.record(False)
                for ket, x in zip(h.ket, v.T):
                    ket.data = np.ascontiguousarray(x)
            self.start = now()
        elif name == "DMRG::sweep::iter.eff_ham.end":
            self.row["native_s"] = now()-self.start
            h = d._dmrg.current_multi_eff_ham
            with action(h) as op:
                basis = np.column_stack([v.data for v in h.ket])
                native = validate(op, basis)
                self.row["native"] = native
                if self.mode in ("replay", "space"):
                    order = list(self.sizes)
                    offset = self.index % len(order)
                    for method in order[offset:] + order[:offset]:
                        r, v = trial(method, op, self.x, self.diag, self.pipe, self.sizes[method], self.tol)
                        r["overlap_smin"] = float(np.linalg.svd(basis.T @ v, compute_uv=False)[-1])
                        self.row[method] = r
                else:
                    order = ("block",)
            success = self.ok(native) and all(
                self.ok(self.row[m]) and np.max(np.abs(np.subtract(
                    self.row[m]["energy"], native["energy"]))) <= 1e-8 for m in order)
            self.record(success)
            self.index += 1

    def ok(self, row):
        return (row.get("converged", 2) >= 2 and row["gram"] <= 1e-7
                and np.max(row["residual"]) <= self.tol)

    def record(self, ok):
        print(json.dumps(dict(**self.row, ok=bool(ok)), allow_nan=False), file=self.stream, flush=True)
        if not ok:
            raise ValueError(f"local verification failed at step {self.index}")


def main(n, mode, out):
    if n not in (4, 5, 6, 7) or mode not in ("replay", "seed", "space"):
        raise ValueError("released controls only")
    if version("block2") != "0.5.4":
        raise ValueError("recheck MultiMPS Tasked bindings for other versions")
    cfg = read(f"configs/blind_N{n}.json")
    cfg["threads"] = int(os.environ["SLURM_CPUS_PER_TASK"])
    physical_cores(cfg["threads"])
    if cfg["N"] != n or cfg["threshold"] != 1e-18 or cfg["subspace"] != 16:
        raise ValueError("unexpected control")
    out.mkdir()
    original = paired.sweep
    with worker() as p, (out/"local.jsonl").open("x") as log:
        test = Replay(cfg, log, p, mode)

        def instrument(d, *args, **kwargs):
            d.set_callback(lambda name, level: test.event(d, name))
            return original(d, *args, **kwargs)

        with patch.object(paired, "sweep", instrument):
            paired.solve(cfg, "pair", out, out/"scratch", "open-local-"+mode, "full")
        if test.index != test.bonds*(len(cfg["dims"])*cfg["sweeps"]+2):
            raise ValueError("missing callbacks")
    summary = check(read(out/"result.json")["records"], "pair")
    if not summary["local_checks"] or abs(np.prod(summary["parity"])-1) > 1e-7:
        raise ValueError("final validation failed")
    print("COMPLETE", mode, test.index, summary["max_residual"])


if __name__ == "__main__":
    main(int(sys.argv[1]), sys.argv[2], Path(sys.argv[3]))
