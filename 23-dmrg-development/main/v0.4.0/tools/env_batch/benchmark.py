"""Compare a11 last-sweep replays in separate processes on a single node."""
import argparse
from hashlib import sha256
import os
from pathlib import Path
import subprocess
import sys

here = Path(__file__).resolve().parent


class Batch:
    """Fastenv keeps its paths, coefficients, cache, and fermion signs."""

    def __init__(self):
        import ctypes as ct
        from spin_dmrg import fastenv
        if sys.version_info[:2] != (3, 9) or sys.implementation.name != "cpython":
            raise RuntimeError("requires research-cluster CPython 3.9")
        self.original = fastenv._project
        self.threads = int(os.environ["SLURM_CPUS_PER_TASK"])
        self.call = ct.PyDLL(str(here/"project.so")).project
        self.call.argtypes = [ct.py_object, ct.py_object, ct.c_int, ct.c_int]
        self.call.restype = ct.c_int
        self.items = []
        self.tiles = self.batches = self.large = 0

    def flush(self):
        if not self.items:
            return
        used = self.call(self.items, None, len(self.items), self.threads)
        if used < 0:
            raise ValueError([(a.shape, a.strides) if a is not None else None
                              for a in self.items[-1-used]])
        if used != self.threads:
            raise RuntimeError(f"worker count {used}, expected {self.threads}")
        self.tiles += len(self.items)
        self.batches += 1
        self.items.clear()

    def project(self, dst, coeff, M, L, R):
        n, u, v = M.shape
        h, x, y = dst.shape
        if max(n, h)*max(u*v, x*y, min(x*v, u*y)) > 1 << 18:
            self.flush()
            self.large += 1
            self.original(dst, coeff, M, L, R)
            return
        self.items.append((dst, coeff, M, L, R))
        if len(self.items) >= 8192:
            self.flush()

    def grow(self, *args, **kwargs):
        from spin_dmrg import fastenv
        fastenv._project = self.project
        try:
            result = fastenv.grow(*args, **kwargs)
            self.flush()
            return result
        finally:
            fastenv._project = self.original
            self.items.clear()


def worker(n, mode):
    import cost_replay as replay
    from spin_dmrg import expand, sweep
    replay.report("mode", mode=mode, N=n, hashes={
        s: sha256((here/s).read_bytes()).hexdigest()
        for s in ("benchmark.py", "project.so", "cost_replay.py")})
    if mode == "check":
        sys.path.insert(0, str(Path.cwd()/"tests"))
        from test_fastenv import check
        batch = Batch()
        for penalty in (0., 8.):
            data = check(n, penalty, batch.grow, project=True)
            replay.report("reference", penalty=penalty, cuts=len(data["rows"]),
                          rect=max(r["rect_err"] for r in data["rows"]),
                          frames=max(r["fused_err"] for r in data["rows"]))
        return
    original = replay.profile_sweep

    def timed(run, ref, detailed):
        # Initial restoration and environment reconstruction are identical.
        # Install before cost_replay wraps grow, so dispatch is fully timed.
        if mode == "batch":
            batch = Batch()
            sweep.grow = expand.grow = batch.grow
        original(run, ref, detailed)
        t = replay.times
        replay.report("environment", mode=mode,
                      grow_s=sum(t[a]["wall"] for a in ("physical_grow", "aux_grow", "rect_grow")),
                      peak_kib=sweep.peak())
        if mode == "batch":
            replay.report("queue", batches=batch.batches, tiles=batch.tiles, large=batch.large)
            if not batch.tiles:
                raise ArithmeticError("no projected tiles")
    replay.profile_sweep = timed
    sys.argv = [str(here/"cost_replay.py"), str(n), "sweep"]
    replay.main()


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("N", type=int, choices=(6, 10))
    p.add_argument("--worker", choices=("check", "base", "batch"))
    p.add_argument("--reverse", action="store_true")
    args = p.parse_args()
    if args.worker:
        worker(args.N, args.worker)
    else:
        modes = ["batch", "base"] if args.reverse else ["base", "batch"]
        if args.N == 6:
            modes.insert(0, "check")
        for name in modes:
            subprocess.run([sys.executable, "-Bu", __file__, str(args.N), "--worker", name],
                           check=True)
