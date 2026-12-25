"""Real block2 0.5.4 Tasked baseline for native_action, in a private process.

Use the same packed vectors as native_gemm. Only operator factors have real
addresses at enqueue time, as in local_eigs.action. The two center vectors
are supplied at execution time. Do not share block2 threading across runs.
"""
from contextlib import contextmanager
from importlib.metadata import version
from time import perf_counter

import block2 as b2
import numpy as np

from native_gemm import Plan as _Base, _lp64, _order, _real


@contextmanager
def _operator_threads(n):
    old = b2.Global.threading
    try:
        th = b2.Threading(b2.ThreadingTypes.OperatorBatchedGEMM, n, 1)
        th.seq_type = b2.SeqTypes.Tasked
        b2.Global.threading = th
        if th.activate_operator() != n or th.n_threads_mkl != 1:
            raise RuntimeError("unexpected block2 operator/MKL thread configuration")
        yield
    finally:
        b2.Global.threading = old
        old.activate_normal()


def _descriptors(sizes, offsets, size):
    # SZ(0,0,i) supplies ordered, distinct labels only for the packed layout.
    # Use the native initializer so that no host address or artificial pointer
    # is passed as a shift. total_memory_double populates block_shifts.
    if len(sizes) > 65536:
        raise ValueError("too many blocks for temporary SZ labels")
    bra, ket = b2.sz.StateInfo(), b2.sz.StateInfo()
    for side, axis in ((bra,0), (ket,1)):
        side.allocate(len(sizes))
        for i, shape in enumerate(sizes.values()):
            side.quanta[i] = b2.SZ(0,0,i)
            side.n_states[i] = shape[axis]
            if side.n_states[i] != shape[axis]:
                raise ValueError("block dimension exceeds the wheel's bond type")
    info = b2.sz.SparseMatrixInfo(b2.IntVectorAllocator())
    info.initialize(bra,ket,b2.SZ(0,0,0),False)
    if (info.n != len(sizes) or info.total_memory_double != size
            or not np.array_equal(info.block_shifts, list(offsets.values()))):
        raise ValueError("block2 layout differs from the packed vector")
    desc = b2.sz.SparseMatrix()
    desc.info = info
    blocks = {}
    for i, (q, (a,d)) in enumerate(sizes.items()):
        view = desc[i]
        if (view.m,view.n) != (a,d) or offsets[q]+a*d > size:
            raise ValueError(f"invalid block2 descriptor for {q!r}")
        blocks[q] = view
    return blocks


def _factor(x):
    if x is None:
        return None
    x = _real(x)
    if x.ndim != 3:
        raise ValueError("expected a batch of real matrices")
    # Matrix requires mutable row-major storage even for a read-only operand.
    if not x.flags.writeable or x.strides[-2:] != (8*x.shape[-1],8):
        x = x.copy(order="C")
    return x


class Plan(_Base):
    """Enqueue X R^T followed by Y += L W once and replay for either root."""
    def __init__(self, sizes, paths, threads):
        if version("block2") != "0.5.4":
            raise ValueError("recheck Tasked queue and offset semantics for this version")
        self.threads = _lp64(threads)
        self.sizes, self._offset = {}, {}
        self.size = self.npaths = self.flops = 0
        for q, (a,b) in sizes.items():
            self.sizes[q] = a,b = _lp64(a),_lp64(b)
            self._offset[q] = self.size
            self.size += a*b
        _lp64(self.size)
        with _operator_threads(self.threads):
            desc = _descriptors(self.sizes, self._offset, self.size)
        self._seq = b2.BatchGEMMSeq(1 << 30, b2.SeqTypes.Tasked)
        self._refs, identities = [], {}

        def identity(n):
            if n not in identities:
                eye = np.eye(n)
                self._refs.append(eye)
                identities[n] = b2.Matrix(eye)
            return identities[n]

        batches = max_work = matched_flops = identity_paths = 0
        for dst, src, L, R in paths:
            a,b = self.sizes[src]
            c,d = self.sizes[dst]
            L, R = _factor(L), _factor(R)
            k = len(L) if L is not None else len(R) if R is not None else 1
            if ((a != c if L is None else L.shape != (k,c,a)) or
                    (b != d if R is None else R.shape != (k,d,b))):
                raise ValueError(f"bad matrix batch from {src!r} to {dst!r}")
            if not k:
                continue
            _lp64(self.npaths+k)
            max_work = max(max_work, _lp64(a*d))
            self._refs.extend(m for m in (L,R) if m is not None)
            for i in range(k):
                lmat = identity(a) if L is None else b2.Matrix(L[i])
                rmat = identity(b) if R is None else b2.Matrix(R[i])
                self._seq.rotate(desc[src], desc[dst], lmat, 0, rmat, 1, 1.)
            batches += 1
            self.npaths += k
            self.flops += 2*k*a*d*(b+c)
            matched_flops += k*_order(a,b,c,d,k,L,R)[0]
            if L is None or R is None:
                identity_paths += k
        # Tasked creates a temporary per thread and private outputs except on
        # thread zero. The identity operands and the queue are persistent.
        scratch = self.threads*max_work + (self.threads-1)*self.size if self.npaths else 0
        self.stats = dict(batches=batches, npaths=self.npaths, flops=self.flops,
                          size=self.size, threads=self.threads, scratch_bytes=8*scratch,
                          operator_threads=self.threads, matched_flops=matched_flops,
                          identity_paths=identity_paths, identity_bytes=8*sum(n*n for n in identities))

    def _run(self, flat, n):
        x = np.require(self._flat(flat), requirements=["W"])
        if x.strides != (8,):
            x = x.copy()
        # A NaN guard would survive even an out-of-range += update.
        guard = np.finfo(np.float64).tiny
        storage = np.empty(self.size+16)
        storage[:8] = storage[-8:] = guard
        y = storage[8:-8]
        src, dst = b2.Matrix(x.reshape(-1,1)), b2.Matrix(y.reshape(-1,1))
        times = []
        with _operator_threads(self.threads):
            before = self._seq.cumulative_nflop
            for _ in range(n):
                start = perf_counter()
                y.fill(0.)
                self._seq(src, dst, 1.)
                times.append(perf_counter()-start)
            if 2*(self._seq.cumulative_nflop-before) != n*self.flops:
                raise RuntimeError("Tasked GEMM count disagrees with the path table")
        if not (np.all(storage[:8] == guard) and np.all(storage[-8:] == guard)):
            raise RuntimeError("Tasked wrote beyond the packed output")
        return y, times


Tasked = Plan
