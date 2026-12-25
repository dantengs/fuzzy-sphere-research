"""Repeated real block actions with the wheel's LP64 MKL. See perf_dgemm.py,
perf_reuse.h and perf_dav_build.sh for the backend, order and link conventions.
Build native_gemm.cpp as _native_gemm.so next to this file.
"""
import ctypes as ct
from heapq import heapreplace
from operator import index
from pathlib import Path
from time import perf_counter

import numpy as np


class _Batch(ct.Structure):
    _fields_ = [("left", ct.c_void_p), ("right", ct.c_void_p), ("src", ct.c_size_t)] + [
        (name, ct.c_int) for name in ("a", "b", "c", "d", "k", "tile")]


class _Destination(ct.Structure):
    _fields_ = [(name, ct.c_size_t) for name in ("pos", "size", "first", "end")]


class _Lane(ct.Structure):
    _fields_ = [(name, ct.c_size_t) for name in ("first", "end", "work")]


def _real(x):
    x = np.asarray(x)
    if np.iscomplexobj(x):
        raise TypeError("real FP64 operands required")
    return np.require(x, dtype=np.float64, requirements=("C", "A"))


def _lp64(x):
    x = index(x)
    if not 0 < x < 2**31:
        raise ValueError("expected a positive LP64 dimension")
    return x


def _order(a, b, c, d, k, left, right):
    """FLOPs per path, signed tile length and scratch in doubles."""
    if left is None and right is None:
        return a*b, 0, 0
    if left is None:
        return 2*a*b*d, 0, 0
    if right is None:
        return 2*c*a*b, 0, 0
    # Same cost as spin5_work._work. Prefer smaller temporary on a tie.
    l, r = (c*b*(a+d), c*b), (a*d*(b+c), a*d)
    fma, tmp = min(l, r)
    # At most 128 KiB per lane unless a single product requires more.
    tile = min(k, max(1, 16384//tmp))
    return 2*fma, tile if l <= r else -tile, tile*tmp


class Plan:
    """For each (dst, src, L, R), accumulate sum_i L[i] X[src] R[i]^T.

    sizes maps each label to (rows, columns). A missing factor is identity.
    Aligned contiguous FP64 factors are borrowed. Keep them unchanged for
    the plan's lifetime. Only paths supplied by the caller are evaluated.
    """
    def __init__(self, sizes, paths, threads):
        self.threads = _lp64(threads)
        self.sizes, self._offset = {}, {}
        self.size = self.npaths = self.flops = 0
        for q, (a, b) in sizes.items():
            self.sizes[q] = a, b = _lp64(a), _lp64(b)
            self._offset[q] = self.size
            self.size += a*b
        if not 0 < self.size <= np.iinfo(np.intp).max//8:
            raise ValueError("invalid flat vector length")
        self._refs = []
        groups = {q: [] for q in sizes}
        costs, scratch = dict.fromkeys(sizes, 0), dict.fromkeys(sizes, 0)
        count = 0
        for dst, src, L, R in paths:
            a, b = self.sizes[src]
            c, d = self.sizes[dst]
            if (L is None and a != c) or (R is None and b != d):
                raise ValueError("identity changed a block dimension")
            L = None if L is None else _real(L)
            R = None if R is None else _real(R)
            k = len(L) if L is not None else len(R) if R is not None else 1
            if ((L is not None and L.shape != (k, c, a)) or
                    (R is not None and R.shape != (k, d, b))):
                raise ValueError(f"bad matrix batch from {src!r} to {dst!r}")
            if not k:
                continue
            flops, tile, work = _order(a, b, c, d, _lp64(k), L, R)
            self._refs.extend(x for x in (L, R) if x is not None)
            groups[dst].append(_Batch(None if L is None else L.ctypes.data,
                                       None if R is None else R.ctypes.data,
                                       self._offset[src], a, b, c, d, k, tile))
            count += 1
            self.npaths += k
            self.flops += k*flops
            costs[dst] += k*flops
            scratch[dst] = max(scratch[dst], work)

        # Assign entire destinations largest-cost first. No partial Y copies
        # or locks, and each destination preserves the input summation order.
        lanes = [[] for _ in range(self.threads)]
        loads = [(0, t) for t in range(self.threads)]
        for q in sorted(sizes, key=costs.get, reverse=True):
            cost, t = loads[0]
            lanes[t].append(q)
            heapreplace(loads, (cost+costs[q], t))
        self._lanes = (_Lane*self.threads)()
        self._dst = (_Destination*len(sizes))()
        self._batches = (_Batch*count)()
        i = j = self._work = 0
        for t, lane in enumerate(lanes):
            self._lanes[t] = _Lane(i, i+len(lane), self._work)
            self._work += (max(map(scratch.get, lane), default=0)+7)//8*8
            for q in lane:
                a, b = self.sizes[q]
                records = groups.pop(q)
                self._dst[i] = _Destination(self._offset[q], a*b, j, j+len(records))
                for rec in records:
                    self._batches[j] = rec
                    j += 1
                i += 1
        self.stats = dict(batches=count, npaths=self.npaths, flops=self.flops,
                          size=self.size, threads=self.threads, scratch_bytes=8*self._work)
        lib = ct.CDLL(str(Path(__file__).resolve().with_name("_native_gemm.so")))
        self._call = lib.native_apply
        self._call.argtypes = [ct.c_int] + [ct.c_void_p]*6
        self._call.restype = ct.c_int

    def pack(self, blocks):
        if blocks.keys() != self.sizes.keys():
            raise ValueError("vector labels differ from plan")
        out = np.empty(self.size)
        for q, shape in self.sizes.items():
            x = _real(blocks[q])
            if x.shape != shape:
                raise ValueError(f"bad vector block {q!r}")
            p = self._offset[q]
            out[p:p+x.size] = x.ravel()
        return out

    def _flat(self, flat):
        x = _real(flat)
        if x.shape != (self.size,):
            raise ValueError("wrong flat vector shape")
        return x

    def unpack(self, flat):
        """Return block views, sharing storage for contiguous FP64 input."""
        x = self._flat(flat)
        return {q: x[p:p+a*b].reshape(a, b) for q, (a, b) in self.sizes.items()
                for p in (self._offset[q],)}

    def _run(self, flat, n):
        x = self._flat(flat)
        y, tmp = np.empty_like(x), np.empty(max(1, self._work))
        args = (self.threads, self._lanes, self._dst, self._batches,
                x.ctypes.data, y.ctypes.data, tmp.ctypes.data)
        times = []
        for _ in range(n):
            start = perf_counter()
            used = self._call(*args)
            times.append(perf_counter()-start)
            if used < 1:
                raise RuntimeError("failed to enforce single-thread MKL")
            self.stats["actual_threads"] = used
        return y, times

    def apply(self, flat):
        return self._run(flat, 1)[0]

    def bench(self, flat, n):
        """Seconds per H action, including output zeroing and thread launch.

        Reuse input, output and workspace. No hidden warmup or plan setup.
        """
        return self._run(flat, _lp64(n))[1]
