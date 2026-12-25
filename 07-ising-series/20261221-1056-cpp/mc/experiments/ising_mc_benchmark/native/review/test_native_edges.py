"""Synthetic, deterministic checks for the compiled measurement API.

Run in the sealed cluster precheck. No production inputs, draws or files.
"""
import io
import json
import math
import struct
import unittest

import numpy as np

from native import _ising_mc as cpp


def arrays(n):
    # Deliberately unequal entries. The tail contributes to K but not D.
    R = np.fromfunction(lambda i, j: (1 + i + j) / 31., (n, n))
    t = np.array([0.19, 0.35, 0.21, 0.0][:n])
    t[-1] = 0.0
    c = np.array([-0.93, 0.34, -1.27, 0.46][:n])
    return R, t, c


def unaligned(x):
    y = np.ndarray(x.shape, dtype=x.dtype,
                   buffer=bytearray(x.nbytes + 1), offset=1)
    y[:] = x
    y.setflags(write=False)
    return y


def reference(R, t, c, order, label):
    w = t.copy()
    for _ in range(order):
        w = np.sum(R * w[None, :], axis=1)
    groups = {3: ((0,), (1, 2)), 4: ((0,), (1,), (2, 3))}[len(t)]
    return tuple(len(groups) * math.fsum(float(v[i] * w[i])
                                         for i in groups[label])
                 for v in (t, c))


class Script:
    """Two scripted zero orders, with an optional damaged second order."""

    def __init__(self, n, malformed=False):
        self.high = n - 1
        self.malformed = malformed
        self.draws = self.labels = 0

    def poisson(self, lam, *, size):
        if not (self.draws == self.labels < 2 and lam == 0.25 and size == 20):
            raise AssertionError("extra or reordered draw")
        self.draws += 1
        orders = np.zeros(size, dtype=np.int64)
        if self.malformed and self.draws == 2:
            orders[-1] = -1
        return orders

    def integers(self, high):
        if not (high == self.high and self.draws == self.labels + 1):
            raise AssertionError("extra or reordered label")
        self.labels += 1
        return np.int64(2 - self.labels)


class NativeEdges(unittest.TestCase):
    def test_binary64_recurrence_and_layout(self):
        for n in (3, 4):
            R, t, c = arrays(n)
            padded = tuple(map(unaligned, (R, t, c)))
            self.assertTrue(all(v.flags.c_contiguous and not v.flags.aligned
                                for v in padded))
            for order in (0, 1, 2, 9, 61):
                for label in range(n - 1):
                    expected = reference(R, t, c, order, label)
                    actual = cpp.moments(*padded, order, label)
                    self.assertTrue(struct.pack("!dd", *actual)
                                    == struct.pack("!dd", *expected))

            for bad in (R.T, R.astype(np.float32),
                        R.astype(R.dtype.newbyteorder("S")), R[:, :-1].copy()):
                with self.assertRaises((ValueError, TypeError, BufferError)):
                    cpp.moments(bad, t, c, 1, 0)
            for bad, label in ((True, 0), (-1, 0), (1, False), (1, n - 1)):
                with self.assertRaises((ValueError, TypeError)):
                    cpp.moments(R, t, c, bad, label)

    def test_arithmetic_status(self):
        for n in (3, 4):
            R, t, c = arrays(n)
            for label in range(n - 1):
                _, K = cpp.moments(R, t, np.full(n, -0.0), 1, label)
                self.assertTrue(K == 0.0 and math.copysign(1.0, K) > 0)

            # A lost summand would evade checks on the final, normal result.
            R[0, 1] = R[1, 0] = t[0] = 1e-200
            with self.assertRaises(ArithmeticError):
                cpp.moments(R, t, c, 1, 1)
            # A prior FP error must not cause a subsequent valid call to fail.
            R, t, c = arrays(n)
            cpp.moments(R, t, c, 1, 1)
            t[0], c[0] = 2.0, np.finfo(np.float64).max
            with self.assertRaises(ArithmeticError):
                cpp.moments(R, t, c, 0, 0)

    def test_partial_evidence_and_stop(self):
        for n in (3, 4):
            for malformed in (True, False):
                R, t, c = arrays(n)
                # For label zero D is normal. K underflows to zero, which
                # cannot be distinguished from an exact zero by isfinite.
                if not malformed:
                    t[0], c[0] = 1e-140, 1e-200
                rng = Script(n, malformed)
                out = io.StringIO()
                error = (ValueError, ArithmeticError) if malformed else ArithmeticError
                with self.assertRaises(error):
                    cpp.measure(out, rng, 0.25, 20, 64, 512, R, t, c)
                self.assertTrue(rng.draws == rng.labels == 2)
                first, last = out.getvalue().splitlines()
                good = [-64, [0] * 20, 0, 0, 1, *reference(R, t, c, 0, 1)]
                self.assertTrue(first == json.dumps(good, separators=(",", ":")))
                damaged = json.loads(last)
                orders = [0] * 19 + [-1 if malformed else 0]
                self.assertTrue(len(damaged) == 7 and damaged[:2] == [-63, orders])
                self.assertTrue(damaged[4:] == [0, None, None])
                if not malformed:
                    self.assertTrue(damaged[2:4] == [0, 0])
                elif n == 3:
                    self.assertTrue(damaged[2:4] == [None, None])
                else:
                    # Scalar Python computes both halves before validation.
                    self.assertTrue(damaged[2:4] == [0, -1])

    def test_write_error_propagates_without_replacement(self):
        class BrokenSink:
            def write(self, text):
                raise OSError("scripted write failure")

        for n in (3, 4):
            rng = Script(n)
            with self.assertRaises(OSError):
                cpp.measure(BrokenSink(), rng, 0.25, 20, 64, 512, *arrays(n))
            self.assertTrue(rng.draws == rng.labels == 1)
