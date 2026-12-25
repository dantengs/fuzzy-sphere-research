"""test_boundary.py — CLEAN. Independent source-only validation, unexecuted.
Synthetic scripted draws only. No reference inputs or spectral calculations.
"""
import json
import math
import sys
import unittest
import warnings
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np

import boundary as mc
import test_series as signed
from test_series import close

GROUPS = ((0,), (1,), (2, 3))
STAGES = {
    "pilot": (301, .5, .025, 64, 512),
    "warm": (302, .5, .025, 128, 512),
    "middle": (303, 1., .025, 128, 512),
    "long": (304, 2., .025, 128, 512),
    "fine": (305, 2., .0125, 128, 512),
}


def exact_norm(G, beta):
    # G^b times the all-ones vector gives its nonnegative row sums.
    # Sequential rational recurrence is independent of integer squaring.
    rows = [[Fraction(float(x)) for x in row] for row in G]
    limit = Fraction(beta)*max(map(sum, rows))
    b = 1
    while b < limit:
        b *= 2
    w = [Fraction(1)]*4
    for _ in range(b):
        w = [sum(x*y for x, y in zip(row, w)) for row in rows]
    return b, max(w)


def pair(H, t, w, label):
    # Restrict the propagated ket before the full Hamiltonian insertion.
    selected = np.zeros(4)
    for i in GROUPS[label]:
        selected[i] = w[i]
    return 3*np.array([t@selected, t@H@selected])


def scripted(index, trial, layers):
    orders = np.zeros(layers, dtype=np.int64)
    if index % 5:
        orders[0] = index % 3
        orders[layers//2-1] = 1
        orders[layers//2] = (index+trial) % 4
        orders[-1] = 2
    return orders, (index+trial) % 3


class Scripted:
    """Reject extra, missing or reordered RNG calls."""

    def __init__(self, case, trial, config, rate):
        self.case, self.trial = case, trial
        _, beta, dt, discard, keep = config
        self.layers, self.lam = int(beta/dt), rate*dt
        self.index, self.stop, self.pending = -discard, keep, None

    def poisson(self, lam, *, size):
        self.case.assertIsNone(self.pending)
        self.case.assertLess(self.index, self.stop)
        self.case.assertEqual((lam, size), (self.lam, self.layers))
        orders, self.pending = scripted(self.index, self.trial, size)
        return orders

    def integers(self, high):
        self.case.assertEqual(high, 3)
        self.case.assertIsNotNone(self.pending)
        label, self.pending = self.pending, None
        self.index += 1
        return np.int64(label)


class TestBoundary(unittest.TestCase):
    def test_physics_and_kernel(self):
        signed.main()  # Entire unchanged signed assembly and coherent trials.
        self.assertIs(mc.interaction, signed.mc.interaction)
        self.assertEqual(mc.GROUPS, GROUPS)
        self.assertEqual(list(mc.STAGES.items()), list(STAGES.items()))
        coeff = mc.interaction()
        for parity in (1, -1):
            base_H, base_t, _, _ = signed.mc.model(parity, coeff)
            for beta in (.5, 1., 2.):
                H, t, q, R, b = mc.model(parity, coeff, beta)
                np.testing.assert_array_equal(H, base_H)
                np.testing.assert_array_equal(t, base_t)
                a = float(max(H.diagonal()))
                G = a*np.eye(4)-H
                self.assertTrue(np.all(G >= 0))
                expected_b, norm = exact_norm(G, beta)
                self.assertIs(type(b), int)
                self.assertEqual(b, expected_b)
                self.assertEqual(mc.block_rate(G, beta), (q, b))
                self.assertTrue(math.isfinite(q) and q >= sys.float_info.min)
                self.assertGreaterEqual(Fraction(q)**b, norm)
                self.assertLess(Fraction(math.nextafter(q, 0.))**b, norm)
                np.testing.assert_array_equal(R, G/q)
                np.testing.assert_array_equal(R > 0, G > 0)
                self.assertTrue(np.all(t[:3] > 0) and t[3] == 0)
                self.assertTrue(np.all(R[:, :3].sum(axis=1) > 0))
                c = H@t
                self.assertNotEqual(c[3], 0.)
                for L, M in ((0, 0), (1, 0), (0, 2), (3, 4), (b, 1)):
                    n = L+M
                    left = np.linalg.matrix_power(R, L)@t
                    right = np.linalg.matrix_power(R, M)@t
                    w = np.linalg.matrix_power(R, n)@t
                    close(mc.propagate(R, t, n), w)
                    self.assertTrue(np.all(w[:3] > 0))
                    self.assertEqual(bool(w[3] > 0), bool(n))
                    observed = []
                    for j in range(3):
                        D, K = mc.moments(R, t, c, n, j)
                        self.assertTrue(D > 0 and math.isfinite(K))
                        close([D, K], pair(H, t, w, j))
                        observed.append((D, K))
                    if n:
                        self.assertNotEqual(c[3]*w[3], 0.)
                        close(observed[2][1]-3*c[2]*w[2], 3*c[3]*w[3])
                    D, K = np.mean(observed, axis=0)
                    close([D, K], [t@w, t@H@w])
                    close([D, K], [left@right, left@H@right])
                    next_D = np.mean([mc.moments(R, t, c, n+1, j)[0]
                                      for j in range(3)])
                    close(K, a*D-q*next_D)
        # Exact threshold and just-above-threshold block selection.
        for x in (1., 2., math.nextafter(2., math.inf)):
            G = x*np.eye(4)
            q, b = mc.block_rate(G, 1.)
            self.assertEqual((q, b), (x, exact_norm(G, 1.)[0]))

    def test_scripted_path(self):
        config = STAGES["pilot"]
        stream, beta, dt, discard, keep = config
        layers = int(beta/dt)
        coeff = mc.interaction()
        models = [mc.model(p, coeff, beta) for p in (1, -1)]
        rngs = [Scripted(self, j, config, models[j][2]) for j in range(2)]
        tokens = [object(), object()]
        calls = []

        def pcg(seed):
            j = len(calls)//2
            self.assertEqual(len(calls), 2*j)
            self.assertLess(j, 2)
            self.assertEqual(seed, [20261221, stream, j])
            if j:
                self.assertEqual(rngs[0].index, keep)
            calls.append("PCG64")
            return tokens[j]

        def generator(token):
            j = len(calls)//2
            self.assertEqual(len(calls), 2*j+1)
            self.assertIs(token, tokens[j])
            calls.append("Generator")
            return rngs[j]

        with TemporaryDirectory() as tmp:
            root = Path(tmp)/"synthetic"
            with patch.object(np.random, "PCG64", pcg), \
                    patch.object(np.random, "Generator", generator), \
                    warnings.catch_warnings(), np.errstate(all="raise"):
                mc.main("pilot", root)
            self.assertEqual(calls, ["PCG64", "Generator"]*2)
            summary = json.loads((root/"summary.json").read_text())
            metadata = dict(method="boundary-v1", stage="pilot", stream=stream,
                            N=5, Ne=5, h=3.160, V0=9.5, V1=2., beta=beta,
                            dt=dt, discard=discard, keep=keep, rng="PCG64",
                            python=sys.version, numpy=np.__version__,
                            raw_moments="reduced", summary_Z_K="absolute",
                            columns=["index", "orders", "left", "right",
                                     "label", "D", "K"])
            self.assertEqual({k: summary[k] for k in metadata}, metadata)
            energies = []
            for trial, name in enumerate(("even", "odd")):
                rng = rngs[trial]
                self.assertEqual(rng.index, keep)
                self.assertIsNone(rng.pending)
                H, t, q, R, b = models[trial]
                a = float(max(H.diagonal()))
                rows = (root/(name+".jsonl")).read_text().splitlines()
                self.assertEqual(len(rows), discard+keep)
                retained = []
                for index, line in enumerate(rows, -discard):
                    row = json.loads(line)
                    orders, label = scripted(index, trial, layers)
                    orders = orders.tolist()
                    L, M = sum(orders[:layers//2]), sum(orders[layers//2:])
                    self.assertEqual(row[:5], [index, orders, L, M, label])
                    self.assertIs(type(row[4]), int)
                    self.assertTrue(all(type(x) is int for x in row[1]))
                    w = t.copy()
                    for order in orders:
                        for _ in range(order):
                            w = R@w
                    expected = pair(H, t, w, label)
                    close(row[5:], expected)
                    if index >= 0:
                        retained.append(expected)
                self.assertEqual(len(retained), keep)
                d, k = np.mean(retained, axis=0)
                factor = math.exp(beta*(q-a))
                s = summary[name]
                self.assertEqual(s["seed"], [20261221, stream, trial])
                self.assertEqual((s["parity"], s["layers"]), (1-2*trial, layers))
                self.assertIs(type(s["block_power"]), int)
                self.assertEqual((s["rate"], s["shift"], s["block_power"]),
                                 (q, a, b))
                self.assertEqual(s["absolute_prefactor"], factor)
                close(s["H"], H)
                close(s["trial"], t)
                close([s["D_reduced"], s["K_reduced"]], [d, k])
                close([s["Z"], s["K"], s["E"]], [factor*d, factor*k, k/d])
                energies.append(k/d)
            close(summary["gap"], energies[1]-energies[0])

    def test_fail_closed(self):
        coeff = mc.interaction()
        H, t, q, R, _ = mc.model(1, coeff, .5)
        c = H@t
        for x in (0., -1., sys.float_info.min/2, math.inf, math.nan):
            with self.assertRaises(ArithmeticError):
                mc.positive(x)
        for G in (-np.eye(4), np.full((4, 4), math.nan), np.eye(3)):
            with self.assertRaises(ValueError):
                mc.block_rate(G, .5)
        with self.assertRaises(ArithmeticError):
            mc.block_rate(np.zeros((4, 4)), .5)
        for n, j in ((-1, 0), (True, 0), (1, -1), (1, 3), (1, False)):
            with self.assertRaises(ValueError):
                mc.moments(R, t, c, n, j)
        with self.assertRaises(ArithmeticError):
            mc.moments(np.zeros_like(R), t, c, 1, 0)
        with self.assertRaises(ArithmeticError):
            mc.moments(R, t, np.full(4, math.nan), 0, 0)
        self.assertEqual(mc.moments(R, t, np.zeros(4), 0, 0)[1], 0.)
        config = STAGES["pilot"]
        rng = Scripted(self, 0, config, q)
        with TemporaryDirectory() as tmp:
            path = Path(tmp)/"failure.jsonl"
            with patch.object(np.random, "PCG64", return_value=object()), \
                    patch.object(np.random, "Generator", return_value=rng), \
                    patch.object(mc, "moments", side_effect=ArithmeticError):
                with self.assertRaises(ArithmeticError):
                    mc.sample(path, 0, config, coeff)
            index = -config[3]
            orders, label = scripted(index, 0, rng.layers)
            orders = orders.tolist()
            half = rng.layers//2
            self.assertEqual(rng.index, index+1)
            self.assertIsNone(rng.pending)
            self.assertEqual(json.loads(path.read_text()),
                             [index, orders, sum(orders[:half]),
                              sum(orders[half:]), label, None, None])
            with self.assertRaises(ValueError):
                mc.sample(path, 0, (301, .5, .025, 0, 1), coeff)


if __name__ == "__main__":
    unittest.main()
