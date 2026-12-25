import json
from pathlib import Path
import unittest

import numpy as np

from frontend import vertices
from validation.path import layers, measure, segment, trajectory
from validation.variational import CHANNELS, fixed_field, two_particle


class VariationalFock(unittest.TestCase):
    def test_pair_matrices_and_quantum_numbers(self):
        for n in (3, 4, 5):
            expected, lift, casimir, parity, lp, lz = two_particle(n, 1)
            ops = vertices.basis(n, 1)
            self.assertEqual(set(ops), set(CHANNELS))
            for name, (l, c2, physical, _) in CHANNELS.items():
                self.assertEqual(len(ops[name]), 2*l+1)
                for index, pair in enumerate(ops[name]):
                    m = index-l
                    self.assertEqual(len(pair), 2)
                    rows = []
                    for j, (one, two) in enumerate(pair):
                        with self.subTest(n=n, channel=name, m=m, operator=j):
                            op = lift(one)+two
                            self.assertLess(abs(op-expected[name][index][j]).max(), 1e-11)
                            self.assertLess(abs(casimir(op)-c2*op).max(), 1e-11)
                            self.assertLess(abs(lz @ op-op @ lz-m*op).max(), 1e-11)
                            ladder = lp @ op-op @ lp
                            if m < l:
                                ladder -= np.sqrt((l-m)*(l+m+1))*expected[name][index+1][j]
                            self.assertLess(abs(ladder).max(), 1e-11)
                            a, b = parity(one, two)
                            raw = physical*(-1)**l
                            self.assertLess(abs(a-raw*one).max(), 1e-11)
                            self.assertLess(abs(b-raw*two).max(), 1e-11)
                            rows.append(op.toarray().ravel())
                    # Operator-space rank does not certify a well-conditioned
                    # metric after acting on a particular projected state.
                    self.assertEqual(np.linalg.matrix_rank(np.stack(rows), tol=1e-11), 2)

    def check_fixed(self, n, path, pairs, g, packed):
        expected = fixed_field(path, pairs, g)
        actual = vertices.measure(n, g, packed)
        self.assertEqual(set(actual), set(CHANNELS))
        for name, ref in expected.items():
            with self.subTest(channel=name):
                # Include asymmetric endpoints so an accidental transpose or
                # Hermitian projection on individual fields cannot pass.
                self.assertGreater(abs(ref[..., 0, 1]-ref[..., 1, 0]).max(), 1e-3)
                np.testing.assert_allclose(actual[name], ref, rtol=1e-11, atol=1e-11)

    def test_fixed_field_all_components(self):
        cfg = json.loads((Path(__file__).resolve().parents[1]/"configs"/"tiny.json").read_text())
        path = trajectory(cfg)["layers"][0]
        packed = np.asarray(measure(cfg, path)["greens"])
        self.check_fixed(3, path, cfg["pairs"], cfg["g"], packed)

    def test_n4_asymmetric_fixed_field(self):
        n, g, a, b = 4, 1., 1, 3
        x = np.random.default_rng(20261212).standard_normal((6, 8*n*(2*n-1)))
        path = layers(n, g, .04, x)
        # Direct, unstabilized one-body Green functions on a short path.
        right = segment(path, 0, a)[:, ::2]
        left = segment(path, b, len(path))[::2]
        f = segment(path, a, b)
        h = right @ np.linalg.solve(left @ f @ right, left)
        packed = np.array([[f @ h, h @ f, f-f @ h @ f, h]])
        self.check_fixed(n, path, [(a, b)], g, packed)
