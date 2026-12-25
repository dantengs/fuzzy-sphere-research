import json
import unittest

import numpy as np

from validation.__main__ import TINY, compare, harmonics
from validation.ed import check
from validation.fock import contact, projected, trial
from validation.path import measure, trajectory


class IndependentPhysics(unittest.TestCase):
    def test_signed_matrices(self):
        for n in (3, 8, 12):
            self.assertTrue(harmonics(n)["passed"])
        mats = {(l, m): y for l, m, y in projected(3)}
        self.assertLess(mats[1, 0][0, 0].real, 0)
        self.assertLess(mats[1, 1][1, 0].real, 0)
        self.assertGreater(mats[1, -1][0, 1].real, 0)

    def test_trial_and_projection(self):
        for n in (2, 3):
            H, _ = contact(n, (n, n), 1)
            T = trial(n)
            self.assertAlmostEqual(T @ (H @ T), 2*n-1)
            report = check(n)
            self.assertTrue(report["passed"])
            self.assertLess(report["ground_energy"], report["finite"]["energy"])
            self.assertLess(report["finite"]["energy"], 2*n-1)
            if n == 2:
                self.assertAlmostEqual(report["ground_energy"], 1.)

    def test_nonzero_path_and_trial(self):
        cfg = json.loads(TINY.read_text())
        path = trajectory(cfg)["layers"][0]
        sample = measure(cfg, path)
        self.assertGreater(abs(sample["energy"]-5), 1e-3)
        for b, a, G, H in sample["greens"][:2]:
            np.testing.assert_allclose(G+H, np.eye(6), atol=1e-12)
            np.testing.assert_allclose(b @ a, b, atol=1e-12)
        zero = measure(cfg, np.broadcast_to(np.eye(6), path.shape))
        self.assertAlmostEqual(zero["energy"], 5.)
        self.assertAlmostEqual(zero["m2"], 4.)
        self.assertAlmostEqual(zero["spin"][0][5], 36.)

    def test_bad_trace(self):
        self.assertFalse(compare([1, 1], [True, False])["passed"])
        self.assertFalse(compare([1+1j], [1-1j])["passed"])
        with self.assertRaises(ValueError):
            compare([np.nan], [1.])
        with self.assertRaises(ValueError):
            compare([[1.]], [1.])
