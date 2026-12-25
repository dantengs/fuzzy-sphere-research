"""Independent finite spectral sums and direct generalized eigensystem checks."""
import json
import unittest

import numpy as np
from scipy.linalg import eigh

from frontend.time_pencil import analyze


DT = .25
ENERGIES = [.35, 1.1, 2.4]
OVERLAPS = [[1., .2], [.6, -.8], [.3, .7]]


def sample(k=3):
    w = np.linspace(.3, 1., 64)
    c = np.array([sum(np.outer(v, v)*np.exp(-t*DT*e)
                      for e, v in zip(ENERGIES[:k], OVERLAPS[:k])) for t in range(16)])
    return w[:, None, None, None]*c, w


class TimePencil(unittest.TestCase):
    def test_exact_three_state_and_physical_time(self):
        c, w = sample()
        result = analyze(c, w, DT)
        json.dumps(result, allow_nan=False)
        self.assertEqual(result["indices"], [1, 4, 7, 10, 13])
        self.assertEqual(result["stride"], 3)
        new, base = result["three"], result["two"]
        self.assertIn("drift_detected", base["warnings"])
        for name in ("early", "late"):
            self.assertAlmostEqual(new[name]["value"], ENERGIES[0], places=12)
            self.assertGreater(base[name]["value"], ENERGIES[0])
            self.assertAlmostEqual(new[name]["minus_baseline"]["value"],
                                   ENERGIES[0]-base[name]["value"])
        self.assertAlmostEqual(new["drift"]["value"], 0., places=12)
        # Annihilation of the two excited shifted overlap vectors.
        v = np.array(new["training"][0][0]["vector"])
        for e, a in zip(ENERGIES[1:], OVERLAPS[1:]):
            self.assertAlmostEqual(v @ np.r_[a, np.exp(-3*DT*e)*np.array(a)], 0., places=12)
        # The extra time slices and equal-time contact must not affect the analysis.
        c[:, [0, 2, 3, 5, 6, 8, 9, 11, 12, 14, 15]] *= 13
        self.assertEqual(result, analyze(c, w, DT))

    def test_rank_and_missing_deletion(self):
        c, w = sample(2)
        result = analyze(c, w, DT)
        self.assertAlmostEqual(result["two"]["late"]["value"], ENERGIES[0])
        row = result["three"]["early"]
        self.assertIsNone(row["value"])
        self.assertIn("insufficient_rank", row["warnings"])
        # Retain the third state in the second half and only the first group of A.
        full, _ = sample()
        full[2:32] = c[2:32]
        result = analyze(full, w, DT)
        row = result["three"]["early"]
        self.assertIsNotNone(row["value"])
        self.assertIsNone(row["se"])
        self.assertEqual(row["failed_deletes"], [0])
        self.assertIn("delete_insufficient_rank", row["warnings"])
        resolution = result["three"]["resolution"][0]
        self.assertIn("weak_metric_k", resolution["metric_k"]["warnings"])
        self.assertIsNone(resolution["mode_separation"]["se"])

    def test_held_isolation_and_paired_errors(self):
        c, w = sample()
        original = analyze(c, w, DT)
        # Change B only, introducing a chain-dependent decay correction.
        c[32:] *= np.exp(-np.outer(np.linspace(.003, .011, 32), np.arange(16)))[:, :, None, None]
        changed = analyze(c, w, DT)
        for name in ("two", "three"):
            self.assertEqual(original[name]["training"][0], changed[name]["training"][0])
            self.assertNotEqual(original[name]["early"]["folds"][0],
                                changed[name]["early"]["folds"][0])
        # Independent two-mode calculation with no diagonal scaling or whitening.
        expected = []
        for drop in [None, *np.split(np.arange(len(w)), 32)]:
            folds = np.split(np.arange(len(w)), 2)
            if drop is not None:
                folds = [np.setdiff1d(f, drop) for f in folds]
            a, b = [c[f][:, [1, 4, 7]].sum(0)/w[f].sum() for f in folds]
            drifts = []
            for train, held in [(a, b), (b, a)]:
                v = eigh(train[1], train[0])[1][:, -1]
                x, y, z = [v @ h @ v for h in held]
                drifts.append(np.log(y*y/(x*z))/(3*DT))
            expected.append(drifts)
        actual = changed["two"]["drift"]["fold_difference"]
        diff = np.array(expected) @ [1., -1.]
        np.testing.assert_allclose(np.r_[actual["value"], actual["deletes"]], diff, atol=1.e-13)
        se = np.sqrt(sum(15/16*np.sum((q-q.mean())**2) for q in np.split(diff[1:], 2)))
        self.assertAlmostEqual(actual["se"], se, places=12)

    def test_distinguish_mode_and_signal_failures(self):
        c, w = sample()
        # Full rank but the transfer modes coincide.
        c[:, 4] = .5*c[:, 1]
        two = analyze(c, w, DT)["two"]
        self.assertIn("unresolved_mode", two["warnings"])
        self.assertIsNone(two["early"]["value"])
        c, w = sample()
        c[:, 4] *= 3
        c[:, 7] *= -1
        two = analyze(c, w, DT)["two"]
        self.assertIn("lambda_ge_one", two["warnings"])
        self.assertIn("nonpositive_early", two["warnings"])
        self.assertIn("nonpositive_projection", two["warnings"])
        self.assertLess(two["early"]["value"], 0.)
        self.assertIn("nonpositive_projection", two["warnings"])
        self.assertIsNone(two["late"]["value"])
        for args in ((c[:, :5], w, DT), (c, w, 0.), (c, -w, DT), (c[:-1], w[:-1], DT)):
            with self.assertRaises(ValueError):
                analyze(*args)


if __name__ == "__main__":
    unittest.main()
