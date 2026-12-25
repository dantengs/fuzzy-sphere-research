"""Run with python -B blind/selftest.py.  Synthetic algebra checks only."""

import json
import unittest

import numpy as np

from extract import extract, extract_mc


class SyntheticChecks(unittest.TestCase):
    def setUp(self):
        # Generic geometric sequences and two nonorthogonal coefficient
        # columns.  The V0 row is arbitrary and never used to select a mode.
        t = np.arange(12)
        mix = np.array([[7., -3.], [1., 2.], [-1., 3.]])
        modes = np.column_stack([0.8 ** t, 0.5 ** t])
        self.c = np.einsum("ik,tk,jk->tij", mix, modes, mix)
        self.j = 0.625 ** t
        self.s0 = -np.log(0.8) / 0.08
        self.j0 = -np.log(0.625) / 0.08
        # Linked, deterministic perturbations for the paired error algebra.
        # These are synthetic deleted inputs, not Monte Carlo observations.
        self.ds = 0.001 * np.array([-3., -1., 1., 3.])
        self.dj = 0.001 * np.array([2., -2., 3., -3.])
        self.cs = self.c[None] * np.exp(-self.ds[:, None] * t * 0.08)[:, :, None, None]
        self.js = self.j[None] * np.exp(-self.dj[:, None] * t * 0.08)

    def test_modes_and_unfitted_points(self):
        self.c[:, 1, 2] += 0.125
        self.c[:, 2, 1] -= 0.125
        self.c[:, 0, :] *= 9
        self.c[:, :, 0] *= 9
        self.j[0] = -5
        out = extract(self.c, self.j)
        json.dumps(out, allow_nan=False)
        self.assertAlmostEqual(out["S"]["gap"], self.s0, places=11)
        self.assertAlmostEqual(out["J"]["gap"], self.j0, places=11)
        self.assertAlmostEqual(out["ratio"]["ratio"], 2 * self.s0 / self.j0, places=11)
        self.assertEqual(out["J"]["curve"][0], -5)
        np.testing.assert_allclose(out["S"]["asymmetry"], 0.25)
        for name, start in (("S", 4), ("J", 5)):
            self.assertEqual(out[name]["windows"]["main"]["indices"],
                             list(range(start, start + 5)))

    def test_paired_statistics(self):
        out = extract_mc(self.c, self.j, self.cs, self.js)
        json.dumps(out, allow_nan=False)
        self.assertTrue(out["ratio"]["accepted"])
        stats = out["ratio"]["mc"]
        x, y = 2 * (self.s0 + self.ds), self.j0 + self.dj
        # For four deletions the jackknife covariance is 9/4 times
        # the ordinary sample covariance (with divisor three).
        cov = np.cov([x, y], ddof=1) * 2.25
        np.testing.assert_allclose(stats["covariance_2S_J"], cov, rtol=1e-9)
        self.assertAlmostEqual(stats["cov_S_J"], cov[0, 1] / 2, places=13)
        self.assertAlmostEqual(stats["cov_2S_J"], cov[0, 1], places=13)
        self.assertAlmostEqual(stats["ratio_se"], np.std(x / y, ddof=1) * 1.5, places=12)
        self.assertAlmostEqual(out["S"]["mc"]["gap_se"], np.sqrt(cov[0, 0]) / 2, places=12)
        self.assertAlmostEqual(out["J"]["mc"]["gap_se"], np.sqrt(cov[1, 1]), places=12)

    def test_singular_metric(self):
        self.c[1, 1:, 1:] = 1.
        out = extract(self.c, self.j)
        self.assertIsNone(out["S"]["gap"])
        self.assertIn("metric_not_positive_definite", out["S"]["reasons"])
        self.assertTrue(out["J"]["accepted"])
        self.assertIsNone(out["ratio"]["ratio"])
        json.dumps(out, allow_nan=False)

    def test_rejected_candidate_kept(self):
        self.j[3] *= np.exp(0.4)
        out = extract(self.c, self.j)
        self.assertIn("early_drift", out["J"]["reasons"])
        self.assertAlmostEqual(out["J"]["candidate_gap"], self.j0)
        self.assertIsNone(out["J"]["gap"])
        self.assertIsNotNone(out["ratio"]["candidate_ratio"])
        self.assertIsNone(out["ratio"]["ratio"])

    def test_repeated_data(self):
        cs = np.stack([self.c] * 4)
        js = np.stack([self.j] * 4)
        out = extract_mc(self.c, self.j, cs, js)
        for name in ("S", "J"):
            self.assertIn("identical_loo_inputs", out[name]["reasons"])
            self.assertTrue(out[name]["mc"]["zero_variance_gap"])
            self.assertEqual(out[name]["mc"]["zero_variance_curve_indices"], list(range(12)))
            self.assertFalse(out[name]["accepted"])
        self.assertEqual(out["ratio"]["mc"]["ratio_se"], 0.)
        self.assertTrue(out["ratio"]["mc"]["zero_variance_ratio"])
        self.assertIsNone(out["ratio"]["ratio"])

    def test_no_deletion_can_be_dropped(self):
        self.js[2, 5] = -1
        out = extract_mc(self.c, self.j, self.cs, self.js)
        self.assertEqual(out["J"]["mc"]["invalid_loo"], [2])
        self.assertIsNone(out["J"]["mc"]["gap_se"])
        self.assertIsNone(out["ratio"]["mc"]["ratio_se"])
        self.assertFalse(out["ratio"]["accepted"])
        self.assertTrue(out["S"]["accepted"])
        json.dumps(out, allow_nan=False)

    def test_paired_drift_guard(self):
        self.js[0, 3] *= np.exp(0.19)
        out = extract_mc(self.c, self.j, self.cs, self.js)
        self.assertEqual(out["J"]["mc"]["invalid_loo"], [])
        self.assertIn("early_paired_drift", out["J"]["reasons"])
        self.assertIsNone(out["J"]["gap"])
        self.assertAlmostEqual(out["J"]["candidate_gap"], self.j0)

    def test_input_contract(self):
        with self.assertRaises(ValueError):
            extract(self.c.transpose(1, 0, 2), self.j)
        with self.assertRaises(ValueError):
            extract(self.c.astype(complex), self.j)
        with self.assertRaises(ValueError):
            extract_mc(self.c, self.j, self.cs, self.js[:-1])
        with self.assertRaises(ValueError):
            extract_mc(self.c, self.j, self.cs[:2], self.js[:2])
        self.j[6] = np.nan
        with self.assertRaises(ValueError):
            extract(self.c, self.j)


if __name__ == "__main__":
    unittest.main(verbosity=2)
