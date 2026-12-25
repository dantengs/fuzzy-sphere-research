"""Synthetic algebra only. Run via python -B blind2/selftest.py."""

import json
import unittest

import numpy as np

from extract import RULES, _covariance, _model, extract, extract_mc


def synthetic():
    t = np.arange(12)
    modes = np.column_stack((0.8**t, 0.5**t))
    basis = np.array([[9., -4.], [1., 2.], [-1., 3.]])
    c = np.einsum("ik,tk,jk->tij", basis, modes, basis)
    return c, 0.625**t


class SyntheticChecks(unittest.TestCase):
    def test_nonorthogonal_modes(self):
        c, j = synthetic()
        c[:, 1, 2] += 0.125
        c[:, 2, 1] -= 0.125
        out = extract(c, j)
        json.dumps(out, allow_nan=False)
        self.assertTrue(out["ratio"]["accepted"], (out["S"]["reasons"], out["J"]["reasons"]))
        self.assertAlmostEqual(out["S"]["gap"], -np.log(0.8)/0.08, places=7)
        self.assertAlmostEqual(out["J"]["gap"], -np.log(0.625)/0.08, places=7)
        self.assertAlmostEqual(out["ratio"]["ratio"], 2*np.log(0.8)/np.log(0.625), places=7)
        self.assertEqual(out["S"]["box_centers"], [4, 5, 6, 7, 8])
        np.testing.assert_allclose(out["S"]["asymmetry"], 0.25)
        json.dumps(RULES, allow_nan=False)

    def test_derivatives(self):
        t = np.arange(7)
        for x in (np.array([0.25, 1.7]), np.array([0.2, 0.6, 1.2, -0.7, 0.4, 0.9])):
            jac = _model(x, t)[1]
            for i, h in enumerate(np.eye(len(x))*1e-6):
                diff = (_model(x+h, t)[0] - _model(x-h, t)[0]) / 2e-6
                np.testing.assert_allclose(jac[:, i], diff.ravel(), atol=2e-9, rtol=2e-8)

    def test_pairing_and_covariance(self):
        c, j = synthetic()
        t = np.arange(12)*0.08
        # Deterministic mock deletions. Different perturbations of amplitudes,
        # rates and time bins leave a nonzero residual covariance off the
        # model tangent plane, even though the central means are exact.
        k = np.arange(8)
        ds = 0.001*(k-3.5)
        dj = 0.001*(np.roll(k, 1)-3.5)
        cs = c[None] * np.exp(-ds[:, None]*t)[:, :, None, None]
        js = j[None] * np.exp(-dj[:, None]*t)
        js *= 1 + 1e-7*np.sin((k[:, None]+1)*np.arange(12))
        cs *= (1 + 1e-7*np.cos((k[:, None]+1)*np.arange(12)))[:, :, None, None]
        vals = js[:, 3:]
        np.testing.assert_allclose(_covariance(vals), np.cov(vals.T) * 49/8, rtol=1e-9)
        np.testing.assert_allclose(_covariance(vals, 2),
                                   np.cov(np.delete(vals, 2, axis=0).T) * 49/7, rtol=1e-9)
        out = extract_mc(c, j, cs, js)
        json.dumps(out, allow_nan=False)
        self.assertTrue(out["ratio"]["accepted"], (out["S"]["reasons"], out["J"]["reasons"]))
        paired = out["ratio"]["mc"]
        self.assertEqual(paired["invalid_loo"], [])
        a = -np.log(0.8)/0.08 + ds
        b = -np.log(0.625)/0.08 + dj
        # The analytic expectation omits only the small, non-model oscillation.
        target = np.cov([2*a, b]) * 49/8
        np.testing.assert_allclose(paired["covariance_2S_J"], target, rtol=0.02, atol=1e-8)
        self.assertAlmostEqual(paired["ratio_se"], np.std(2*a/b, ddof=1)*7/np.sqrt(8),
                               delta=2e-5)

    def test_repeated_and_rejected(self):
        c, j = synthetic()
        out = extract_mc(c, j, np.stack([c]*4), np.stack([j]*4))
        self.assertFalse(out["ratio"]["accepted"])
        self.assertIn("identical_loo_inputs", out["S"]["reasons"])
        self.assertTrue(out["J"]["mc"]["zero_variance_gap"])
        self.assertEqual(out["ratio"]["mc"]["ratio_se"], 0.)
        j[9] = -j[9]
        out = extract(c, j)
        self.assertEqual(out["J"]["curve"][9], j[9])
        self.assertIsNone(out["J"]["gap"])
        self.assertIsNotNone(out["J"]["candidate_gap"])
        self.assertIn("exact_center_log_residual", out["J"]["reasons"])

    def test_singular_and_contract(self):
        c, j = synthetic()
        c[:, 2, 2] = 0
        out = extract(c, j)
        self.assertIn("main_zero_diagonal_scale", out["S"]["reasons"])
        self.assertIsNone(out["S"]["gap"])
        self.assertTrue(out["J"]["accepted"])
        with self.assertRaises(ValueError):
            extract(c.transpose(1, 0, 2), j)
        with self.assertRaises(ValueError):
            extract_mc(c, j, np.stack([c]*4), np.stack([j]*3))


if __name__ == "__main__":
    unittest.main(verbosity=2)
