"""Manufactured sequences and linear-algebra checks, no production inputs."""

import json
import unittest

import numpy as np

from extract import (_channel, _contrast, _covariance, _helmert, _model,
                     extract, extract_mc)


def manufactured():
    t = np.arange(12)
    mix = np.array([[9., -4.], [1., 2.], [-1., 3.]])
    modes = np.column_stack((0.8**t, 0.5**t))
    signal = np.einsum("ik,tk,jk->tij", mix, modes, mix)
    background = np.array([[5., 3., 1.], [3., 4., 2.], [1., 2., 3.]]) * 32.
    return signal, background, 0.625**t


def mock_deletions():
    s, b, j = manufactured()
    k = np.arange(8)
    t = np.arange(12)*0.08
    ds, dj = 0.001*(k-3.5), 0.001*(np.roll(k, 1)-3.5)
    z = (k[:, None]+1)*np.arange(12)
    curves = s[None]*(np.exp(-ds[:, None]*t)*(1+1e-7*np.cos(z)))[:, :, None, None]
    curves += (1+k[:, None, None, None]/16)*b
    currents = j[None]*np.exp(-dj[:, None]*t)*(1+1e-7*np.sin(z))
    return s+b, j, curves, currents, ds, dj


class SyntheticTests(unittest.TestCase):
    def test_profile_equivalence(self):
        n = 10
        h = _helmert(n)
        np.testing.assert_allclose(h @ np.ones(n), 0, atol=1e-15)
        np.testing.assert_allclose(h @ h.T, np.eye(n-1), atol=1e-15)
        np.testing.assert_allclose(h.T @ h, np.eye(n)-np.ones((n,n))/n, atol=1e-15)
        # Independent block GLS calculation including an arbitrary intercept.
        design = np.kron(np.ones((n, 1)), np.eye(3))
        z = np.sin(np.arange(3*n)**2).reshape(n, 3)
        v = np.cos(np.arange(3*n))
        cov = np.diag(np.arange(1., 3*n+1.)) + np.outer(v, v)
        wd = np.linalg.solve(cov, design)
        beta = np.linalg.solve(design.T @ wd, wd.T @ z.ravel())
        resid = z.ravel() - design @ beta
        direct = resid @ np.linalg.solve(cov, resid)
        r = _contrast(z).ravel()
        p = np.kron(h, np.eye(3))
        reduced = r @ np.linalg.solve(p @ cov @ p.T, r)
        self.assertAlmostEqual(direct, reduced, places=12)

    def test_prediction_and_constant_invariance(self):
        s, b, j = manufactured()
        for scale in (0, 1, 16):
            out = extract(s+scale*b, j)
            json.dumps(out, allow_nan=False)
            self.assertTrue(out["ratio"]["accepted"], (out["S"]["reasons"], out["J"]["reasons"]))
            self.assertAlmostEqual(out["S"]["gap"], -np.log(0.8)/0.08, places=7)
            self.assertAlmostEqual(out["J"]["gap"], -np.log(0.625)/0.08, places=7)
            self.assertAlmostEqual(out["ratio"]["ratio"], 2*np.log(0.8)/np.log(0.625), places=7)
            self.assertEqual(out["S"]["windows"]["main"]["nominal_df"], 21)

    def test_projected_derivatives(self):
        t = np.arange(7)
        for x in (np.array([0.25, 1.7]), np.array([0.2, 0.6, 1.2, -0.7, 0.4, 0.9])):
            p = np.eye(7) if len(x) == 2 else np.kron(_helmert(7), np.eye(3))
            jac = p @ _model(x, t)[1]
            for i, h in enumerate(np.eye(len(x))*1e-6):
                diff = _contrast(_model(x+h, t)[0] - _model(x-h, t)[0]) / 2e-6
                np.testing.assert_allclose(jac[:, i], diff.ravel(), atol=2e-9, rtol=2e-8)

    def test_jackknife_signal(self):
        c, j, cs, js, ds, dj = mock_deletions()
        vals = js[:, 3:]
        np.testing.assert_allclose(_covariance(vals), np.cov(vals.T) * 49/8, rtol=1e-9)
        np.testing.assert_allclose(_covariance(vals, 2),
                                   np.cov(np.delete(vals, 2, axis=0).T) * 49/7, rtol=1e-9)
        out = extract_mc(c, j, cs, js)
        json.dumps(out, allow_nan=False)
        self.assertTrue(out["ratio"]["accepted"], (out["S"]["reasons"], out["J"]["reasons"]))
        paired = out["ratio"]["mc"]
        self.assertEqual(paired["invalid_loo"], [])
        a, b = -np.log(0.8)/0.08+ds, -np.log(0.625)/0.08+dj
        # The analytic comparison omits only the injected 1e-7 modulation.
        target = np.cov([2*a, b])*49/8
        np.testing.assert_allclose(paired["covariance_2S_J"], target, rtol=0.02, atol=1e-8)
        self.assertAlmostEqual(paired["ratio_se"], np.std(2*a/b, ddof=1)*7/np.sqrt(8),
                               delta=2e-5)

    def test_rejection(self):
        c, j, cs, js, _, _ = mock_deletions()
        out = extract_mc(c, j, np.stack([c]*4), np.stack([j]*4))
        self.assertFalse(out["ratio"]["accepted"])
        self.assertIn("identical_loo_inputs", out["S"]["reasons"])
        self.assertTrue(out["J"]["mc"]["zero_variance_gap"])
        self.assertEqual(out["ratio"]["mc"]["ratio_se"], 0.)
        # A localized violation in a nominally noisy current must be rejected.
        j[9] *= -1
        js[:, 9] *= -1
        fit, _ = _channel("J", j[:, None], js[:, :, None])
        self.assertIn("main_raw_residual", fit["reasons"])
        self.assertIsNone(fit["gap"])
        # Constant time traces contain no information on the decay.
        cs[3] = c[0]
        failed = extract_mc(c, j, cs, js)
        self.assertIn(3, failed["S"]["mc"]["invalid_loo"])
        self.assertIsNone(failed["S"]["mc"]["gap_se"])
        self.assertIsNone(failed["ratio"]["mc"]["ratio_se"])
        json.dumps(failed, allow_nan=False)


if __name__ == "__main__":
    unittest.main(verbosity=2)
