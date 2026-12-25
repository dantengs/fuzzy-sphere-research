"""Independent algebraic checks for LQ1. Manufactured data only, no archives."""
import unittest
from unittest.mock import patch

import numpy as np
from numpy.testing import assert_allclose

from frontend import lqcd_fit as fit


PAIRS = ((0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2))
Z = np.array([[1., 2., 1.], [1., -1., 2.], [2., 1., -1.]])


def upper(matrices):
    return np.array([[a[i, j] for i, j in PAIRS] for a in matrices])


def spectrum(x, times):
    """Full matrices by direct multiplication, also for complex-step derivatives."""
    k = len(x)//4
    v = x[k:].reshape(k, 3)
    return upper([v.T @ np.diag(x[:k]**t) @ v for t in times])


class LQFitTests(unittest.TestCase):
    def test_model_and_jacobian(self):
        times = np.array([0, 1, 3, 7, 15])
        for k in (1, 2, 3):
            x = np.r_[np.array([.86, .52, .15])[:k], Z[:k].ravel()]
            assert_allclose(fit.model(x, times), spectrum(x, times), atol=2e-14)
            # Complex steps on the independent matrix expression avoid subtraction.
            h = 1.e-24
            columns = [spectrum(x+1j*h*e, times).imag.ravel()/h for e in np.eye(len(x))]
            assert_allclose(fit.model(x, times, True), np.array(columns).T,
                            atol=2e-13, rtol=1e-13)

    def test_ratio_influence_and_scaling(self):
        rng = np.random.default_rng(621)
        n = 23
        w = rng.uniform(.1, 1., n)
        a = rng.normal(size=(n, 17, 3, 3))
        a = a+a.swapaxes(-1, -2)
        a[:, 0] *= 1.e6  # Equal-time diagnostics must not enter the fit covariance.
        avg = np.average(a, weights=w, axis=0)
        h = np.array([wi*upper((row-avg)[1:]).ravel() for wi, row in zip(w, a)])
        ref = np.cov(h, rowvar=False, ddof=1)/(n*w.mean()**2)
        for scale in (1., 12.5):
            weights = scale*w
            mean, cov = fit.moments(a*weights[:, None, None, None], weights)
            assert_allclose(mean, avg, atol=1e-12)
            assert_allclose(cov, ref, atol=1e-14)

    def test_whitening_singular_covariance(self):
        # Heteroscedastic rank-three matrix with seven coordinates.
        a = np.random.default_rng(12).normal(size=(7, 3))*np.arange(1, 8)[:, None]
        cov = a @ a.T
        for shrink in (.25, .5, 1.):
            white = fit.metric(cov, shrink)
            reg = (1-shrink)*cov+shrink*np.diag(np.diag(cov))
            assert_allclose(white @ reg @ white.T, np.eye(7), atol=2.e-14)
            assert_allclose(white.T @ white, np.linalg.inv(reg), atol=2.e-14)
        with self.assertRaises(ValueError):
            fit.metric(np.diag([1., 0.]), .5)

    def test_exact_multistate_nonzero_window_start(self):
        # Dimensionless decays per time index, deliberately unordered.
        times = np.arange(3, 17)
        for k in (1, 2, 3):
            e = np.array([.25, .72, .087])[:k]
            v = Z[:k]
            y = upper([v.T @ np.diag(np.exp(-e*t)) @ v for t in times])
            result = fit.fit(y, 1000*np.eye(y.size), k)
            self.assertEqual(len(result["attempts"]), 3)
            self.assertLess(result["loss"], 1.e-12)
            assert_allclose(result["energy"], np.sort(e)/.08, rtol=1.e-8)
            for a, i in zip(result["overlap"], np.argsort(e)):
                # Overall sign per state is arbitrary. Compare rank-one residues.
                assert_allclose(np.outer(a, a), np.outer(v[i], v[i])*np.exp(-3*e[i]),
                                rtol=1.e-8)

    def test_loss_in_original_units_and_failed_starts(self):
        rng = np.random.default_rng(63)
        y = spectrum(np.r_[.75, .52, Z[:2].ravel()], np.arange(8))
        y += .05*rng.normal(size=y.shape)
        a = rng.normal(size=(len(y.ravel()), 6))
        cov = a @ a.T
        white = fit.metric(cov, .5)
        ans = fit.fit(y, white, 1)
        x = np.r_[np.exp(-.08*ans["energy"]), ans["overlap"].ravel()]
        r = (spectrum(x, np.arange(len(y)))-y).ravel()
        reg = .5*(cov+np.diag(np.diag(cov)))
        self.assertAlmostEqual(ans["loss"], r @ np.linalg.solve(reg, r), places=11)
        with patch.object(fit, "least_squares", side_effect=ValueError("synthetic failure")):
            failure = fit.fit(y, white, 1)
        self.assertIsNone(failure["energy"])
        self.assertEqual(len(failure["attempts"]), 3)
        self.assertIn("no_convergence", failure["warnings"])

    def test_boundary_state_mimics_lower_gap(self):
        # Synthetic example. Source energies (0,2), trial weights (1,1).
        # Model A has targets 2,3,4. Only the excited source couples to 3.
        # Model B has targets 2,1,4, all fed by the ground source.
        # Energies are in units of inverse Theta0. Baseline Theta0=15.36.
        t = np.arange(1, 17)/192.
        fits = []
        for theta in (.5, 1., 2.):
            def correlator(middle):
                weights = np.stack([np.exp(-2*t), middle, np.exp(-4*t)], axis=1)
                return upper([Z.T @ np.diag(w) @ Z for w in weights])/(1+np.exp(-2*theta))

            a = correlator(np.exp(-2*(theta-t))*np.exp(-3*t))
            b = correlator(np.exp(-2)*np.exp(-t))
            if theta == 1.:
                assert_allclose(a, b, atol=2.e-14)
            else:
                self.assertGreater(np.abs(a-b).max(), .1)
            ans = fit.fit(a, 1000*np.eye(a.size), 3)
            self.assertLess(ans["loss"], 1.e-12)
            fits.append(ans["energy"][0]*15.36)
        # All depths give the same apparent gap, although A's true gap is 2.
        assert_allclose(fits, [1., 1., 1.], rtol=1.e-7)
