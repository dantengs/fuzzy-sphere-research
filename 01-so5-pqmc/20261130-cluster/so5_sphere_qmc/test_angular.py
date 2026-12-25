"""Numerical regressions for orbital form factors, Wick contractions and R."""

from itertools import combinations
import unittest

import numpy as np
from numpy.polynomial.legendre import leggauss

from .angular import angular_ed, angular_qmc, orbital_weights, summarize_angular
from .ed import hamiltonian


class AngularTests(unittest.TestCase):
    def test_dipole_from_lll_orbital_integral(self):
        # x=(1+cos(theta))/2; the norm density of orbital j is proportional
        # to x^j(1-x)^(n-1-j). Integrate the Y10/Y00 moment independently.
        y, quadrature = leggauss(12)
        x = (1+y)/2
        for n in (1, 2, 5, 8):
            expected = []
            for j in range(n):
                measure = quadrature * x**j * (1-x)**(n-1-j)
                expected.append(np.sqrt(3) * (measure @ y) / measure.sum())
            np.testing.assert_allclose(orbital_weights(n)[1], expected, atol=2e-14)

    def test_theta_zero(self):
        for n in (1, 2, 3):
            states, _ = hamiltonian(n, 1.0)
            trial_bits = sum(9 << (4*j) for j in range(n))
            psi = np.array([int(bits == trial_bits) for bits in states], dtype=float)
            rho = np.diag(np.tile([1,0],n))[None, :, :]
            np.testing.assert_allclose(angular_ed(states, psi, n), [4, 0], atol=1e-13)
            np.testing.assert_allclose(angular_qmc(rho)[0], [4, 0], atol=1e-13)

    def test_wick_against_explicit_fock_transition(self):
        # A random transition between two Slater trial pairs generally has
        # a non-Hermitian up-spin density. Expand both determinants in Fock space.
        n = 3
        rng = np.random.default_rng(7301)
        def unitary():
            return np.linalg.qr(rng.normal(size=(2*n,2*n)) + 1j*rng.normal(size=(2*n,2*n)))[0]
        left, right = unitary(), unitary()
        lu, ru = left[:,:n], right[:,:n]
        valley = np.tile([1,-1],n)
        ld, rd = valley[:,None]*left[:,n:], valley[:,None]*right[:,n:]
        rho = ru @ np.linalg.solve(lu.conj().T @ ru, lu.conj().T)
        choices = np.array(list(combinations(range(2*n), n)))
        w = np.repeat(orbital_weights(n), 2, axis=1) * valley
        weight_up = np.linalg.det(lu[choices]).conj() * np.linalg.det(ru[choices])
        weight_down = np.linalg.det(ld[choices]).conj() * np.linalg.det(rd[choices])
        moments = w[:,choices].sum(axis=-1)
        diagonal = ((moments[:,:,None] - moments[:,None,:])/n)**2
        transition = np.outer(weight_up,weight_down)
        expected = (np.einsum("lij,ij->l",diagonal,transition) / transition.sum()).real
        np.testing.assert_allclose(angular_qmc(rho[None])[0], expected, atol=2e-12)

    def test_ed_on_nonuniform_state(self):
        # At n=2, the state with all four flavors on the same orbital has
        # zero Gamma multipoles. Opposite polarizations on the two orbitals
        # yield zero uniform signal and a nonzero dipole.
        mixed_bits = (6 << 4) | 9
        self.assertEqual(bin(mixed_bits).count("1"), 4)
        result = angular_ed([15, mixed_bits], np.array([1.,1j]), 2)
        # Dipole eigenvalue is 2*(−1/sqrt(3)) − 2*(1/sqrt(3)), divided by n.
        np.testing.assert_allclose(result, [0, 2/3], atol=1e-13)

    def test_correlated_ratio_jackknife(self):
        base = np.array([1.,3.,4.,2.])
        result = summarize_angular(np.stack([base, base/4],axis=-1)[None,:,:])
        self.assertEqual(result["correlation_ratio_status"], "ok")
        self.assertAlmostEqual(result["correlation_ratio"], .75)
        self.assertAlmostEqual(result["correlation_ratio_se"], 0.)
        samples = np.array([[[2.,1.],[-2.,1.]]])
        self.assertIsNone(summarize_angular(samples)["correlation_ratio"])
        samples[0,:,0] = [0.,2.]
        result = summarize_angular(samples)
        self.assertEqual(result["correlation_ratio_status"], "zero_leave_one_chain_s0")
        self.assertIsNone(result["correlation_ratio_se"])


if __name__ == "__main__":
    unittest.main()
