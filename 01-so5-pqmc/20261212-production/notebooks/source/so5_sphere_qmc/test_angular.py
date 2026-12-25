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

    def test_tiny_ratio_and_overflowing_sweep_sum(self):
        for s0 in (1e-100, 1e308):
            with self.subTest(s0=s0), np.errstate(over="raise", invalid="raise"):
                samples = np.tile([s0, 0.5 * s0], (2, 3, 1))
                result = summarize_angular(samples)
                self.assertEqual(result["s0"], s0)
                self.assertEqual(result["correlation_ratio_status"], "ok")
                self.assertEqual(result["correlation_ratio"], 0.5)
                self.assertEqual(result["correlation_ratio_se"], 0.0)

    def test_nonfinite_jackknife_ratio(self):
        cases = (
            ("pooled ratio", 1e-200, [1e200, 1e200]),
            ("leave-one-out ratio", 1e-200, [1e200, -1e200]),
            ("standard error", 1e-100, [4.5e208, 4.5e208, -4.5e208, -4.5e208]),
        )
        for case, s0, s1 in cases:
            with self.subTest(case=case):
                samples = np.column_stack((np.full(len(s1), s0), s1))[None, :, :]
                result = summarize_angular(samples)
                self.assertIsNone(result["correlation_ratio"])
                self.assertIsNone(result["correlation_ratio_se"])
                self.assertNotEqual(result["correlation_ratio_status"], "ok")

    def test_near_cancelling_weighted_chain_sums(self):
        from .angular import summarize_multipoles

        b = 2**53
        s0 = np.array([[b, -b], [b + 2, -b]], dtype=float)
        angular = np.stack((s0, np.zeros_like(s0)), axis=-1)
        multipoles = np.zeros((2, 2, 6))
        multipoles[:, :, 0] = s0
        # The two positive samples sum to 2*b + 2, halfway between floats.
        for weights in (None, np.ones(s0.shape)):
            with self.subTest(weighted=weights is not None):
                self.assertEqual(summarize_angular(angular, weights=weights)["s0"], 0.5)
                result = summarize_multipoles(multipoles, weights=weights)
                self.assertEqual(result["s0_para"], 0.5)
                self.assertAlmostEqual(result["s0_iso"], 0.1)
                self.assertEqual(result["so5_anisotropy"], 0.5)

    def test_scale_independent_jackknife_and_signed_sums(self):
        from .afqmc import _measurement_summary
        for scale in (1e-200, 1e200):
            with self.subTest(scale=scale), np.errstate(over="raise", invalid="raise"):
                samples = np.array([[[1.0, 0.0], [1.0, 2 * scale]]])
                angular = summarize_angular(samples)
                self.assertAlmostEqual(angular["s1_se"] / scale, 1.0)
                self.assertAlmostEqual(angular["correlation_ratio_se"] / scale, 1.0)
                self.assertAlmostEqual(_measurement_summary(samples)["m2_se"] / scale, 1.0)

        data = np.array([[1.0, 2**60], [1.0, 1.0], [1.0, -2**60]])
        self.assertEqual(summarize_angular(data[None, :, :])["s1"], 1 / 3)
        self.assertEqual(_measurement_summary(data[None, :, :])["m2"], 1 / 3)
        # The small signed term must also survive a within-chain sweep reduction.
        self.assertEqual(summarize_angular(np.tile(data[:, None, :], (1, 2, 1)))["s1"], 1 / 3)

    def test_within_chain_centering(self):
        from ._xfloat import batch_chain_moments, xf_to_float
        st = batch_chain_moments([1, 1], [2**53, 2**53 + 2])
        self.assertAlmostEqual(xf_to_float(st["sE2"]), np.sqrt(2))
        # Two positive observations displace the mean, so subtracting it from
        # the negative observation would overflow before applying its weight.
        with np.errstate(over="raise", invalid="raise"):
            st = batch_chain_moments([1e-200] * 3, [1.7e308, 1.7e308, -1.7e308])
            expected = 1.7e108 * np.sqrt(8 / 3)
            self.assertAlmostEqual(xf_to_float(st["sE2"]) / expected, 1.0)

    def test_first_moment_rounding_across_batches_and_chains(self):
        from ._xfloat import batch_chain_moments, chain_resid_norms, combine_chain_moments
        from ._xfloat import xf_from_float, xf_to_float
        from .afqmc import _measurement_summary

        b = 2**53
        y = [b, b + 2, b + 2, b + 2]
        direct = batch_chain_moments([1] * 4, y)
        halves = combine_chain_moments(batch_chain_moments([1, 1], y[:2]),
                                       batch_chain_moments([1, 1], y[2:]))
        for moments in (direct, halves):
            self.assertAlmostEqual(xf_to_float(moments["sE2"]), np.sqrt(3))
            for offset in (-2, 0, 2, 4):
                pool = b + offset
                expected = np.sqrt(sum((v - pool)**2 for v in y))
                total, within = chain_resid_norms(moments, xf_from_float(pool))
                self.assertAlmostEqual(xf_to_float(total), expected)
                self.assertAlmostEqual(xf_to_float(within), np.sqrt(3))

        # W and WY round in different directions. At the exact common
        # observable the two remainders must cancel in WY - 3*W.
        weighted = batch_chain_moments([b, b + 2], [3, 3])
        singletons = combine_chain_moments(batch_chain_moments([b], [3]),
                                           batch_chain_moments([b + 2], [3]))
        for moments in (weighted, singletons):
            total, within = chain_resid_norms(moments, xf_from_float(3))
            self.assertEqual(xf_to_float(total), 0)
            self.assertEqual(xf_to_float(within), 0)

        merged = batch_chain_moments([], [])
        for v in [2**60, 1, -2**60] * 3:
            merged = combine_chain_moments(merged, batch_chain_moments([1], [v]))
        self.assertEqual(xf_to_float(merged["WY"]), 3.0)

        samples = np.array([[[b, 0], [-b, 0]], [[b + 2, 0], [-b, 0]]], dtype=float)
        self.assertEqual(_measurement_summary(samples)["energy"], 0.5)

    def test_extended_weight_exponents(self):
        samples = np.ones((1, 2, 2))
        for exponents in ([1.9, 1.9], np.array([2**64 - 1, 1], dtype=np.uint64)):
            for chain_means in (True, False):
                with self.subTest(exponents=exponents, chain_means=chain_means):
                    with self.assertRaises(ValueError):
                        summarize_angular(
                            samples[0] if chain_means else samples, already_chain_means=chain_means,
                            chain_weights_xf=([0.5, 0.5], exponents),
                        )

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
