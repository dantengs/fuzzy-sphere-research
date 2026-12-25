"""Deterministic independent Fock checks of the optional FSS observables."""
from itertools import combinations
import unittest
from unittest.mock import patch

import numpy as np

from .angular import (fss_observables_qmc, fss_observables_ed, fss_samples,
                      orbital_weights_lmax, spherical_harmonic_bands,
                      summarize_fss, multipole_qmc)
from .correlators import CorrelatorEstimator


def slater_transition(n, transition):
    rng = np.random.default_rng(4700+n)
    left = np.linalg.qr(rng.normal(size=(2*n, 2*n))+1j*rng.normal(size=(2*n, 2*n)))[0]
    right = np.linalg.qr(left + .035*(rng.normal(size=left.shape)+1j*rng.normal(size=left.shape)))[0] if transition else left
    z = np.tile([1., -1.], n)
    full = []
    for orbitals in (left, right):
        mat = np.zeros((4*n, 2*n), dtype=complex)
        up = [4*(i//2)+i%2 for i in range(2*n)]
        dn = [i+2 for i in up]
        mat[up, :n] = orbitals[:, :n]
        mat[dn, n:] = z[:, None]*orbitals[:, n:]
        full.append(mat)
    configs = [tuple(sorted(tuple(4*(i//2)+i%2 for i in u)+tuple(4*(i//2)+2+i%2 for i in d)))
               for u in combinations(range(2*n), n) for d in combinations(range(2*n), n)]
    states = [sum(1 << i for i in cfg) for cfg in configs]
    bra, ket = [np.array([np.linalg.det(mat[list(cfg)]) for cfg in configs]) for mat in full]
    rho = right[:, :n] @ np.linalg.solve(left[:, :n].conj().T @ right[:, :n], left[:, :n].conj().T)
    return states, configs, bra, ket, rho


def independent_image(configs, state, matrix):
    """Fermion signs from positions in sorted occupied lists, not bit parity."""
    image = {}
    for occupied, amplitude in zip(configs, state):
        for iq, q in enumerate(occupied):
            rem = list(occupied)
            rem.pop(iq)
            for p in np.flatnonzero(matrix[:, q]):
                if p in rem:
                    continue
                ip = sum(x < p for x in rem)
                target = tuple(rem[:ip]+[int(p)]+rem[ip:])
                image[target] = image.get(target, 0j) + (-1)**(iq+ip)*matrix[p, q]*amplitude
    return image


class FSSObservableTests(unittest.TestCase):
    def test_singlet_ground_state_current_sign(self):
        from scipy.sparse.linalg import eigsh
        from .ed import hamiltonian
        from cluster.fss_g_cal_analysis import observables
        for n,g in ((4,.95),(5,.90)):
            with self.subTest(n=n,g=g):
                states,h=hamiltonian(n,g)
                _,vectors=eigsh(h,k=1,which="SA",tol=1e-12,
                                v0=np.random.default_rng(770+n).normal(size=len(states)))
                ed=fss_observables_ed(states,vectors[:,0],n,n-1)
                self.assertLess(ed["C_J"][2],0)
                self.assertEqual(ed["Delta_J_tilde_status"],"ok")
                self.assertGreater(ed["Delta_J_tilde"],1.5)
                self.assertLess(ed["Delta_J_tilde"],2.6)
                means={**ed,**{k:np.asarray(ed[k]) for k in ("s_para","s_perp","s_curr")}}
                self.assertAlmostEqual(observables(means,n)["DeltaJ"],ed["Delta_J_tilde"],delta=1e-12)

    def test_current_nonnegative_sign_rejected(self):
        from .angular import fss_realspace
        for spectra in ([0.,0.],[0.,-1.]):
            result=fss_realspace([1.,0.],spectra)
            self.assertIsNone(result["Delta_J_tilde"])
            self.assertEqual(result["Delta_J_tilde_status"],"non_negative_C_J")

    def test_all_harmonic_norms_and_legacy(self):
        for n in (2, 3, 4, 8, 16):
            weights = orbital_weights_lmax(n, n-1)
            product = 1.
            for ell in range(n):
                if ell:
                    product *= (n-ell)/(n+ell)
                self.assertAlmostEqual(np.mean(weights[ell]**2), product, delta=2e-15)
                for _, vec in spherical_harmonic_bands(n, n-1)[ell]:
                    self.assertAlmostEqual(np.sum(vec**2)/n, product, delta=2e-14)
        for n in (1, 2):
            self.assertEqual(orbital_weights_lmax(n, 2).shape, (3, n))
            np.testing.assert_array_equal(orbital_weights_lmax(n, 2)[n:], 0.)
        np.testing.assert_array_equal(orbital_weights_lmax(1, 0), [[1.]])
        for invalid in (True, 1.0, -1, 4):
            with self.assertRaises(ValueError):
                orbital_weights_lmax(4, invalid)

    def test_full_lmax_relative_norms(self):
        for n in (32, 48, 64):
            form = 1.
            weights = orbital_weights_lmax(n, n-1)
            for ell, bands in spherical_harmonic_bands(n, n-1).items():
                if ell:
                    form *= (n-ell)/(n+ell)
                self.assertLess(abs(np.mean(weights[ell]**2)/form-1), 1e-12)
                for _, vec in bands:
                    self.assertLess(abs(np.dot(vec, vec)/(n*form)-1), 1e-12)

    def test_full_lmax_without_extended_precision(self):
        from .angular import _spherical_harmonic_bands_cached
        _spherical_harmonic_bands_cached.cache_clear()
        # Model Windows NumPy, where longdouble has only float64 precision.
        with patch('numpy.longdouble', np.float64):
            n = 64
            form = 1.
            for ell, bands in spherical_harmonic_bands(n, n-1).items():
                if ell:
                    form *= (n-ell)/(n+ell)
                for _, vec in bands:
                    self.assertLess(abs(np.dot(vec, vec)/(n*form)-1), 1e-12)

    def test_wick_vs_independent_fock_n2_to_n4(self):
        sz, sx = np.diag([1., -1.]), np.array([[0., 1.], [1., 0.]])
        flavors = (np.kron(sz, sz), np.kron(sx, sz), np.kron(sx, np.eye(2)))
        for n in (2, 3, 4):
            for transition in (False, True):
                states, configs, bra, ket, rho = slater_transition(n, transition)
                overlap = np.vdot(bra, ket)
                actual = fss_observables_qmc(rho[None], lmax=n-1)
                if transition:
                    self.assertGreater(np.linalg.norm(rho-rho.conj().T), .01)
                for key, flavor in zip(('s_para', 's_perp', 's_curr'), flavors):
                    for ell, bands in spherical_harmonic_bands(n, n-1).items():
                        value = 0j
                        for m, vec in bands:
                            y = np.diag(vec, -m)
                            for orb in ((y,) if m == 0 else (y, y.T)):
                                op = np.kron(orb, flavor)
                                lb = independent_image(configs, bra, op)
                                rk = independent_image(configs, ket, op)
                                value += sum(np.conj(v)*rk.get(k, 0j) for k, v in lb.items())
                        expected = (value/overlap).real/(n*n*(2*ell+1))
                        self.assertAlmostEqual(actual[key][0, ell], expected, delta=1e-12)
                charge = np.array([sum(1 if i%4 in (0, 3) else -1 for i in cfg) for cfg in configs])/n
                for name, power in (('m2', 2), ('m5_pow4', 4)):
                    expected = (np.vdot(bra, charge**power*ket)/overlap).real
                    self.assertAlmostEqual(actual[name][0], expected, delta=1e-12)
                if not transition:
                    ed = fss_observables_ed(states, ket, n, n-1)
                    for key in ('s_para', 's_perp', 's_curr', 'm2', 'm5_pow4'):
                        np.testing.assert_allclose(actual[key][0], ed[key], rtol=0, atol=1e-12)

    def test_legacy_and_current_tau_zero(self):
        for n in (2, 3, 4):
            *_, rho = slater_transition(n, True)
            ru = rho[None]
            z = np.tile([1., -1.], n)
            rd = np.eye(2*n)-z[:, None]*ru.conj().swapaxes(-1, -2)*z
            block = lambda a: a.reshape(1, n, 2, n, 2).transpose(0, 1, 3, 2, 4)
            for avg in (False, True):
                obs = fss_observables_qmc(ru, lmax=2, avg_spatial=avg)
                np.testing.assert_allclose(np.column_stack((obs['s_para'], obs['s_perp'])),
                                           multipole_qmc(ru, avg_spatial=avg), rtol=0, atol=1e-12)
                est = CorrelatorEstimator(n, 1., avg_spatial=avg)
                current = est._spin_flip_1body(block(np.eye(2*n)-ru), block(np.eye(2*n)-rd),
                                              block(ru), block(rd), 1, use_tau_z=False)
                np.testing.assert_allclose(n*n*obs['s_curr'][:, 1], current, rtol=0, atol=1e-12)

    def test_summary_preserves_weighted_chains(self):
        rng = np.random.default_rng(90)
        samples = rng.uniform(.1, 1., (4, 5, 10))
        weights = rng.uniform(.1, 1., (4, 5))
        summary = summarize_fss(samples, lmax=2, weights=weights)
        chain = summary['fss_chain_means']
        again = summarize_fss(None, lmax=2, already_chain_means=True,
                              chain_weights_xf=chain['weight_xf'], chain_weights_lo=chain['weight_lo'],
                              wy_xf=chain['wy_xf'], wy_lo=chain['wy_lo'])
        expected = np.sum(samples*weights[:, :, None], axis=(0, 1))/weights.sum()
        self.assertAlmostEqual(summary['m2'], expected[0], delta=1e-15)
        self.assertAlmostEqual(summary['m5_pow4'], expected[-1], delta=1e-15)
        self.assertEqual(summary['m2'], again['m2'])
        self.assertEqual(summary['m5_pow4'], again['m5_pow4'])
        self.assertAlmostEqual(summary['u4_single'], 1-expected[-1]/(3*expected[0]**2), delta=1e-15)

    def test_lossless_chain_export_beyond_two_float_terms(self):
        samples = np.zeros((3, 3, 7))
        samples[:, 0, :] = np.array([2.**400, 2.**200, 1.])[:, None]
        samples[0, 1, :] = -2.**400
        samples[0, 2, :] = -2.**200
        summary = summarize_fss(samples, lmax=1)
        self.assertEqual(summary['m2'], 1/9)
        chain = summary['fss_chain_means']
        exact = chain['wy_dyadic']
        terms = np.array(exact['integers'], dtype=object)
        pooled = sum(int(row[0]) for row in terms)
        self.assertEqual(float(pooled)*2.**exact['exponent'], 1.)
        restored = summarize_fss(None, lmax=1, exact_dyadic=chain['exact_dyadic'])
        self.assertEqual(restored['m2'], 1/9)


if __name__ == '__main__':
    unittest.main()
