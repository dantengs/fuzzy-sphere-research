"""Independent checks of the analytic Gaussian mixture normalization."""
from itertools import combinations
import unittest

import numpy as np
from scipy.linalg import expm
from scipy.special import roots_hermitenorm

from validation import fock, singlet_ed
from validation import singlet_norm as norm


def two_particle(a):
    """Explicit 2 by 2 minors in the four-orbital single-spin space."""
    pairs = list(combinations(range(4), 2))
    return np.array([[a[i, k]*a[j, l]-a[j, k]*a[i, l] for k, l in pairs]
                     for i, j in pairs])


class SingletNorm(unittest.TestCase):
    def test_gaussian_quadrature_and_mixture(self):
        # Evaluate the actual Slater propagators at real Gaussian nodes. No
        # centered densities or analytic many-body Gaussian factors are used.
        x, weights = roots_hermitenorm(14)
        product = np.eye(36)
        for c, k, a in fock.generators(2, 1.):
            step = np.zeros((36, 36), complex)
            for y, w in zip(x, weights):
                b = two_particle(expm(y*np.sqrt(-.04*k+0j)*a))
                step += w*np.kron(b, b.conj())/np.sqrt(2*np.pi)
            np.testing.assert_allclose(step, norm._factor(2, c, k, a), atol=3e-14, rtol=0)
            product = product @ step
        transfer = product @ product.conj().T
        # At N=2 the two local rotation axes on the second orbital flip the
        # signs of the X and Y components. U2 retains +Z on both orbitals.
        angle = .9/np.sqrt(2)
        first = np.kron(fock.Z, fock.Y)
        second = (-np.kron(fock.Z, fock.X)+np.kron(fock.I, fock.Z))/np.sqrt(2)
        branches = [np.eye(4)] + [np.eye(4)*np.cos(angle)+1j*np.sin(angle)*axis
                                  for axis in (first, second)]
        np.testing.assert_allclose(branches, norm.bridges(2, .9), rtol=0, atol=1e-14)
        # Filled up sites (0,2) have lexicographic pair index 1.
        t = np.eye(36)[1*6+1]
        for length in (7, 32, 192):
            m = length//2
            left = t @ np.linalg.matrix_power(transfer, length-m)
            right = np.linalg.matrix_power(transfer, m) @ t
            z = []
            for u in branches:
                op = two_particle(u)
                z.append(left @ np.kron(op, op.conj()) @ right)
            np.testing.assert_allclose(norm._ratios(2, length), z/np.array(z[0]),
                                       atol=1e-12, rtol=0)
            for alpha in (0., .25, 1.):
                expected = z[0]/(z[0]+alpha*(z[1]+z[2])/2)
                self.assertAlmostEqual(norm.expected_weight(2, length, alpha), expected, 12)

    def test_physical_unbridged_transfer(self):
        # On the conjugate leg only, taking the occupied complement reverses
        # the lexicographic order. Particle-hole parity times the valley J is
        # constant at fixed N. This equivalence is for the layer WITHOUT U.
        n, d = 3, 20
        step = norm._step(n)
        transformed = step.reshape((d,)*4)[:, ::-1, :, ::-1].reshape(step.shape)
        q, v = singlet_ed._transfers(n, .04)[2]["discrete"]
        physical = (v*q) @ v.conj().T
        np.testing.assert_allclose(transformed/transformed[0, 0], physical/physical[0, 0],
                                   atol=2e-12, rtol=0)
        self.assertEqual(norm.expected_weight(n, 192, 0.), 1.)
        self.assertTrue(.8 <= norm.expected_weight(n, 192, .25) <= 1.)

    def test_reject_invalid_inputs(self):
        for args in ((4, 32, .25), (2, 1, .25), (2, 32, np.nan), (3, 32, -.25)):
            with self.assertRaises(ValueError):
                norm.expected_weight(*args)
