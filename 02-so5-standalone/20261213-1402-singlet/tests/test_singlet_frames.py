"""Cross-check normalized Slater numerators without stochastic sampling."""
import unittest

import numpy as np
from numpy.testing import assert_allclose

from frontend.rng import bridges as engine_rotations
from validation import singlet_frames as sf


class SingletFrameTests(unittest.TestCase):
    def test_physical_block_and_raw_determinant(self):
        j = np.diag([1., -1.]*3)
        u = np.array([np.eye(6), *engine_rotations(3, .9, "orbital_rotating")])
        assert_allclose(u, sf.bridges(3, .9), atol=5.e-16)
        for eps in sf.EPSILONS:
            left, right = sf.parameters(eps, u)
            for z in (left, right):
                b = sf.frame(z, boost=True)
                q = sf.frame(z)
                assert_allclose(b.conj().T @ j @ b, j, atol=3.e-12, rtol=0)
                assert_allclose(q[:, ::2].conj().T @ q[:, ::2], np.eye(3), atol=1.e-15)
                self.assertAlmostEqual(np.linalg.norm(sf.state(q)), 1.)
            path = sf.frame(left, boost=True).conj().T @ sf.frame(right, boost=True)
            a, c = path[::2, ::2], path[1::2, ::2]
            assert_allclose(a.conj().T @ a-c.conj().T @ c, np.eye(3), atol=1.e-11, rtol=0)
            self.assertGreaterEqual(abs(np.linalg.det(a))**2, 1.)
        with self.assertRaises(ValueError):
            sf.frame(sf.parameters(0., u)[0], boost=True)

    def test_limiting_pair_algebra(self):
        # At the boundary the middle orbital's left/right spinors are orthogonal.
        # O2^2 = P^dagger^2 P^2 + (2/3) O2 in the six-particle sector.
        l, r = sf.parameters(0., sf.bridges(3, .9))
        b = 1+l[0].conjugate()*r[0]
        g = (1+abs(l[0])**2)*(1+abs(r[0])**2)
        one = abs(b)**2/(3*g)
        two = (2/3)*one+(8/9)*b.real/g
        limit = sf.check()["normalized_numerator_limit"]
        assert_allclose([limit["one"], limit["two"]], [one, two], rtol=1.e-13)
        self.assertGreater(min(one, two), 0.)

    def test_unsuppressed_ratio_and_growth(self):
        for row in sf.check()["rows"]:
            eps = row["epsilon"]
            d = np.array(row["d"])
            self.assertTrue(np.all((.03 < d/eps**2) & (d/eps**2 < .3)))
            self.assertTrue(.92 < row["reweight"] < .93)
            assert_allclose(row["mix"], d @ [1, .125, .125])
            self.assertTrue(.27 < eps**2*row["weighted_one"] < .32)
            self.assertTrue(1. < eps**2*row["weighted_two"] < 1.2)
