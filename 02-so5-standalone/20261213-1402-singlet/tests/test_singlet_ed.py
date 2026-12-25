"""Numerical identities for the independent finite-depth singlet reference."""
import unittest

import numpy as np
from scipy.linalg import expm
from scipy.sparse.linalg import expm_multiply

from validation import ed, fock, singlet_ed


class SingletReference(unittest.TestCase):
    def test_geometry(self):
        for args in ((4, 32), (2, 30), (3, 35), (3, 32, 0.), (2, 32, np.nan)):
            with self.assertRaises(ValueError):
                singlet_ed.reference(*args)
        for n, r in ((2, 1), (3, 2)):
            result = singlet_ed.reference(n, 192)
            for name in ("continuous", "discrete"):
                row = result[name]
                self.assertEqual(row["one"].shape, (33, r))
                self.assertEqual(row["two"].shape, (17, r, r))
                self.assertEqual(row["connected"].shape, (17, r, r))
                self.assertTrue(np.isfinite(row["energy"]))
                self.assertGreaterEqual(np.linalg.eigvalsh(row["connected"]).min(), -1e-12)
                np.testing.assert_allclose(row["one"][::-1], row["one"], atol=1e-12, rtol=0)
                direct = row["two"] - row["one"][16:, :, None]*row["one"][16::-1, None, :]
                np.testing.assert_allclose(row["connected"], direct, atol=1e-12, rtol=0)

    def test_continuous_full_cross_matrix(self):
        # An independent sparse exponential from the *two* physical endpoints.
        n, length, dt = 3, 36, .04
        h, ops = fock.contact(n, (n, n), 1.)
        state = expm_multiply(-dt*h, fock.trial(n), start=0, stop=length, num=length+1)
        ref = singlet_ed.reference(n, length, dt)["continuous"]
        m = length//2
        den = state[0] @ state[-1]
        self.assertAlmostEqual(ref["energy"], state[m] @ (h @ state[m])/den, places=11)
        one = [[state[length-t] @ (op @ state[t])/den for op in ops]
               for t in range(m-16, m+17)]
        np.testing.assert_allclose(ref["one"], one, atol=2e-12, rtol=0)
        for j in range(17):
            a, b = m-j, m+j
            left = np.stack([state[length-b] @ op for op in ops])
            right = np.stack([op @ state[a] for op in ops], axis=1)
            two = left @ expm_multiply((-dt*(b-a))*h, right)/den
            np.testing.assert_allclose(ref["two"][j], two, atol=2e-12, rtol=0)

    def test_discrete_density_and_explicit_propagation(self):
        # Independent dense expm of the full Fock-space density squares,
        # using neither the three spectral projectors nor a transfer eigensystem.
        n, dt, length = 2, .04, 40
        h, (op,) = fock.contact(n, (n, n), 1.)
        terms, residual = ed.half_steps(n, (n, n), h.toarray())
        self.assertLess(residual, 1e-12)
        for term, args in zip(terms, fock.generators(n, 1.)):
            factor, square = singlet_ed._half_step(n, *args, dt)
            np.testing.assert_allclose(square, term, atol=1e-13, rtol=0)
            np.testing.assert_allclose(factor, expm(-dt*term/2), atol=1e-13, rtol=0)
        mat = ed.symmetric_step(terms, dt)
        t = fock.trial(n)
        powers = [np.linalg.matrix_power(mat, i) for i in range(length+1)]
        den = t @ powers[-1] @ t
        m = length//2
        actual = singlet_ed.reference(n, length, dt)
        ref = actual["discrete"]
        self.assertAlmostEqual(ref["energy"], (t @ powers[m] @ h @ powers[m] @ t / den).real, 11)
        for j in range(17):
            a, b = m-j, m+j
            one = t @ powers[length-a] @ op @ powers[a] @ t / den
            two = t @ powers[length-b] @ op @ powers[2*j] @ op @ powers[a] @ t / den
            self.assertAlmostEqual(one, ref["one"][16-j, 0], 11)
            self.assertAlmostEqual(two, ref["two"][j, 0, 0], 11)
        # O0 happens to commute with the continuous Hamiltonian at N=2.
        self.assertLess(abs(h @ op - op @ h).max(), 1e-13)
        self.assertLess(np.ptp(actual["continuous"]["connected"]), 1e-12)

    def test_second_order_at_fixed_physical_times(self):
        # Double the slice count and double each separation index.
        a = singlet_ed.reference(3, 32, .04)
        b = singlet_ed.reference(3, 64, .02)
        x = a["continuous"]["connected"][:9]
        np.testing.assert_allclose(x, b["continuous"]["connected"][::2],
                                   atol=1e-12, rtol=0)
        coarse = abs(a["discrete"]["connected"][:9]-x).max()
        fine = abs(b["discrete"]["connected"][::2]-x).max()
        self.assertTrue(3.9 < coarse/fine < 4.1)
