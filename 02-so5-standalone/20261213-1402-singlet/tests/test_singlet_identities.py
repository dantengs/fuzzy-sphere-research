"""Finite-sector identities at g=1. No Monte Carlo data or spectral input."""
import unittest

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

from validation import fock, singlet_ed


def integer_contact(n):
    """Clear pair-product denominators in the (N,N) spin sector."""
    # For k=0 the denominators divide binomial(2N-2,t) for each pair sum t.
    # At N=3 the k=2 pair contributes a further denominator 3.
    scale = {2: 2, 3: 6}[n]
    h, ops = fock.contact(n, (n, n), 1.)
    out = []
    for matrix in (h, *ops):
        scaled = matrix * scale
        rounded = np.rint(scaled.data)
        assert_allclose(scaled.data, rounded, atol=1e-12, rtol=0)
        scaled.data = rounded.astype(np.int64)
        out.append(scaled)
    return out


class SmallSingletIdentities(unittest.TestCase):
    def test_exact_commutators(self):
        h, o = integer_contact(2)
        self.assertEqual((h @ o - o @ h).count_nonzero(), 0)
        h, o0, o2 = integer_contact(3)
        c0, c2 = h @ o0 - o0 @ h, h @ o2 - o2 @ h
        self.assertGreater(c0.count_nonzero(), 0)
        self.assertGreater(c2.count_nonzero(), 0)
        self.assertEqual((5*c0 + 2*c2).count_nonzero(), 0)

    def test_n2_trial_decomposition(self):
        # Certify the three components by integer polynomial projections.
        # This proves support for this trial vector only, without diagonalization.
        h, o = integer_contact(2)
        trial = fock.trial(2)
        t = trial.astype(np.int64)
        assert_array_equal(t, trial)
        total = np.zeros_like(t)
        for e, charge, tenths in ((1, 5, 3), (3, 3, 5), (6, 0, 2)):
            x, den = t, 1
            for other in (1, 3, 6):
                if e != other:
                    x = h @ x - 2*other*x
                    den *= 2*(e-other)
            # x/den is the component. 120 clears all three denominators.
            self.assertEqual(120 % den, 0)
            total += (120//den)*x
            assert_array_equal(h @ x, 2*e*x)
            assert_array_equal(o @ x, 2*charge*x)
            self.assertEqual(10*(x @ x), tenths*den**2)
        assert_array_equal(total, 120*t)

    def test_n2_finite_projection(self):
        for slices in (32, 192, 384):
            theta = .04*slices
            weights = np.array([3., 5*np.exp(-2*theta), 2*np.exp(-5*theta)])
            p, q, r = weights / weights.sum()
            ref = singlet_ed.reference(2, slices, .04)["continuous"]
            assert_allclose(ref["energy"], p+3*q+6*r, atol=1e-12, rtol=0)
            assert_allclose(ref["one"], 5*p+3*q, atol=1e-12, rtol=0)
            assert_allclose(ref["two"], 25*p+9*q, atol=1e-12, rtol=0)
            # Pairwise squared differences avoid cancellation near zero.
            variance = 4*p*q + 25*p*r + 9*q*r
            assert_allclose(ref["connected"], variance, atol=1e-12*np.sqrt(variance),
                            rtol=0)

    def test_conservation_applies_to_continuous_evolution(self):
        # Only the conserved quadratic form is required to be constant in j.
        # The ordered finite-step product at dt=.04 breaks this identity.
        for n, direction in ((2, [1]), (3, [5, 2])):
            ref = singlet_ed.reference(n, 192, .04)
            v = np.array(direction)
            exact = v @ ref["continuous"]["connected"] @ v
            split = v @ ref["discrete"]["connected"] @ v
            assert_allclose(exact, exact[0], atol=1e-12, rtol=0)
            self.assertGreater(np.ptp(split), 1e-12)
