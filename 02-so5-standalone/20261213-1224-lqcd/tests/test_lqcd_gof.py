import unittest

import numpy as np

from validation.lqcd_gof import shifts, tail


class Null(unittest.TestCase):
    def test_ratio_recenter(self):
        rng = np.random.default_rng(781)
        c = rng.normal(size=(9, 16, 6))
        w = rng.uniform(.01, 1., 9)
        null = rng.normal(size=(16, 6))
        draws = rng.integers(9, size=(5, 9))
        counts = np.array([np.bincount(d, minlength=9) for d in draws])
        moved = c+w[:, None, None]*(null-c.sum(0)/w.sum())
        explicit = np.array([moved[d].sum(0)/w[d].sum() for d in draws])
        np.testing.assert_allclose(shifts(c, w, counts)+null, explicit, atol=2.e-14)

    def test_failed_bounds(self):
        a = tail(2., [1., None, 2., 3.])
        self.assertEqual(a, dict(missing=1, exceed=2, lower=.6, upper=.8))
