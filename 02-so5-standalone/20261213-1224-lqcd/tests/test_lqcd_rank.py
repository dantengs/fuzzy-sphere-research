import unittest

import numpy as np

from validation.lqcd_rank import lower


class Bound(unittest.TestCase):
    def test_congruence_and_relaxation(self):
        r = np.random.default_rng(3107)
        i, j = np.triu_indices(3)
        for t in (1, 6, 16):
            a = r.normal(size=(6*t, 6*t))
            cov = a.T@a+np.eye(6*t)
            v = r.normal(size=(t, 3))
            approx = v[:, :, None]*v[:, None, :]
            self.assertLess(lower(approx, cov), 1e-20)
            e = r.normal(size=(t, 3, 3))
            e = (e+e.swapaxes(1, 2))/2
            h = e[:, i, j].ravel()
            bound = lower(approx+e, cov)
            self.assertGreaterEqual(bound, 0.)
            self.assertLessEqual(bound, h@np.linalg.solve(cov, h)+1e-10)
            self.assertGreater(lower(-np.eye(3)[None]*np.ones((t, 1, 1)), cov), 0.)
