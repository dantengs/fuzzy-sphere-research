import unittest

import numpy as np

from validation.lqcd_profile import profile


class Profile(unittest.TestCase):
    def test_profile_at_fixed_rate(self):
        for k in (1, 2):
            q = np.array([.75, .25])[:k]
            v = np.array([[1., 2., 3.], [2., -1., .1]])[:k]
            y = np.array([(v.T@np.diag(q**t)@v)[np.triu_indices(3)] for t in range(8)])
            ref = dict(energy=-np.log(q)/.08, overlap=v, loss=0.)
            p = profile(y, np.eye(y.size), ref, [.75, .5, 1.])
            self.assertLess(abs(p[0]["delta"]), 1.e-20)
            self.assertGreater(p[1]["delta"], .1)
            self.assertGreater(p[2]["delta"], .001)
