import unittest

import numpy as np

from validation import lqcd_audit as audit, lqcd_synthetic as synthetic


class Validation(unittest.TestCase):
    def test_synthetic_streams_and_invalid_intervals(self):
        for role, n in enumerate([128, 256]):
            x, w = synthetic._sample("weak", 1, role)
            self.assertEqual(x.shape, (n, 17, 3, 3))
            np.testing.assert_array_equal(x, x.swapaxes(2, 3))
            np.testing.assert_array_equal(w, synthetic._sample("weak", 1, role)[1])
            self.assertFalse(np.array_equal(w, synthetic._sample("ordinary", 1, role)[1]))
        summary = synthetic._summary([dict(covered=True, center_error=.1), dict(covered=None)])
        self.assertEqual(summary["failed_intervals"], 1)
        self.assertEqual(summary["coverage"], .5)
        self.assertNotIn("bias", summary)

    def test_reconstructed_residual_detects_misreporting(self):
        v = np.array([[2., -.5, 1.]])
        mu = np.array([v.T@v*np.exp(-i*.08*3.) for i in range(4)])
        fit = dict(overlap=v*np.exp(-.12), energy=[3.], loss=0.,
                   attempts=[dict(status=1, loss=0.)])
        inv = np.eye(18)
        self.assertLess(audit.residual(fit, mu, inv, 1, 3, 1), 1.e-25)
        fit["energy"] = [2.5]
        with self.assertRaises(AssertionError):
            audit.residual(fit, mu, inv, 1, 3, 1)
