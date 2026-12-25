"""Large oblique projectors can defeat a binary64 check of a DD result."""
import unittest
from unittest.mock import patch

import numpy as np

from dqcp_v2 import _dd_linalg, stabilization


class DDProjectorResidualTests(unittest.TestCase):
    def setUp(self):
        # D = u v^T with v^T u = a - (a - 1) = 1 exactly in the stored
        # numbers. The products in D^2 are of order a^2 and cancel.
        a = self.a = 1_000_000.1
        self.density = np.array([[[1, 0], [0, 0]],
                                 [[a, 1j*a], [1j*(a-1), 1-a]]], dtype=complex)

    def check_cuts(self, tolerance=1e-11):
        return stabilization._validate_dd_cuts(
            self.density, np.zeros(2), 1, tolerance, 0
        )

    def test_recheck_only_large_cut_without_changing_measurement(self):
        before = self.density.copy()
        with patch.object(_dd_linalg, "dd_matmul", wraps=_dd_linalg.dd_matmul) as mul:
            residual, spread = self.check_cuts()
            self.assertEqual(mul.call_count, 1)
        self.assertEqual(residual, 0.0)
        self.assertEqual(spread, 0.0)
        np.testing.assert_array_equal(self.density, before)

    def test_true_one_ulp_defect_still_fails(self):
        a = self.a
        delta = np.spacing(a)
        self.density[1, 0, 0] += delta
        # For D' = D + delta E_00 the exact defect is
        # delta (D E_00 + E_00 D - E_00 + delta E_00).
        defect = delta * np.array([[2*a-1+delta, 1j*a], [1j*(a-1), 0]])
        expected = np.linalg.norm(defect) / np.linalg.norm(self.density[1])
        self.assertGreater(expected, 1e-11)
        with self.assertRaisesRegex(stabilization.UnresolvedNumerics, "DD projector residual"):
            self.check_cuts()
        residual, _ = self.check_cuts(tolerance=1.01 * expected)
        np.testing.assert_allclose(residual, expected, rtol=1e-14, atol=0)


if __name__ == "__main__":
    unittest.main()
