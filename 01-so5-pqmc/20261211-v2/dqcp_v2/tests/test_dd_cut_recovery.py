"""Checks for selective recovery of failed binary64 projector measurements."""
import unittest
from unittest.mock import patch

import numpy as np

from dqcp_v2 import _dd_linalg, model, stabilization


class DDCutRecoveryTests(unittest.TestCase):
    def setUp(self):
        self.layers = np.tile(np.eye(4, dtype=complex), (4, 2, 1, 1))
        self.trial = np.stack([model.trial_frames(2)[0]] * 2)
        self.pairs = ((1, 1), (1, 3))

    def log_drift(self):
        # Mimic a failure of the binary64 accumulated log volume on ONE chain
        # and cut. The underlying layers and their exact DD reference are intact.
        qr = stabilization._qr_history
        def distorted(*args):
            frames, logs, condition, residual = qr(*args)
            logs[1, 1] += 1e-6
            return frames, logs, condition, residual
        return patch.object(stabilization, "_qr_history", side_effect=distorted)

    def measure(self, **options):
        return stabilization.unequal_time_greens_qr_many(
            self.layers, self.trial, self.pairs, measurement_backend="python", **options
        )

    def test_cross_cut_failure_recovers_only_affected_chain(self):
        reference = self.measure(adaptive_dd_threshold=None)
        with self.log_drift():
            with self.assertRaisesRegex(stabilization.UnresolvedNumerics, "cross-cut logdet"):
                self.measure(adaptive_dd_threshold=None)
            result = self.measure()
            cuts, cut_diagnostics = stabilization.stabilized_cut_greens(self.layers, self.trial)
        self.assertEqual(result["dd_promoted_chains"], (1,))
        self.assertLessEqual(cut_diagnostics.max_cut_logdet_spread, 1e-11)
        np.testing.assert_array_equal(cuts, reference["density"])
        for actual, expected in zip(result["pairs"], reference["pairs"]):
            for key in ("density_t1", "density_t2", "G_t2_t1", "H_t1_t2"):
                np.testing.assert_array_equal(actual[key], expected[key])

    def test_projector_residual_alone_triggers_dd(self):
        # Perturb one cut solve, leaving log-volume and condition benign.
        solve = np.linalg.solve
        first_cut = True
        def distorted(*args):
            nonlocal first_cut
            result = solve(*args)
            if first_cut:
                result[1] *= 1.00001
                first_cut = False
            return result
        with patch.object(np.linalg, "solve", side_effect=distorted):
            result = self.measure()
        self.assertEqual(result["dd_promoted_chains"], (1,))
        self.assertLessEqual(result["diagnostics"].max_qr_residual, 1e-11)
        np.testing.assert_array_equal(result["density"][0,1], self.trial[1] @ self.trial[1].T)

    def test_unresolved_dd_measurement_is_rejected(self):
        refine = _dd_linalg.refine_unequal_greens_dd_single
        # Recheck the numerical arrays themselves, even if the auxiliary
        # reported 'spread' field looks finite and small.
        for damaged, message in (("logs", "cross-cut logdet"), ("density", "projector residual"),
                                 ("zero_rank", "particle-number"),
                                 ("G_t2_t1", "equal-time Green")):
            with self.subTest(damaged=damaged):
                def corrupt(*args, **kwargs):
                    result = refine(*args, **kwargs)
                    if damaged == "zero_rank":
                        result["density"][0].fill(0.0)
                    elif damaged == "logs":
                        result[damaged][0] += 0.001
                    else:
                        result[damaged][0] *= 2.0
                    return result
                with self.log_drift(), patch.object(
                    _dd_linalg, "refine_unequal_greens_dd_single", side_effect=corrupt
                ), self.assertRaisesRegex(stabilization.UnresolvedNumerics, message):
                    self.measure()


if __name__ == "__main__":
    unittest.main()
