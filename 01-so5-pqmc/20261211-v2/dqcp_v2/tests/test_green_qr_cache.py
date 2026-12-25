"""Same-field and work-count regression tests for interval QR reuse."""
import os
import unittest
from unittest.mock import patch

import numpy as np

from dqcp_v2 import model, propagator, stabilization


class IntervalQRCacheTests(unittest.TestCase):
    def setUp(self):
        n = 3
        prop = propagator.QuadratureStrang2(n, 1., .04, use_numba=False)
        rng = np.random.default_rng(61526)
        fields = rng.normal(size=(7, 2, prop.n_fields))
        fields[:, 0] = 0
        self.layers = np.stack([prop.layer(x) for x in fields])
        self.trial = np.stack([model.trial_frames(n)[0]] * 2)
        # Out-of-order targets include repeated ends, an equal cut and a duplicate.
        self.pairs = ((3, 7), (1, 6), (0, 7), (0, 0), (4, 6), (1, 3), (3, 7))

    def measure(self, mode, threshold):
        with patch.dict(os.environ, {"DQCP_V2_GREEN_QR": mode}):
            return stabilization.unequal_time_greens_qr_many(
                self.layers, self.trial, self.pairs, adaptive_dd_threshold=threshold
            )

    def assert_matches(self, actual, expected):
        self.assertEqual(actual["dd_promoted_chains"], expected["dd_promoted_chains"])
        self.assertEqual(actual["diagnostics"], expected["diagnostics"])
        np.testing.assert_allclose(actual["chain_max_condition"], expected["chain_max_condition"],
                                   rtol=2e-14, atol=0)
        np.testing.assert_array_equal(actual["chain_max_cut_logdet_spread"],
                                      expected["chain_max_cut_logdet_spread"])
        for a, b in zip(actual["pairs"], expected["pairs"]):
            for name in ("density_t1", "density_t2", "G_t2_t1", "H_t1_t2"):
                np.testing.assert_allclose(a[name], b[name], rtol=2e-13, atol=2e-13)

    def test_cached_work_and_matrices(self):
        with patch.dict(os.environ, DQCP_V2_MEASUREMENT_BACKEND="python"), \
                patch.object(np.linalg, "qr", wraps=np.linalg.qr) as qr:
            reference = self.measure("reference", None)
            qr_ref = qr.call_count
            qr.reset_mock()
            cached = self.measure("cached", None)
            qr_cached = qr.call_count
        # One complementary frame QR; four full histories; no interval QR.
        self.assertEqual(qr_cached, 1 + 4 * len(self.layers))
        self.assertEqual(qr_ref - qr_cached, 2 * (4 + 5 + 7 + 2))
        self.assert_matches(cached, reference)

    def test_selective_dd_uses_same_chain_and_outputs(self):
        reference = self.measure("reference", 1.01)
        self.assertEqual(reference["dd_promoted_chains"], (1,))
        self.assert_matches(self.measure("cached", 1.01), reference)

    def test_unknown_mode_fails(self):
        with self.assertRaisesRegex(ValueError, "DQCP_V2_GREEN_QR"):
            self.measure("invalid", None)
