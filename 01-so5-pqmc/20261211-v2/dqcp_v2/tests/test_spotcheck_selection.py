"""Regression for selecting raw fields from saved diagnostic extrema."""
import unittest

import numpy as np

from dqcp_v2.so5_pqmc import _spotcheck_paths


class SpotcheckSelectionTests(unittest.TestCase):
    def setUp(self):
        self.arr = {
            "chain_ids": np.array([15, 7]),
            "worst_max_condition_scores": np.array([8., 19.]),
            "worst_max_condition_fields": np.array([[[1.]], [[2.]]]),
            "worst_max_condition_sweeps": np.array([4, 6]),
            "worst_max_cut_logdet_spread_scores": np.array([1.e-12, 2.e-12]),
            "worst_max_cut_logdet_spread_fields": np.array([[[3.]], [[4.]]]),
            "worst_max_cut_logdet_spread_sweeps": np.array([5, 11]),
        }

    def test_same_chain_different_sweeps_keeps_both_paths(self):
        (condition, a), (spread, b) = _spotcheck_paths(self.arr)
        self.assertEqual(condition, dict(criterion="max_condition", chain_id=7, score=19., sweep=6))
        self.assertEqual(spread, dict(criterion="max_cut_logdet_spread", chain_id=7, score=2.e-12, sweep=11))
        np.testing.assert_array_equal(a, [[2.]])
        np.testing.assert_array_equal(b, [[4.]])

    def test_different_chains_without_sweep_metadata(self):
        self.arr["worst_max_cut_logdet_spread_scores"][0] = 3.e-12
        del self.arr["worst_max_cut_logdet_spread_sweeps"]
        (condition, _), (spread, b) = _spotcheck_paths(self.arr)
        self.assertEqual(condition["chain_id"], 7)
        self.assertEqual(spread["chain_id"], 15)
        self.assertIsNone(spread["sweep"])
        np.testing.assert_array_equal(b, [[3.]])
