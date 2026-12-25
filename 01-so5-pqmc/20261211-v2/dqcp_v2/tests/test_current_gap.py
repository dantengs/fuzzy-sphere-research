import json
import unittest
import numpy as np

from dqcp_v2 import analysis, so5_pqmc
from dqcp_v2.run_targeted_validation import format_control_differences


class CurrentGapTests(unittest.TestCase):
    def setUp(self):
        self.times = 0.08 * np.arange(16)
        self.weights = np.linspace(0.4, 1.5, 32)
        self.amplitudes = np.linspace(0.85, 1.15, len(self.weights))
        self.window = (0.16, 0.88)

    def fit(self, values, window=None):
        numerator = (self.weights * self.amplitudes)[:, None] * values[None, :]
        total = numerator.sum(axis=0)
        loo = (total - numerator) / (self.weights.sum() - self.weights)[:, None]
        return analysis.current_gap_plateau(self.times, total / self.weights.sum(), loo, window or self.window)

    def test_pure_exponential_including_following_lags(self):
        record = self.fit(np.exp(-3.0 * self.times))
        self.assertEqual(record["status"], "CONDITIONAL_PASS")
        self.assertAlmostEqual(record["value"], 3.0)
        self.assertIn("following_minus_full", record["comparisons"])
        self.assertLess(record["subwindows"]["early"]["window"][1], record["subwindows"]["late"]["window"][0])

    def test_excited_state_and_late_signal_drift_are_rejected(self):
        record = self.fit(np.exp(-3.0 * self.times) + np.exp(-7.0 * self.times))
        self.assertIn("late_minus_early", record["failed_checks"])
        self.assertGreater(record["value"], 3.0)
        late_drift = np.exp(-3.0 * self.times + np.maximum(0.0, self.times - self.window[1]))
        record = self.fit(late_drift)
        self.assertEqual(record["failed_checks"], ["following_minus_full"])

    def test_short_window_remains_diagnostic(self):
        record = self.fit(np.exp(-3.0 * self.times), (0.16, 0.48))
        self.assertAlmostEqual(record["value"], 3.0)
        self.assertIn("fewer_than_six_in_window", record["failed_checks"])
        self.assertNotEqual(record["status"], "CONDITIONAL_PASS")
        truncated = self.fit(np.exp(-3.0 * self.times), (0.16, 1.5))
        self.assertIn("window_outside_measured_grid", truncated["failed_checks"])
        edge = self.fit(np.exp(-3.0 * self.times), (0.16, 1.12))
        self.assertAlmostEqual(edge["value"], 3.0)
        self.assertIn("fewer_than_three_following_lags", edge["failed_checks"])
        self.assertNotEqual(edge["status"], "CONDITIONAL_PASS")

    def test_degenerate_chain_errors_are_reportable(self):
        y = np.exp(-3.0 * self.times)
        report = analysis.current_gap_plateau(self.times, y, np.tile(y, (4, 1)), self.window)
        self.assertIn("full_snr", report["failed_checks"])
        json.dumps(report, allow_nan=False)

    def test_archived_summary_cannot_certify_current_or_ratio(self):
        summary = {
            "primary_singlet": {"status": "CONDITIONAL", "E_S": 4.0, "se": 0.1,
                                "DeltaS_J": 2.5, "DeltaS_J_se": 0.1},
            "multiplet_fits": {"current_J": {"status": "CONDITIONAL", "value": 3.2329, "se": 0.0191}},
            "singlet_window_plateau": {"status": "CONDITIONAL_PASS"}, "reweight_ess_fraction": 1.0,
            "drift": {"energy": {"z": 0.0}}, "autocorrelation": {"energy": {"status": "CONDITIONAL"}},
            "high_precision": {"status": "EMPIRICALLY_VERIFIED_HIGH_PREC"},
            "equal_time": {"energy": {"value": 1.0, "se": 0.01}, "m2": {"value": 0.5, "se": 0.001}},
            "descendant_gls": {"status": "UNRESOLVED"},
        }
        gates = so5_pqmc.evaluate_point_gates(summary, dt_control_summary=summary, ed_reference={"E_J": 3.1207})
        self.assertFalse(gates["flags"]["current_window_plateau"])
        self.assertFalse(gates["flags"]["dt_control"])
        self.assertFalse(gates["flags"]["current_normalized_singlet"])
        j_comparison = gates["ed_comparison"]["E_J"]
        self.assertTrue(j_comparison["within_precision_budget"])
        self.assertFalse(j_comparison["statistically_consistent"])
        self.assertNotEqual(j_comparison["status"], "PASS")
        self.assertIn("UNRESOLVED", format_control_differences(gates["controls"]["dt_control"]))

        current = summary["multiplet_fits"]["current_J"]
        current.update(status="CONDITIONAL_PASS", window=[0.4, 1.0], value=3.12, se=0.01)
        current["plateau"] = {"status": "CONDITIONAL_PASS", "value": 3.12, "se": 0.01}
        confirmed = so5_pqmc.evaluate_point_gates(summary, dt_control_summary=summary, ed_reference={"E_J": 3.1207})
        self.assertTrue(confirmed["flags"]["current_window_plateau"])
        self.assertEqual(confirmed["controls"]["dt_control"]["E_J"]["status"], "CONDITIONAL_PASS")
        self.assertTrue(confirmed["flags"]["ed_benchmark"])


if __name__ == "__main__":
    unittest.main()
