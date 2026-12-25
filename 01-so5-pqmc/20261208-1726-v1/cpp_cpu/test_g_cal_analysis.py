"""Synthetic calibration tests; never read campaign or ED result files."""
import copy
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cluster import g_cal_analysis as analysis


def fixture(g, n=5, theta=14.0):
    primary = {"phi_perp": .6, "phi_para": .6, "tensor_T": 1.4, "current_J": 2., "singlet_S": 2.5,
               "stress_Tmn_gevp": 3 + g - 1, "stress_Tmn": 3 + g - .95,
               "dphi": 1.6 + g - 1, "ddphi": 2.6 + 2 * (g - 1),
               "dT": 2.4 + g - 1, "dJ": 3 + g - 1,
               "t3": 2.2, "dt3": 3.2 + g - 1, "t4": 3., "dt4": 4 + g - 1,
               "t5": 4., "t6": 5., "hook_21": 3., "hook_31": 4.}
    ts = np.linspace(.1, .9, 9).tolist()
    channels, dimensions = {}, {}
    for name, value in primary.items():
        channels[name] = {"gap": value, "gap_se": .01, "taus": ts,
                          "eff_taus": ts, "eff_gap": [value] * len(ts), "eff_gap_se": [.01] * len(ts),
                          "fit_window_taus": ts, "fit_weights": [1.] * len(ts),
                          "window_min_exterior_buffer_tau": 6.}
        dimensions[name] = {"Delta": value, "Delta_se": .01}
    return {"n": n, "g": g, "theta": theta, "dt": .02,
            "multipoles": {"so5_rel_anisotropy": .001, "so5_rel_anisotropy_se": .01,
                           "r_iso": .5 + (n - 6) * (g - 1), "r_iso_se": .01},
            "correlators": {"channels": channels, "self_calibrated": {
                "alpha_qmc": 1., "alpha_qmc_se": .005, "dimensions": dimensions}}}


class CalibrationAnalysisTests(unittest.TestCase):
    def test_quantitative_projection_gates(self):
        run = fixture(1.)
        self.assertTrue(analysis.theta_gate(run, ["ddphi"])["eligible"])
        run["correlators"]["channels"]["ddphi"]["window_min_exterior_buffer_tau"] = 4.9
        self.assertFalse(analysis.theta_gate(run, ["ddphi"])["eligible"])
        run = fixture(1.)
        run["correlators"]["self_calibrated"]["dimensions"]["phi_para"]["Delta"] += .06
        self.assertFalse(analysis.theta_gate(run, ["ddphi"])["eligible"])
        run = fixture(1.)
        run["correlators"]["channels"]["ddphi"]["eff_gap"] = list(np.linspace(1, 2, 9))
        self.assertFalse(analysis.theta_gate(run, ["ddphi"])["eligible"])

    def test_missing_tail_fails_closed(self):
        run = fixture(1.)
        del run["correlators"]["channels"]["ddphi"]["eff_gap_se"]
        self.assertFalse(analysis.theta_gate(run, ["ddphi"])["eligible"])

    def test_broad_errors_cannot_certify_symmetry_or_tail(self):
        run = fixture(1.)
        run["correlators"]["self_calibrated"]["dimensions"]["phi_para"]["Delta_se"] = 2.
        self.assertFalse(analysis.theta_gate(run, ["ddphi"])["eligible"])

    def test_missing_covariance_tost_and_high_precision_equivalence(self):
        # Without covariance, split=0.01 with se_para=0.02, se_perp=0.01 gives
        # conservative upper bound se=0.03 -> TOST upper 0.07 > 0.05 (fails closed).
        run = fixture(1.)
        dims = run["correlators"]["self_calibrated"]["dimensions"]
        dims["phi_para"]["Delta"] += .01
        dims["phi_para"]["Delta_se"] = .02
        gate = analysis.theta_gate(run, ["ddphi"])["checks"]["so5"]
        self.assertFalse(gate["passed"])
        self.assertGreater(gate["tost_upper"], .05)
        # With measured covariance resolving a tiny 0.002 finite-dt splitting at
        # high precision (z=10), TOST upper 0.0024 <= 0.05 passes rather than
        # penalizing high statistics.
        run = fixture(1.)
        sc = run["correlators"]["self_calibrated"]
        sc["dimensions"]["phi_para"]["Delta"] += .002
        sc["dimensions"]["phi_para"]["Delta_se"] = .001
        sc["dimensions"]["phi_perp"]["Delta_se"] = .001
        sc["dimension_covariance"] = {
            "channels": ["phi_para", "phi_perp"],
            "matrix": [[1e-6, 0.98e-6], [0.98e-6, 1e-6]],
        }
        gate = analysis.theta_gate(run, ["ddphi"])["checks"]["so5"]
        self.assertTrue(gate["passed"])
        self.assertGreater(gate["z"], 3.0)
        run = fixture(1.)
        run["correlators"]["channels"]["ddphi"]["eff_gap_se"] = [10.] * 9
        self.assertFalse(analysis.theta_gate(run, ["ddphi"])["eligible"])

    def test_measured_lag_not_fit_endpoint_controls_coverage(self):
        run = fixture(1.)
        run["correlators"]["channels"]["ddphi"]["fit_window_taus"] = [.1, .2, .3, .4, .5, .6, .7]
        gate = analysis.theta_gate(run, ["ddphi"])
        self.assertAlmostEqual(gate["checks"]["ddphi"]["geometry"]["tau_max_over_alpha"], .9)

    def test_tail_uses_measured_late_intervals_beyond_short_fit_window(self):
        ch = fixture(1.)["correlators"]["channels"]["ddphi"]
        ch["fit_window_taus"] = [.5, .6]
        tail = analysis.tail_slope(ch, 1.)
        self.assertTrue(tail["passed"])
        self.assertEqual(tail["n_points"], 5)
        self.assertEqual(tail["tau_range"], [.5, .9])
        # Contiguous valid late intervals past fit_window are all included;
        # a single noise-floor failure strictly past max(window) keeps the clean
        # contiguous prefix, whereas any missing interval inside fit_window fails closed.
        ch["eff_gap"][-1] = None
        tail = analysis.tail_slope(ch, 1.)
        self.assertTrue(tail["passed"])
        self.assertEqual(tail["n_points"], 4)
        ch["eff_gap"][5] = None
        tail = analysis.tail_slope(ch, 1.)
        self.assertFalse(tail["passed"])
        self.assertIn(tail["status"], ("insufficient_tail_points", "missing_fit_window_interval"))

    def test_tail_fixed_weight_covariance_propagation(self):
        ch = fixture(1.)["correlators"]["channels"]["ddphi"]
        ch["fit_window_taus"] = [.5, .6]
        ch["eff_gap"] = [2.6 + .01 * x for x in ch["eff_taus"]]
        cov = np.eye(9) * .00005 + np.ones((9, 9)) * .00005
        ch["eff_gap_covariance"] = {"indices": list(range(9)), "matrix": cov.tolist()}
        tail = analysis.tail_slope(ch, 1.)
        coefficient = np.asarray(tail["fixed_slope_coefficients"])
        chosen = np.ix_(tail["indices"], tail["indices"])
        self.assertAlmostEqual(tail["slope_se"], np.sqrt(coefficient @ cov[chosen] @ coefficient))
        self.assertEqual(tail["covariance"], "measured_effective_mass_covariance")
        self.assertTrue(tail["passed"])
        # Without covariance, large conservative uncertainty fails closed.
        del ch["eff_gap_covariance"]
        ch["eff_gap_se"] = [.25] * 9
        tail = analysis.tail_slope(ch, 1.)
        self.assertFalse(tail["passed"])
        self.assertEqual(tail["covariance"], "unavailable")

    def test_dual_theta_uses_gap_not_fixed_current_dimension(self):
        run, peer = fixture(1.), fixture(1., theta=10.)
        peer["correlators"]["channels"]["current_J"]["gap"] = 2.2
        gate = analysis.theta_gate(run, ["ddphi"], peers=[run, peer])
        self.assertIn("dual_theta", gate["failed"])

    def test_known_roots_and_cost_minimum_and_bootstrap(self):
        frozen = analysis.analyze_calibration([fixture(.8), fixture(1.), fixture(1.2)], n_boot=100)
        for criterion in ("B", "A1", "A2"):
            out = frozen["tuning"]["sizes"]["5"][criterion]
            self.assertAlmostEqual(out["g_star"], 1.)
            self.assertGreater(out["g_star_se"], 0.)
            self.assertIn("t6", out["at_g_star"])
            if criterion in ("B", "A1"):
                self.assertEqual(out["wls_linear"]["status"], "ok")
                self.assertAlmostEqual(out["wls_linear"]["g_star"], 1.)
                self.assertGreater(out["wls_linear"]["g_star_se"], 0.)
                self.assertIn("t6", out["at_g_star_wls"])
        self.assertAlmostEqual(frozen["tuning"]["sizes"]["5"]["B_legacy"]["g_star"], .95)
        json.dumps(frozen, allow_nan=False)

    def test_stress_gevp_required_for_B(self):
        runs = [fixture(.8), fixture(1.2)]
        for run in runs:
            del run["correlators"]["self_calibrated"]["dimensions"]["stress_Tmn_gevp"]
        out = analysis.analyze_calibration(runs, n_boot=0)["tuning"]["sizes"]["5"]
        self.assertIsNone(out["B"]["g_star"])
        self.assertAlmostEqual(out["B_legacy"]["g_star"], .95)

    def test_ineligible_middle_point_does_not_create_interpolation_bridge(self):
        runs = [fixture(.8), fixture(1.), fixture(1.2)]
        runs[1]["correlators"]["self_calibrated"]["dimensions"]["phi_para"]["Delta"] += .9
        out = analysis.analyze_calibration(runs, n_boot=0)["tuning"]["sizes"]["5"]
        self.assertIsNone(out["B"]["g_star"])
        self.assertIsNone(out["A2"]["g_star"])

    def test_multiple_roots_are_not_silently_chosen(self):
        roots, flat = analysis._roots(np.array([0., 1., 2.]), np.array([-1., 1., -1.]))
        self.assertEqual(roots, [.5, 1.5])
        self.assertFalse(flat)
        self.assertTrue(analysis._roots([0., 1.], [0., 0.])[1])

    def test_cross_size_ratio_crossing(self):
        runs = [fixture(g, n=n) for n in (5, 7) for g in (.8, 1., 1.2)]
        crossings = analysis.analyze_calibration(runs, n_boot=50)["tuning"]["C"]["crossings"]
        self.assertEqual(len(crossings), 1)
        self.assertAlmostEqual(crossings[0]["g_c"], 1.)
        self.assertGreater(crossings[0]["g_c_se"], 0.)

    def test_cross_size_uses_shared_interval_with_unequal_g_grids(self):
        runs = [fixture(g, n=5) for g in (.8, 1., 1.2)]
        runs += [fixture(g, n=7) for g in (.85, 1.05, 1.25)]
        crossings = analysis.analyze_calibration(runs, n_boot=20)["tuning"]["C"]["crossings"]
        self.assertEqual(len(crossings), 1)
        self.assertAlmostEqual(crossings[0]["g_c"], 1.)
        self.assertGreater(crossings[0]["g_c_se"], 0.)

    def test_covariance_validation_and_correlated_bootstrap(self):
        runs = [fixture(.8), fixture(1.2)]
        for run in runs:
            sc = run["correlators"]["self_calibrated"]
            labels = list(sc["dimensions"])
            cov = np.eye(len(labels)) * .0001
            i, j = labels.index("ddphi"), labels.index("phi_perp")
            cov[i, j] = cov[j, i] = .00009
            sc["dimension_covariance"] = {"channels": labels, "matrix": cov.tolist()}
        out = analysis.analyze_calibration(runs, n_boot=50)["tuning"]["sizes"]["5"]["A1"]
        self.assertIn("measured_dimension_covariance_used", out["flags"])
        self.assertAlmostEqual(out["residual_se_bounds"][0][0], np.sqrt(.00002))

    def test_both_tcc_layouts_blind_and_immutable(self):
        frozen = analysis.analyze_calibration([fixture(.8), fixture(1.2)], n_boot=0)
        refs = [{"sizes": {"5": {"g_star": 1., "channels_gstar": {"phi": {"gap": .6, "Delta": .6}}}}},
                {"5": {"g": 1., "channels": {"t6": {"gap": 5., "Delta": 5.}}}}]
        before = copy.deepcopy(frozen)
        compared = analysis.blind_compare(frozen, refs)
        self.assertEqual(frozen, before)
        self.assertEqual(len(compared["comparisons"]), 6)
        self.assertAlmostEqual(compared["comparisons"][0]["channels"]["phi_perp"]["Delta"]["difference"], 0.)
        self.assertEqual(compared["comparisons"][0]["at_reference_g"]["status"], "within_frozen_support")
        self.assertIn("stress_Tmn_gevp", compared["comparisons"][0]["channels"])
        frozen["tuning"]["sizes"]["5"]["B"]["g_star"] = .7
        with patch.object(Path, "read_text", side_effect=AssertionError("ED opened too early")):
            with self.assertRaises(ValueError):
                analysis.load_blind_comparison(frozen, ["do-not-open.json"])

    def test_richardson_is_checked_against_raw_not_trusted(self):
        coarse, fine = fixture(1.), fixture(1.)
        coarse["dt"] = .04
        expected = {"n": 5, "g": 1., "theta": 14., "dt_coarse": .04, "dt_fine": .02,
                    "observables": {}, "gaps": {}, "dimensions": {"phi_perp": {"value": .6, "se": .02, "status": "ok"}}}
        with patch("so5_sphere_qmc.critical_analysis.richardson_extrapolate_dt", return_value=expected):
            self.assertEqual(analysis.validate_richardson(expected, coarse, fine), expected)
            bad = copy.deepcopy(expected)
            bad["dimensions"]["phi_perp"]["value"] = 99.
            with self.assertRaises(ValueError):
                analysis.validate_richardson(bad, coarse, fine)

    def test_real_richardson_energy_coefficients_and_se(self):
        from so5_sphere_qmc.critical_analysis import richardson_extrapolate_dt
        coarse, fine = fixture(1.), fixture(1.)
        coarse.update(dt=.04, energy=-2., energy_se=.02)
        fine.update(dt=.02, energy=-1., energy_se=.01)
        rich = richardson_extrapolate_dt(coarse, fine)
        analysis.validate_richardson(rich, coarse, fine)
        self.assertAlmostEqual(rich["observables"]["energy"]["value"], 0.)
        self.assertAlmostEqual(rich["observables"]["energy"]["se"], np.sqrt(.02 ** 2 + (2 * .01) ** 2))
        rich["observables"]["energy"]["se"] = .001
        with self.assertRaises(ValueError):
            analysis.validate_richardson(rich, coarse, fine)


if __name__ == "__main__":
    unittest.main()
