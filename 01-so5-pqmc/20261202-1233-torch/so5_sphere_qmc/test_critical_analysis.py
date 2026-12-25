"""Unit tests for Richardson dt->0 extrapolation, R_iso crossing finder, and scaling drift fits."""

import unittest
from unittest.mock import patch

import numpy as np

from .__main__ import linear_limit
from .critical_analysis import (
    estimate_crossings,
    fit_scaling_drift,
    richardson_extrapolate_dt,
)


class CriticalAnalysisTests(unittest.TestCase):
    def test_richardson_extrapolate_dt(self):
        def make_res(dt):
            return {
                "n": 6,
                "g": 0.9,
                "theta": 5.0,
                "dt": dt,
                "energy": 10.0 + 4.0 * dt,
                "energy_se": 0.01,
                "m2": 2.5 - 2.0 * dt,
                "m2_se": 0.005,
                "multipoles": {
                    "s0_iso": 2.5 - 2.0 * dt,
                    "s0_iso_se": 0.005,
                    "r_iso": 0.8 + 0.5 * dt,
                    "r_iso_se": 0.002,
                },
                "correlators": {
                    "n_anchors": 1,
                    "min_buffer": 0,
                    "A_phi": 1.2 + 0.4 * dt,
                    "A_phi_se": 0.004,
                    "self_calibrated": {
                        "alpha_qmc": 0.25 + 0.1 * dt,
                        "alpha_qmc_se": 0.002,
                        "dimensions": {
                            "phi_perp": {"Delta": 0.52 + 0.6 * dt, "Delta_se": 0.008},
                        },
                    },
                    "channels": {
                        "current_J": {
                            "gap": 8.0 - 3.0 * dt, "gap_se": 0.04,
                            "fit_window_taus": [0.2, 0.3, 0.4],
                            "fit_weights": [1.0 / 3, 1.0 / 3, 1.0 / 3],
                        },
                        "phi_perp": {
                            "gap": 2.1 + 1.0 * dt, "gap_se": 0.02,
                            "fit_window_taus": [0.2, 0.3, 0.4],
                            "fit_weights": [1.0 / 3, 1.0 / 3, 1.0 / 3],
                        },
                    },
                },
            }

        ext = richardson_extrapolate_dt(make_res(0.05), make_res(0.025))
        self.assertAlmostEqual(ext["observables"]["energy"]["value"], 10.0, places=12)
        self.assertAlmostEqual(ext["observables"]["energy"]["se"], np.hypot(2 * 0.01, 0.01), places=12)
        self.assertAlmostEqual(ext["observables"]["r_iso"]["value"], 0.8, places=12)
        self.assertAlmostEqual(ext["observables"]["A_phi"]["value"], 1.2, places=12)
        self.assertAlmostEqual(ext["observables"]["alpha_qmc"]["value"], 0.25, places=12)
        self.assertAlmostEqual(ext["gaps"]["phi_perp"]["value"], 2.1, places=12)
        self.assertAlmostEqual(ext["dimensions"]["phi_perp"]["value"], 0.52, places=12)

    def test_estimate_crossings(self):
        gs = np.array([0.90, 0.95, 1.00, 1.05, 1.10])
        # Crossing at g_c = 1.02, R_c = 0.72
        g_true = 1.02
        r_true = 0.72
        scan = {
            16: [{"g": float(g), "r_iso": float(r_true + 1.2 * (g - g_true) + 0.5 * (g - g_true) ** 2), "r_iso_se": 0.001} for g in gs],
            24: [{"g": float(g), "r_iso": float(r_true + 1.8 * (g - g_true) + 0.5 * (g - g_true) ** 2), "r_iso_se": 0.001} for g in gs],
        }
        crossings = estimate_crossings(scan, deg=2, n_boot=400, seed=123)
        self.assertEqual(len(crossings), 1)
        c = crossings[0]
        self.assertEqual(c["status"], "ok")
        self.assertAlmostEqual(c["g_c"], g_true, places=10)
        self.assertAlmostEqual(c["r_c"], r_true, places=10)
        self.assertGreater(c["g_c_se"], 0.0)
        self.assertLess(c["g_c_se"], 0.01)

    def test_bootstrap_tracks_the_selected_crossing(self):
        gs = np.array([0.0, 0.25, 0.5, 0.75, 1.0])

        def curve(roots):
            return (gs - roots[0]) * (gs - roots[1])

        def bootstrap(point, draws):
            y = curve(point)
            scan = {
                n: [dict(g=g, r_iso=v, r_iso_se=0.1) for g, v in zip(gs, vs)]
                for n, vs in [(2, y), (4, np.zeros_like(gs))]
            }
            noise = []
            for roots in draws:
                noise.extend([curve(roots) - y, np.zeros_like(gs)])
            with patch.object(np.random, "default_rng") as factory:
                factory.return_value.normal.side_effect = noise
                return estimate_crossings(scan, deg=2, n_boot=len(draws))[0]

        moved = bootstrap((0.4, 0.9), [(0.7, 0.9), (0.4, 0.9)])
        self.assertAlmostEqual(moved["g_c"], 0.4)
        self.assertEqual(moved["boot_valid_fraction"], 1.0)
        self.assertEqual(moved["boot_branch_switch_fraction"], 0.0)
        self.assertAlmostEqual(moved["g_c_se"], 0.3 / np.sqrt(2.0))

        entered = bootstrap((0.1, 1.01), [(-0.01, 0.9)])
        self.assertAlmostEqual(entered["g_c"], 0.1)
        self.assertEqual(entered["boot_valid_fraction"], 0.0)
        self.assertEqual(entered["boot_branch_switch_fraction"], 1.0)
        self.assertIsNone(entered["g_c_se"])

    def test_large_constant_extrapolations(self):
        value = 1.7e308
        runs = [dict(n=1, g=0.0, theta=2.0, dt=t, energy=value, energy_se=1.0)
                for t in (1.0, 2.0)]
        rows = [dict(qmc=r, ed={"energy": value}) for r in runs]
        with np.errstate(over="raise", invalid="raise"):
            dt_fit = linear_limit(rows, "energy")
            drift = fit_scaling_drift([1, 2], [value, value], [1.0, 1.0])
            richardson = richardson_extrapolate_dt(*runs)["observables"]["energy"]
        self.assertEqual(dt_fit["finest_two_intercept"], value)
        self.assertEqual(richardson["value"], value)
        self.assertEqual(dt_fit["intercept"], value)
        self.assertEqual(dt_fit["slope"], 0.0)
        for fit in drift["models"].values():
            self.assertEqual(fit["extrapolated"], value)
            self.assertEqual(fit["slope"], 0.0)
            self.assertEqual(fit["chi2"], 0.0)

    def test_large_nonconstant_fit(self):
        # The weighted projection of these observations overflows in their
        # original units even though both coefficients fit into a float.
        rows = [
            dict(qmc=dict(dt=t, energy=y, energy_se=1e307), ed={"energy": 1e308})
            for t, y in [(1.0, 1.2e308), (2.0, 1.4e308), (3.0, 1.6e308)]
        ]
        with np.errstate(over="raise", invalid="raise"):
            fit = linear_limit(rows, "energy")
        self.assertAlmostEqual(fit["intercept"] / 1e308, 1.0)
        self.assertAlmostEqual(fit["slope"] / 2e307, 1.0)
        self.assertAlmostEqual(fit["finest_two_intercept"] / 1e308, 1.0)
        self.assertLess(fit["chi2"], 1e-24)

    def test_fit_scaling_drift(self):
        ns = np.array([6, 8, 12, 16, 24, 32], dtype=float)
        ys_inv_n = 0.55 + 1.2 / ns
        ses = np.full_like(ns, 0.002)
        fit = fit_scaling_drift(ns, ys_inv_n, ses)
        self.assertAlmostEqual(fit["models"]["inv_N"]["extrapolated"], 0.55, places=12)
        self.assertAlmostEqual(fit["models"]["inv_N"]["slope"], 1.2, places=12)
        self.assertLess(fit["models"]["inv_N"]["chi2"], 1e-20)

        ys_inv_sqrt = 0.55 + 0.8 / np.sqrt(ns)
        fit2 = fit_scaling_drift(ns, ys_inv_sqrt, ses)
        self.assertAlmostEqual(fit2["models"]["inv_sqrt_N"]["extrapolated"], 0.55, places=12)
        self.assertLess(fit2["models"]["inv_sqrt_N"]["chi2"], 1e-20)


if __name__ == "__main__":
    unittest.main()
