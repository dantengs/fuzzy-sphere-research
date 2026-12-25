"""Unit tests for Richardson dt->0 extrapolation, R_iso crossing finder, and scaling drift fits."""

import unittest

import numpy as np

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
                        "phi_perp": {"gap": 2.1 + 1.0 * dt, "gap_se": 0.02},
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
