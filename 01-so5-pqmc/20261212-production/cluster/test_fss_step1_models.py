"""Synthetic-only tests; no simulation/reference files are opened."""
from __future__ import annotations
import json
import unittest

import numpy as np

from cluster.fss_step1_models import (OBSERVABLES, MODELS, _public, fit_model,
                             analyze_models, local_sensitivities, loso_predictions)


def synthetic(correction=0.0, flat=False, sizes=(12, 16, 24, 32, 48), noise=0.0):
    rng = np.random.default_rng(421)
    points = []
    for n in sizes:
        for g in np.linspace(0.8, 1.2, 7):
            x = (g-1.02)*(n/24)**0.7
            y = 0.6 if flat else 0.6+0.9*x-0.3*x*x+0.7*x**3+correction*24/n
            p = {"n": n, "g": float(g), "S0": n**(-0.6), "errors": {}}
            for i, key in enumerate(OBSERVABLES):
                p[key] = (1+0.2*i)*y+noise*rng.normal()
                p["errors"][key] = 0.003
            p["errors"]["S0"] = 0.003*n**(-0.6)
            points.append(p)
    return points


class ModelTests(unittest.TestCase):
    def test_known_collapse(self):
        result = fit_model(synthetic(), "R_perp", profile_grid=11)
        self.assertEqual(result["status"], "accepted", result.get("reasons"))
        self.assertAlmostEqual(result["gc"], 1.02, places=4)
        self.assertAlmostEqual(result["invnu"], 1.4, places=3)
        self.assertFalse(result["coverage_claim"])
        json.dumps(_public(result), allow_nan=False)

    def test_known_correction(self):
        points = synthetic(correction=0.15)
        bad = fit_model(points, "R_perp", profile_grid=9)
        good = fit_model(points, "R_perp", MODELS[1], profile_grid=9)
        self.assertEqual(bad["status"], "rejected")
        self.assertEqual(good["status"], "accepted", good.get("reasons"))
        self.assertAlmostEqual(good["gc"], 1.02, places=3)

    def test_flat_unidentified(self):
        fit = fit_model(synthetic(flat=True), "R_perp", profile_grid=9)
        self.assertEqual(fit["status"], "unidentified")
        self.assertTrue(fit["gc_profile"]["flat"])
        self.assertIsNone(fit["gc_profile"]["support_bracket"])
        self.assertFalse(fit["coverage_claim"])

    def test_fractional_correction_exponent_is_fitted(self):
        points = synthetic()
        for p in points:
            p["R_perp"] += 0.2*(p["n"]/24)**(-0.45)
            p["errors"]["R_perp"] = 0.0003
        fit = fit_model(points, "R_perp", MODELS[2], profile_grid=11)
        self.assertEqual(fit["status"], "accepted", fit["reasons"])
        self.assertAlmostEqual(fit["Delta_phi"], 0.55, places=3)
        self.assertAlmostEqual(fit["gc"], 1.02, places=4)
        self.assertTrue(fit["Delta_phi_profile"]["identified"])

    def test_zero_correction_nuisance_failure_is_not_gc_failure(self):
        fit = fit_model(synthetic(), "R_perp", MODELS[2], profile_grid=9)
        self.assertTrue(fit["gc_profile"]["identified"])
        self.assertFalse(fit["Delta_phi_profile"]["identified"])
        self.assertFalse(fit["identifiable"])
        self.assertEqual(fit["status"], "unidentified")
        self.assertIn("not evidence that gc itself is unidentified", fit["identification_policy"])

    def test_underdetermined(self):
        fit = fit_model(synthetic(sizes=(24, 32)), "R_perp")
        self.assertEqual(fit["status"], "rejected")
        self.assertIn("underdetermined", fit["reasons"][0])

    def test_loso_no_leakage_and_rejection(self):
        clean = synthetic()
        corrupted = [dict(p, R_perp=p["R_perp"]+(0.5 if p["n"] == 48 else 0)) for p in clean]
        before = loso_predictions(clean, "R_perp", profile_grid=9)
        after = loso_predictions(corrupted, "R_perp", profile_grid=9)
        b = next(f for f in before["folds"] if f["held_out_N"] == 48)
        a = next(f for f in after["folds"] if f["held_out_N"] == 48)
        self.assertEqual(b["training_fit"], a["training_fit"])
        np.testing.assert_array_equal(b["predictions"], a["predictions"])
        self.assertEqual(a["status"], "rejected")
        self.assertLess(a["held_out_p"], 0.01)
        self.assertEqual(a["held_out_dof"], 7)
        self.assertTrue(np.isfinite(a["prediction_se"]).all())

    def test_bootstrap_training_uncertainty(self):
        # Hold-out corruption in every draw must not alter training predictions.
        points = synthetic(sizes=(12, 16, 24, 32))
        rng = np.random.default_rng(4)
        draws = [[dict(p, R_perp=p["R_perp"]+rng.normal(0, 0.003)) for p in points]
                 for _ in range(16)]
        fit = loso_predictions(points, "R_perp", bootstrap_draws=draws,
                               profile_grid=7, max_bootstrap=16)
        self.assertTrue(all(f["bootstrap_successes"] >= 13 for f in fit["folds"]))
        usable = [f for f in fit["folds"] if "prediction_se" in f]
        self.assertTrue(usable)
        self.assertTrue(all("bootstrap" in f["prediction_uncertainty"] for f in usable))
        json.dumps(fit, allow_nan=False)
        altered = [[dict(p, R_perp=p["R_perp"]+(100 if p["n"] == 32 else 0))
                    for p in draw] for draw in draws]
        repeated = loso_predictions(points, "R_perp", bootstrap_draws=altered,
                                    profile_grid=7, max_bootstrap=16)
        a = next(f for f in fit["folds"] if f["held_out_N"] == 32)
        b = next(f for f in repeated["folds"] if f["held_out_N"] == 32)
        np.testing.assert_array_equal(a["prediction_se"], b["prediction_se"])

    def test_aggregate_no_false_certificate(self):
        result = analyze_models(synthetic(sizes=(24, 32)), profile_grid=7)
        self.assertEqual(result["status"], "not_certified")
        self.assertFalse(result["all_models_and_variants_pass"])
        self.assertFalse(result["model_spread_within_budget"])
        self.assertEqual(len(result["gates"]), 12)
        json.dumps(result, allow_nan=False)

    def test_bootstrap_skips_invalid_placeholders(self):
        points = synthetic(sizes=(12, 16, 24, 32))
        points += [{"n": 24, "g": 0.79, "projection_valid": False},
                   {"n": 24, "g": 0.78, "R_perp": 0.5, "errors": {"R_perp": 0.0}}]
        draws = [[dict(p, R_perp=p["R_perp"]+(i-8)*0.0001)
                  if "R_perp" in p else dict(p) for p in points] for i in range(16)]
        result = loso_predictions(points, "R_perp", bootstrap_draws=draws,
                                  profile_grid=7, max_bootstrap=16)
        self.assertTrue(all(f["bootstrap_successes"] == 16 for f in result["folds"]))
        self.assertTrue(all("prediction_se" in f for f in result["folds"]))
        json.dumps(result, allow_nan=False)

    def test_reduced_chi2_gate_is_independent_of_pvalue_gate(self):
        points = synthetic(sizes=(12, 24, 48))
        points = [p for i, p in enumerate(points) if i % 7 in (0, 1, 5, 6)]
        rng = np.random.default_rng(12)
        for p in points:
            p["R_perp"] += rng.normal(0, 0.004)
        result = fit_model(points, "R_perp", profile_grid=7)
        self.assertGreater(result["gof_p"], 0.01)
        self.assertGreater(result["reduced_chi2"], 2)
        self.assertFalse(result["gof_pass"])
        self.assertEqual(result["status"], "rejected")
        points = synthetic()
        for p in points:
            if p["n"] == 48:
                p["R_perp"] += 0.009
        fold = loso_predictions(points, "R_perp", profile_grid=7)["folds"][-1]
        self.assertGreater(fold["held_out_p"], 0.01)
        self.assertGreater(fold["held_out_reduced_chi2"], 2)
        self.assertFalse(fold["held_out_gof_pass"])
        self.assertEqual(fold["status"], "rejected")

    def test_derivative_and_zero_lower_bound(self):
        points = synthetic()
        for p in points:
            for key in OBSERVABLES:
                p[key] = 1+2*(p["g"]-1)+0.4*(p["g"]-1)**2
        result = local_sensitivities(points, target_g=1)
        for row in result["results"]:
            self.assertEqual(row["status"], "accepted")
            self.assertAlmostEqual(row["derivative"], 2, places=8)
            self.assertGreater(row["derivative_se"], 0)
            self.assertGreater(row["delta_g_conservative"], row["delta_g"])
        flat = local_sensitivities(synthetic(flat=True), target_g=1)
        self.assertTrue(all(r["status"] == "rejected" for r in flat["results"]))
        self.assertTrue(all(r["delta_g_conservative"] is None for r in flat["results"]))
        json.dumps(flat, allow_nan=False)

    def test_derivative_bad_polynomial_rejected(self):
        points = synthetic()
        for p in points:
            p["R_perp"] = np.sin(80*p["g"])
        result = local_sensitivities(points, target_g=1)
        rows = [r for r in result["results"] if r["observable"] == "R_perp"]
        self.assertTrue(all(r["status"] == "rejected" for r in rows))


if __name__ == "__main__":
    unittest.main()
