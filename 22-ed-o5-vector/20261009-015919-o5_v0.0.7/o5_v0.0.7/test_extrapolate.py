"""Self-contained standard-library tests; never reads scientific result files."""
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

SPEC = importlib.util.spec_from_file_location("o5_extrapolate", Path(__file__).with_name("extrapolate.py"))
ex = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(ex)


def summary(n):
    return {
        "status": "complete", "N": n,
        "selected": {"id": f"n{n}-synthetic", "U1": .16 + .2/n, "h1": -.08 - .1/n,
                     "objective": {"Q_protected": .03, "alpha_protected": 2.0,
                                   "dimensions": {name: .5 + j/2 + .4/n for j, name in enumerate(ex.DIMENSIONS)}}},
        "search": {"reason": "local_tolerance", "converged_local": True, "boundary": False},
    }


class ExtrapolationTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="extrapolate_test_", dir=Path(__file__).parent)
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        for n in ex.SIZES:
            self.put(n, summary(n))

    def put(self, n, obj):
        path = self.root / f"n{n}" / "fit_summary.json"
        path.parent.mkdir(exist_ok=True)
        path.write_text(json.dumps(obj), encoding="utf-8")

    def test_exact_inverse_N_all_observables_and_windows(self):
        r = ex.analyze(self.root)
        self.assertEqual(r["status"], "complete")
        expected = {"U1": .16, "h1": -.08, **{name: .5+j/2 for j, name in enumerate(ex.DIMENSIONS)}}
        for name, value in expected.items():
            for fit in r["fits"][name].values():
                self.assertAlmostEqual(fit["intercept"], value, places=11)
                self.assertLess(fit["max_abs_residual"], 1e-12)
            self.assertLess(r["sensitivity"][name]["primary_leave_one_out"]["intercept_range"]["width"], 1e-11)
        self.assertEqual(len(r["raw_data"]), 6)
        self.assertEqual(r["inputs"][0]["summary"], summary(5))
        self.assertEqual(len(r["inputs"][0]["sha256"]), 64)
        self.assertFalse(r["confidence_intervals_reported"])
        self.assertFalse(r["optimized_limits_certified"])

    def test_exact_quadratic_and_minimum_support(self):
        ns = list(ex.SIZES)
        r = ex.polynomial_fit(ns, [1.3 - .7/n + 2.2/n**2 for n in ns], 2)
        for actual, expect in zip(r["coefficients_in_powers_of_inverse_N"], [1.3, -.7, 2.2]):
            self.assertAlmostEqual(actual, expect, places=10)
        with self.assertRaises(ValueError):
            ex.polynomial_fit([7, 8, 9, 10], [1, 2, 3, 4], 2)
        result = ex.analyze(self.root)
        fit = result["fits"]["phi"]["quadratic_n6_10"]
        self.assertEqual(fit["leave_one_out"]["status"], "insufficient_sizes_after_omission")

    def test_missing_size_no_partial_extrapolation(self):
        (self.root / "n7" / "fit_summary.json").unlink()
        r = ex.write_result(self.root)
        self.assertEqual(r["status"], "incomplete")
        self.assertNotIn("fits", r)
        self.assertEqual(r["issues"], [{"N": 7, "reason": "missing_fit_summary"}])
        self.assertTrue((self.root / "extrapolation.json").is_file())

    def test_failed_size_not_replaced_by_selected_candidate(self):
        s = summary(8)
        s["status"] = "failed"
        self.put(8, s)
        r = ex.analyze(self.root)
        self.assertEqual(r["status"], "incomplete")
        self.assertNotIn("fits", r)
        self.assertNotIn(8, r["usable_sizes"])

    def test_boundaries_and_budget_are_diagnostics(self):
        s = summary(10)
        s["status"] = "bounded_search_complete"
        s["search"] = {"reason": "point_budget", "converged_local": False, "boundary": True}
        self.put(10, s)
        r = ex.analyze(self.root)
        self.assertEqual(r["status"], "candidate_diagnostic_only")
        self.assertEqual(r["candidate_qualifications"][0]["N"], 10)
        self.assertEqual(len(r["candidate_qualifications"][0]["reasons"]), 3)
        self.assertFalse(r["optimized_limits_certified"])
        self.assertIn("fits", r)
        self.assertFalse(r["sensitivity"]["phi"]["pointwise_numerical_or_coupling_uncertainty_propagated"])

    def test_budget_cannot_be_hidden_by_converged_flag(self):
        s = summary(9)
        s["search"]["reason"] = "point_budget"
        self.put(9, s)
        self.assertEqual(ex.analyze(self.root)["status"], "candidate_diagnostic_only")

    def test_bad_inputs_fail_closed(self):
        cases = []
        for value in [None, True, "0.1", float("nan"), float("inf")]:
            s = summary(5)
            s["selected"]["U1"] = value
            cases.append(s)
        s = summary(5); s["selected"]["objective"]["dimensions"].pop("phi"); cases.append(s)
        s = summary(5); s["search"].pop("boundary"); cases.append(s)
        s = summary(5); s["N"] = 6; cases.append(s)
        s = summary(5); s["selected"]["objective"]["alpha_protected"] = 0; cases.append(s)
        for s in cases:
            with self.subTest(summary=s):
                self.put(5, s)
                r = ex.analyze(self.root)
                self.assertEqual(r["status"], "incomplete")
                self.assertNotIn("fits", r)

    def test_curved_data_produces_real_window_and_loo_drift(self):
        for n in ex.SIZES:
            s = summary(n)
            s["selected"]["objective"]["dimensions"]["phi"] += 3/n**2
            self.put(n, s)
        r = ex.analyze(self.root)
        sens = r["sensitivity"]["phi"]
        self.assertGreater(sens["max_abs_linear_window_drift"], 1e-3)
        self.assertGreater(sens["primary_leave_one_out"]["intercept_range"]["width"], 1e-3)
        self.assertAlmostEqual(r["fits"]["phi"]["quadratic_n5_10"]["intercept"], .5, places=11)

    def test_cli_and_atomic_output(self):
        cli = Path(ex.__file__)
        proc = subprocess.run([sys.executable, str(cli), str(self.root)], capture_output=True, text=True)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(json.loads((self.root / "extrapolation.json").read_text(encoding="utf-8"))["status"], "complete")
        self.assertFalse((self.root / "extrapolation.json.tmp").exists())
        (self.root / "n10" / "fit_summary.json").unlink()
        proc = subprocess.run([sys.executable, str(cli), str(self.root)], capture_output=True, text=True)
        self.assertEqual(proc.returncode, 2, proc.stderr)
        self.assertNotIn("fits", json.loads((self.root / "extrapolation.json").read_text(encoding="utf-8")))


if __name__ == "__main__":
    unittest.main()
