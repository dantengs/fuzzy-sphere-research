"""Bounded synthetic statistical gates; no raw results or external references."""
import unittest
from unittest.mock import patch

import numpy as np

from cluster import fss_g_cal_analysis as f
from cluster.test_fss_g_cal import synthetic_results


def points(seed=59, noise=0., error=.002, sizes=(12,16,24,32)):
    rng=np.random.default_rng(seed)
    return [{"n":n,"g":float(g),"R_perp":.5+.2*x+.03*x*x+rng.normal(0,noise),
             "errors":{"R_perp":error}}
            for n in sizes for g in np.linspace(.7,1.3,13)
            for x in [(g-1)*n**(.65/2)]]


class Step1FitTests(unittest.TestCase):
    def test_local_windows_ignore_remote_bad_data(self):
        rows=points(sizes=(12,24))
        for p in rows:
            if p["g"]<.85 or p["g"]>1.15:p["R_perp"]+=50
        result=f.crossing_analysis(rows,"R_perp")
        self.assertEqual(result["status"],"ok")
        pair=result["pairs"][0]
        self.assertAlmostEqual(pair["gc"],1.,places=10)
        self.assertEqual(pair["existence_status"],"UNTESTED")
        self.assertIsNone(pair["existence_probability"])
        for window,quality in zip(pair["local_fit"]["windows"],pair["local_fit"]["fits"]):
            self.assertLessEqual(window[1]-window[0],.201)
            self.assertEqual(quality["dof"],2)
            self.assertTrue(quality["goodness_accepted"])

    def test_local_bad_goodness_is_rejected(self):
        rows=points(sizes=(12,24),error=1e-5)
        for p in rows:p["R_perp"]+=.03*np.sin(35*p["g"])
        result=f.crossing_analysis(rows,"R_perp")
        self.assertNotEqual(result["status"],"ok")
        self.assertTrue(any(not q["goodness_accepted"] for row in result["pairs"]
                            for window in row["local_windows"] for q in window["fits"]))

    def test_missing_slots_and_invalid_errors_are_barriers(self):
        rows=points(sizes=(12,24))
        rows=[p for p in rows if not (p["n"]==12 and p["g"]==1.)]
        result=f.crossing_analysis(rows,"R_perp")
        self.assertIn(1.,result["grid_segments"]["12"]["invalid_g"])
        self.assertNotEqual(result["status"],"ok")
        for invalid in (0.,-1.,float("nan"),None):
            rows=points(sizes=(12,24))
            for p in rows:
                if p["g"]==1.:p["errors"]["R_perp"]=invalid
            result=f.crossing_analysis(rows,"R_perp")
            self.assertNotEqual(result["status"],"ok")

    def test_existence_denominator_counts_missing_draws_and_point_nine(self):
        central=f.crossing_analysis(points(sizes=(12,24)),"R_perp")
        draws=[f.crossing_analysis(points(sizes=(12,24)),"R_perp",reference=central)]*9
        f.attach_crossing_bootstrap(central,draws,10)
        self.assertEqual(central["pairs"][0]["existence_probability"],.9)
        self.assertEqual(central["existence_status"],"GO")
        f.attach_crossing_bootstrap(central,draws[:8],10)
        self.assertEqual(central["pairs"][0]["existence_probability"],.8)
        self.assertEqual(central["existence_status"],"NO_GO")

    def test_direct_parametric_bootstrap_is_labelled(self):
        result=f.crossing_analysis(points(sizes=(12,24),error=1e-5),"R_perp",bootstrap=20)
        self.assertEqual(result["existence_status"],"GO")
        self.assertIn("Gaussian",result["bootstrap_policy"])
        self.assertEqual(result["pairs"][0]["existence_draws"]["requested"],20)

    def test_good_collapse_and_unpenalized_quality(self):
        fit=f.collapse_fit(points(noise=.001),"R_perp")
        self.assertEqual(fit["status"],"ok",fit)
        self.assertAlmostEqual(fit["gc"],1.,delta=.01)
        self.assertAlmostEqual(fit["invnu"],.65,delta=.03)
        self.assertLessEqual(fit["chi2"],fit["chi2_penalized"]+1e-9)
        self.assertGreaterEqual(fit["pvalue"],.01)
        self.assertLessEqual(fit["reduced_chi2"],2.)

    def test_bad_collapse_retains_candidate_but_rejects(self):
        rows=points(noise=.02,error=.0002)
        fit=f.collapse_fit(rows,"R_perp")
        self.assertEqual(fit["status"],"rejected_goodness",fit)
        self.assertIn("candidate_gc",fit)
        self.assertNotIn("gc",fit)
        self.assertLess(fit["pvalue"],.01)
        loose=f.collapse_fit(rows,"R_perp",min_pvalue=0.,max_reduced_chi2=np.inf)
        self.assertEqual(loose["status"],"ok")

    def test_flat_and_boundary_are_not_fits(self):
        rows=points()
        for p in rows:p["R_perp"]=.5
        self.assertEqual(f.collapse_fit(rows,"R_perp")["status"],"degenerate_flat_observable")
        for p in rows:p["R_perp"]=(p["g"]-2.)*p["n"]**.4
        self.assertNotEqual(f.collapse_fit(rows,"R_perp")["status"],"ok")

    def test_sole_family_cannot_freeze_and_missing_lambda_is_explicit(self):
        original=f.collapse_fit
        def limited(rows,key,**kwargs):
            if key not in ("R_perp","R_iso"):return {"status":"test_missing_observable"}
            return original(rows,key,**kwargs)
        with patch.object(f,"collapse_fit",side_effect=limited), patch.object(f,"rg_drift",return_value={"status":"insufficient_sizes"}):
            report=f.analyze_calibration(synthetic_results(chains=40),bootstrap=32,windows=[])
        summary=report["summary"]
        self.assertEqual(summary["consensus"]["independent_family_count"],1)
        self.assertNotEqual(summary["status"],"ok")
        self.assertFalse(report["tuning_frozen"])
        self.assertIsNotNone(summary["gc"])
        realspace=summary["consensus"]["family_evidence"]["realspace"]
        self.assertEqual(set(realspace["rejected_members"]),{"lambda_pi2","lambda_2pi3"})
        self.assertIn("realspace",summary["consensus"]["missing_families"])

    def test_two_incompatible_families_cannot_freeze(self):
        original_fit=f.collapse_fit
        original_rg=f.rg_drift
        def limited(rows,key,**kwargs):
            if key not in ("R_perp","R_iso"):return {"status":"test_missing_observable"}
            return original_fit(rows,key,**kwargs)
        def shifted_rg(rows):
            result=original_rg(rows)
            if result.get("gc") is not None:result["gc"]+=.2
            return result
        with patch.object(f,"collapse_fit",side_effect=limited), patch.object(f,"rg_drift",side_effect=shifted_rg):
            report=f.analyze_calibration(synthetic_results(),bootstrap=32,windows=[])
        summary=report["summary"]
        self.assertEqual(summary["consensus"]["independent_family_count"],2)
        self.assertFalse(summary["consensus"]["gc_intervals_compatible"])
        self.assertIn("family_gc_intervals_unavailable_or_incompatible",summary["freeze_reasons"])
        self.assertFalse(report["tuning_frozen"])


if __name__=="__main__":
    unittest.main()
