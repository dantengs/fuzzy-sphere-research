"""Deterministic frozen-bracket tests; no external data or cluster access."""
from __future__ import annotations

import copy
import json
import math
import unittest

import numpy as np

from cluster import bracket_spectroscopy_analysis as a


SOURCE = {"path": "frozen.json", "sha256": "synthetic", "tuning_frozen": True, "ed_used": False, "summary": {
    "status": "ok", "gc_bracket": [.9, 1., 1.1], "gc_stat": .02, "dg": .1}}


def run(n=16, branch="center", alpha_eff=1.2, covariance=True, phi=.6):
    values = {"current_J": 2., "phi_perp": phi, "phi_para": phi,
              "tensor_T": 1.5, "t3": 2., "t4": 2.5,
              "stress_Tmn": 3., "stress_Tmn_gevp": 3.6,
              "singlet_S": 1.7}
    for high, low, level in a.PAIRS:
        values[high] = values[low] + level*alpha_eff
    channels = {k: {"gap": v, "gap_se": .001, "taus": [0., .8],
                    "fit_window_taus": [.1,.3], "eff_taus": [.1,.2,.3],
                    "eff_gap": [v,v,v], "eff_gap_se": [.0001]*3,
                    "window_min_exterior_buffer_tau": 8.}
                for k,v in values.items()}
    corr = {"channels": channels, "taus": [0.,.8], "self_calibrated": {
        "alpha_qmc": 1., "alpha_qmc_se": .0005,
        "dimensions": {k: {"Delta":v, "Delta_se":.001} for k,v in values.items()}}}
    if covariance:
        labels = sorted(values)
        cov = np.full((len(labels),len(labels)),.3e-6)
        np.fill_diagonal(cov,1e-6)
        corr["gap_covariance"] = {"channels":labels,"matrix":cov.tolist()}
    return {"n":n,"branch":branch,"g":SOURCE["summary"]["gc_bracket"][a.BRANCHES.index(branch)],
            "dt":.05,"theta":20.,"fss":{"so5_rel_anisotropy":.001},"correlators":corr}


class AnalysisTests(unittest.TestCase):
    def test_free_scale_not_forced_to_current_and_exact_identity(self):
        report = a.analyze_spectroscopy([run()], SOURCE)
        point = report["per_point"][0]
        fit = point["free_r_summary"]
        self.assertEqual(fit["status"],"ok")
        self.assertAlmostEqual(fit["alpha_eff"],1.2)
        self.assertAlmostEqual(fit["r"],1.2)
        self.assertAlmostEqual(point["free_r"]["current_J"]["value"],2/1.2)
        self.assertEqual(point["delta_J2"]["current_J"]["value"],2.)
        self.assertEqual(point["delta_J2"]["current_J"]["se"],0.)
        self.assertEqual(fit["dof"],5)
        self.assertLess(fit["chi2"],1e-20)
        self.assertEqual(len(fit["pairs"]),6)
        self.assertEqual(fit["pairs"][2]["parent"],"current_J")

    def test_measured_ratio_covariance_and_shared_parent(self):
        r = run()
        point = a.analyze_spectroscopy([r], SOURCE)["per_point"][0]
        # Delta_phi=2 E_phi/E_J, derivatives (1,-.3).
        expected = math.sqrt(1e-6 + .09e-6 - .6*.3e-6)
        self.assertAlmostEqual(point["delta_J2"]["phi_perp"]["se"], expected)
        fit = point["free_r_summary"]
        self.assertAlmostEqual(fit["spacing_covariance_for_fit"][0][1], .35e-6)
        self.assertIsNotNone(fit["alpha_eff_alpha_J_covariance"])
        # Check the complete r gradient including its covariance with E_J.
        names = r["correlators"]["gap_covariance"]["channels"]
        cov = np.asarray(r["correlators"]["gap_covariance"]["matrix"])
        grad = np.zeros(len(names))
        for pair in fit["pairs"]:
            grad[names.index(pair["descendant"])] += pair["weight"]/pair["level"]
            grad[names.index(pair["parent"])] -= pair["weight"]/pair["level"]
        grad[names.index("current_J")] -= .6
        self.assertAlmostEqual(fit["r_se"], math.sqrt(grad@cov@grad))

    def test_covariance_free_error_is_upper_bound(self):
        r = run(covariance=False)
        point = a.analyze_spectroscopy([r],SOURCE)["per_point"][0]
        self.assertAlmostEqual(point["delta_J2"]["phi_perp"]["se"],.0013)
        self.assertEqual(point["delta_J2"]["current_J"]["se"],0.)
        fit = point["free_r_summary"]
        self.assertEqual(fit["fit_covariance"],"diagonal_gap_fallback_with_shared_parent_terms")
        self.assertAlmostEqual(fit["spacing_covariance_for_fit"][0][1],.5e-6)
        self.assertGreaterEqual(fit["alpha_eff_se"],fit["fit_se_diagonal_or_measured"])

    def test_invalid_covariance_rejected(self):
        r = run()
        r["correlators"]["gap_covariance"]["matrix"][0][1]=1.
        point = a.analyze_spectroscopy([r],SOURCE)["per_point"][0]
        self.assertEqual(point["gap_covariance_status"],"invalid_or_incomplete")
        self.assertEqual(point["delta_J2"]["phi_perp"]["uncertainty"],"covariance_free_upper_bound")

    def test_midpoint_gate_missing_boundary_and_failure(self):
        for value in (None,.01,.015,-.01):
            r=run();r["fss"]["so5_rel_anisotropy"]=value
            p=a.analyze_spectroscopy([r],SOURCE)["per_point"][0]
            self.assertFalse(p["midpoint_anisotropy_gate"]["passed"])
            self.assertFalse(p["delta_J2"]["phi_perp"]["eligible"])
            self.assertEqual(p["free_r_summary"]["status"],"insufficient_eligible_descendants")
        r=run();r.pop("fss")
        self.assertEqual(a.analyze_spectroscopy([r],SOURCE)["per_point"][0]["midpoint_anisotropy_gate"]["status"],"missing_midpoint_fss_anisotropy")

    def test_projection_tail_missing_fails_closed(self):
        r=run();r["correlators"]["channels"]["phi_perp"].pop("eff_gap")
        p=a.analyze_spectroscopy([r],SOURCE)["per_point"][0]
        self.assertFalse(p["delta_J2"]["phi_perp"]["eligible"])
        self.assertFalse(p["projection_diagnostics"]["phi_perp"]["eligible"])
        self.assertEqual(len(p["free_r_summary"].get("pairs",[])),0)  # required base channel gate

    def test_three_flow_regimes_for_both_normalizations(self):
        for kind, slopes in (("bracketed_fan_out",(-.5,0.,.5)),("same_direction_drift",(.3,.4,.5)),("converged_within_errors",(0.,0.,0.))):
            rows=[run(n,b,phi=.8+slopes[i]/math.sqrt(n)) for n in (16,36,64) for i,b in enumerate(a.BRANCHES)]
            report=a.analyze_spectroscopy(rows,SOURCE)
            for norm in ("delta_J2","free_r"):
                flow=report["rg_flow"][norm]["phi_perp"]
                self.assertEqual(flow["classification"]["classification"],kind)
                self.assertFalse(flow["classification"]["ambiguous"])
                self.assertEqual(len(flow["branches"]["center"]["adjacent_shifts"]),2)
                self.assertAlmostEqual(flow["branches"]["center"]["fit"]["intercept"],.8/(1 if norm=="delta_J2" else 1.2))

    def test_ambiguous_and_insufficient_flow(self):
        rows=[run(n,b,phi=.8+(0.,0.,.5)[i]/math.sqrt(n)) for n in (16,36) for i,b in enumerate(a.BRANCHES)]
        flow=a.analyze_spectroscopy(rows,SOURCE)["rg_flow"]["delta_J2"]["phi_perp"]
        self.assertTrue(flow["classification"]["ambiguous"])
        self.assertEqual(flow["classification"]["classification"],"insufficient_data")
        single=a.analyze_spectroscopy([run()],SOURCE)["rg_flow"]["delta_J2"]["phi_perp"]
        self.assertEqual(single["branches"]["center"]["fit"]["status"],"insufficient_sizes")

    def test_calibration_propagation_at_sizes_and_infinity(self):
        rows=[run(n,b,phi=.7+2*(SOURCE["summary"]["gc_bracket"][i]-1)+.1/math.sqrt(n)) for n in (16,36,64) for i,b in enumerate(a.BRANCHES)]
        report=a.analyze_spectroscopy(rows,SOURCE)
        prop=report["calibration_propagation"]["delta_J2"]["phi_perp"]
        for row in prop["per_n"]+[prop["extrapolated"]]:
            self.assertAlmostEqual(row["derivative"],2.)
            self.assertAlmostEqual(row["cal_stat"],.04)
            self.assertAlmostEqual(row["cal_bracket"],.2)
            self.assertAlmostEqual(row["total_with_cal_stat"],math.hypot(row["statistical_se"],.04))
            self.assertAlmostEqual(row["curvature"],0.,places=10)
            self.assertIsNotNone(row["curvature_se"])
        self.assertTrue(prop["extrapolated"]["common_size_support"])

    def test_nonuniform_curvature(self):
        rows=[{"n":16,"branch":b,"g":g,"value":g*g,"se":.001} for b,g in zip(a.BRANCHES,(.8,1.,1.3))]
        row=a._g_dependence(rows)[0]
        self.assertAlmostEqual(row["curvature"],2.)
        self.assertTrue(row["monotone"])
        self.assertTrue(row["monotonicity_resolved"])

    def test_stress_is_posthoc_and_preferred(self):
        r=run()
        report=a.analyze_spectroscopy([r],SOURCE)
        stress=report["stress_posthoc_check"][0]
        self.assertEqual(stress["channel"],"stress_Tmn_gevp")
        self.assertFalse(stress["used_for_tuning"])
        self.assertTrue(stress["free_r"]["passed"])
        self.assertFalse(stress["delta_J2"]["passed"])
        before=report["per_point"][0]["free_r_summary"]["alpha_eff"]
        r["correlators"]["channels"]["stress_Tmn_gevp"]["gap"]=100.
        after=a.analyze_spectroscopy([r],SOURCE)["per_point"][0]["free_r_summary"]["alpha_eff"]
        self.assertEqual(before,after)
        r["correlators"]["channels"].pop("stress_Tmn_gevp")
        self.assertEqual(a.analyze_spectroscopy([r],SOURCE)["stress_posthoc_check"][0]["channel"],"stress_Tmn")

    def test_stress_falls_back_when_preferred_tail_invalid(self):
        r=run()
        r['correlators']['channels']['stress_Tmn_gevp'].pop('eff_gap')
        check=a.analyze_spectroscopy([r], SOURCE)['stress_posthoc_check'][0]
        self.assertEqual(check['channel'], 'stress_Tmn')
        self.assertTrue(check['delta_J2']['consistent_2sigma'])

    def test_invalid_source_uncertainty_and_point_size(self):
        for key,value in (('dg',0.), ('dg',None), ('status',None), ('gc_bracket',[-.1,1.,1.1])):
            source=copy.deepcopy(SOURCE);source['summary'][key]=value
            with self.assertRaises(ValueError):a.analyze_spectroscopy([run()],source)
        for n in (True,1,2.5):
            r=run();r['n']=n
            with self.assertRaises(ValueError):a.analyze_spectroscopy([r],SOURCE)

    def test_strict_stress_boundary_does_not_accept_zero_equals_zero(self):
        r=run(alpha_eff=1.)
        r["correlators"]["channels"].pop("stress_Tmn_gevp")
        labels=sorted(r["correlators"]["channels"])
        errors=[]
        for name in labels:
            error=0. if name in ("current_J","stress_Tmn") else .001
            r["correlators"]["channels"][name]["gap_se"]=error
            errors.append(error)
        r["correlators"]["gap_covariance"]={"channels":labels,"matrix":np.diag(np.square(errors)).tolist()}
        check=a.analyze_spectroscopy([r],SOURCE)["stress_posthoc_check"][0]["delta_J2"]
        self.assertEqual(check["delta_minus_3"],0.)
        self.assertEqual(check["se"],0.)
        self.assertFalse(check["consistent_2sigma"])

    def test_frozen_source_and_json_and_duplicate_guard(self):
        rows=[run()];source=copy.deepcopy(SOURCE)
        original=copy.deepcopy(rows)
        report=a.analyze_spectroscopy(rows,source)
        self.assertEqual(rows,original)
        self.assertEqual(source,SOURCE)
        self.assertTrue(report["tuning_frozen"])
        self.assertFalse(report["ed_used"])
        json.dumps(report,allow_nan=False)
        with self.assertRaises(ValueError):a.analyze_spectroscopy(rows+rows,source)
        rows[0]["g"]=1.03
        with self.assertRaises(ValueError):a.analyze_spectroscopy(rows,source)

    def test_source_metadata_and_provenance_guards(self):
        for key,value in (("tuning_frozen",False),("ed_used",True)):
            source=copy.deepcopy(SOURCE);source[key]=value
            with self.assertRaises(ValueError):a.analyze_spectroscopy([run()],source)
        source=copy.deepcopy(SOURCE);source["summary"]["gc_bracket"]=[]
        with self.assertRaises(ValueError):a.analyze_spectroscopy([run()],source)
        r=run();task={key:r.pop(key) for key in ("n","g","branch","dt","theta")}
        r["provenance"]={"task":task}
        p=a.analyze_spectroscopy([r],SOURCE)["per_point"][0]
        self.assertEqual(p["branch"],"center")
        self.assertEqual(p["n"],16)
        r["g"]=1.001
        with self.assertRaises(ValueError):a.analyze_spectroscopy([r],SOURCE)
        rows=[run(16),run(36)];rows[1]["dt"]=.025
        with self.assertRaises(ValueError):a.analyze_spectroscopy(rows,SOURCE)

    def test_nonfinite_channel_fails_closed_json_safe(self):
        r=run();r["correlators"]["channels"]["singlet_S"]["gap"]=float("nan")
        result=a.analyze_spectroscopy([r],SOURCE)
        self.assertFalse(result["per_point"][0]["gaps"]["singlet_S"]["eligible"])
        json.dumps(result,allow_nan=False)


if __name__ == "__main__":
    unittest.main()

