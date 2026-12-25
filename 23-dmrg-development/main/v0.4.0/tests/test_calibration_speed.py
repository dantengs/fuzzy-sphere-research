"""Offline consistency checks for the calibration-speed extensions."""
from pathlib import Path
import sys
import unittest

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HERE/"scripts/calibration_speed"))

from predict import corrected_trial, secant, shifted_secant, stale_trial
from lift import size6, size10
from cost import snapshots
from budget import read
from audit import frozen, live, quotients
from slope import route, prefix

DATA = HERE/"results_cluster"


class Tests(unittest.TestCase):
    def test_exact_constant(self):
        low = [dict(g=a,F=0.5-a,dF=-1.) for a in (0.,1.)]
        high = dict(g=0.,F=.56,dF=-1.)
        self.assertAlmostEqual(corrected_trial(low,high)["trial_g"],.56)
        self.assertAlmostEqual(shifted_secant(low,high),.56)
        self.assertAlmostEqual(corrected_trial(low,dict(g=0.,F=.56))["trial_g"],.56)
        with self.assertRaises(ValueError):
            corrected_trial(low,dict(g=0.,F=.56),affine=True)
        self.assertAlmostEqual(secant(*low),.5)
        # Only the optional derivative term changes the linear slope.
        high["dF"] = -1.4
        self.assertAlmostEqual(corrected_trial(low,high,affine=True)["trial_g"],.4)
        for change in [dict(g=.1),dict(F=1.5),dict(dF=1.),dict(dF=float("nan"))]:
            with self.assertRaises(ValueError):
                corrected_trial(low,dict(high,**change))

    def test_reused_derivative(self):
        guards = dict(step=.01,slope_radius=.01,residual_limit=.0001)
        trial = stale_trial(.5,.003,1.,-1.,**guards)
        self.assertAlmostEqual(trial["trial_g"],.503)
        self.assertAlmostEqual(trial["extra_linear_R"],.00003)
        for actual in (-1.01,-1.,-.99):
            self.assertLessEqual(abs(trial["dg"]+.003/actual),trial["extra_step"]+1e-17)
        for bad in [dict(step=.002),dict(slope_radius=1.),dict(residual_limit=.00001)]:
            with self.assertRaises(ValueError):
                stale_trial(.5,.003,1.,-1.,**{**guards,**bad})

    def test_real_endpoints(self):
        six,ten = size6(DATA),size10(DATA)
        self.assertEqual(len(six),16)
        self.assertEqual(len(ten),4)
        self.assertTrue(all(.9431<r["corrected_g"]<.9441 for r in ten))
        self.assertTrue(all(abs(r["high_g"]-.9435890550052864)<1e-13 for r in ten))

    def test_real_linear_response(self):
        p = read(DATA/"fastg/raw/n10/b/report.json")["point"]
        q = read(DATA/"calibration_speed/points/step/score.json")
        all_rows = snapshots(p,q["point"])
        self.assertEqual(all_rows[0]["dR"],0.)
        self.assertEqual(all_rows[0]["dDelta"],0.)
        self.assertAlmostEqual(all_rows[-1]["R"],0.,places=12)
        self.assertAlmostEqual(all_rows[-1]["dF_abs"]/q["point"]["gap_J"],q["relative_absolute"],places=12)

    def test_replay(self):
        raw = DATA/"fastg/raw"
        points = DATA/"calibration_speed/points"
        expected = (2355.,1555.,1711.)
        routes = list(route(raw,points))
        self.assertEqual(len(routes),len(expected))
        for row,total in zip(routes,expected):
            self.assertEqual(row["total_s"],total)
            self.assertEqual(row["warm_pair_saved_max_s"],43.)
        variants = list(prefix(10,raw,read(raw/"n10/b/report.json")))
        self.assertEqual(len(variants),4)
        self.assertEqual(variants[0]["modeled_saved_s"],177.)
        self.assertEqual(variants[-1]["delta_from_full"],0.)
        self.assertEqual([v["comparable_drift"] for v in variants],[False,False,False,True])

    def test_measured_boundaries(self):
        f,l = frozen(DATA/"calibration_speed"),live(DATA/"calibration_speed")
        self.assertEqual({x["N"] for x in f},{6,10})
        self.assertEqual(len(quotients(DATA/"calibration_speed")),4)
        self.assertEqual({(x["N"],x["rev"]) for x in l},{(n,r) for n in (6,8) for r in (True,False)})


if __name__=="__main__":
    unittest.main()
