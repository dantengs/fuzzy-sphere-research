"""Costs, counterexamples and held-out data for the offline replay."""
from pathlib import Path
import unittest

from records import Sample, archived, ten, union
from replay import check, curve, solve, tables
from match import summary


def toy(g,offset=0.,tilt=0.):
    # J has a constant gap. Move the mean of T only.
    return Sample(summary(g,[1.,3.,4.+offset+(.5+tilt)*(1.-g),3.8],
                          [0.,0.,-.5-tilt,0.]),True,{})


class Replay(unittest.TestCase):
    def test_affine_and_curvature(self):
        b = [.8,1.2]
        s = toy(b[0])
        for method in ("linear","shift","curvature","shift_slope"):
            low = [toy(g,.1,0. if method=="shift" else .2) for g in b]
            f = curve(b,method,anchor=s,low=low)
            row,status = solve(b,f)
            self.assertEqual(status,"inside")
            self.assertAlmostEqual(row["g"],1.)
            self.assertAlmostEqual(row["Delta_S"],2.8)
            with self.assertRaises(ValueError):
                f(1.21)

    def test_no_root_and_bad_anchor(self):
        b = [.8,1.2]
        self.assertEqual(solve(b,curve(b,"linear",anchor=toy(.8,1.))),(None,"not_bracketed"))
        with self.assertRaises(ValueError):
            curve(b,"curvature",low=[toy(x) for x in b],anchor=toy(1.))
        with self.assertRaises(ValueError):
            curve(b,"raw",low=[toy(1.2),toy(.8)])

    def test_history_and_overlap(self):
        a = archived("high1",True)
        b = archived("high1")
        self.assertEqual(union(a,b),union(b))
        self.assertLess(union(a)[1],union(b)[1])
        c = Sample(a.point,True,{next(iter(a.work)):(0,0)})
        with self.assertRaises(ValueError):
            union(a,c)
        self.assertEqual(union(ten("lo",True))[0],76)
        self.assertEqual(union(ten("lo"))[0],106)

    def test_refuse_shared_solve_as_holdout(self):
        v = archived("final")
        with self.assertRaises(ValueError):
            check({},None,{next(iter(v.work))[0]},v,"contamination")

    def test_all_directions(self):
        old = Path.cwd()
        trials,errors = tables()
        self.assertEqual(old,Path.cwd())
        self.assertEqual((len(trials),len(errors)),(27,44))
        def find(label,side,k):
            return next(x for x in errors if x["low"]==label and x["method"]==k and
                        x["anchor"]==side and x["held"]=="final")
        self.assertFalse(find("coarse","lo","shift")["input_labels"])
        self.assertFalse(find("first","none","raw")["target_errors_small"])
        self.assertFalse(find("first","hi","shift")["parents_available"])
        self.assertIsNone(find("first","hi","shift")["with_check_work_fraction"])
        good = find("first","lo","shift")
        self.assertTrue(good["parents_available"] and good["components_small"])
        self.assertAlmostEqual(good["with_check_work_fraction"],.7839332,6)
        self.assertFalse(find("first","lo","shift_slope")["target_errors_small"])
        self.assertFalse(find("none","lo","linear")["components_small"])
        self.assertTrue(all(abs(x["delta_R"])<=x["abs_sum_R"]+2e-13 for x in errors))


if __name__=="__main__":
    unittest.main()
