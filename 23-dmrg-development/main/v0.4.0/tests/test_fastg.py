"""Scalar control tests, including symmetric checks on the true N6 anchor records."""
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT.parent/"v0.3.0"), *(str(ROOT/"scripts"/name) for name in
                ("calibration","physics_jt","fastg"))]
from policy import budget, combined, next_g, read, state_ok, screens
from step import assess
from support import exchange


class TestAdaptive(unittest.TestCase):
    def test_missing_pair_drift_is_not_convergence(self):
        ok = dict(stable=True,sweeps=4,drift=1e-6,budget=5e-5)
        first = dict(stable=True,drift=None,sweeps=2)
        self.assertEqual(screens([first,ok,ok]),(False,True))
        self.assertEqual(screens([ok,first,ok]),(False,False))
        self.assertEqual(screens([dict(ok,drift=1e-4),ok,ok]),(False,False))
        self.assertEqual(screens([ok,ok,ok]),(True,True))
        path = ROOT/"results_cluster/fastg/raw/n10/b/report.json"
        self.assertEqual(screens(read(path)["rows"]),(False,True))

    def test_frozen_n6(self):
        raw = ROOT/"results_cluster"/"calibration_n6"/"raw"
        p = read(raw/"proposal.json")["final"]
        for label,row in zip(("lo","hi"),p["rows"]):
            runs = [read(raw/label/"pilot"/(r+".json")) for r in ("pair","current","stress")]
            obs = combined(row["g"],runs)
            for key in ("Delta_S","R","F","dF"):
                self.assertAlmostEqual(obs[key],row[key],places=13)
        self.assertLess(abs(next_g(6,obs,True)-p["root"]),1e-6)
        with self.assertRaises(ValueError):
            combined(.86,runs)

    def test_step_and_no_unsafe_update(self):
        c = dict(g=.9431,F=.1,dF=-.8)
        self.assertAlmostEqual(next_g(10,c,True),.9441)
        self.assertEqual(next_g(10,c,False),.9431)
        self.assertEqual(next_g(10,dict(c,dF=0.),True),.9431)
        self.assertEqual(next_g(10,dict(c,dF=.1),True),.9431)
        self.assertAlmostEqual(budget(10,6000),5e-5)
        self.assertGreater(budget(10,1000),budget(10,4000))

    def test_spectra(self):
        rows = [dict(L2=[0.,.0001],C2=[0.,0.]),dict(L2=[2.],C2=[3.]),dict(L2=[6.],C2=[0.])]
        self.assertTrue(state_ok(rows))
        rows[0]["L2"][1] = 6.
        self.assertFalse(state_ok(rows))

    def test_ungated_cancellation(self):
        old = dict(g=.86, energy=dict(vacuum=1.,current=2.,stress=2.5,S=3.),
                   slope=dict(vacuum=0.,current=0.,stress=0.,S=0.))
        new = dict(old,g=.861,F=0.,R=0.,dF=-.7,gap_J=1.)
        self.assertTrue(assess(old,new,True)["passed"])
        self.assertFalse(assess(old,new,False)["passed"])
        self.assertFalse(assess(old,dict(new,dF=0.),True)["passed"])
        # Even when F is unchanged, reject too much cancellation or poor S stability.
        err = dict(old["energy"],current=2.00002,stress=2.50003)
        out = assess(old,dict(new,energy=err),True)
        self.assertAlmostEqual(out["net_change"],0.,places=12)
        self.assertFalse(out["passed"])
        self.assertFalse(assess(old,dict(new,energy=dict(err,current=2.,stress=2.5,S=2.999)),True)["passed"])

    def test_archived_controls(self):
        from extensions import inspect_caps, inspect_step
        from account import warm_prefixes
        root = ROOT/"results_cluster"/"fastg"
        self.assertEqual(len(inspect_caps(root)),3)
        checks = read(root/"caps/score.json")
        self.assertNotEqual(checks[0]["match"],checks[0]["match_ed"])
        self.assertEqual(checks[1]["match"],checks[1]["match_ed"])
        for n in (6,10):
            orig = read(root/f"n{n}_summary.json")
            self.assertTrue(orig["accepted"])
            self.assertLessEqual(abs(orig["ed_at_final"]["R"]),1e-4)
            self.assertLess(orig["jt_fast_sweeps"],orig["jt_cold_sweeps"])
            warm = warm_prefixes(n,root/"raw",root)
            self.assertFalse(warm[0]["budget_ok"])
            self.assertTrue(warm[-1]["budget_ok"])
            self.assertEqual(orig["final"]["g"],warm[-1]["g"])
            self.assertEqual(orig["final"]["Delta_S"],warm[-1]["Delta_S"])
            score,ed,_ = inspect_step(n,root)
            self.assertEqual(score["point"]["g"],ed["g"])
            self.assertEqual(score["point"]["g"],read(root/f"raw/n{n}/b/report.json")["forecast"])
            self.assertEqual(score["point"],read(root/"extensions.json")[f"n{n}"]["point"])

    def test_exchange_order(self):
        fwd = exchange(0.,1.,0.,-.5,0.,-1.)
        bwd = exchange(1.,0.,-.5,0.,-1.,0.)
        self.assertEqual(fwd["violation"],0.)
        self.assertEqual(bwd["left_margin"],fwd["right_margin"])
        self.assertEqual(exchange(0.,1.,0.,1.,0.,-1.)["violation"],1.)
        with self.assertRaises(ValueError):
            exchange(0.,1.,0.,1.,0.,float("nan"))


if __name__=="__main__":
    unittest.main()
