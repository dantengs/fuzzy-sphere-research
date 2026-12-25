"""Offline regression checks for the full-expansion combined benchmark."""
from copy import deepcopy
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parent))
from audit_combined import decision,limits,pairs,replay
from compare import OBS,first_tolerance,physical


class Combined(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data=replay()
        cls.w=[r for r in cls.data["workers"] if r["N"]==10]
        cls.r=[r for r in cls.data["rounds"] if r["N"]==10]

    @staticmethod
    def sample(mode,bundle):
        ident=dict.fromkeys("parent N g cap job threads seed init extra tol budget".split(),1)
        ident.update(mode=mode,bundle=bundle)
        return (dict(identity=ident,rows=[{k:[0.,1.] for k in OBS}]),)

    def test_only_z_switches_library(self):
        self.assertEqual(first_tolerance("z3"),1e-6)
        a=self.sample("a1","old")
        for m,good,bad in [("z2","new","old"),("y3","old","new")]:
            self.assertEqual(max(physical(a,self.sample(m,good)).values()),0.)
            with self.assertRaises(ValueError):
                physical(a,self.sample(m,bad))

    def test_identical_work_and_limits(self):
        self.assertTrue(self.data["outcome"][0]["eligible"])
        for change in (dict(first_tol=1e-9),dict(strict_max_residual=2e-9),
                       dict(first_max_added=525),dict(strict_max_added=0)):
            w=deepcopy(self.w)
            next(r for r in w if r["mode"]=="z2").update(change)
            with self.assertRaises(ValueError):
                limits(10,w,self.r)
        r=deepcopy(self.r)
        next(t for t in r if t["mode"]=="z3")["native_rect"]=0
        with self.assertRaises(ValueError):
            limits(10,self.w,r)

    def test_second_order_and_both_roots(self):
        with self.assertRaises(ValueError):
            decision(self.data["comparisons"][:-1],"z")
        for k in ("L20","energy1","slope0"):
            r=deepcopy(self.r)
            next(t for t in r if t["mode"]=="z3" and t["stable"])[k]+=2e-5
            results=list(pairs(self.w,r,policy="z"))
            self.assertTrue(results[0]["physics"])
            self.assertFalse(results[1]["physics"])
            self.assertFalse(decision(self.data["comparisons"][:2]+results,"z")["eligible"])


if __name__=="__main__":
    unittest.main()
