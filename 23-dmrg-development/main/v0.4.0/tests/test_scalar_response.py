"""Held-out scalar interpolation and consistency of the four measured levels."""
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"/"cal14"))
from scalar import assess, estimate, intercept, pair_functions, same_pair, tangent, validate_point
from response import build, rows_to_point
from match import summary
from resources import load, summarize


def point(g):
    # An analytically normalized spectrum with a moving vacuum and an exactly linear Y(R).
    q = 2.*g
    return summary(g,[q,q+2.,q+4.-g,q+2.+g/2.],[2.,2.,1.,2.5])


class ScalarResponseTest(unittest.TestCase):
    def test_intercept_needs_no_coupling(self):
        self.assertAlmostEqual(intercept(dict(R=-.25,Delta_S=2.25),dict(R=.75,Delta_S=3.25)),2.5)
        for i in (0.,1e-14,1.):
            with self.assertRaises(ValueError):
                intercept(dict(R=i,Delta_S=0.),dict(R=1.,Delta_S=1.))

    def test_holdout(self):
        a,b,h = map(point,(.7,1.2,1.))
        p = assess(a,b,h)
        for key in ("R_linear","R_cubic","g_linear","g_cubic","lo_tangent","hi_tangent"):
            self.assertAlmostEqual(p[key],2.5,places=13)
            self.assertAlmostEqual(p["err_"+key],0.,places=13)
        with self.assertRaises(ValueError):
            assess(a,b,a)
        with self.assertRaises(ValueError):
            pair_functions(a,b)(1.21)
        with self.assertRaises(ValueError):
            estimate(a,point(.9))
        with self.assertRaises(ValueError):
            tangent(dict(h,dR=0.))

    def test_normalization_and_separate_score(self):
        a,b = point(.7),point(1.2)
        e = [2.,4.,5.,4.6]
        held = summary(1.,e,[2.,2.,1.,2.5])
        check = assess(a,b,held)
        self.assertAlmostEqual(check["err_R_linear"],-.1)
        self.assertEqual(check["R_linear"],estimate(a,b)["R_linear"])
        with self.assertRaises(ValueError):
            validate_point(dict(held,Delta_S=2.7))
        with self.assertRaises(ValueError):
            validate_point(dict(held,dDelta_S=float("nan")))

    def test_do_not_join_different_runs(self):
        def meta(g):
            return dict(N=6,source="cold",M_pair=64,M_J=128,M_T=128,
                        point=point(g),stable=True,labels=True)
        a,b = meta(.7),meta(1.2)
        self.assertAlmostEqual(same_pair(a,b)["R_cubic"],2.5)
        for k,v in (("N",8),("source","ED"),("M_pair",65),("M_J",256),("M_T",1024),
                    ("labels",False),("stable",False)):
            with self.subTest(k=k),self.assertRaises(ValueError):
                same_pair(a,dict(b,**{k:v}))
        def trial(g,v):
            return dict(g=g,energy=v,slope=v,C2=v,L2=v)
        with self.assertRaises(ValueError):
            rows_to_point([trial(1.,[1.,5.]),trial(1.1,[3.]),trial(1.,[4.])])

    def test_small_data_replay(self):
        entries,checks,grid = build(ROOT/"results_cluster",False)
        self.assertEqual(len(entries),37)
        self.assertEqual(len(checks),5)
        self.assertFalse(grid)
        self.assertTrue(all(abs(x["err_R_linear"])<2e-7 for x in checks))
        ten, = [x for x in checks if (x["N"],x["source"])==(10,"cold")]
        self.assertAlmostEqual(ten["R_linear"],2.8312065131922246,places=12)
        self.assertAlmostEqual(ten["check_S"],2.8312063650442347,places=12)

    def test_missing_worker_stage(self):
        ref = load(ROOT/"results_cluster"/"calibration_n6"/"raw")[0]
        meta = dict(ref[0],job="999999",write_blocks=None,read_blocks=None)
        trial = summarize([ref,(meta,*ref[1:4],[])])
        self.assertIsNone(trial["io_input_blocks"])
        self.assertIsNone(trial["io_output_blocks"])
        self.assertEqual(trial["physical_core_h"],2*summarize([ref])["physical_core_h"])
        self.assertEqual(trial["concurrent_sample_gib"],summarize([ref])["concurrent_sample_gib"])

    def test_failed_attempts_are_explicit(self):
        archive = ROOT/"results_cluster"/"calibration_n6"/"raw"
        with self.assertRaises(ValueError):
            load(archive,exceptions={"44318":("FAILED","1:0")})
        with self.assertRaises(ValueError):
            load(archive,exceptions={"99":("FAILED","1:0")})


if __name__=="__main__":
    unittest.main()
