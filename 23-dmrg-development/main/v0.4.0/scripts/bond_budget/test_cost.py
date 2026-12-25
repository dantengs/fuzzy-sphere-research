"""Check units, schedules and the distinction between time and concurrency."""
from pathlib import Path
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parent))
import cost_projection as c


class Resources(unittest.TestCase):
    def setUp(self):
        self.conf={r["role"]:r for r in c.anchor()}
        self.eq=list(c.forecast(list(c.match([*c.archive(),*c.provisional()]))))

    def test_anchors(self):
        for role in c.ROLES:
            cfg=self.conf[role]
            h,u=c.estimate(14,c.BASE[role],cfg)
            self.assertAlmostEqual(3600*h,cfg["round_s"])
            self.assertAlmostEqual(u,cfg["RSS14_gib"])
            self.assertAlmostEqual(cfg["RSS12_low_gib"]*1.5**cfg["p_mem"],cfg["RSS12_high_gib"])
        self.assertAlmostEqual(self.conf["stress"]["RSS14_gib"],99965728/2**20)
        self.assertAlmostEqual(self.conf["pair"]["round_s"],2389.3487994316965+122.58211220288649)

    def test_per_process_budget(self):
        import plan
        p=plan.plan(14,[8000,24000,24000],[4,2,2],[64,320,336])
        self.assertEqual(p["over_budget"],["current"])
        self.assertEqual(p["sum_reservations_gib"],64+328+336)
        self.assertAlmostEqual(p["core_h"],32*p["serial_h"])
        self.assertAlmostEqual(p["parallel_h_if_independent"],2*10623.73149290838/3600)
        with self.assertRaises(ValueError):
            plan.plan(14,[8000,24000,24000],[4,2,2],[128,256])
        self.assertEqual(c.reserve(5.),8)
        self.assertEqual(c.reserve(5.1),16)

    def test_totals(self):
        out=list(c.predict_all(self.conf,self.eq,"weight"))
        for row in out:
            times=[row[k+"_h"] for k in c.ROLES]
            peaks=[row[k+"_gib"] for k in c.ROLES]
            self.assertAlmostEqual(row["wall_h"],max(times))
            self.assertAlmostEqual(row["core_h"],32*sum(times))
            self.assertAlmostEqual(row["max_gib"],max(peaks))
            self.assertAlmostEqual(row["sum_gib"],sum(peaks))
            self.assertEqual(row["current_M"],row["stress_M"])
            self.assertGreaterEqual(row["all_alloc_gib"],row["sum_gib"]*1.6)
        self.assertLess(out[1]["max_alloc_gib"],1511)
        self.assertGreater(out[1]["all_alloc_gib"],1511)
        self.assertGreater(out[2]["max_gib"],1511)

    def test_competing_assumptions(self):
        def last(**kw):
            return list(c.predict_all(self.conf,self.eq,"weight",**kw))[-1]
        base=last()
        self.assertGreater(base["wall_h"],last(common=False)["wall_h"])
        self.assertGreater(base["wall_h"],last(curve="power")["wall_h"])
        self.assertLess(base["wall_h"],last(curve="exp")["wall_h"])
        self.assertGreater(last(pt=3.)["wall_h"],last(pt=2.)["wall_h"])
        self.assertEqual(last(pt=3.)["max_gib"],base["max_gib"])


if __name__=="__main__":
    unittest.main()
