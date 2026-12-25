"""Independent checks of raw timing, cap identities and diagnostic ratios."""
import copy
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parent))
import check_raised as c


class Raised(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.files=c.members(c.RAW.read_bytes())
        cls.snap=c.snapshot((c.OUT/c.SNAP).read_bytes())
        cls.data=c.compare(cls.files,cls.snap)

    def test_counters_and_timing(self):
        p,j,t=self.data["raised_costs"]
        self.assertEqual([x["returns"] for x in (p,j,t)],[4,2,2])
        self.assertEqual([(x["M"],x["actual"]) for x in (p,j,t)],
                         [(8000,8000),(24000,28614),(24000,27941)])
        self.assertAlmostEqual(j["observed_gib"],199195520/2**20)
        self.assertAlmostEqual(j["observed_mean_s"],20189.55201473413/2)
        self.assertTrue(all(x["observed_mean_s"]*x["returns"]<x["worker_s"] for x in (p,j,t)))

    def test_separate_accuracy_metrics(self):
        rows=self.data["raised_diagnostics"]
        self.assertEqual({(r["role"],r["metric"]) for r in rows if r["at_target"]},
                         {("vacuum","weight"),("S","weight"),("stress","weight")})
        for row in rows:
            self.assertAlmostEqual(row["observed_over_target"]*row["target_N12"],row["observed"])
            self.assertAlmostEqual(row["observed_over_model"]*row["predicted"],row["observed"])
        self.assertTrue(all(x["observed_over_target"]>1.7 for x in rows if x["metric"]=="angle"))

    def test_changed_evidence(self):
        s=copy.deepcopy(self.snap)
        s["items"][0]["timer"]["peak_kib"]=1
        with self.assertRaises(ValueError):
            c.compare(self.files,s)
        s=copy.deepcopy(self.snap)
        s["items"][0]["plan"]["caps"]["current"][-1]=30000
        with self.assertRaises(ValueError):
            c.compare(self.files,s)


if __name__=="__main__":
    unittest.main()
