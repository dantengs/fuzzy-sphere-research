"""Parse only complete, ordered solver sweeps. No solver or production data."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"/"cal14"))
from stage_cost import ab_sweeps, intervals, pair_sweeps


LOG = """ | Tread = 0.000 | Twrite = 9.000
Sweep = 1 | Direction = backward | Bond dimension = 8000 | Noise = 0
 <-- Site = 2-3 | Ndav = 3 | Tdav = 3.01
 <-- Site = 1-2 | Ndav = 4 | Tdav = 1.01
 <-- Site = 0-1 | Ndav = 5 | Tdav = 2.01
Time sweep = 10.000 | 66 TFLOP/SWP
 | Tread = 0.333 | Twrite = 0.444 | Tmporead = 0.000
 | Teig = 6.030 | Tblk = 9.801 | Torth = 0.000
 INIT-R <-- Site = 1 .. Bmem = 60 B
 | Tread = 0.000 | Twrite = 8.000 | data = 30 GB
"""


class SweepTimes(unittest.TestCase):
    def test_parallel_couplings(self):
        def worker(job,g,role,start,end):
            return dict(job=job,g=g,role=role,start=f"2026-12-23T00:00:0{start}+08:00",
                        end=f"2026-12-23T00:00:0{end}+08:00")
        rows = [worker("A",1.,"pair",0,4),worker("B",1.,"current",0,2),
                worker("C",1.,"stress",0,4),worker("D",1.01,"pair",1,3),
                worker("E",1.02,"current",2,4)]
        out = list(intervals(rows))
        self.assertEqual([r["n_g"] for r in out],[1,2,3,2])
        self.assertEqual([r["workers"] for r in out],[3,4,4,3])
        self.assertEqual([r["n_g_with_three_roles"] for r in out],[1,1,0,0])
        self.assertEqual(sum(r["workers"]*r["seconds"] for r in out),14)
        with self.assertRaises(ValueError):
            list(intervals(rows+[rows[0]]))

    def test_setup_excluded(self):
        r, = ab_sweeps(LOG, 2)
        self.assertEqual((r["M"],r["ndav"],r["read_s"],r["write_s"]), (8000,12,.333,.444))
        self.assertEqual(r["solve_s"], 6.03)
        self.assertEqual(r["sweep_s"], 10.)

    def test_ab_reject(self):
        for a,b in (("1-2","0-1"),("Ndav = 4","Ndav = 4000"),("Ndav = 5",""),
                    ("6.030","10.1"),("6.030","6.030 | Teig = 2.0"),
                    ("Tread = 0.333",""),("Torth",""),("backward","forward")):
            with self.subTest(a=a,b=b), self.assertRaises(ValueError):
                list(ab_sweeps(LOG.replace(a,b), 2))

    def test_pair_cut_order(self):
        row = dict(elapsed=6., direction="right", cap=6000, records=[
            dict(k=k, env=1.25, setup=.2, solve=.75, napply=25) for k in (1,2)])
        r, = pair_sweeps([row], 3)
        self.assertEqual((r["env_s"],r["solve_s"],r["napply"]), (2.5,1.5,50))
        with self.assertRaises(ValueError):
            list(pair_sweeps([dict(row, direction="left")], 3))
        with self.assertRaises(ValueError):
            list(pair_sweeps([dict(row, elapsed=1.)], 3))
        row["records"][0]["env"] = -1
        with self.assertRaises(ValueError):
            list(pair_sweeps([row], 3))


if __name__ == "__main__":
    unittest.main()
