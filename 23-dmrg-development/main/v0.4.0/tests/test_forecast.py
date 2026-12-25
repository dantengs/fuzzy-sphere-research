"""Check the external finite-g table without using target spectra to choose seeds."""
from pathlib import Path
import json
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"/"cal14"))
from forecast import archive, forecast, last_three, seed


class Forecast(unittest.TestCase):
    def test_replay(self):
        for n in (10,11,12,13,14,16,18,20):
            r = forecast(n)
            self.assertFalse(r["measured"])
            self.assertEqual([p["N"] for p in r["train"]],list(range(6,min(n,13))))
            self.assertAlmostEqual(sum(p["weight"] for p in r["train"]),1)
            self.assertAlmostEqual(sum(p["weight"]*p["g"] for p in r["train"]),r["centre"])
            f = ROOT/f"results_cluster/finite_g/priors/N{n}.json"
            a = json.loads(f.read_text())
            if n==12:
                self.assertEqual([p["N"] for p in a["train"]],[6,8,10])
                self.assertAlmostEqual(a["centre"],1.0092265906560651,places=13)
            else:
                self.assertEqual(a["centre"],r["centre"])
        with self.assertRaises(ValueError):
            forecast(22)

    def test_recurrence(self):
        g,_ = archive()
        old = last_three(g,12)
        self.assertAlmostEqual(old["amplification"],5.)
        for i in range(11,16):
            g[i] = float("nan")
        self.assertEqual(old,last_three(g,12))
        g[10] += .0001
        self.assertAlmostEqual(last_three(g,12)["centre"]-old["centre"],.00025)

    def test_multisize(self):
        model = lambda n:.3+.04*n+1.5/n
        r = seed({n:model(n) for n in [6,8,10,12,14]},16)
        self.assertAlmostEqual(r["centre"],model(16),places=13)
        for d in [{6:1,8:1},{6:1,8:1,12:1},{6:1,8:1,10:float("nan")},{6:1,8:1,10:-1}]:
            with self.assertRaises(ValueError):
                seed(d,12)
        with self.assertRaises(ValueError):
            last_three({6:1,8:1,10:1},14)


if __name__=="__main__":
    unittest.main()
