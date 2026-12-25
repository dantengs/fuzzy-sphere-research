"""Shape and evidence checks for the local resource model."""
from pathlib import Path

import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parent))
import budget as b


class Budget(unittest.TestCase):
    def setUp(self):
        self.points=list(b.archive())
        self.proxy=list(b.provisional())

    def test_exact_power_crossing(self):
        raw=[b.evidence(10,"current",m,m,1/m**2,1/m,"test") for m in (20,100)]
        self.assertAlmostEqual(b.exponent(*raw,"weight"),2.)
        self.assertAlmostEqual(b.crossing(raw,"weight",1/55**2),55.)
        self.assertIsNone(b.crossing(raw,"angle",1/200))
        with self.assertRaises(ValueError):
            b.exponent(*reversed(raw),"weight")

    def test_models_honor_anchors(self):
        for model in b.MODELS:
            for n,v in [(12,4500),(14,7800)]:
                self.assertAlmostEqual(b.predict(4500,7800,12,14,n,model),v)
        self.assertAlmostEqual(b.predict(3,6,10,12,16,"exp"),24)
        self.assertAlmostEqual(b.predict(10,12,10,12,15,"power"),15)

    def test_two_sweeps(self):
        self.assertEqual(len(self.proxy),4)
        s=next(r for r in self.proxy if r["role"]=="S")
        self.assertAlmostEqual(s["weight"],1.392297536942914e-06,places=16)
        self.assertEqual(s["M"],6000)
        j=next(r for r in self.proxy if r["role"]=="current")
        self.assertEqual((j["M"],j["actual"]),(16000,20750))
        self.assertAlmostEqual(j["angle"],.00684167033189631)

    def test_small_AB_spin(self):
        row=next(r for r in self.points if r["N"]==8 and r["role"]=="stress" and r["M"]==2304)
        self.assertAlmostEqual(row["angle"],6*1.5457079715730515e-05,places=15)

    def test_no_leakage(self):
        baseline=list(b.match(self.points))
        control=list(b.match([*self.points,*self.proxy]))
        self.assertEqual(baseline,[r for r in control if r["N"]<14])
        self.assertTrue(all(r["method"]=="translated" for r in control if r["N"]==14))
        self.assertFalse(any(r["N"]==10 and r["role"]=="vacuum" for r in control))
        self.assertEqual(list(b.backtest(baseline)),[r for r in b.backtest(control) if r["N"]<14])

    def test_envelope(self):
        match=list(b.match([*self.points,*self.proxy]))
        outputs=list(b.forecast(match))
        self.assertEqual(len(outputs),30)
        for metric in ("weight","angle"):
            rows=[x for x in outputs if x["metric"]==metric and x["role"]=="pair"]
            self.assertAlmostEqual(rows[0]["sqrt"],4500)
            peak=max(t["M_equiv"] for t in match if t["N"]==14 and t["role"] in ("vacuum","S")
                     and t["metric"]==metric)
            self.assertAlmostEqual(rows[1]["sqrt"],peak)
            self.assertLess(rows[-1]["power"],rows[-1]["sqrt"])
            self.assertLess(rows[-1]["sqrt"],rows[-1]["exp"])


if __name__=="__main__":
    unittest.main()
