"""Local timing attributions must preserve directions and all audited seconds."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parent))
from center_report import combine,paired_slots,slots,split


def logged(reverse=False):
    order=[0,1,2]
    if reverse:
        order.reverse()
    return "\n".join(f"Site = {k}- {k+1} .. Mmps = 4 Ndav = {i+1} E = 1. Tdav = 0.0{i} T = .1"
                     for i,k in enumerate(order+order[::-1]))


class Attribution(unittest.TestCase):
    def test_counter_and_rate(self):
        x=split(20,2.,10,1.)
        self.assertAlmostEqual(x["count_s"],1.)
        self.assertEqual(x["cost_s"],0.)
        x=split(10,2.,10,1.)
        self.assertEqual(x["count_s"],0.)
        self.assertAlmostEqual(x["cost_s"],1.)
        x,y=split(70,2.,31,2.1),split(31,2.1,70,2.)
        for k in ("saved_s","cost_s","count_s"):
            self.assertAlmostEqual(x[k],-y[k])
        for k in (0,-1):
            with self.assertRaises(ValueError):
                split(k,0.,2,.4)

    def test_direction_and_printed_zero(self):
        self.assertEqual(slots(logged(),2)["right",1],(4,1,0.))
        self.assertEqual(slots(logged(True),2)["left",3],(4,1,0.))
        logs={("j22a","strict"):logged(),("j22r","strict"):logged(True)}
        rows=list(paired_slots(2,"1",logs,"strict","j"))
        self.assertEqual(len(rows),6)
        total=combine(rows)
        self.assertEqual(total["a_n"],total["b_n"])
        self.assertAlmostEqual(total["saved_s"],0.)
        self.assertEqual([r["b_n"] for r in rows if r["direction"]=="left"],[3,2,1])

    def test_corrupt_log(self):
        for v in (logged()[:-66],logged().replace("0- 1","0- 2",1),logged().replace("1- 2","0- 1",1)):
            with self.assertRaises(ValueError):
                slots(v,2)


if __name__=="__main__":
    unittest.main()
