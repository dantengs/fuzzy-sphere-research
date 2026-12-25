"""Regression checks for same-g replay and resource accounting. There is no solver entry."""
import unittest
from review import costs, dw_line, results


class Audit(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = results()

    def test_one_charge_for_two_levels(self):
        one = dict(N="12",role="pair",state="vacuum",g="1",sweep="2",job="9",M="20",
                   actual="",solve_s="75",L2=".0004",C2="0")
        two = dict(one,state="S",solve_s="")
        all_,prod = list(costs([one,two],{"9"}))
        self.assertEqual((all_["mean_round_s"],prod["rounds"],prod["valid"]),(75.,1,1))
        for items in ([one], [one,dict(two,solve_s="75")], [one,dict(two,g=".9")]):
            with self.assertRaises(ValueError):
                list(costs(items,{"9"}))

    def test_exclude_scaling(self):
        rows = {(x["scope"],x["role"],x["M"]):x for x in self.rows["cost"]}
        stats = rows["production","current",4000]
        self.assertEqual((stats["rounds"],stats["valid"],rows["tests","current",4000]["rounds"]),(12,0,7))
        self.assertAlmostEqual(stats["role_fraction"],.32437,5)
        self.assertEqual(len(self.rows["solver"]),142)
        self.assertAlmostEqual(sum(x["role_fraction"] for x in rows.values()
                                   if x["scope"]=="production" and x["role"]=="stress"),1.)

    def test_held_DW(self):
        self.assertAlmostEqual(dw_line(4.,.2,3.,.1),2.)
        self.assertAlmostEqual(dw_line(4.,.2,3.,.1,.05),2.5)
        with self.assertRaises(ValueError):
            dw_line(3.,.1,4.,.2)
        invalid = [r for r in self.rows["dw10"] if not r["labels"]]
        self.assertEqual([r["role"] for r in invalid],["stress"]*3)
        for r in self.rows["errors10"]:
            if r["method"]=="zero_DW" and r["observable"]=="Delta_S":
                self.assertFalse(r["uses_held_DW"] or r["labels"])
                self.assertGreater(abs(r["signed_error"]),2.e-4)

    def test_cancellation(self):
        r, = [r for r in self.rows["terms12"] if r["observable"]=="R"]
        self.assertLess(abs(r["signed_error"]),3.e-5)
        self.assertGreater(r["sum_abs"],1.e-3)
        t, = [r for r in self.rows["tangent12"] if r["tag"]=="high2"]
        self.assertLess(abs(t["dgF"]),2.e-5)
        self.assertGreater(abs(t["at_final_dDelta_S"]),2.e-5)

    def test_omitted_work(self):
        jt,all_=([r for r in self.rows["omitted12"] if r["channel"]==k] for k in ("JT","all"))
        self.assertAlmostEqual(jt[0]["omitted_h"],42.04444,5)
        self.assertAlmostEqual(jt[1]["fraction"],.424679,6)
        self.assertGreater(all_[0]["original_h"],jt[0]["original_h"])
        self.assertLess(all_[0]["omitted_h"],all_[1]["omitted_h"])


if __name__=="__main__":
    unittest.main()
