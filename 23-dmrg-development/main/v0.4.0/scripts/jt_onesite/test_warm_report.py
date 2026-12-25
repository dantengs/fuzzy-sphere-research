"""Negative controls for the frozen three-size campaign. Uses no solver."""
from copy import deepcopy
import unittest

from warm_report import allocations,pair_rows,read_all,tracks,validation


class Review(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.r=read_all()

    def test_keep_all_runs_but_count_each_control_once(self):
        jobs=list(allocations(self.r))
        self.assertEqual([x["unique_workers"] for x in jobs],[6,6,4])
        self.assertEqual(len(list(pair_rows(self.r))),5)
        self.assertEqual(len(list(tracks(self.r))),20)
        first,last=self.r[0],self.r[-1]
        self.assertEqual(set(first["variants"]),{"22r","22k"})
        self.assertEqual(set(last["variants"]),{"22r"})

    def test_missing_sector_and_wrong_energy_have_independent_flags(self):
        v=self.r[1]["variants"]["22k"]
        self.assertTrue(v["tests"]["t_labels"])
        self.assertFalse(v["tests"]["t_physical"])
        self.assertGreater(abs(v["by_role"]["t"]["delta"]["E"]),1e-6)
        self.assertFalse(v["support"])
        self.assertEqual([v["sectors"][r+"_strict"]["removed"] for r in "jt"],[281,301])
        self.assertTrue(self.r[1]["variants"]["22r"]["support"])

    def test_no_missing_or_selected_results(self):
        self.assertRaises(ValueError,validation,self.r[1:])
        self.assertRaises(ValueError,validation,self.r[::-1])
        for field in ("material","peak_ok","physics","support"):
            altered=deepcopy(self.r)
            item=altered[1]["variants"]["22k"]
            item[field]=not item[field]
            self.assertRaises(ValueError,validation,altered)

    def test_no_missing_qr_or_peak_addition(self):
        for field in ("wall_s","peak_gib"):
            altered=deepcopy(self.r)
            item=altered[-1]["variants"]["22r"]["points"]["22r"]["total"]
            item[field]+=0.5
            self.assertRaises(ValueError,validation,altered)


if __name__=="__main__":
    unittest.main()
