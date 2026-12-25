"""Offline synthetic identity and comparison tests. No solver imports."""
from copy import deepcopy
import unittest

from design import HERE, LIMIT, METHODS, frozen, pair_test, read, transfer


class TransferTest(unittest.TestCase):
    def setUp(self):
        self.old = dict(E=2.,slope=-3.,L2=6.,C2=0.,norm=1.)
        self.new = dict(self.old,E=2.-3.*0.0004)

    def test_fixed_parent(self):
        result = transfer(self.old,.9437,self.new,.9441)
        self.assertLess(max(map(abs,result["difference"].values())),1e-14)

    def test_refuse_contamination(self):
        for key in self.old:
            bad = dict(self.new,**{key:self.new[key]+1e-5})
            with self.assertRaises(ValueError):
                transfer(self.old,.9437,bad,.9441)
        with self.assertRaises(ValueError):
            transfer(self.old,.9437,self.old,.9437)

    def test_distinguish_drift_and_bias(self):
        pair = {k:dict(rows=[dict(self.new),dict(self.new)]) for k in METHODS}
        self.assertTrue(all(pair_test(pair,[self.new]).values()))
        for k,v in LIMIT.items():
            data = deepcopy(pair)
            data["spin"]["rows"][0][k] += 1.01*v
            self.assertFalse(pair_test(data)["spin_drift"])
        for method in METHODS:
            for r in pair[method]["rows"]:
                r["E"] += 0.001
        self.assertTrue(pair_test(pair)["cross"])
        self.assertFalse(pair_test(pair,[self.new])["ab_old"])

    def test_public_parent_seals(self):
        self.assertEqual(frozen(HERE.parents[1]/"results_cluster/spin5_t"),
                         read(HERE/"parents.json"))


if __name__=="__main__":
    unittest.main()
