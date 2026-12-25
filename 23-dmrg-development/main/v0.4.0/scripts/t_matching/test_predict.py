"""Read-only prediction tests, including deliberate misuse of the two endpoints."""
import sys
import unittest

from deploy import confirm_gate
from predict import (DMRG, LEVELS, digest, evaluate, fitted, match, prereqs, public,
                     replace_t, rows)


class TestProposal(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.files = {}
        cls.lo, cls.hi = [public(k, g, cls.files) for k, g in zip(("lo", "hi"), match.ENDS[10])]
        cls.pair = cls.lo["final"], cls.hi["final"]

    def test_channel_identity(self):
        p = self.pair[0]
        q = replace_t(p, p["energy"]["stress"]+1.e-4, p["slope"]["stress"]-.0001)
        self.assertEqual(p["Delta_S"], q["Delta_S"])
        self.assertAlmostEqual(q["F"]-p["F"], 2.e-4, 13)
        self.assertAlmostEqual(q["dF"]-p["dF"], -2.e-4, 13)
        self.assertAlmostEqual(q["R"]-p["R"], 2.e-4/p["gap_J"], 13)

    def test_bracket(self):
        p = fitted(self.pair)
        self.assertTrue(p["eligible"])
        self.assertLess(abs(p["root"]-p["independent"]), 2.e-13)
        self.assertLess(abs(p["predicted"]["R"]), 1.e-12)
        self.assertFalse(fitted([self.pair[0], self.pair[0]])["eligible"])
        with self.assertRaises(ValueError):
            evaluate(self.pair, self.pair[0]["g"]-.0001)
        with self.assertRaises(ValueError):
            fitted(self.pair[::-1])

    def test_inputs(self):
        self.assertIn("fsdmrg.ed", sys.modules)
        self.assertIsNone(sys.modules["fsdmrg.ed"])
        self.assertTrue(all(k.split("/")[0] in ("lo", "hi", "inputs.sha256") for k in self.files))
        self.assertTrue(all(digest(DMRG/k) == h for k, h in self.files.items()))
        with self.assertRaises(ValueError):
            public("hi", self.pair[0]["g"], {})
        with self.assertRaises((ValueError, FileNotFoundError)):
            confirm_gate("confirm", {"proposal_sha256": "0"*64})

    def test_warm(self):
        prereq, (fwd, rev) = prereqs()
        self.assertLess(max(prereq["N6_max_abs"].values()), 1.e-8)
        with self.assertRaises(ValueError):
            rows(self.lo, fwd)
        first, second = rows(self.hi, fwd), rows(self.hi, rev)
        for level in LEVELS:
            for method in ("ab", "spin"):
                a, b = first[level][method], second[level][method]
                self.assertLess(abs(a["R"]-b["R"]), 1.e-9)
                self.assertEqual(a["Delta_S"], self.hi[level]["Delta_S"])


if __name__ == "__main__":
    unittest.main()
