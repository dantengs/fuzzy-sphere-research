"""Sensitivity and mixed-input checks using the public high endpoint only."""
from copy import deepcopy
import unittest

from confirm import contrasts, errors, margin
from predict import (TOL, public, replace_t, rows, review)


class TestCommonPoint(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        archive = review.review(review.PROOFS/"transfer10-a-44754.tar.gz", repo=True)
        hi = public("hi", .9441, {})
        main = rows(hi, archive)["final"]
        cls.data = {k: {"actual": v} for k, v in main.items()}

    def test_tolerance_interval(self):
        p = self.data["spin"]["actual"]
        lo, hi = margin(p)["T_energy_shift_interval"]
        for eps, passed in ((lo-1.e-7, False), (lo+1.e-7, True), (hi-1.e-7, True), (hi+1.e-7, False)):
            row = replace_t(p, p["energy"]["stress"]+eps, p["slope"]["stress"])
            self.assertEqual(margin(row)["accepted"], passed)

    def test_common_coordinate_only(self):
        p = self.data["ab"]["actual"]
        q = deepcopy(p)
        q["g"] += 1.e-12
        with self.assertRaises(ValueError):
            errors(p, q)
        swapped = deepcopy(self.data)
        swapped["ab"]["actual"]["energy"]["S"] += 1.e-8
        with self.assertRaises(ValueError):
            contrasts(swapped)

    def test_shift_and_scale(self):
        changes = contrasts(self.data)
        d = changes["spin_minus_ab"]
        self.assertEqual(d["Delta_S"], 0.)
        self.assertEqual(d["dDelta_S"], 0.)
        self.assertAlmostEqual(d["F"], 2*d["energy"]["stress"], 13)
        self.assertAlmostEqual(d["dF"], 2*d["slope"]["stress"], 13)
        self.assertEqual(d["acceptance_changes_at_fixed_tolerance"],
                         d["cutoff_interval_lower_inclusive"] <= TOL < d["cutoff_interval_upper_exclusive"])


if __name__ == "__main__":
    unittest.main()
