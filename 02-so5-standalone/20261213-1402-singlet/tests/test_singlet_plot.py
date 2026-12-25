"""Synthetic S1 fixtures only. No measurements, spectrum evaluation or fitting."""
import csv
from io import StringIO
import unittest

from validation import singlet_plot as sp


def encode(rows):
    f = StringIO()
    out = csv.DictWriter(f, fieldnames=list(rows[0]))
    out.writeheader()
    out.writerows(reversed(rows))
    return f.getvalue().encode("utf-8-sig")


class SingletPlot(unittest.TestCase):
    def setUp(self):
        self.small = [dict(n=3, slices=length, mode=mode, j=j, k=0, l=0, quantity="connected",
                           value=.1*j, se=.03, discrete=.11*j, continuous=.12*j)
                      for length, mode in ((192, "base"), (384, "base"), (384, "off"), (384, "strong"))
                      for j in range(17)]
        self.large = [dict(n=n, slices=384, j=j, k=0, c=j-8, se=1, weighted_two=j+1, disc=9,
                           top_chain_share=.4, top_field_share=.2, neg_mass=-8., pos_mass=j)
                      for n in (8, 12) for j in range(17)]

    def read(self):
        return sp.points(encode(self.small), encode(self.large))

    def test_filter_order_and_signed_values(self):
        self.small += [dict(self.small[0], **x) for x in
                       (dict(quantity="two"), dict(k=2), dict(l=2), dict(n=2))]
        self.large += [dict(self.large[0], k=2), dict(self.large[0], slices=192)]
        self.small[0]["se"] = None
        rows = self.read()
        self.assertEqual(len(rows), 102)
        self.assertEqual([r["j"] for r in rows], list(range(17))*6)
        self.assertIsNone(rows[0]["se"])
        self.assertEqual(rows[-1]["tau"], 1.28)
        self.assertEqual([r["c"] for r in rows[-17:]], list(range(-8, 9)))
        self.assertEqual(rows[-1]["top_field_share"], .2)

    def test_no_missing_time_or_duplicate(self):
        removed = self.small.pop()
        with self.assertRaisesRegex(ValueError, "six S1"):
            self.read()
        self.small.extend([removed, removed])
        with self.assertRaisesRegex(ValueError, "duplicate"):
            self.read()

    def test_component_and_reference_integrity(self):
        self.large[0]["neg_mass"] += .1
        with self.assertRaisesRegex(ValueError, "components"):
            self.read()
        self.large[0]["neg_mass"] = -8.
        self.small[-1]["discrete"] += 1
        with self.assertRaisesRegex(ValueError, "reference"):
            self.read()
