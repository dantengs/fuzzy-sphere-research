"""Replay authentic small-N evidence and reject deliberately altered in-memory copies."""
import json
import unittest
from unittest.mock import patch

import review


class ReviewTest(unittest.TestCase):
    source = review.PROOFS/"transfer6-a-44752.tar.gz"

    def setUp(self):
        self.data = review.files_of(self.source.read_bytes())

    def change(self,path,modify):
        record = json.loads(self.data[path])
        modify(record)
        self.data[path] = json.dumps(record).encode()

    def rejected(self,why):
        with patch.object(review,"files_of",return_value=self.data):
            with self.assertRaisesRegex(ValueError,why):
                review.review(self.source)

    def test_originals(self):
        for filename in (self.source,review.PROOFS/"transfer8-a-44753.tar.gz"):
            result = review.review(filename)
            self.assertTrue(all(result["tests"].values()))
            self.assertFalse(result["candidate"])

    def test_changed_transfer(self):
        self.change("warm/spin/transfer.json",lambda d:d["measured"].update(E=14.))
        self.rejected("physical state changed")

    def test_earlier_generation(self):
        self.change("warm/ab/check.json",lambda d:d.update(generation=1))
        self.rejected("wrong measurement")

    def test_misidentified_sector(self):
        self.change("warm/spin/check.json",lambda d:d.update(target=[12,0,0,4]))
        self.rejected("wrong measurement")

    def test_unexpected_backend(self):
        self.change("warm/spin/solve-imports.json",
                    lambda d:d.update({"spin_dmrg.sweep":"elsewhere/sweep.py"}))
        self.rejected("wrong snapshot")

    def test_parent_hash(self):
        self.change("warm/ab/result.json",lambda d:d["identity"]["parent"].update(manifest="0"*64))
        self.rejected("child identity")

    def test_zero_noise(self):
        self.change("warm/spin/result.json",lambda d:d["identity"]["settings"].update(noise=1e-6))
        self.rejected("changed schedule")

    def test_operator_readout(self):
        self.change("warm/ab/check.json",lambda d:d["measured"].update(P=0.))
        self.rejected("wrong measurement")

    def test_real_n10_acceptance(self):
        first = review.review(review.PROOFS/"transfer10-a-44754.tar.gz")
        self.assertTrue(first["candidate"])
        self.assertEqual(first["order"],["ab","spin"])
        self.assertGreaterEqual(first["ratios"]["total"]["saving"],.2)
        self.assertLessEqual(first["ratios"]["total"]["peak_ratio"],1.1)

    def test_physical_cores(self):
        path = "logs/twarm-44752.out"
        self.data[path] = self.data[path].replace(b'"task": 16',b'"task": 32')
        self.rejected("wrong cores")


if __name__=="__main__":
    unittest.main()
