"""Local metadata tests. No numerical backend imports or cluster calls."""
from copy import deepcopy
import json
import unittest

import readout_report as r


class ReadoutTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = r.audit_all()
        cls.receipt = next(r.PROOFS.glob("*-44775.tar.gz"))
        cls.data = r.files_of(cls.receipt.read_bytes())
        cls.rev = json.loads(cls.data["revision.json"])
        cls.sample = json.loads(cls.data["mean/spin.json"])
        cls.original = r.review(next(r.WARM_PROOFS.glob("*-44754.tar.gz")))["spin"]

    def test_checked_tables(self):
        for k,v in r.tables(self.rows).items():
            self.assertEqual((r.PROOFS/k).read_bytes(),v.encode())
        self.assertEqual([row["job"] for row in self.rows if not row["passed"]],["44770"])

    def test_scope(self):
        self.assertEqual(set(r.EXPECTED.values()),{6,8,10})
        self.assertEqual(set(self.sample["values"]),{"H","P","L2","C2"})
        self.assertFalse(any("residual" in k for k in self.sample))
        self.assertIn("H_residual",self.original["measured"])
        self.assertEqual(self.rows[-1]["order"],["spin","ab"])

    def test_corrupt_observables(self):
        for name in ("norm","after","H","P","slope","L2","C2"):
            with self.subTest(name=name), self.assertRaises(ValueError):
                m = deepcopy(self.sample)
                if name in ("norm","after","slope"):
                    m[name] += 2*r.TOL
                else:
                    m["values"][name] += 2*r.TOL
                    m["slope"] = -m["values"]["P"]
                    m["error"][name] = m["values"][name]-self.original["measured"][name]
                r.physical(m,self.original)

    def test_changed_input_or_threading(self):
        data = self.data.copy()
        data["inputs.sha256"] = data["inputs.sha256"].split(b"\n",1)[1]
        with self.assertRaises(ValueError):
            r.sources(data,self.rev,False)
        data = self.data.copy()
        key = "logs/mean-44775.out"
        data[key] = data[key].replace(b"NATIVE_THREADS 8",b"NATIVE_THREADS 16")
        with self.assertRaises(ValueError):
            r.allocation(data,"44775",10,["ab","spin"],r.REDUCED)

    def test_different_manifest(self):
        m = deepcopy(self.sample)
        parent = deepcopy(m["parent"])
        m["parent"]["spin"]["manifest"] = "0"*64
        data = {**self.data,"mean/spin.json":json.dumps(m).encode()}
        t = json.loads(data["logs/44775-spin.json"])
        with self.assertRaisesRegex(ValueError,"wrong endpoint"):
            r.track(data,"44775",self.rev,"spin",t,r.sources(data,self.rev,False),parent,self.original)

    def test_preserve_rejection_and_reverse_gate(self):
        for row in (0,2):
            with self.assertRaises(ValueError):
                r.sequence(self.rows[:row]+self.rows[row+1:])
        rows = deepcopy(self.rows)
        rows[-2]["spin"]["readout_speedup"] = 1.249
        with self.assertRaisesRegex(ValueError,"reverse without qualifying trial"):
            r.sequence(rows)


if __name__=="__main__":
    unittest.main()
