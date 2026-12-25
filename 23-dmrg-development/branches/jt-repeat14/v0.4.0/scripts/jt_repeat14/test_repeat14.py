"""Small replay and negative tests on actual Slurm receipts, with no numerical backend."""
import json
import math
import unittest

import replay14 as audit
from fixed import PROOFS,state_gate


class Stability(unittest.TestCase):
    def test_two_eligible_pairs_required(self):
        row = dict(dot=2,E=5e-5,M=16000,L2=6.,C2=0.)
        previous = dict(row,E=0.)
        for impl in (audit.gate,state_gate):
            self.assertTrue(impl("t",row,previous)["stable"])
            for prev in (None,dict(previous,dot=1),dict(previous,M=8000)):
                self.assertIsNone(impl("t",row,prev)["drift"])
                self.assertFalse(impl("t",row,prev)["stable"])
            for bad in (dict(row,E=math.nextafter(5e-5,1.)),dict(row,dot=1),
                        dict(row,C2=.01),dict(row,L2=5.989)):
                self.assertFalse(impl("t",bad,previous)["stable"])

    def test_duration(self):
        self.assertEqual(audit.seconds("1-01:02:03"),90123)


class Replay(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.raw = (PROOFS/audit.FILES["six"]).read_bytes()
        cls.files = audit.files_of(cls.raw)
        cls.alloc,cls.logs,cls.staged = audit.job_inputs(cls.files,"44814","six",False)

    def test_smoke(self):
        x = audit.audit("six",raw=self.raw)
        for tag,trace in x["tracks"].items():
            expected = [2,2] if tag[1]=="a" else [1,2,2]
            hist = trace["history"]
            self.assertEqual([row["dot"] for row in hist],expected)
            self.assertIsNone(hist[0]["drift"])
            self.assertTrue(trace["final"]["stable"])
            self.assertEqual(hist[0]["noise"],[1e-7,0.])
            self.assertTrue(all(row["noise"]==[0.,0.] for row in hist[1:]))
            self.assertTrue(all(row["Ndav"]>0 for row in hist))
        j,t = [x["B_minus_A"][role]["final"] for role in "jt"]
        change = audit.joint(x["tracks"])["B_minus_A"]["jt_response"]
        self.assertAlmostEqual(change["F"],2*t["E"]-3*j["E"],places=12)
        self.assertAlmostEqual(change["dF"],2*t["slope"]-3*j["slope"],places=12)
        self.assertEqual([n for n,b in audit.products(dict(six=x)) if b],
                         ["summary.json","tracks.csv","rounds.csv"])

    def test_wrong_slot(self):
        bad = self.files.copy()
        key = "logs/44814.final"
        bad[key] = bad[key].replace(b"JobState=COMPLETED",b"JobState=FAILED")
        with self.assertRaisesRegex(ValueError,"Slurm"):
            audit.job_inputs(bad,"44814","six",False)

    def test_changed_schedule(self):
        for flag in ("1.00e-07","1.00e-14"):
            log = self.logs["jb"].replace(flag,"1.00e-10")
            with self.assertRaisesRegex(ValueError,"changed noise"):
                audit.track(self.files,"jb","six",self.alloc,log,self.staged)

    def test_bad_transfer(self):
        bad = self.files.copy()
        for key in ("runs/ja/result.json","runs/ja/transfer.json"):
            body = json.loads(bad[key])
            body.get("transfer",body)["measured"]["E"] += .0001
            bad[key] = json.dumps(body).encode()
        with self.assertRaisesRegex(ValueError,"changed fixed state"):
            audit.track(bad,"ja","six",self.alloc,self.logs["ja"],self.staged)

    def test_incomplete_checkpoint(self):
        bad = self.files.copy()
        bad["runs/tb/checkpoints/generation_00000002/COMPLETE"] = b"0"*64
        with self.assertRaisesRegex(ValueError,"checkpoint"):
            audit.track(bad,"tb","six",self.alloc,self.logs["tb"],self.staged)


if __name__=="__main__":
    unittest.main()
