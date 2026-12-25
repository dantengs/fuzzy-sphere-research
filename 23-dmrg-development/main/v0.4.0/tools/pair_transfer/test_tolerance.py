"""Tolerance comparisons must not weaken the original paired-transfer checks."""
import json
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parent))
from audit_tolerance import OUT,RUNS,decisions,inspect,pairs
from audit_transfer import unpack
from compare import local
from test_report import Copy


class Checks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        path=OUT/(RUNS[0]+".tar.gz")
        cls.path=path
        cls.files=unpack(path.read_bytes())
        cls.job,cls.workers,cls.rounds=inspect(path,tolerances=True)

    def test_baseline(self):
        diff=list(pairs(self.workers,self.rounds))
        self.assertEqual([r["first_tol"] for r in diff],[1.e-7,1.e-6])
        self.assertTrue(all(r["physics"] and r["memory"] for r in diff))

    def test_reject_wrong_family(self):
        with self.assertRaises(ValueError):
            inspect(self.path)

    def test_reject_non_strict_confirmation(self):
        step=json.loads(self.files["logs/y3/generation_00000004.json"])["history"][-1]
        step["records"][0]["residual"][1]=1.e-8
        with self.assertRaisesRegex(ValueError,"bad local solve"):
            local(step,6,256,"left")
        local(step,6,256,"left",1.e-6)

    def test_reject_forged_tolerance(self):
        files=dict(self.files)
        for key in ("config","result"):
            path="logs/y3/"+key+".json"
            d=json.loads(files[path])
            d.get("identity",d)["first_tol"]=1.e-5
            files[path]=json.dumps(d).encode()
        with self.assertRaisesRegex(ValueError,"solver settings"):
            inspect(Copy(files),tolerances=True)

    def test_memory_rejection(self):
        q=[dict(first_tol=t,N=n,physics=True,memory=False,wall_saving=.5,baseline_s=2.,trial_s=1.,
                peak_ratio=1.07,final_slope=0.,final_energy=0.,final_L2=0.)
           for t in (1.e-7,1.e-6) for n in (6,8,10,10)]
        self.assertTrue(all(not x["qualified"] for x in decisions(q)))
        for x in q:
            x["memory"]=True
            x["peak_ratio"]=1.
        self.assertTrue(all(x["qualified"] for x in decisions(q)))
        q[-1]["physics"]=False
        self.assertFalse(list(decisions(q))[-1]["qualified"])

    def test_first_round_is_not_a_decision(self):
        a=[dict(r) for r in self.rounds]
        for r in a:
            if r["mode"]=="x2" and not r["stable"]:
                r["energy1"]+=.004
        d=list(pairs(self.workers,a))[0]
        self.assertGreater(d["first_energy"],.003)
        self.assertTrue(d["physics"])


if __name__=="__main__":
    unittest.main()
