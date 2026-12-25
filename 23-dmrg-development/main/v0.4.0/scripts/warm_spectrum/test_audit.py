"""Mutate archived cold-start metadata in memory to exercise the offline gates."""
from copy import deepcopy
import json
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parent))
import audit_confirm as c
import audit_ladder as ladder


class Cold(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.n=6
        cls.tag,cls.job=c.CASES[0].split("-")
        path=c.OUT/(c.CASES[0]+".tar.gz")
        cls.files=c.unpack(path.read_bytes())
        cls.p=json.loads(cls.files["logs/cold/plan.json"])

    def test_point_and_locks(self):
        self.assertAlmostEqual(c.locked_prediction()["Delta_S"],2.8312076719705583)
        for update in (dict(g=.861),dict(spectral_gate=False),dict(parent="old")):
            with self.assertRaises(ValueError):
                c.check_plan(dict(self.p,**update),self.n,self.files)
        with self.assertRaises(ValueError):
            c.sources(dict(self.files,job=b"new"),self.n,self.tag)

    def test_qn_and_order(self):
        for role,key,value in (("pair","energy",[4.,1.]),("stress","L2",[6.011]),
                              ("current","noise",[1e-4,0.]),("current","C2",[float("nan")])):
            rows=json.loads(self.files[f"logs/cold/{role}/result.json"])["rows"]
            rows[-1][key]=value
            with self.assertRaises(ValueError):
                c.plan_row(role,self.p,rows,len(rows)-1)

    def test_history_and_manifest(self):
        f=dict(self.files)
        key="logs/cold/pair/result.json"
        rec=json.loads(f[key])
        rec["records"][0]["records"][0]["residual"][1]=2e-9
        f[key]=json.dumps(rec).encode()
        with self.assertRaisesRegex(ValueError,"local solve"):
            c.track(f,"pair",self.p,self.job)
        f=dict(self.files)
        last=max(k for k in f if k.startswith("cold/stress/checkpoints/") and k.endswith("/COMPLETE"))
        f[last]=b"0"*64
        with self.assertRaisesRegex(ValueError,"unsealed"):
            c.track(f,"stress",self.p,self.job)

    def test_guard(self):
        key="logs/cold/guard-current.json"
        g=json.loads(self.files[key])
        for field,value in (("cpus",[0,0,1,1]),("counters",dict(forbidden=1))):
            with self.assertRaisesRegex(ValueError,"guard"):
                c.allocation({**self.files,key:json.dumps(dict(g,**{field:value})).encode()},
                             self.job,self.tag,self.n)

    def test_seed_and_schedule_are_separate(self):
        path=ladder.OUT/"la6a-44913.tar.gz"
        bill,workers,tracks,_=ladder.records(path,6)
        rows=list(ladder.differences(bill,workers,tracks))
        self.assertEqual([x["comparison"] for x in rows],["schedule_a","schedule_b","basis_fixed","basis_raised"])
        self.assertTrue(all(w["eligible"] for w in workers.values()))
        self.assertTrue(all(not r["energy_equivalent"] for r in rows[:2]))
        self.assertTrue(rows[2]["energy_equivalent"])
        altered=deepcopy(tracks)
        altered["fixed_a"][-1]["slope"][1]+=1.e-4
        self.assertFalse(list(ladder.differences(bill,workers,altered))[2]["energy_equivalent"])


if __name__=="__main__":
    unittest.main()
