"""Check that a faster result cannot bypass physical, schedule or memory checks."""
from copy import deepcopy
import json
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parent))
import audit_step as audit


class Checks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.n=6
        name=audit.RUNS[cls.n]
        cls.tag,cls.job=name.split("-")
        cls.f=audit.unpack((audit.OUT/(name+".tar.gz")).read_bytes())
        cls.seal=audit.inputs(cls.f,cls.n,cls.tag,cls.job)
        cls.plan,cls.base=audit.parent(cls.seal,cls.n)
        cls.ticks,_,_=audit.times(cls.f,cls.n,cls.tag,cls.job)
        cls.samples=[audit.trial(cls.f,cls.n,cls.job,k,cls.seal,cls.plan,cls.base,cls.ticks)
                     for k in audit.PROFILES]

    def test_import_and_unbroken_history(self):
        rec=audit.read(self.f,"strict/pair/result")
        rec["transfer"]["initial_energy"][1]+=.1
        with self.assertRaisesRegex(ValueError,"import"):
            audit.transfer(rec,self.base["pair"][-1])
        damaged=dict(self.f)
        damaged["strict/pair/checkpoints/generation_00000002/COMPLETE"]=b"0"*64
        with self.assertRaisesRegex(ValueError,"generation"):
            audit.generations(damaged,"strict/pair",rec,"pair")

    def test_no_strict_round_relaxation_or_wrong_library(self):
        for role,key,change in (("current","result","threshold"),("pair","result","tolerance"),
                                ("pair","native","rect")):
            path="graduated/"+role+"/"+key
            d=audit.read(self.f,path)
            if key=="result":
                d["rows"][-1][change]=d["rows"][0][change]
            else:
                d[change]=0
            trial=dict(self.f)
            trial["logs/"+path+".json"]=json.dumps(d).encode()
            if key=="result":
                trial[f"logs/graduated/{role}/round-2.json"]=json.dumps(d["rows"][-1]).encode()
            with self.assertRaisesRegex(ValueError,"threshold|kernel"):
                audit.trial(trial,self.n,self.job,"graduated",self.seal,self.plan,self.base,self.ticks)

    def test_pairing_and_limits(self):
        def result():
            a,b=deepcopy(self.samples)
            for tracks,workers,point in (a,b):
                point["N"]=10
                for w in workers:
                    w.update(N=10,wall_s=100.,peak_gib=1.)
            for w in b[1]:
                w["wall_s"]=80.
            return a,b
        a,b=result()
        self.assertTrue(audit.compare(a,b)[1]["recommended"])
        for key in audit.LIMITS:
            a,b=result()
            b[0]["pair"][-1][key][1]+=1.e-4
            self.assertFalse(audit.compare(a,b)[1]["recommended"])
        a,b=result()
        b[1][2]["peak_gib"]=1.051
        self.assertFalse(audit.compare(a,b)[1]["recommended"])
        a,b=result()
        b[1][1]["wall_s"]=101.
        self.assertFalse(audit.compare(a,b)[1]["recommended"])
        b[1][1]["M"]+=1
        with self.assertRaisesRegex(ValueError,"crossed"):
            audit.compare(a,b)

    def test_swapped_workers(self):
        damaged=dict(self.f)
        k=f"logs/{self.job}-graduated-pair.json"
        damaged[k]=self.f[k.replace("graduated","strict")]
        with self.assertRaisesRegex(ValueError,"timing"):
            audit.times(damaged,self.n,self.tag,self.job)


if __name__=="__main__":
    unittest.main()
