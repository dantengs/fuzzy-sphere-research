"""Synthetic curves with known windows and gaps at each projection length."""
import json
from pathlib import Path
import unittest

import numpy as np

from frontend import config, design, rng


def curve(gap, start=0):
    times = np.arange(1,9)/4
    slopes = gap+np.array([0,-.002,-.001,.001,.002])
    values = np.exp(-slopes[:,None]*times).astype(complex)
    values[:,:start] = 0
    return values


class DesignTests(unittest.TestCase):
    def setUp(self):
        base = json.loads((Path(__file__).resolve().parents[1]/"configs"/"tiny.json").read_text())
        self.base = dict(base,slices=16,dt=.125,chain_id=7,init_mode="zeros",
                         pairs=[[8-i,8+i] for i in range(1,9)])
        self.rules = dict(window=3,padding=2,z=2,min_snr=5,max_relative_se=.1,warmup=6,block_length=9)
        self.pilots = design.pilot_configs(self.base,self.rules)

    def test_bad_pilot_grids(self):
        for changes in (dict(slices=15,pairs=[[7,8],[6,9],[5,10]]),
                        dict(pairs=[[8,8],[7,9],[6,10]]),dict(pairs=[[7,9],[5,11],[6,10]]),
                        dict(pairs=[[6,8],[8,10],[6,10]]),dict(pairs=[[7,9],[6,10]]),
                        dict(chain_id=-1)):
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                design.pilot_configs(dict(self.base,**changes),self.rules)

    def test_independent_windows_and_deep_majority(self):
        data = dict(pilot=dict(current_J=curve(2),tensor_T=curve(2),dJ=curve(1,3)),
                    pilot_deep=dict(current_J=curve(1),tensor_T=curve(1),dJ=curve(1)),
                    pilot_deeper=dict(current_J=curve(1),tensor_T=curve(1,4),dJ=curve(2)))
        result = design.choose(data,self.pilots,self.rules)
        json.dumps(result,allow_nan=False)
        self.assertEqual({v["depth"] for v in result.values()},{2})
        self.assertEqual(result["current_J"]["indices"],[0,1,2])
        self.assertEqual(result["tensor_T"]["indices"],[4,5,6])
        self.assertEqual(result["dJ"]["status"],"NO_PLATEAU")
        self.assertEqual(result["dJ"]["indices"],[])
        candidates = result["dJ"]["candidates"]
        self.assertEqual(len(candidates),6)
        self.assertEqual(candidates[0]["comparisons"][0]["status"],"FIT_FAILED")
        self.assertEqual(candidates[3]["times"],[1.,1.25,1.5])
        self.assertEqual([c["status"] for c in candidates[3]["comparisons"]],["PASS","GAP_MISMATCH"])
        self.assertAlmostEqual(candidates[3]["fits"]["pilot_deeper"]["gap"],2)
        prod = design.production_configs(self.base,self.rules,result)
        self.assertEqual([c["slices"] for c in self.pilots.values()],[16,20,24])
        self.assertTrue(all(c["init_mode"]=="gaussian" for c in self.pilots.values()))
        self.assertEqual(self.base["init_mode"],"zeros")
        self.assertEqual(self.base["chain_id"],7)
        streams = set()
        for name,cfg in {**self.pilots,**prod}.items():
            config.validate(cfg)
            self.assertEqual(cfg["chain_id"],0)
            self.assertIn(name,cfg["task_id"])
            streams.add(rng.initial_state(cfg["root_seed"],cfg["task_id"],0).tobytes())
        self.assertEqual(len(streams),9)
        for grid,length,dt in (("base",24,.125),("half",48,.0625),("deep",28,.125)):
            for label,mode in (("hot","gaussian"),("cold","zeros")):
                p = prod[f"{grid}_{label}"]
                self.assertEqual((p["slices"],p["dt"],p["init_mode"]),(length,dt,mode))
                self.assertEqual((p["warmup"],p["block_length"]),(6,9))
                self.assertTrue(all(a+b==length for a,b in p["pairs"]))
                self.assertEqual([(b-a)*dt for a,b in p["pairs"]],[.25,.5,.75,1.25,1.5,1.75])

    def test_tie_and_no_plateau(self):
        data = {name:dict(dJ=curve(1)) for name in self.pilots}
        data["pilot"]["dJ"] = curve(1,2)
        result = design.choose(data,self.pilots,self.rules)
        self.assertEqual(result["dJ"]["depth"],1)
        self.assertEqual(result["dJ"]["indices"],[2,3,4])
        prod = design.production_configs(self.base,self.rules,result)
        self.assertEqual(prod["base_hot"]["slices"],20)
        data["pilot_deep"]["dJ"] = curve(2)
        result = design.choose(data,self.pilots,self.rules)
        self.assertEqual(result["dJ"]["status"],"NO_PLATEAU")
        with self.assertRaisesRegex(ValueError,"no passing"):
            design.production_configs(self.base,self.rules,result)

    def test_independent_error_boundary(self):
        a = dict(status="PASS",gap=100.,se=3.)
        b = dict(status="PASS",gap=110.,se=4.)
        self.assertEqual(design.compare_gaps(a,b,2),dict(status="PASS",delta=10.,se=5.))
        self.assertEqual(design.compare_gaps(a,b,1.9)["status"],"GAP_MISMATCH")

    def test_mismatched_inputs(self):
        data = {name:dict(dJ=curve(1)) for name in self.pilots}
        wrong = dict(self.pilots,pilot_deep=self.pilots["pilot_deeper"])
        with self.assertRaisesRegex(ValueError,"inconsistent"):
            design.choose(data,wrong,self.rules)
        with self.assertRaisesRegex(ValueError,"channels"):
            design.choose(dict(data,pilot=dict(dT=curve(1))),self.pilots,self.rules)
        with self.assertRaisesRegex(ValueError,"column"):
            design.choose(dict(data,pilot=dict(dJ=curve(1)[:,:-1])),self.pilots,self.rules)
        passing = dict(status="PASS",depth=1,indices=[0,1,2])
        for bad in (dict(depth=2),dict(indices=[-1,0,1]),dict(indices=[1,2,4]),
                    dict(indices=[6,7,8]),dict(indices=[0,1]),dict(status="NO_PLATEAU")):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                design.production_configs(self.base,self.rules,dict(dJ=passing,dT=dict(passing,**bad)))
