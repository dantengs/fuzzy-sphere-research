"""Synthetic curves with known windows and gaps at each projection length."""
import json
from pathlib import Path
import unittest

import numpy as np

from frontend import config, design, protocol, rng


def curve(gap, start=0, stop=8):
    times = np.arange(1,9)/4
    slopes = gap+np.array([0,-.002,-.001,.001,.002])
    values = np.exp(-slopes[:,None]*times).astype(complex)
    values[:,:start] = 0
    values[:,stop:] = 0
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
                    pilot_deeper=dict(current_J=curve(1,stop=3),tensor_T=curve(1,4,7),dJ=curve(2)))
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

    def test_n12_full_grid_across_all_controls(self):
        root = Path(__file__).resolve().parents[1]/"configs"
        base = protocol.load(root/"blind_n12.json")
        rules = protocol.load(root/"rules"/"blind_n12.json")
        protocol.check_rules(rules)
        pilot = design.pilot_configs(base,rules)["pilot"]
        self.assertEqual((pilot["n"],pilot["g"],pilot["slices"],pilot["dt"]),(12,1,344,.04))
        self.assertEqual(pilot["pairs"][-1],[154,190])
        for depth in (1,2):
            chosen = dict(dJ=dict(depth=depth,status="PASS",indices=[5,6,7]))
            prod = design.production_configs(base,rules,chosen)
            self.assertEqual(len(prod),6)
            length = 344 + 2*depth*rules["padding"]
            for label in ("hot","cold"):
                a,b,c = (prod[grid+"_"+label] for grid in ("base","half","deep"))
                self.assertEqual((a["slices"],b["slices"],c["slices"]),
                                 (length,2*length,length+2*rules["padding"]))
                self.assertEqual(b["pairs"],[[2*i,2*j] for i,j in a["pairs"]])
                for cfg in (a,b,c):
                    grid = [(j-i)*cfg["dt"] for i,j in cfg["pairs"]]
                    self.assertEqual(grid,[.08*i for i in range(1,19)])
        with self.assertRaisesRegex(ValueError,"no passing"):
            design.production_configs(base,rules,dict(dJ=dict(depth=1,status="NO_PLATEAU",indices=[])))

    def test_short_pair_cannot_override_conflicting_deeper_fit(self):
        data = {name:dict(dJ=curve(1)) for name in self.pilots}
        data["pilot_deeper"]["dJ"] = curve(2)
        row = design.choose(data,self.pilots,self.rules)["dJ"]
        self.assertEqual(row["status"],"NO_PLATEAU")
        self.assertEqual(row["candidates"][0]["comparisons"][0]["veto"],"DEEPER_MISMATCH")

    def test_tie_and_no_plateau(self):
        data = {name:dict(dJ=curve(1)) for name in self.pilots}
        data["pilot"]["dJ"] = curve(1,2)
        result = design.choose(data,self.pilots,self.rules)
        self.assertEqual(result["dJ"]["depth"],1)
        self.assertEqual(result["dJ"]["indices"],[5,6,7])
        self.assertEqual(result["dJ"]["conflicts"],[])
        prod = design.production_configs(self.base,self.rules,result)
        self.assertEqual(prod["base_hot"]["slices"],20)
        data["pilot_deep"]["dJ"] = curve(2)
        result = design.choose(data,self.pilots,self.rules)
        self.assertEqual(result["dJ"]["status"],"NO_PLATEAU")
        with self.assertRaisesRegex(ValueError,"no passing"):
            design.production_configs(self.base,self.rules,result)

    def test_two_exponential_plateaus(self):
        root = Path(__file__).resolve().parents[1]
        base = json.loads((root/"configs"/"blind_smoke.json").read_text())
        rules = json.loads((root/"tests"/"blind_rules.json").read_text())
        k = [1,2,3,5,10,15,20,30,40,50,60,70,80]
        base.update(slices=200,pairs=[[100-i,100+i] for i in k])
        t = 2*base["dt"]*np.array(k)
        pilots = design.pilot_configs(base,rules)
        generator = np.random.default_rng(0)
        data = {}
        for name in pilots:
            x = (np.exp(-3*t)+.01*np.exp(-.3*t))*(1+.002*generator.standard_normal((4,len(t))))
            data[name] = dict(dJ=np.vstack([x.mean(0),(x.sum(0)-x)/3]))
        result = design.choose(data,pilots,rules)["dJ"]
        json.dumps(result,allow_nan=False)
        self.assertEqual(result["status"],"NO_PLATEAU")
        self.assertEqual(result["indices"],[])
        self.assertEqual([c["point"] for c in result["conflicts"]],list(pilots))
        for conflict in result["conflicts"]:
            self.assertGreater(conflict["excess"],2.5)
            point = conflict["point"]
            gaps = []
            for window in conflict["windows"]:
                x = data[point]["dJ"][:,window]
                gaps.append((-np.diff(np.log(x),axis=1)/np.diff(t[window])).mean(axis=1))
            self.assertAlmostEqual(gaps[0][0],2.96,delta=.01)
            self.assertAlmostEqual(gaps[1][0],.30,delta=.01)
            diff = gaps[0]-gaps[1]
            self.assertAlmostEqual(conflict["delta"],diff[0])
            self.assertAlmostEqual(conflict["se"],np.sqrt(3)*np.std(diff[1:]))

    def test_paired_conflict_in_one_pilot_and_roundoff(self):
        # The slope noise cancels exactly. Independent-window SE would miss this.
        data = {p:dict(dJ=curve(1),dT=curve(1)) for p in self.pilots}
        data["pilot"]["dT"] = curve(2)
        for ch,gap,shift in (("dJ",2,.001),("dT",1,1e-14)):
            x = curve(gap)
            x[:,3:5] = 0
            x[:,5:] *= np.exp(-shift*np.arange(6,9)/4)
            data["pilot_deeper"][ch] = x
        result = design.choose(data,self.pilots,self.rules)
        self.assertEqual(result["dJ"]["status"],"NO_PLATEAU")
        conflict, = result["dJ"]["conflicts"]
        self.assertEqual(conflict["point"],"pilot_deeper")
        self.assertEqual(conflict["windows"],[[0,1,2],[5,6,7]])
        self.assertAlmostEqual(conflict["delta"],-.001)
        self.assertLess(conflict["se"],1e-13)
        self.assertEqual(result["dT"]["conflicts"],[])
        self.assertEqual(result["dT"]["depth"],2)
        self.assertEqual(result["dT"]["indices"],[5,6,7])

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
