"""Real DMRG records and analytic invariants, with no additional diagonalization."""
from copy import deepcopy
from decimal import Decimal as D,localcontext
import sys
import unittest

sys.modules["fsdmrg.ed"]=None
from decision import TARGET,assemble,classify
from inputs import BASE,SNAP,OUT,RAW,members,snapshot
from evidence import spectra
from report import decompose,point,projection,run12,tables
from inspect_point import inspect
from match import summary


class Decisions(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tracks=run12("final")
        cls.caps={"pair":3000,"current":8000,"stress":8000}

    def test_real_rounds_and_auxiliary_energy(self):
        checks,p=point(self.tracks,self.caps)
        self.assertTrue(all(s["quiet"] and s["eligible"] for s in checks.values()))
        self.assertAlmostEqual(p["Delta_S"],2.8162957585022794)
        tracks=deepcopy(self.tracks)
        tracks["stress"][-1]["energy"][0]=tracks["stress"][-1]["aux"]
        self.assertRaisesRegex(ValueError,"physical energy",point,tracks,self.caps)

    def test_label_drift_and_noise_are_separate(self):
        rows=deepcopy(self.tracks["pair"])
        rows[-1]["L2"][1]=.01
        self.assertEqual(classify("pair",rows,3000)["action"],"check_cap")
        rows[-1]["L2"][1]=.00999
        self.assertTrue(classify("pair",rows,3000)["eligible"])
        rows[-1]["L2"][1]=.2
        # A mixture with 90% L=0 and 10% L=1 saturates the fixed-Lz bound.
        self.assertAlmostEqual(classify("pair",rows,3000)["leak_limit"][1],.1)
        rows[-1]["noise"]=[1e-7,0.]
        self.assertEqual(classify("pair",rows,3000)["action"],"strict_return")

    def test_no_convergence_across_caps_or_one_site(self):
        rows=deepcopy(self.tracks["current"])
        self.assertEqual(classify("current",rows,12000)["action"],"next_cap")
        for change in ({"dot":1},{"M":4000}):
            prior=dict(rows[0],**change)
            q=classify("current",[prior,rows[1]],8000)
            self.assertIsNone(q["drift"])
            self.assertFalse(q["eligible"])
        rows[-1]["sweeps"]+=2
        self.assertRaisesRegex(ValueError,"nonconsecutive",classify,"current",rows,8000)

    def test_refuse_uncertified_terminal(self):
        for change in ({"stable":False},{"stable":None},{"action":"unresolved"}):
            tracks=deepcopy(self.tracks)
            tracks["stress"][-1].update(change)
            self.assertIsNone(point(tracks,self.caps)[1])

    def test_noisy_reference_endpoint_or_invalid_norm(self):
        rows=deepcopy(self.tracks["current"])
        rows[-2]["noise"]=[1e-7,0.]
        self.assertTrue(classify("current",rows,8000)["eligible"])
        rows[-2]["noise"]=[0.,1e-7]
        self.assertFalse(classify("current",rows,8000)["eligible"])
        for change in ({"noise":[0.]},{"norm":.9},{"sweeps":3}):
            with self.assertRaises(ValueError):
                classify("current",[dict(rows[-1],**change)],8000)

    def test_unmatched_or_malformed(self):
        for change in ({"g":1.5},{"slope":[float("inf")]},{"energy":[1.]},
                       {"energy":[20.,19.]},{"L2":[-1.,0.]},{"drift":0.1}):
            data=deepcopy(self.tracks)
            data["pair"][-1].update(change)
            with self.assertRaises(ValueError):
                assemble(data,self.caps)
        q=deepcopy(self.tracks)
        q["current"][-1]["C2"]=[3.5]
        checks,p=point(q,self.caps)
        self.assertEqual(checks["current"]["action"],"check_sector")
        self.assertIsNone(p)


class Evidence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.files=members(RAW.read_bytes())
        cls.snap=snapshot((OUT/SNAP).read_bytes())
        cls.tracks,cls.costs=spectra(cls.files,cls.snap)

    def test_reject_incomplete_states(self):
        rows=tables()
        self.assertEqual(len(rows["costs"]),6)
        self.assertNotIn("original",{r["name"] for r in rows["points"]})
        self.assertEqual({r["N"] for r in rows["points"]},{12,14})
        partial=[r for r in rows["returns"] if r["N"]==16]
        self.assertEqual(len(partial),9)
        self.assertFalse(any(r["eligible"] for r in partial))
        self.assertEqual({r["job"] for r in partial if r["action"]=="check_cap"},
                         {"44828","44829","44831","44832"})
        self.assertEqual(sum(r["closed"] for r in partial),4)

    def test_bad_generation_and_parent(self):
        changed=dict(self.files)
        key=next(k for k in changed if k.endswith("generation_00000004/COMPLETE") and "/runs/ta/" in k)
        changed[key]=b"wrong"
        self.assertRaisesRegex(ValueError,"marker",spectra,changed,self.snap)
        wrong=deepcopy(self.snap)
        wrong["items"][0]["checkpoint"]["sha"]="0"*64
        self.assertRaisesRegex(ValueError,"mismatch",spectra,self.files,wrong)

    def test_same_six_sweeps_vs_whole_run(self):
        a,b=[x for x in self.costs if x["role"]=="stress"]
        self.assertEqual((a["sweeps"],b["sweeps"]),(8,6))
        self.assertAlmostEqual(1-b["wall_s"]/a["wall_s"],.49422,5)
        self.assertAlmostEqual(1-b["six_net_s"]/a["six_net_s"],.34167,5)
        self.assertLess(b["peak_gib"],a["peak_gib"])

    def test_direct_decimal_estimator(self):
        # Different algebra: differentiate unscaled gaps directly.
        def direct(rows):
            p,j,t=[rows[k][-1] for k in TARGET]
            def fields(name):
                q,s=map(lambda v:D(str(v)),p[name])
                return (D(str(j[name][0]))-q,D(str(t[name][0]))-q,s-q)
            a,b,c=fields("energy")
            u,v,w=fields("slope")
            r=2*b/a-3
            slope=(a*w-c*u)/(a*v-b*u)
            return 2*c/a-r*slope,r
        with localcontext() as ctx:
            ctx.prec=44
            for name in ("a","b","standard","fine"):
                rows=self.tracks[name]
                _,p=point(rows,{k:rows[k][-1]["M"] for k in TARGET})
                v,r=direct(rows)
                self.assertAlmostEqual(projection(p)["Delta_S_tangent"],float(v),12)
                self.assertAlmostEqual(p["R"],float(r),12)

    def test_inspect_and_decompose(self):
        root=BASE/"results_cluster/calibration_n12/dmrg"
        low=[root/k for k in ("finalp/pair","finalj/current","finalt/stress")]
        high=[root/k for k in ("stablep/pair","widerj/current","widert/stress")]
        report=inspect(low,high)
        self.assertRaisesRegex(ValueError,"increasing caps",inspect,high,low)
        self.assertRaisesRegex(ValueError,"wrong input",inspect,low[::-1])
        t=report["differences"][-1]
        self.assertAlmostEqual(t["signed_error"],-1.9841346726e-4,12)
        self.assertAlmostEqual(t["current"],.00144092022,10)
        self.assertGreater(t["sum_abs"],abs(t["signed_error"])*10)

    def test_constant_energy_and_slope_origin(self):
        e=[1.,3.,4.01,3.8]
        d=[-3.,-2.,-1.,-2.5]
        p=summary(.9,e,d)
        q=summary(.9,[v+3 for v in e],[v-7 for v in d])
        self.assertTrue(all(abs(t["signed_error"])<1e-12 for t in decompose("shift",p,q)))
        q=summary(1.,e,d)
        self.assertRaisesRegex(ValueError,"same g",decompose,"mixed",p,q)
        self.assertRaisesRegex(ValueError,"singular",projection,summary(.9,e,[0.]*4))


if __name__=="__main__":
    unittest.main()
