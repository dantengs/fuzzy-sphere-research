"""Replay tests for real receipts plus negative cases, without any numerical backend."""
from copy import deepcopy
import json
import unittest

from trial import (PROOFS,PHASES,TOL,allocation,audit,charge_delta,compare,counters,
                   files_of,order,rejected,tables)
from jt_response import diagnostic,explain,first_material,model
from policy import G,parents,transfer


def receipt(job):
    return next(PROOFS.glob(f"*-{job}.tar.gz"))


class ABTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.j8 = audit(receipt(44788))
        cls.data = files_of(receipt(44788).read_bytes())
        cls.alloc,cls.logs = allocation(cls.data,"44788",8,order(8))

    def test_schedule(self):
        self.assertEqual(set(G),{6,8,10})
        self.assertEqual(set(PHASES),{"first","strict","check"})
        self.assertTrue(all(self.j8["tests"].values()))
        self.assertFalse(self.j8["material"])
        self.assertEqual(len(set(self.alloc["cpus"])),16)
        for method,trial in self.j8["tracks"].items():
            a,b = trial["rounds"]
            self.assertEqual((a["dot"],b["dot"]),(int(method[1]),2))
            self.assertEqual(a["local"]["updates"],2*(17-a["dot"]))
            self.assertEqual(b["cfg"]["threshold"],1e-18)

    def test_right_boundary_hint_is_not_direction(self):
        first = self.j8["tracks"]["j12"]["rounds"][0]
        self.assertTrue(first["conversion_hint"])
        self.assertFalse(first["solve_forward"])
        self.assertEqual((first["start"],first["center"]),(14,15))
        body = self.logs["j12","first"]
        self.assertEqual(first["local"],counters(body,first,8))
        for changed in (body.replace("backward","forward",1),
                        body.replace("SOLVE_FORWARD False","SOLVE_FORWARD True"),
                        body.replace("Ndav","invalid",1)):
            with self.assertRaises(ValueError):
                counters(changed,first,8)

    def test_broken_affinity(self):
        d = self.data.copy()
        key = "logs/jtone-44788.out"
        a,b = d[key].split(b"PHYSICAL_CORES ",1)
        line,tail = b.split(b"\n",1)
        info = json.loads(line)
        info["cpus"][0] = info["cpus"][1]
        d[key] = a+b"PHYSICAL_CORES "+json.dumps(info).encode()+b"\n"+tail
        with self.assertRaises(ValueError):
            allocation(d,"44788",8,order(8))

    def test_compare_charge_and_rank_separately(self):
        a = dict(side="left",cuts={"2":{"a":2,"b":4}})
        b = dict(side="left",cuts={"2":{"a":3,"c":1}})
        self.assertEqual(charge_delta(a,b),dict(before=2,after=2,added=1,removed=1,changed=1,rank_l1=6))
        with self.assertRaises(ValueError):
            charge_delta(a,dict(b,side="right"))
        observed = self.j8["tracks"]["j12"]["rounds"][1]["support_changes"]
        self.assertGreater(observed["changed"],0)
        self.assertEqual(observed["added"]+observed["removed"],0)

    def test_parent_linear_regression(self):
        p = parents()["8"]["j"]
        row = self.j8["tracks"]["j12"]["rounds"][0]["initial"]
        self.assertLess(max(map(abs,transfer(p,row,G[8]).values())),TOL)
        for key in ("E","slope","L2","C2","norm"):
            with self.subTest(key=key),self.assertRaises(ValueError):
                transfer(p,{**row,key:row[key]+2*TOL},G[8])

    def test_strict_endpoint_decides(self):
        x = deepcopy(self.j8["tracks"])
        x["j12"]["rounds"][-1]["final"]["E"] += .001
        checks,result = compare(x,8)
        self.assertFalse(checks["j_cross"] or checks["response"] or result["material"])
        self.assertAlmostEqual(result["response_delta"]["F"]-self.j8["response_delta"]["F"],-.003)

    def test_cancellation_and_cost_limits(self):
        ref = {r:dict(E=0.,slope=0.) for r in ("j","t")}
        change = dict(j=dict(E=2.,slope=1.),t=dict(E=3.,slope=2.))
        x = diagnostic(change,ref)
        self.assertEqual(x["F"]["total"],0.)
        self.assertEqual(x["F"]["absolute_sum"],12.)
        self.assertEqual(x["dF"]["total"],1.)
        b = self.j8["points"]
        self.assertAlmostEqual(model(b,1)["saving"],self.j8["ratios"]["total"]["saving"])
        k = first_material(b)
        self.assertGreaterEqual(model(b,k)["saving"],.20)
        self.assertLess(model(b,k-1)["saving"],.20)
        with self.assertRaises(ValueError):
            model(b,0)
        self.assertIn("hypothetical",explain(self.j8))

    def test_fixed_wavefunction_is_not_an_optimized_state(self):
        x = explain(self.j8)
        # T penalty is part of the variational objective, not the physical energy.
        t = x["post_hoc_fixed_state"]["t"]
        d = t["fixed_minus_strict"]
        self.assertAlmostEqual(t["auxiliary_difference"],d["E"]+8*d["C2"])
        self.assertGreater(t["auxiliary_difference"],10*t["local_quadratic_estimate"])
        j = self.j8["tracks"]["j12"]["rounds"][0]
        self.assertGreater(j["energy_change"],0.)
        self.assertLess(j["final"]["E"]-self.j8["tracks"]["j22"]["rounds"][1]["final"]["E"],1e-5)
        self.assertGreater(j["support_peak"]["before"],j["support_peak"]["after"])

    def test_failed_receipt_is_preserved(self):
        self.assertEqual(rejected(receipt(44786))["failed_stage"],"j12-first")

    def test_tables(self):
        if not (PROOFS/"summary.json").exists():
            self.skipTest("archive not sealed yet")
        good = [audit(p) for p in PROOFS.glob("*.tar.gz") if not p.name.endswith("-44786.tar.gz")]
        good.sort(key=lambda r:int(r["job"]))
        self.assertEqual({x["revision"]["N"] for x in good},set(G))
        for name,body in tables(good,[rejected(receipt(44786))]).items():
            self.assertEqual((PROOFS/name).read_bytes(),body.encode())


if __name__=="__main__":
    unittest.main()
