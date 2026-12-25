"""Test negative cases with resealed in-memory copies, never edit measured evidence."""
import json
from pathlib import Path
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parent))
import audit_transfer as audit
from compare import DRIFT,LABEL,status
from pack import CANDIDATE,pack
from test_report import Copy


class Check(unittest.TestCase):
    def setUp(self):
        self.path=audit.BASE/(audit.RUNS[0]+".tar.gz")
        self.files=audit.unpack(self.path.read_bytes())

    def change(self,key,modify):
        name="logs/"+key+".json"
        item=json.loads(self.files[name])
        modify(item)
        self.files[name]=json.dumps(item).encode()

    def reject(self,reason):
        with self.assertRaisesRegex(ValueError,reason):
            audit.inspect(Copy(self.files))

    def test_reseal(self):
        _,workers,_=audit.inspect(Copy(self.files))
        self.assertEqual([x["sweeps"] for x in workers],[4,4])
        self.assertTrue(all(x["same_states"] for x in workers))

    def test_incomplete_parent(self):
        self.change("anchor",lambda raw:raw.update(g=raw["old"]["g"]))
        self.reject("changed parent")

    def test_moved_parent(self):
        self.change("a1/result",lambda raw:raw["transfer"]["energy"].reverse())
        self.reject("parent readout")

    def test_early_accept(self):
        def edit(row):
            row.update(stable=True,action="finish",changes={"energy":0})
        self.change("b2/result",lambda r:edit(r["rows"][0]))
        self.change("b2/round-1",edit)
        self.reject("stopping rule")

    def test_fabricated_drift(self):
        def edit(row):
            row["changes"].update(energy=0.)
        self.change("b2/result",lambda r:edit(r["rows"][-1]))
        self.change("b2/round-2",edit)
        self.reject("stopping rule")

    def test_wrong_label(self):
        self.change("a1/result",lambda r:r["direct"]["L2"].__setitem__(1,.01))
        self.reject("full chain")

    def test_stale_generation(self):
        self.change("b2/generation_00000002",lambda r:r.update(sha256="0"*64))
        self.reject("changed checkpoint")

    def test_guard(self):
        self.change("a1/guard",lambda r:r["counters"].update(forbidden=1))
        self.reject("loaded provider")

    def test_wrong_time(self):
        self.change("b2/cost",lambda r:r.update(wall_s=.001))
        self.reject("cost mismatch")

    def test_route(self):
        def edit(row):
            row["tiles"]-=1
        self.change("b2/result",lambda r:edit(r["rows"][0]))
        self.change("b2/round-1",edit)
        self.reject("projection")

    def test_thresholds(self):
        row=dict(energy=[0.,4.],slope=[-1.,-2.],L2=[.0,.0])
        self.assertFalse(status(row,row["energy"],None)["stable"])
        self.assertTrue(status(row,row["energy"],dict(row,energy=[DRIFT,4.]))["stable"])
        self.assertFalse(status(row,row["energy"],dict(row,energy=[0.,4.+2*DRIFT]))["stable"])
        for l in (LABEL,-LABEL):
            self.assertFalse(status(dict(row,L2=[l,0.]),[8*l,4.],row)["stable"])

    def test_pairing(self):
        jobs=[dict(N=10,g=.9441,parent_manifest="same",sweeps=4,M=3000,job="test",threads=16,
                   mode=mode,sweep_s=r,wall_s=r,peak_mib=1.) for mode,r in
              zip(("a1","b2","b3","a4"),(1,.94,.94,1))]
        self.assertTrue(audit.decision(jobs)["recommend_isolated_point"])
        for k,v in (("wall_s",1.),("sweep_s",1.),("peak_mib",1.051)):
            failed=[dict(x) for x in jobs]
            failed[2][k]=v
            self.assertFalse(audit.decision(failed)["recommend_isolated_point"])
        for k,v in (("parent_manifest","other"),("M",4000),("sweeps",2)):
            failed=[dict(x) for x in jobs]
            failed[2][k]=v
            with self.assertRaisesRegex(ValueError,"same-parent"):
                audit.decision(failed)

    def test_package(self):
        raw,meta=pack([self.path])
        data=audit.unpack(raw)
        self.assertEqual(meta["provider"],CANDIDATE)
        self.assertNotIn("walk.so",data)
        self.assertEqual(audit.listed(data["pair-path.sha256"]),
                         {**{k:audit.sha(v) for k,v in data.items() if k!="pair-path.sha256"},
                          "walk.so":meta["library"]})

    def test_quarantine(self):
        self.assertFalse(audit.excluded()["accepted"])
        with self.assertRaises(ValueError):
            audit.inspect(audit.BASE/(audit.EXCLUDED+".tar.gz"))


if __name__=="__main__":
    unittest.main()
