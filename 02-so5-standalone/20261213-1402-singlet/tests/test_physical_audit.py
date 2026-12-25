"""Run the post-seal verification paths without touching real observations."""
from copy import deepcopy
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from frontend import config, physical, physical_statistics as pp, physical_study as study
from validation import physical_audit as audit, physical_fields as full
from validation import physical_legacy as legacy
from validation import physical_diagnostics as diag
from .test_physical_study import synthetic


class IndependentChecks(unittest.TestCase):
    def test_descriptive_diagnostics(self):
        with self.assertRaisesRegex(ValueError,"incomplete"):
            diag._scalars(None,8,[0],None,[])
        z = diag._ratio(np.array([1.,4.,6.]),np.array([1.,2.,2.]))
        self.assertAlmostEqual(z["mean"],2.2)
        self.assertAlmostEqual(z["se"],np.sqrt(1.5*(1.2**2+.4**2+1.6**2))/5)
        self.assertAlmostEqual(z["top5"],1.)
        r = np.array([[1,0,.6],[0,1,0],[.6,0,1.]])
        self.assertAlmostEqual(diag._geometry(r[None,None])["residual_squared"][0],.64)
        self.assertEqual(diag._geometry(np.ones((1,1,3,3)))["status"],"indefinite")
        for name,d in (("dJ",4),("tensor_T",3)):
            x,w = synthetic(d)
            case,raw = pp.analyze(name,x,w,pp.masks(8,16,32,16))
            data = diag._channel({name:x[:,None],"weight":w[:,None]},name,case,raw)
            self.assertEqual(data["antisymmetric"]["max_abs_z"],0)
            for key,row in data["methods"].items():
                y = row["fixed_direction"]["8"]
                self.assertAlmostEqual(y["mean"]/y["se"]/case["rows"][key]["snr"]["value"],1.)
                self.assertAlmostEqual(np.linalg.norm(row["late_jk_roles"]),
                                       case["rows"][key]["windows"][-1]["jk"])

    def test_block_discrepancy_purely_imaginary(self):
        x = np.array([1.e8+3j])
        audit._verify(x,x,"block")
        with self.assertRaisesRegex(ArithmeticError,"imaginary"):
            audit._verify(x,x+1j,"block")

    def test_failed_subspace_embedding(self):
        # A singular pair leaves the unused columns at zero on both sides.
        x,w = synthetic(4)
        x[:,:,:,1] = x[:,:,:,0]
        x[:,:,1,:] = x[:,:,0,:]
        names = ["gevp01","gevp012","gevp013","gevp0123"]
        v = audit._directions(x[:16],w[:16],names)
        np.testing.assert_array_equal(v,np.array([[np.nan if str(i) in key else 0.
                                                  for i in range(4)] for key in names]))
        _,raw = pp.analyze("dJ",x,w,pp.masks(8,16,32,16))
        np.testing.assert_array_equal(v,raw["v"][0,[4,10,12,14]])
        self.assertTrue(np.isnan(raw["curve"][:,4]).all())

    def test_legacy_differences(self):
        z = np.ones((2,17,1,3,3),complex)
        x = dict(weight=np.arange(2.),field_sha256=np.ones((2,32),np.uint8),
                 dJ=z,tensor_T=z)
        two = dict(x,dJ=z[...,:2,:2].copy(),tensor_T=z[...,:2,:2])
        two["dJ"][0,2,0,1,0] += .5j
        self.assertGreater(legacy._compare(x,two,True)["dJ"]["max_error"],.4)
        with self.assertRaisesRegex(ValueError,"matrix"):
            legacy._compare(x,two,False)
        with self.assertRaisesRegex(ValueError,"weight"):
            legacy._compare(x,dict(two,weight=x["weight"][::-1]),True)

    @unittest.skipUnless("DQCP_TEST_EXE" in os.environ,"requires native Linux build")
    def test_native_cli_pair(self):
        cfg = study.settings(3)
        cfg.update(slices=40,pairs=[[20-j,20+j] for j in range(17)],task_id="test-legacy-time",
                   warmup=3,block_length=2,checkpoint_every=5,measure_every=1,trace=1)
        with TemporaryDirectory() as td, patch.dict(os.environ), patch.multiple(
                study,SIZES=(3,),CHAINS=2,TRAIN=1,settings=lambda n:cfg):
            root,out = Path(td)/"run",Path(td)/"times"
            pin = study.freeze(root,Path(os.environ["DQCP_TEST_EXE"]),Path(os.environ["DQCP_TEST_BLAS"]))
            plan = study.inspect(root,pin)
            for i in range(2):
                study._worker(root,plan,pin,3,i)
            seal = study.seal(root,pin)
            digest = legacy.verify(root,pin,seal,out)
            self.assertEqual(digest,study.archive.digest(out/"checks.json"))
            rows = json.loads((out/"checks.json").read_bytes())["rows"]
            self.assertEqual([r["mode"] for r in rows],["legacy","physical","physical","legacy"])
            self.assertEqual([r["checks"]["dJ"]["entries"] for r in rows],
                             [6*17*5*d*d for d in (2,4,4,2)])

    def test_full_pair_reference(self):
        for n in (3,8,12):
            rnd = np.random.default_rng(758+n)
            # Asymmetric inputs exercise both orientations and non-Hermitian D.
            x,y = rnd.normal(size=(2,4,2*n,2*n))
            packed = (x+1j*y)*.1
            expected = full.reference(full._pair_matrices(n,1.),packed)
            actual = physical.measure(n,1.,packed[None])
            for name,z in expected.items():
                np.testing.assert_allclose(z,actual[name][0],rtol=1e-10,atol=1e-10)

    def test_stream_and_training_digest(self):
        for n in (8,12):
            ids,order = audit._identities(n)
            cfg = study.settings(n)
            point = study._point(cfg,config.static_tables(cfg))
            self.assertEqual(order,point["train"]+point["hold"])
            self.assertEqual(ids,[v["stream"] for v in point["streams"]])

    def test_recompute_and_reject_changes(self):
        for name,d in (("dJ",4),("tensor_T",3)):
            x,w = synthetic(d)
            summary,raw = pp.analyze(name,x,w,pp.masks(12,16,32,24))
            audit._case(12,name,x,w,summary,raw,16,24)
            spoof = deepcopy(summary)
            spoof["advantage"] = not summary["advantage"]
            with self.assertRaisesRegex(ArithmeticError,"decision"):
                audit._case(12,name,x,w,spoof,raw,16,24)
            raw["v"][-1,-1,0]+=1
            with self.assertRaisesRegex(ArithmeticError,"mismatch"):
                audit._case(12,name,x,w,summary,raw,16,24)
