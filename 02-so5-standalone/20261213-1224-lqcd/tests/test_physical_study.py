import itertools
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np
from scipy.linalg import eigh

from frontend import archive, physical_statistics as stat, physical_study as pp, remeasure


def synthetic(d):
    rnd = np.random.default_rng(756)
    n = 48
    w = rnd.uniform(.25,1,n)
    z = np.eye(d)+rnd.normal(size=(d,d))*.15
    decay = np.exp(-np.outer(np.arange(17)*.08,.4+np.arange(d)*.25))
    mean = np.einsum("ti,ji,ki->tjk",decay,z,z)
    mean = .5*(mean+mean.swapaxes(1,2))
    noise = rnd.normal(size=(n,17,d,d))*.001
    return w[:,None,None,None]*(mean+.5*(noise+noise.swapaxes(-1,-2))),w


class Comparisons(unittest.TestCase):
    def setUp(self):
        self.masks = stat.masks(8,16,32,32)

    def test_holdout_cannot_train(self):
        for name,d in (("dJ",4),("tensor_T",3)):
            x,w = synthetic(d)
            report,a = stat.analyze(name,x,w,self.masks)
            y = x.copy()
            y[16:] *= np.exp(-np.arange(17)*.08)[None,:,None,None]
            _,b = stat.analyze(name,y,w,self.masks)
            for k in a:
                if k=="v" or k.endswith(("_metric","_transfer","_index")):
                    np.testing.assert_array_equal(a[k],b[k])
            self.assertEqual(len(report["rows"]),16 if d==4 else 6)
            np.testing.assert_allclose(b["ols"]-a["ols"],1,rtol=1e-10,atol=1e-10)
            np.testing.assert_allclose(b["secant"]-a["secant"],1,rtol=1e-10,atol=1e-10)
            # Each test deletion leaves every training weight fixed.
            np.testing.assert_array_equal(a["v"][17:49],np.tile(a["v"][0],(32,1,1)))

    def test_snr_uses_complete_chains(self):
        x,w = synthetic(4)
        report,out = stat.analyze("dJ",x,w,self.masks)
        m = report["order"].index("snr0123")
        def direct(indices,vec):
            y = x[indices,8]
            wt = w[indices]
            obs = np.einsum("bij,i,j->b",y,vec,vec)
            mu = sum(obs)/sum(wt)
            s = np.linalg.norm(obs-mu*wt)*np.sqrt(len(wt)/(len(wt)-1))/sum(wt)
            return mu/s
        for i in (0,4,18,49,70):
            tr,te = [np.repeat(idx,counts[i].astype(int)) for idx,counts in
                     zip((np.arange(16),np.arange(16,48)),self.masks)]
            v = out["v"][i,m]
            self.assertAlmostEqual(direct(te,v)/out["snr"][i,m],1.,places=8)
            mean = x[tr].sum(0)/w[tr].sum()
            best = (-1.,None)
            for p in itertools.product(stat.GRID,repeat=3):
                a = np.array([1.,*p])/np.sqrt(np.diag(mean[0]))
                if a@mean[8]@a/(a@mean[0]@a) + 1.e-12 < mean[8,0,0]/mean[0,0,0]:
                    continue
                score = direct(tr,a)
                if score>best[0]:
                    best = score,a
            np.testing.assert_allclose(v,best[1],atol=1.e-11)

    def test_gevp_units_and_all_resample_roles(self):
        x,w = synthetic(3)
        report,out = stat.analyze("tensor_T",x,w,self.masks)
        for i in (0,1,28,63):
            a,b = [c[i] for c in self.masks]
            tr = np.einsum("b,btij->tij",a,x[:16])/(a@w[:16])
            te = np.einsum("b,btij->tij",b,x[16:])/(b@w[16:])
            _,q = eigh(tr[1],tr[0])
            z = q[:,-1]@te@q[:,-1]
            np.testing.assert_allclose(out["curve"][i,-1],z,atol=1e-12)
            for j in (1,12):
                slope = -np.polyfit(.08*np.arange(j,j+5),np.log(z[j:j+5]),1)[0]
                self.assertAlmostEqual(slope,out["ols"][i,-1,j-1],places=10)
        r = report["rows"]["gevp012"]["comparisons"]["0"]["reduction"]
        drift = out["ols"][:,:,-1]-out["ols"][:,:,0]
        y = abs(drift[:,0])-abs(drift[:,-1])
        self.assertAlmostEqual(r["jk"],np.sqrt(15*np.var(y[1:17])+31*np.var(y[17:49])))
        np.testing.assert_allclose(r["ci_family"],np.quantile(y[49:],[.05/16,1-.05/16]))

    def test_failure_retained_and_rank_not_repaired(self):
        x,w = synthetic(3)
        x[:,:,:,2] = x[:,:,:,1]
        x[:,:,2,:] = x[:,:,1,:]
        r,_ = stat.analyze("tensor_T",x,w,self.masks)
        self.assertFalse(r["advantage"])
        self.assertEqual(r["rows"]["gevp012"]["drift"]["failed_boot"],32)
        self.assertIsNone(r["rows"]["gevp012"]["drift"]["ci_family"])
        x,w = synthetic(3)
        x[16:,16,0,0] *= -1
        r,_ = stat.analyze("tensor_T",x,w,self.masks)
        self.assertFalse(r["advantage"])
        self.assertIsNone(r["rows"]["0"]["windows"][-1]["value"])
        y = np.ones(81)
        y[-1] = np.nan
        row = stat._summarize(y,16,32)
        self.assertIsNone(row["ci95"])
        self.assertEqual(row["failed_boot"],1)

    def test_streams_and_field_reuse(self):
        seen = set()
        a = np.arange(64,dtype=np.uint8).reshape(2,32)
        pp._fresh(a,seen)
        with self.assertRaises(ValueError):
            pp._fresh(a[::-1],seen)
        orig = pp.settings(8)
        self.assertEqual(orig["pairs"][8],[184,200])
        self.assertEqual(orig["slices"],pp.settings(12)["slices"])
        self.assertNotEqual(orig["task_id"],pp.settings(12)["task_id"])


@unittest.skipUnless("DQCP_TEST_EXE" in os.environ,"requires native Linux build")
class NativeStudy(unittest.TestCase):
    def test_small_prospective_run(self):
        cfg = pp.settings(3)
        cfg.update(slices=40,pairs=[[20-j,20+j] for j in range(17)],task_id="test-pp1-only",
                   warmup=3,block_length=2,checkpoint_every=5,measure_every=1,trace=1)
        with TemporaryDirectory() as td, patch.dict(os.environ), patch.multiple(
                pp,SIZES=(3,),CHAINS=8,TRAIN=4,settings=lambda n:cfg),patch.object(
                    stat,"masks",lambda n,a,b,m=stat.masks:m(n,a,b,16)):
            root = Path(td)/"study"
            pin = pp.freeze(root,Path(os.environ["DQCP_TEST_EXE"]),Path(os.environ["DQCP_TEST_BLAS"]))
            plan = pp.inspect(root,pin)
            with self.assertRaises(ValueError):
                pp.inspect(root,"0"*64)
            for i in range(8):
                pp._worker(root,plan,pin,3,i)
            pp._worker(root,plan,pin,3,0)
            seal = pp.seal(root,pin)
            out = Path(td)/"results"
            with self.assertRaisesRegex(ValueError,"seal"):
                pp.analyze(root,pin,"unbound",out)
            digest = pp.analyze(root,pin,seal,out)
            self.assertEqual(digest,archive.digest(out/"report.json"))
            self.assertEqual(len((out/"summary.csv").read_text().splitlines()),23)
            chain,probe = pp._job(root,3,0)
            with self.assertRaises(ValueError):
                remeasure._read(probe)
            with self.assertRaises(FileExistsError):
                pp.seal(root,pin)
            path = probe/"report.json"
            r = json.loads(path.read_bytes())
            r["errors"].pop("weight")
            archive.write_json(path,r)
            (probe/"COMPLETE").write_text(archive.digest(path))
            with self.assertRaisesRegex(ValueError,"provenance"):
                pp._receipt(root,plan,pin,3,0)
