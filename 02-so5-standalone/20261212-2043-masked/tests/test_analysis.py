"""Hand-checkable synthetic records. No Monte Carlo draws are needed."""
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from frontend import analysis, archive, compact, config


class OfflineAnalysis(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        path = Path(__file__).resolve().parents[1]/"configs"/"tiny.json"
        self.cfg = json.loads(path.read_text(encoding="utf8"))

    def chain(self, cid, *, bad_sum=False, incomplete=False, binary="a", edit=None, **changes):
        cfg = dict(self.cfg, chain_id=cid, **changes)
        folder = self.root/str(cid)
        meta = config.prepare(cfg,folder)
        length = cfg["block_length"]
        m = 3*length
        weight = (0.25,0.5,1.)[cid]
        base = (1.,2.,4.)[cid]
        energy = np.repeat(base + np.arange(3) - 1j*base,length)
        data = dict(energy=energy,m2=np.ones(m,complex),weight=np.full(m,weight),
                    accept=np.full(m,.375),field_sha256=np.arange(m*32,dtype="u1").reshape(m,32))
        for j in range(3):
            prefix = f"B{j+1}_"
            w = weight*length
            data[prefix+"count"] = np.array([length],np.int32)
            data[prefix+"weight"] = np.array([w])
            data[prefix+"energy"] = np.array([w*energy[j*length]+float(bad_sum)])
            data[prefix+"m2"] = np.array([w],complex)
            data[prefix+"structure"] = np.array([w,0.,0.],complex)
            data[prefix+"spin"] = w*np.arange(32,dtype=complex).reshape(4,8)
            data[prefix+"spin_one"] = np.zeros((3,8),complex)
            data[prefix+"singlet_one"] = np.zeros((3,2),complex)
            data[prefix+"singlet_two"] = np.zeros((4,2,2),complex)
        if edit:
            edit(data)
        gen = folder/"checkpoints"/"1"
        archive.atomic(gen/"state.bin", archive.pack(data))
        receipt = {k:meta[k] for k in ("run_id","problem_id","input_sha256")}
        receipt.update(schema=config.VERSIONS["schema"],mode="full/-1/-1",attempt="fixture",measurements=m,
                       implementation=config.VERSIONS["implementation"],
                       binary_sha256=binary*64,blas_sha256="b"*64,
                       generation=1,sha256=archive.digest(gen/"state.bin"),
                       sweep=cfg["warmup"] + m*cfg["measure_every"] - int(incomplete))
        archive.write_json(gen/"manifest.json",receipt)
        archive.atomic(gen/"COMPLETE",archive.digest(gen/"manifest.json").encode())
        archive.atomic(gen.parent/"latest",b"1\n")
        return folder

    def test_weighted_ratio_and_paired_delete_one_chain(self):
        folders = [self.chain(i) for i in range(3)]
        result = analysis.analyze(folders)
        self.assertEqual(result,analysis.analyze(reversed(folders)))
        self.assertEqual(result["jackknife"],"WHOLE_CHAIN")
        m = 3*self.cfg["block_length"]
        combined = result["combined"]
        self.assertEqual(combined["weight"],m*1.75)
        energy = combined["energy"]
        self.assertEqual(energy["value"],dict(real=[4.],imag=[-3.]))
        self.assertEqual(energy["numerator"],dict(real=[m*7.],imag=[-m*5.25]))
        self.assertEqual(combined["spin"]["value"]["real"][3][6],30.)
        self.assertEqual(result["blocks"]["B2"]["energy"]["value"]["real"],[4.])
        # With weights (1,2,4) and chain means (2,3,5), leave-one estimates
        # are (26/6,22/5,8/3). Their spread is shared by real and imaginary SE.
        loo = np.array([26/6,22/5,8/3])
        se = np.sqrt((2/3)*sum((loo-loo.mean())**2))
        for part in ("real","imag"):
            self.assertAlmostEqual(energy["se"][part][0],se)
        drift = result["drift"]["energy"]["B3_minus_B1"]
        self.assertEqual(drift["delta"],2.)
        self.assertAlmostEqual(drift["se"],0.)
        self.assertAlmostEqual(result["kish_weight_ess"],m*49/21)

    def test_connected_endpoint_order_and_paired_covariance(self):
        def endpoints(data):
            for j,b in enumerate(analysis.BLOCKS):
                # Artificial distinct values at t=2,4,6. Test (a,b)=(2,4).
                w = data[b+"_weight"][0]
                v = data[b+"_energy"][0].real/w
                s = data[b+"_singlet_one"]
                s[0,0],s[1,1] = w*(v+1j),w*(2*v-3j)
                data[b+"_singlet_two"][2,1,0] = w*(7+j)
                p = data[b+"_spin_one"]
                p[0,5],p[1,5] = w*v,w*(v+2j)
        out = analysis.analyze([self.chain(i,edit=endpoints) for i in range(3)])
        def complex_array(x):
            return np.array(x["real"])+1j*np.array(x["imag"])
        for j,row in [(1,out["combined"]),*enumerate(out["blocks"].values())]:
            # Direct deletion ratios under unequal chain weights 1,2,4.
            def singlet(v):
                return 7+j-(2*v-3j)*(v+1j)
            def parallel(v):
                return 21-v*(v+2j)
            loo = np.array([20/6,17/5,5/3])+j
            x,y = singlet(loo),parallel(loo)
            s,p = row["connected"]["singlet"],row["connected"]["phi_para"]
            self.assertAlmostEqual(complex_array(s["value"])[2,1,0],singlet(3+j))
            self.assertAlmostEqual(complex_array(p["value"])[2],parallel(3+j))
            self.assertAlmostEqual(complex_array(s["value"])[2,0,1],0.)
            for part in ("real","imag"):
                z = getattr(x,part)
                self.assertAlmostEqual(s["se"][part][2][1][0],np.sqrt(2/3*sum((z-z.mean())**2)))
            factors = row["covariance_factors"]
            f = complex_array(factors["connected.singlet"])[:,2,1,0]
            g = complex_array(factors["connected.phi_para"])[:,2]
            self.assertAlmostEqual(sum(f*g.conj()),2/3*sum((x-x.mean())*(y-y.mean()).conj()))

    def test_domination_by_one_chain(self):
        rows = [dict(weight=w,energy=np.array([w*x],complex))
                for w,x in [(1.,1.),(1e-20,2.),(1e-20,3.)]]
        _,deletes = analysis._ratios(rows)
        np.testing.assert_allclose(deletes["energy"][:,0],[2.5,1.,1.])

    def test_influence_shares_and_counterfactual(self):
        folders = [self.chain(i) for i in range(3)]
        out = analysis.analyze(reversed(folders),top_k=2)
        self.assertEqual(out["combined"]["energy"]["value"]["real"],[4.])
        energy = out["influence"]["energy"]
        self.assertEqual([(r["chain_id"],r["measurement"],r["sweep"],r["h"])
                          for r in energy["top"]],[(2,4,13,2.),(2,5,15,2.)])
        self.assertEqual(energy["top"][0]["field_sha256"],bytes(range(128,160)).hex())
        two = energy["sensitivity"]["2"]
        self.assertAlmostEqual(two["abs_h_share"],4/12)
        self.assertAlmostEqual(two["h2_share"],8/14.25)
        self.assertAlmostEqual(two["weight_share"],2/10.5)
        self.assertAlmostEqual(two["without_top"],60/17)
        self.assertAlmostEqual(two["delta"],60/17-4)
        self.assertAlmostEqual(energy["sensitivity"]["5"]["abs_h_share"],7/12)
        self.assertIsNone(out["influence"]["m2"]["sensitivity"]["2"]["h2_share"])
        self.assertIsNone(analysis.analyze([folders[0]])["influence"]["m2"]["sensitivity"]["10"]["delta"])
        with self.assertRaisesRegex(ValueError,"top_k"):
            analysis.analyze(folders,top_k=0)

    def test_uncertainty_limits(self):
        out = analysis.analyze([self.chain(0)])
        self.assertEqual(out["jackknife"],"INSUFFICIENT_CHAINS")
        self.assertIsNone(out["combined"]["energy"]["se"])
        self.assertIsNone(out["combined"]["connected"]["singlet"]["se"])
        self.assertIsNone(out["combined"]["covariance_factors"])
        self.assertIsNone(out["drift"]["energy"]["B3_minus_B1"]["z"])
        self.assertIsNone(out["split_rhat"]["energy"]["value"])
        x = np.tile([1.,-1.],8)
        self.assertGreater(analysis._split_rhat([x,x+4])["value"],1.)
        self.assertIsNone(analysis._split_rhat([x*0,x*0+1])["value"])
        self.assertIsNone(out["chains"][0]["autocorrelation"]["energy"]["tau_int"])
        self.assertIsNone(analysis._autocorrelation(np.full(100,.1))["tau_int"])
        corr = analysis._autocorrelation(np.tile([1.,-1.],50))
        self.assertEqual(corr["tau_int"],.5)
        self.assertEqual(corr["serial_ess"],100.)

    def test_refuse_duplicate_streams_mixed_plans_and_versions(self):
        f = self.chain(0)
        with self.assertRaisesRegex(ValueError,"duplicate"):
            analysis.analyze([f,f])
        with self.assertRaisesRegex(ValueError,"mixed"):
            analysis.analyze([f,self.chain(1,step=.2)])
        with self.assertRaisesRegex(ValueError,"executable"):
            analysis.analyze([f,self.chain(2,binary="c")])
        meta = json.loads((f/"input.json").read_text())
        meta["versions"]["convention"] = "unknown"
        archive.write_json(f/"input.json",meta)
        with self.assertRaisesRegex(ValueError,"versions"):
            analysis.analyze([f])

    def test_refuse_partial_or_inconsistent_series(self):
        with self.assertRaisesRegex(ValueError,"incomplete"):
            analysis.analyze([self.chain(0,incomplete=True)])
        with self.assertRaisesRegex(ValueError,"inconsistent"):
            analysis.analyze([self.chain(1,bad_sum=True)])

    def test_cross_version_input_and_receipt(self):
        versions=config.VERSIONS
        old=dict(versions,implementation="cpp17-chain/2")
        inputs=config.tensors(self.cfg)
        legacy=dict(inputs,integers=inputs["integers"][:-1])
        receipt={"implementation":versions["implementation"]}
        config.check_implementation(old,{},legacy)
        config.check_implementation(versions,receipt,inputs)
        for args in ((old,receipt,legacy),(old,{},inputs),(versions,{},inputs),(versions,receipt,legacy)):
            with self.assertRaisesRegex(ValueError,"implementation"):
                config.check_implementation(*args)

    def test_measurement_hash_layout_and_legacy(self):
        missing = lambda data:data.pop("field_sha256")
        with self.assertRaisesRegex(ValueError,"field_sha256"):
            analysis.analyze([self.chain(0,edit=missing)])
        with self.assertRaisesRegex(ValueError,"field_sha256"):
            analysis.analyze([self.chain(1,edit=lambda d:d.update(field_sha256=np.zeros((6,31),"u1")))])
        with patch.object(config,"IMPLEMENTATION_REVISION",3), \
             patch.dict(config.VERSIONS,implementation="cpp17-chain/3"):
            older = self.chain(2,edit=missing)
        out = analysis.analyze([older])
        self.assertIsNone(out["influence"]["energy"]["top"][0]["field_sha256"])

    def test_compaction_samples_round_trip_and_failure_cleanup(self):
        def samples(data):
            m = len(data["energy"])
            data.update(accepted=np.ones((15,8),"u1"),dd=np.zeros(m,"u1"),refined=np.zeros(m,"i4"),
                        condition=np.ones(m),spread=np.zeros(m),qr_residual=np.zeros(m),
                        projector_residual=np.zeros(m),spin=np.arange(m*32,dtype="c16").reshape(m,4,8))
            # Preserve each block sum but give the two targets different influential rows.
            data["energy"][2:4] += [5,-5]
            data["m2"][4:6] += [1,-1]
        source = self.chain(0,edit=samples)
        dest = self.root/"new"
        old,raw = archive.generation(source)
        with patch.object(compact,"analyze",side_effect=[analysis.analyze([source]),{}]):
            with self.assertRaisesRegex(ValueError,"round trip"):
                compact.compact(source,dest)
        self.assertEqual(list(self.root.iterdir()),[source])
        with patch("builtins.print"):
            compact.compact(source,dest,top_k=1)
        _,stored = archive.generation(dest)
        np.testing.assert_array_equal(stored["sample_indices"],[0,2,4,5])
        np.testing.assert_array_equal(stored["sample_spin"],raw["spin"][[0,2,4,5]])
        np.testing.assert_array_equal(stored["field_sha256"],raw["field_sha256"])
        self.assertEqual(old,archive.generation(source)[0])
        self.assertEqual(analysis.analyze([source]),analysis.analyze([dest]))
        with self.assertRaises(FileExistsError):
            compact.compact(source,dest)
        with self.assertRaises(ValueError):
            compact.compact(source,source/"inside")


if __name__ == "__main__":
    unittest.main()
