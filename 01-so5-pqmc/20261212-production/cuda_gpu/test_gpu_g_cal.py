"""Generic native CUDA plan, coupling scan and independent Fock/Wick regressions."""
import contextlib
import ctypes
import io
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from cpp_cpu.operators import (
    Diag1Body, OneBodyCustomMatrix, PairStressGEVP, SpinFlip1Body, SpinRaisingCustomMatrix,
    SpinRaisingInserted, SpinRaisingPure, calibration_operators, extended_high_rank_operators,
    higher_order_operators, operator_plan_fingerprint, operator_spec, standard_operators,
)
from cpp_cpu.wrapper import CompiledPlan, aggregate_plan, replay_inputs, summarize_plan_correlators
from so5_sphere_qmc.correlators import build_time_pairs
from cuda_gpu import run_gpu_g_calibration as campaign
from cuda_gpu.calibration_shards import archive_path, load_raw, shard_path

HERE = Path(__file__).resolve().parent
STRESS = "stress_Tmn_gevp"
TOL = dict(rtol=1e-12, atol=1e-12)


def physical_grid(cfg):
    _, mapping = build_time_pairs(cfg["slices"], cfg["correlator_tau_steps"], n_anchors=cfg["n_anchors"],
                                  min_buffer=cfg["min_buffer"], anchor_grid_step=cfg["anchor_grid_step"])
    return {round(lag*cfg["dt"], 12): [(round(a*cfg["dt"], 12), round(b*cfg["dt"], 12))
                                      for a,b in pairs] for lag,pairs in mapping.items()}


def tiny_suite(*args, **kwargs):
    # Keep the physical coarse/fine policy, but replace the expensive production depth.
    tasks, pairs = actual_build_suite(*args, **kwargs)
    for cfg in tasks[:2]:
        step = cfg["anchor_grid_step"]
        cfg.update(slices=12*step, theta=12*step*cfg["dt"], min_buffer=step,
                   correlator_tau_steps=[0,2*step,4*step,6*step])
    return tasks[:2], pairs[:1]


actual_build_suite = campaign.build_suite


def synthetic_runner(**kw):
    """Sample surrogate retaining native chain/lag/time axes and extreme weight exponents."""
    n, c, s = kw["n"], kw["chains"], kw["sweeps"]
    plan = CompiledPlan(n, kw["operators"])
    rng = np.random.default_rng(kw["seed"])
    pairs, mapping = build_time_pairs(kw["slices"], kw["correlator_tau_steps"],
        n_anchors=kw["n_anchors"], min_buffer=kw["min_buffer"], anchor_grid_step=kw["anchor_grid_step"])
    dt = kw["theta"]/kw["slices"]
    values = np.zeros((s,c,len(pairs),3,plan.width))
    for name, start, size, shape, _ in plan.layout:
        gaps = 1 + rng.random(c)/10
        for j, (a,b) in enumerate(pairs):
            curve = np.exp(-dt*(b-a)*gaps)
            if shape:
                matrix = np.stack([np.diag(x**np.arange(1,shape[0]+1)) for x in curve])
                values[:,:,j,0,start:start+size] = matrix.reshape(c,size)
            else:
                values[:,:,j,0,start] = curve
    weights = 1 + rng.random((s,c))
    corr = aggregate_plan(values, weights, pairs, mapping, n, plan, slices=kw["slices"], dt=dt,
                          min_buffer=kw["min_buffer"], n_anchors=kw["n_anchors"])
    mant, exp = corr["chain_weights_xf"]
    corr.update(chain_weights_xf=(mant,exp-1200), chain_weights=np.zeros(c),
                anchor_grid_step=kw["anchor_grid_step"])
    summary = dict(n=n, g=kw["g"], theta=kw["theta"], dt=dt, chains=c,
                   operator_plan_fingerprint=plan.fingerprint, energy=-1., energy_se=.01,
                   correlator_data=corr)
    raw = dict(samples=rng.normal(size=(s,c,2)), weights=weights, angular_samples=np.ones((s,c,2)),
               multipole_samples=1+rng.random((s,c,6)), accepts=np.full(c,s), tuned_step_by_chain=np.ones(c),
               correlator_data=corr)
    return (summary,raw) if kw.get("_return_raw") else summary


class HostPlan(unittest.TestCase):
    def test_planning_without_cpu_native_library_or_torch(self):
        script = """
import sys
def reject_cpu_library(event, args):
    if event == 'ctypes.dlopen' and 'libdqcp_cpu' in str(args[0]):
        raise AssertionError('CPU native library opened by GPU plan compilation')
sys.addaudithook(reject_cpu_library)
from cuda_gpu.run_gpu_g_calibration import build_suite
from cpp_cpu.operators import calibration_operators
from cpp_cpu.wrapper import CompiledPlan
from cluster.g_cal_analysis import theta_gate
assert CompiledPlan(5, calibration_operators(5)).width > 0
assert build_suite()[0]
assert 'torch' not in sys.modules
"""
        subprocess.run([sys.executable, "-B", "-c", script], cwd=HERE.parent, check=True)

    def test_plan_layout_fingerprints_and_stress_components(self):
        n = 6
        matrix = np.diag(np.arange(2*n)) + .5j*np.eye(2*n,k=1)
        for avg in (False,True):
            for factory in (standard_operators,higher_order_operators,calibration_operators,extended_high_rank_operators):
                specs = list(factory(n,avg_spatial=avg))
                specs += [OneBodyCustomMatrix("diag",matrix,kind="diag"),
                          OneBodyCustomMatrix("flip",matrix,kind="flip"),
                          SpinRaisingCustomMatrix("cross",3,matrix)]
                specs += [PairStressGEVP("m"+str(m),M=m) for m in range(-2,3)]
                plan = CompiledPlan(n,specs,avg)
                self.assertEqual(plan.fingerprint,operator_plan_fingerprint(specs,n=n,avg_spatial=avg))
                self.assertEqual(plan.width, sum(d.width for d in plan.descriptors))
                self.assertEqual(set(d.opcode for d in plan.descriptors), set(range(1,9)))
                self.assertTrue(plan.matrices.flags.c_contiguous)
                for m in range(-2,3):
                    meta = plan.block_metadata["m"+str(m)]
                    self.assertEqual(meta["magnetic_components"],[m])
                    self.assertEqual(meta["one_point_policy"],"symmetry_known_zero")
                if factory == calibration_operators:
                    self.assertEqual(plan.block_metadata[STRESS]["magnetic_components"],
                                     list(range(-2,3)) if avg else [0])

    def test_malformed_specs(self):
        for spec in (lambda: PairStressGEVP(M=True), lambda: PairStressGEVP(M=3),
                     lambda: PairStressGEVP(M=0, avg_spatial=True),
                     lambda: CompiledPlan(1,[PairStressGEVP()]),
                     lambda: CompiledPlan(3,[OneBodyCustomMatrix("wrong",np.eye(4))]),
                     lambda: CompiledPlan(3,[SpinRaisingPure("excess",7)])):
            with self.assertRaises(ValueError):
                spec()

    def test_native_validator_without_cuda(self):
        cxx = os.environ.get("CXX") or shutil.which("c++") or shutil.which("clang++") or shutil.which("g++")
        if not cxx:
            self.skipTest("C++17 host compiler unavailable")
        # A valid J=1 M=0 tensor exercises the same compiler as the native runner.
        src = r'''
#include "plan_validation.cuh"
#include <cstdlib>
int main() {
    dq_cuda_tables t{};
    t.n=2; t.modes=3;
    double waves[6]={}; int partners[6]={};
    t.pair=waves; t.partner=partners;
    dqcuda::PlanComplex a[16]={};
    a[10]={1.,0.};
    dq_cuda_channel_desc s{};
    s.opcode=OP_PAIR_STRESS_GEVP; s.ell=2; s.scale=1; s.width=1;
    s.right_matrix=-1; s.legacy_slot=-1;
    dq_cuda_operator_plan p{1,1,2,1,&s,nullptr,a};
    auto valid=[&]() {
        try { dqcuda::HostOperatorPlan compiled(t,p); return true; }
        catch(const std::invalid_argument&) { return false; }
    };
    if (!valid()) return 1;
    for(int i=0;i<12;++i) {
        auto saved=s;
        auto old=a[10];
        switch(i) {
            case 0: s.ell=5; break;
            case 1: a[10].x=.5; break;
            case 2: a[3].x=.1; break;
            case 3: a[15].x=.1; break;
            case 4: a[10].x=-1.; break;
            case 5: a[10].y=1.; break;
            case 6: a[10].x=std::numeric_limits<double>::infinity(); break;
            case 7: s.right_matrix=0; break;
            case 8: s.left_matrix=-1; break;
            case 9: s.legacy_slot=19; break;
            case 10: s.scale=2; break;
            case 11: s.width=4; break;
        }
        if(valid()) return i+2;
        s=saved; a[10]=old; a[3]={}; a[15]={};
    }
    return EXIT_SUCCESS;
}'''
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"probe.cpp"
            path.write_text(src, encoding="utf-8")
            exe = Path(tmp)/("probe.exe" if os.name=="nt" else "probe")
            subprocess.run([cxx,"-std=c++17","-Wall","-Wextra","-Werror","-I",str(HERE),
                            str(path),"-o",str(exe)],check=True)
            subprocess.run([str(exe)],check=True)

    def test_source_files_lf(self):
        for path in HERE.iterdir():
            if path.suffix in {".py",".cu",".cuh",".h",".md"} or path.name=="Makefile":
                self.assertNotIn(b"\r\n", path.read_bytes(), path.name)


class HostCampaign(unittest.TestCase):
    def test_grid_and_replayable_plan(self):
        for suite, ns, count in (("ed_g_cal",{5,8,12},32), ("large_n_g_cal",{16,20,24},30)):
            tasks,pairs = campaign.build_suite(suite)
            if suite=="ed_g_cal":
                cpu,_ = campaign.reference.build_suite()
                for a,b in zip(tasks,cpu):
                    for key in ("task_id","n","g","theta","slices","min_buffer","correlator_tau_steps",
                                "anchor_grid_step","seed"):
                        self.assertEqual(a[key],b[key])
            by_id = {t["task_id"]:t for t in tasks}
            self.assertEqual({t["n"] for t in tasks},ns)
            self.assertEqual(len(tasks),count)
            for _,a,b in pairs:
                self.assertEqual(physical_grid(by_id[a]),physical_grid(by_id[b]))
            with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stdout(io.StringIO()) as captured:
                path=Path(tmp)/"plan.json"
                cmd=["--suite",suite,"--out-dir",tmp,"--devices","0,1","--chunk-chains","2",
                     "--list-tasks","--write-plan",str(path),"--shard-count","2"]
                self.assertEqual(campaign.main(cmd),0)
                self.assertEqual(captured.getvalue().splitlines(),list(by_id))
                report=json.loads(path.read_text())
                self.assertEqual(len(report["sampled_table"]),count)
                self.assertEqual(len(report["production_commands"]),2*count)
                self.assertEqual(report["sampled_table"][0]["task"]["devices"],[0,1])
                self.assertTrue(all("cuda_gpu.run_gpu_g_calibration" in c for c in report["production_commands"]))

    def test_blind_shards_xfloat_and_analysis(self):
        with tempfile.TemporaryDirectory() as tmp, patch.object(campaign,"build_suite",tiny_suite), \
                patch.object(campaign,"run_cuda_gpu",side_effect=synthetic_runner):
            cmd=["--out-dir",tmp,"--chains","4","--shard-count","2","--sweeps","2","--warmup","0","--n-anchors","2"]
            tasks,_ = tiny_suite(chains=4,sweeps=2,warmup=0,n_anchors=2)
            out=Path(tmp)
            for index in range(2):
                self.assertEqual(campaign.main(cmd+["--shard-index",str(index)]),0)
            raws = []
            cfg=tasks[0]
            for i in range(2):
                manifest = shard_path(cfg,out,i,2)
                prov=json.loads(manifest.read_text())["provenance"]
                args=(archive_path(manifest,prov["sampling_fingerprint"]),prov["sampling_fingerprint"],
                      cfg["operator_plan_fingerprint"],2,2)
                arrays,corr=load_raw(*args)
                self.assertTrue(np.all(corr["chain_weights_xf"][1] < -1100))
                raws.append((arrays,corr))
            ret=campaign.main(cmd+["--merge-shards","--reconcile-richardson","--analyze"])
            self.assertEqual(ret,0,(out/"manifest.json").read_text())
            merged=json.loads((out/(cfg["task_id"]+".json")).read_text())
            self.assertEqual(merged["provenance"]["engine"],"cuda_gpu")
            self.assertEqual(merged["chains"],4)
            self.assertIn(STRESS,merged["correlators"]["channels"])
            base=dict(raws[0][1])
            for g in ("means_2pt","means_1pt_by_time","means_1pt_t1","means_1pt_t2"):
                base[g]={k:np.concatenate([r[g][k] for _,r in raws]) for k in base[g]}
            base["chain_weights_xf"]=tuple(np.concatenate([r["chain_weights_xf"][i] for _,r in raws]) for i in (0,1))
            # A common binary exponent shift cancels in all weighted ratios.
            mant,exps=base["chain_weights_xf"]
            base["chain_weights_xf"]=mant,exps+1200
            base["chain_weights"]=np.ldexp(mant,exps+1200)
            expected=summarize_plan_correlators(base,calibration_operators(5),deterministic_weights=False)
            np.testing.assert_array_equal(merged["correlators"]["channels"][STRESS]["C_matrix"],
                                          expected["channels"][STRESS]["C_matrix"])
            self.assertTrue(json.loads((out/"calibration_frozen.json").read_text())["frozen"])
            self.assertEqual(campaign.main(cmd+["--n-anchors","4","--merge-shards"]),1)
            manifest=shard_path(cfg,out,0,2)
            path=archive_path(manifest,json.loads(manifest.read_text())["provenance"]["sampling_fingerprint"])
            with path.open("ab") as f:
                f.write(b"tampered")
            self.assertEqual(campaign.main(cmd+["--shard-index","0"]),1)


@unittest.skipUnless(sys.platform.startswith("linux") and (HERE/"libdqcp_cuda.so").is_file(),
                     "requires Linux Python and the native CUDA shared library")
class NativePlan(unittest.TestCase):
    @staticmethod
    def measure(*args,**kwargs):
        from cuda_gpu import measure_pair_gpu
        return measure_pair_gpu(*args,**kwargs)

    def test_independent_wick_standard_and_higher(self):
        from cpp_cpu.test_high_rank_framework import physical_configuration
        from so5_sphere_qmc.correlators import CorrelatorEstimator
        n=5
        _,greens=physical_configuration(n)
        for avg in (False,True):
            for higher in (False,True):
                specs=(higher_order_operators if higher else standard_operators)(n,avg_spatial=avg)
                expected=CorrelatorEstimator(n,1.,avg_spatial=avg,higher_order=higher).evaluate_pair(greens)
                got=self.measure(n,1.,.04,greens,avg_spatial=avg,operators=specs)
                for actual,oracle in zip(got,expected):
                    self.assertEqual(actual.keys(),oracle.keys())
                    for key in actual:
                        np.testing.assert_allclose(actual[key],oracle[key],err_msg=key,**TOL)

    def test_fock_all_m_stress(self):
        from cpp_cpu.test_high_rank_framework import physical_configuration
        from cpp_cpu.test_stress_wick import PairFockOracle
        for n in (2,4):
            layers,greens=physical_configuration(n)
            oracle=PairFockOracle(n).correlators(layers[0],layers[2]@layers[1],layers[3])
            specs=[PairStressGEVP(f"{m}_{part}",M=m,component=part)
                   for m in [None,-2,-1,0,1,2] for part in ("real","imag")]
            two,late,early=self.measure(n,1.,.04,np.array(greens)[:,0],operators=specs)
            self.assertEqual((late,early),({},{}))
            oracle[None]=sum(oracle.values())/5
            for m,expected in oracle.items():
                np.testing.assert_allclose(two[f"{m}_real"]+1j*two[f"{m}_imag"],expected,**TOL)

    def test_stress_ed_trial_state_and_zero_endpoint_slots(self):
        from cpp_cpu.test_stress_ed import InteractingStressOracle
        from cuda_gpu import CudaEngine
        from so5_sphere_qmc.correlators import PropagatorCache
        n=4
        exact,means=InteractingStressOracle(n,.84).measure(0.,0.,0.)
        layers=np.tile(np.eye(2*n,dtype=complex),(2,1,1,1))
        g=np.ascontiguousarray(PropagatorCache(layers).displaced_pair(0,2))
        ops=[PairStressGEVP(str(m),M=m) for m in range(-2,3)]
        engine=CudaEngine(n,.84,.02,operators=ops)
        raw=np.full((1,3,engine.width),np.nan)
        engine.lib.dq_cuda_measure_pair_plan(engine._table,ctypes.byref(engine.plan.native),1,
                                             g.ctypes.data,raw.ctypes.data)
        for j,m in enumerate(range(-2,3)):
            np.testing.assert_allclose(raw[0,0,4*j:4*j+4].reshape(2,2),exact[m],**TOL)
            np.testing.assert_allclose(means[m],0,rtol=0,atol=1e-12)
        np.testing.assert_array_equal(raw[:,1:],0)

    def test_extended_ranks_against_fock_coefficients(self):
        from cpp_cpu.test_high_rank_framework import physical_configuration, FockDeterminant, orbital_matrices
        n=6
        layers,greens=physical_configuration(n)
        fock=FockDeterminant(layers)
        rng=np.random.default_rng(2051)
        left,right=(rng.normal(size=(12,12))*.08+1j*rng.normal(size=(12,12))*.08 for _ in range(2))
        specs=list(extended_high_rank_operators(n))+[SpinRaisingCustomMatrix("cross_"+p,5,left,right,component=p)
                                                    for p in ("real","imag")]
        specs += [SpinRaisingPure("stable_T",2,scale=2.),SpinRaisingInserted("stable_dT",2)]
        two=self.measure(n,1.,.04,greens,operators=specs)[0]
        pure=fock.coefficients()
        for rank in range(3,7):
            np.testing.assert_allclose(two[f"t{rank}"],pure[rank].real,**TOL)
        np.testing.assert_allclose(two["stable_T"],4*pure[2].real,**TOL)
        for family,valley,ranks in (("dt",np.diag([1.,-1.]),range(2,6)),("hook",np.eye(2),range(2,5))):
            expected=np.mean([fock.coefficients(a,a) for a in orbital_matrices(n,1,True,valley)],axis=0)
            for rank in ranks:
                key=(f"hook_{rank}1" if family=="hook" else ("stable_dT" if rank==2 else f"dt{rank}"))
                np.testing.assert_allclose(two[key],expected[rank].real,err_msg=key,**TOL)
        np.testing.assert_allclose(two["stable_T"],two["tensor_T"],**TOL)
        np.testing.assert_allclose(two["stable_dT"],two["dT"],**TOL)
        np.testing.assert_allclose(two["cross_real"]+1j*two["cross_imag"],fock.coefficients(left,right)[5],**TOL)

    def test_scaled_adversarial_oracles(self):
        from cpp_cpu import test_high_rank_framework as oracle
        case=oracle.HighRankFramework()
        with patch.object(oracle,"measure_pair_cpp",self.measure):
            case.test_full_svd_extreme_tail_and_complex_insertion()
            case.test_rank_five_gram_and_scaled_elementary_coefficients()
            case.test_mixed_identity_at_all_degrees_of_full_rank_complex_h()
            case.test_uniform_scale_and_metric_rejection()

    def test_exact_null_rows_and_representable_subnormal(self):
        from cpp_cpu.test_high_rank_framework import metric_pair
        rng = np.random.default_rng(84)
        d = 10
        source = rng.normal(size=(2,d)) + 1j*rng.normal(size=(2,d))
        hole = np.zeros((d,d), dtype=complex)
        hole[[1,7]] = source
        # The only nonzero two-particle coefficient is the squared area of
        # these two row vectors. A J insertion counts the two occupied indices.
        area = np.linalg.det(source @ source.conj().T).real
        channels = [SpinRaisingPure("area",2), SpinRaisingPure("null",3),
                    SpinRaisingCustomMatrix("count",2,np.diag([1.,-1.]*5))]
        two = self.measure(5,1.,.04,metric_pair(hole,hole),operators=channels)[0]
        np.testing.assert_allclose(two["area"],area,rtol=1e-13,atol=0.)
        np.testing.assert_allclose(two["count"],4*area,rtol=1e-13,atol=0.)
        np.testing.assert_array_equal(two["null"],0.)

        # The tiny column is oblique. After removing its projection onto
        # the large column, its remaining singular length is DBL_TRUE_MIN.
        tiny = np.nextafter(0.,1.)
        hole = np.array([[2.**1022,tiny],[0.,tiny]],dtype=complex)
        measured = self.measure(1,1.,.04,metric_pair(hole,hole),
                                operators=[SpinRaisingPure("area",2)])[0]
        np.testing.assert_allclose(measured["area"],2.**-104,rtol=1e-13,atol=0.)

    def test_full_degree_against_independent_complex_determinant(self):
        from cpp_cpu.test_high_rank_framework import metric_pair
        rng = np.random.default_rng(76763)
        for d in (96,128):
            with self.subTest(d=d):
                def unitary():
                    x = rng.normal(size=(d,d)) + 1j*rng.normal(size=(d,d))
                    return np.linalg.qr(x)[0]
                h = (unitary()*np.exp(np.linspace(-.8,.8,d))) @ unitary().conj().T
                specs = [SpinRaisingPure("det",d),
                         SpinRaisingCustomMatrix("count",d,np.diag([1.,-1.]*(d//2)))]
                two = self.measure(d//2,1.,.04,metric_pair(h,h),operators=specs)[0]
                reference = np.exp(2*np.linalg.slogdet(h)[1])
                np.testing.assert_allclose(two["det"],reference,rtol=1e-13,atol=0.)
                np.testing.assert_allclose(two["count"],d*d*reference,rtol=1e-13,atol=0.)

    def test_dense_and_harmonic_one_body_batched(self):
        from cpp_cpu.operators import spherical_harmonic_bands_any_l
        n=5
        rng=np.random.default_rng(895)
        def matrices(shape):
            return .12*(rng.normal(size=shape)+1j*rng.normal(size=shape))
        g=matrices((8,3,2*n,2*n))
        al,ar=matrices((2*n,2*n)),matrices((2*n,2*n))
        specs=[OneBodyCustomMatrix(kind+part,al,ar,kind=kind,component=part,spin_sign=1,scale=-.8)
               for kind in ("diag","flip") for part in ("real","imag")]
        specs+= [SpinFlip1Body("L3",3,"identity"),Diag1Body("diag3",3,"identity",spin_sign=1)]
        two,late,early=self.measure(n,1.,.03,g,operators=specs)
        tr=lambda a: np.trace(a,axis1=-2,axis2=-1)
        def flip(l,r):
            return tr(l.conj().T@g[6]@r@g[5])+tr(l.conj().T@g[7]@r@g[4])
        def diag(l,r):
            a=tr(l.conj().T@(g[2]+g[3]))
            b=tr(r@(g[0]+g[1]))
            return (a*b+tr(l.conj().T@g[6]@r@g[4])+tr(l.conj().T@g[7]@r@g[5]),a,b)
        value,a,b=diag(al,ar)
        for p in ("real","imag"):
            part=lambda x: getattr(x,p)
            for x,y in ((two["flip"+p],.64*part(flip(al,ar))),(two["diag"+p],.64*part(value)),
                        (late["diag"+p],-.8*part(a)),(early["diag"+p],-.8*part(b))):
                np.testing.assert_allclose(x,y,**TOL)
        bands=spherical_harmonic_bands_any_l(n,3)[3]
        mats=[np.kron(y,np.eye(2)) for m,v in bands for y in
              ([np.diag(v,-m),np.diag(v,m)] if m else [np.diag(v)])]
        np.testing.assert_allclose(two["L3"],np.mean([flip(y,y).real for y in mats],axis=0),**TOL)
        for row,v in zip((two,late,early),diag(mats[0],mats[0])):
            np.testing.assert_allclose(row["diag3"],v.real,**TOL)
        # The public compiler interns the dense L=3 matrices. Exercise the C ABI
        # band representation independently (the input Green matrices are batched).
        from cuda_gpu import CudaEngine
        from cpp_cpu.wrapper import unpack_plan
        engine=CudaEngine(n,1.,.03,operators=specs[-2:])
        for desc in engine.plan.descriptors:
            desc.left_matrix=desc.right_matrix=-1
        raw=np.empty((3,3,engine.width))
        engine.lib.dq_cuda_measure_pair_plan(engine._table,ctypes.byref(engine.plan.native),3,
                                             g.ctypes.data,raw.ctypes.data)
        for i,expected in enumerate((two,late,early)):
            values=unpack_plan(raw[:,i,:],engine.plan,endpoint=(i!=0))
            for key,v in values.items():
                np.testing.assert_allclose(v,expected[key],**TOL)

    def test_native_rejects_invalid_arrays_and_nonfinite_output(self):
        from cuda_gpu import CudaEngine
        n=4
        engine=CudaEngine(n,1.,.04,operators=[PairStressGEVP()])
        plan=engine.plan
        g=np.zeros((8,1,2*n,2*n),dtype=np.complex128)
        out=np.empty((1,3,plan.width))
        def call():
            return engine.lib.dq_cuda_measure_pair_plan(ctypes.byref(engine.tables),ctypes.byref(plan.native),
                1,g.ctypes.data,out.ctypes.data)
        call()
        self.assertTrue(np.all(out==0))
        g[0,0,0,0]=np.nan
        with self.assertRaises(FloatingPointError):
            call()
        g[:]=0
        plan.matrices[0,-1,-1]=1
        with self.assertRaises(FloatingPointError):
            call()
        with self.assertRaises(ValueError):
            self.measure(n,1.,.04,g[:7])
        g.fill(1e200)
        with self.assertRaises(FloatingPointError):
            self.measure(n,1.,.04,g,operators=[OneBodyCustomMatrix("overflow",np.eye(2*n))])

    def test_live_replay_legacy_parity(self):
        from cuda_gpu import CudaEngine
        n=5
        tapes=replay_inputs(n,.84,.02,8,2,2,1541)
        for higher in (False,True):
            opts=dict(tau_steps=[0,1,2],bridge_weight=.25,chunk_chains=1,higher_order=higher)
            legacy=CudaEngine(n,.84,.02).run(*tapes,**opts)
            specs=(higher_order_operators if higher else standard_operators)(n)
            actual=CudaEngine(n,.84,.02,operators=specs).run(*tapes,**opts)
            np.testing.assert_array_equal(actual["decisions"],legacy["decisions"])
            for group in ("means_2pt","means_1pt_t2","means_1pt_t1","means_1pt_by_time"):
                a,b=(v["correlator_data"][group] for v in (actual,legacy))
                self.assertEqual(a.keys(),b.keys())
                for key in a:
                    np.testing.assert_allclose(a[key],b[key],err_msg=key,**TOL)

    def test_optional_per_pair_reduced_accumulation(self):
        from cuda_gpu import CudaEngine
        n=4
        engine=CudaEngine(n,.84,.02,operators=calibration_operators(n))
        tapes=replay_inputs(n,.84,.02,8,2,4,76593)
        result=engine.run(*tapes,warmup=1,tau_steps=[0,2,4],n_anchors=2,anchor_grid_step=1,
                          per_pair=True,bridge_weight=.25,chunk_chains=1)
        raw=result["raw_pairs"]
        sums=np.einsum("rc,rcpjw->cpjw",result["weights"],raw)
        _,exponents=result["correlator_data"]["chain_weights_xf"]
        np.testing.assert_allclose(result["pair_sums"],np.ldexp(sums,-exponents[:,None,None,None]),**TOL)

    def test_live_calibration_geometry_and_analysis(self):
        from cuda_gpu import run_cuda_gpu
        from cluster.g_cal_analysis import theta_gate
        for n in (5,8,12,16):
            for grid in (1,2):
                run=run_cuda_gpu(n,.84,.24,12*grid,0,2,2,seed=30,operators=calibration_operators(n),
                    n_anchors=2,min_buffer=grid,anchor_grid_step=grid,correlator_tau_steps=[0,2*grid,4*grid,6*grid])
                corr=run["correlator_data"]
                self.assertEqual(corr["anchor_grid_step"],grid)
                self.assertEqual(corr["means_2pt"][STRESS].shape,(2,4,2,2))
                self.assertTrue(np.isfinite(corr["means_2pt"][STRESS]).all())
                self.assertEqual(corr["block_metadata"][STRESS]["magnetic_components"],list(range(-2,3)))
                self.assertIn(STRESS,run["correlators"]["channels"])
                self.assertIn("dimensions",run["correlators"]["self_calibrated"])
                self.assertIn("eligible",theta_gate(run,[STRESS]))

    def test_multi_gpu_bitwise_calibration(self):
        from cuda_gpu import run_cuda_gpu
        from cuda_gpu.test_v4_wp4 import assert_bitwise
        kw=dict(n=5,g=.84,theta=.16,slices=8,warmup=0,sweeps=2,chains=4,seed=3109,
                operators=calibration_operators(5),anchor_grid_step=2,n_anchors=2,
                correlator_tau_steps=[0,2,4],bridge_weight=.25)
        a=run_cuda_gpu(**kw)
        b=run_cuda_gpu(**kw,devices=[0,0],chunk_chains=1)
        assert_bitwise(self,a,b)

    def test_live_campaign_tiny(self):
        for shards in (1,2):
            with self.subTest(shards=shards), tempfile.TemporaryDirectory() as tmp, \
                    patch.object(campaign,"build_suite",tiny_suite):
                args=["--out-dir",tmp,"--warmup","0","--sweeps","2","--chains",str(2*shards),
                      "--shard-count",str(shards),"--n-anchors","2"]
                for index in range(shards):
                    stage=["--shard-index",str(index)] if shards>1 else []
                    self.assertEqual(campaign.main(args+stage),0)
                merge=["--merge-shards"] if shards>1 else []
                code=campaign.main(args+merge+["--reconcile-richardson","--analyze"])
                self.assertEqual(code,0,(Path(tmp)/"manifest.json").read_text())
                self.assertTrue(json.loads((Path(tmp)/"calibration_frozen.json").read_text())["frozen"])


if __name__ == "__main__":
    unittest.main()
