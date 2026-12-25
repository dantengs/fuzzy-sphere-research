"""Three-point CUDA ABI, independent Fock oracles, sampling and exact shard pooling."""
import contextlib
import ctypes
import io
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from cpp_cpu.ope import (CompiledTriplePlan, Triple1Body, TripleSpinRaisingPairSinglet,
                         TripleSpinRaisingPure, TripleTerm, required_pairs_for_triples,
                         standard_ope_specs, triple_plan_fingerprint)
from cpp_cpu.wrapper import replay_inputs
from cuda_gpu import run_gpu_ope as campaign

HERE=Path(__file__).resolve().parent
NATIVE=sys.platform.startswith("linux") and (HERE/"libdqcp_cuda.so").is_file()
TOL=dict(rtol=1e-13,atol=1e-13)


def _fixture(n,cuts):
    from scipy.linalg import expm
    from so5_sphere_qmc.banded import BandedChannels
    from so5_sphere_qmc.correlators import PropagatorCache
    ch=BandedChannels(n,1.,.04)
    fields=np.random.default_rng(419+n).normal(scale=.18,size=(4,ch.n_fields))
    layers=np.stack([expm(a) for a in ch.assemble(fields)])
    cache=PropagatorCache(layers[:,None])
    a,b,c=cuts
    greens=tuple(v[0] for t in cuts for v in cache.equal_time(t))
    greens+=tuple(v[0] for i,j in ((a,b),(b,c),(a,c)) for v in cache.displaced_pair(i,j)[4:])
    return layers,greens


def _synthetic(**kw):
    n,c=kw["n"],kw["chains"]
    triple,pair=campaign.plans(n)
    triples=kw["ope_triples"]
    pairs=required_pairs_for_triples(triples,kw["slices"])
    count=1+(kw["sweeps"]-1)//kw["measure_every"]
    rng=np.random.default_rng(kw["seed"])
    weights=(rng.uniform(.55,.99,c), np.full(c,-1200,np.int64))
    ps=np.zeros((c,len(pairs),3,pair.width))
    ps[:,:,0,:]=rng.uniform(.8,1.1,(c,len(pairs),pair.width))
    ts=rng.uniform(.1,.3,(c,len(triples),3,triple.width))
    for name,start,width in triple.layout:
        if name=="ward_Q":
            ts[:,:,0,start]=2*ts[:,:,2,start]
    return {},dict(triples=triples,pairs=pairs,pair_sums=ps,triple_sums=ts,
        correlator_data=dict(operator_plan_fingerprint=pair.fingerprint),
        ope_data=dict(chain_weights_xf=weights,triple_plan_fingerprint=triple.fingerprint,count=count))


class HostOPE(unittest.TestCase):
    def test_plan_geometry_and_list(self):
        for suite,ns in (("ed_ope",(4,5,8)),("large_n_ope",(12,16,20,24))):
            with tempfile.TemporaryDirectory() as folder, contextlib.redirect_stdout(io.StringIO()) as capture:
                path=Path(folder)/"plan.json"
                self.assertEqual(campaign.main(["--suite",suite,"--write-plan",str(path),"--list-tasks",
                    "--dtau-l","0","2","--dtau-r","1,3","--n-anchors","2","--min-buffer","3"]),0)
                rows=json.loads(path.read_text())["sampled_table"]
                self.assertEqual([r["task"]["n"] for r in rows],list(ns))
                self.assertEqual(capture.getvalue().splitlines(),[r["task"]["task_id"] for r in rows])
                for row in rows:
                    cfg=row["task"]
                    plan,pair=campaign.plans(cfg["n"])
                    self.assertEqual({d.opcode for d in plan.descriptors},{1,2,3})
                    self.assertEqual(cfg["operator_plan_fingerprint"],pair.fingerprint)
                    self.assertEqual(cfg["triple_plan_fingerprint"],triple_plan_fingerprint(plan.specs,n=cfg["n"]))
                    self.assertEqual(cfg["pairs"],list(map(list,required_pairs_for_triples(cfg["triples"],cfg["slices"]))))
                    self.assertEqual({(b-a,c-b) for a,b,c in cfg["triples"]},{(0,1),(0,3),(2,1),(2,3)})
                    if cfg["n"]==4:
                        self.assertEqual(cfg["g"],.8870575105187036)

    def test_import_and_plan_compile_without_native_cpu_or_torch(self):
        script="""
import sys
def audit(event,args):
    if event=='ctypes.dlopen' and 'libdqcp_cpu' in str(args[0]):
        raise AssertionError('loaded CPU binary')
    if event=='import' and args[0]=='torch':
        raise AssertionError('imported torch')
sys.addaudithook(audit)
import cuda_gpu
from cuda_gpu.run_gpu_ope import plans
assert plans(4)[0].width>0
assert 'torch' not in sys.modules
"""
        subprocess.run([sys.executable,"-B","-c",script],cwd=HERE.parent,check=True)

    def test_compiled_validation_without_cuda(self):
        compiler=os.environ.get("CXX") or shutil.which("c++") or shutil.which("clang++") or shutil.which("g++")
        if not compiler:
            self.skipTest("requires a C++17 compiler")
        src=r'''
#include "triple_validation.cuh"
#include <limits>
int main() {
    dq_cuda_triple_channel_desc channels[3]{};
    auto &p=channels[0], &o=channels[1], &s=channels[2];
    p.opcode=1; p.rank1=p.rankm=p.conjugate_sign=p.width=1; p.scale=1;
    o.opcode=2; o.kind=1; o.s1=o.sm=o.s2=o.conjugate_sign=1; o.nterms=1; o.width=3; o.scale=1;
    s.opcode=3; s.kind=0; s.rank1=s.conjugate_sign=s.width=1; s.scale=1;
    dq_cuda_triple_term term{};
    double matrix[32]{};
    dq_cuda_triple_plan plan{3,5,1,1,channels,&term,matrix};
    auto valid=[&]{
        try { dqcuda::HostTriplePlan compiled(2,plan); return true; }
        catch(const std::invalid_argument&) { return false; }
    };
    if(!valid()) return 1;
    for(int i=0;i<16;++i) {
        auto pa=p, oa=o, sa=s;
        switch(i) {
        case 0: p.rankm=4; break;
        case 1: p.conjugate_sign=-1; break;
        case 2: o.s1=0; break;
        case 3: o.sm=2; break;
        case 4: o.s2=0; break;
        case 5: o.kind=2; break;
        case 6: o.width=2; break;
        case 7: o.first_term=1; break;
        case 8: term.mid=1; break;
        case 9: term.imag=std::numeric_limits<double>::quiet_NaN(); break;
        case 10: matrix[7]=std::numeric_limits<double>::infinity(); break;
        case 11: s.kind=2; break;
        case 12: s.rank1=5; break;
        case 13: s.opcode=1000; break;
        case 14: s.component=2; break;
        case 15: p.scale=std::numeric_limits<double>::quiet_NaN(); break;
        }
        if(valid()) return i+2;
        p=pa; o=oa; s=sa; term={}; matrix[7]=0.;
    }
    return 0;
}'''
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/"validate.cpp"
            path.write_text(src,encoding="utf-8")
            exe=Path(tmp)/("validate.exe" if os.name=="nt" else "validate")
            subprocess.run([compiler,"-std=c++17","-Werror","-Wall","-Wextra","-I",str(HERE),str(path),
                            "-o",str(exe)],check=True)
            subprocess.run([str(exe)],check=True,env=dict(os.environ,PATH=str(Path(compiler).parent)+os.pathsep+os.environ["PATH"]))

    def test_exact_shard_archive_and_analysis(self):
        from cpp_cpu.ope import summarize_ope_correlators
        from cpp_cpu.ope_analysis import aggregate_ope_reduced
        from cpp_cpu.wrapper import unpack_plan
        with tempfile.TemporaryDirectory() as folder, patch.object(campaign,"run_cuda_gpu",side_effect=_synthetic):
            tmp=Path(folder)
            base=["--out-dir",folder,"--only-task","N04_ope","--chains","4","--shard-count","2",
                  "--warmup","0","--sweeps","3","--measure-every","2","--dtau-l","1","--dtau-r","1"]
            for index in (0,1):
                self.assertEqual(campaign.main(base+["--shard-index",str(index)]),0)
            ret=campaign.main(base+["--merge-shards","--analyze"])
            self.assertEqual(ret,0,(tmp/"manifest_N04_ope.json").read_text())
            result=json.loads((tmp/"N04_ope.json").read_text())
            p=result["provenance"]
            cfg=p["task"]
            plan,pair=campaign.plans(4)
            archive=campaign.archive_path(tmp/"N04_ope.json",p["sampling_fingerprint"])
            with np.load(archive,allow_pickle=False) as f:
                ts,ps,wm,we=[f[k] for k in ("triple_sums","pair_sums","weight_mantissa","weight_exponent")]
            self.assertTrue(np.all(we==-1200))
            chunks=[_synthetic(n=4,chains=2,slices=cfg["slices"],ope_triples=cfg["triples"],
                               sweeps=3,measure_every=2,seed=seed)[1] for seed in p["sampling"]["seeds"]]
            for key,loaded in (("triple_sums",ts),("pair_sums",ps)):
                np.testing.assert_array_equal(loaded,np.concatenate([r[key] for r in chunks]))
            # Repeat the reduction at unit exponent independently. Global rescaling
            # preserves every full and deleted-chain ratio, including complex marginals.
            zero=np.zeros_like(we)
            pm=ps/wm[:,None,None,None]
            pd=dict(pairs=cfg["pairs"],chain_weights_xf=(wm,zero))
            for i,k in enumerate(("means_2pt","means_1pt_t2","means_1pt_t1")):
                pd[k]=unpack_plan(pm[:,:,i,:],pair,i!=0)
            ym,ye=np.frexp(ts)
            reduced=aggregate_ope_reduced((wm,zero,ym,ye,ts/wm[:,None,None,None]),2,cfg["triples"],
                plan=plan,slices=cfg["slices"],dt=cfg["dt"],pair_data=pd)
            oracle=campaign._json_finite(summarize_ope_correlators(reduced))
            for op in plan.specs:
                for quantity in ("raw","connected","ratio"):
                    self.assertEqual(result["ope"]["channels"][op.name][quantity],
                                     oracle["channels"][op.name][quantity])
            self.assertEqual(campaign.main(base+["--analyze"]),0)
            self.assertEqual(campaign.main(base+["--warmup","1","--analyze"]),1)
            with archive.open("ab") as f:
                f.write(b"bad")
            self.assertEqual(campaign.main(base+["--analyze"]),1)

    def test_lf_sources(self):
        for path in HERE.iterdir():
            if path.suffix in {".cu",".cuh",".h",".py",".md"} or path.name=="Makefile":
                self.assertNotIn(b"\r\n",path.read_bytes(),str(path))


@unittest.skipUnless(NATIVE,"requires Linux and the native CUDA library")
class NativeOPE(unittest.TestCase):
    @staticmethod
    def evaluate(n,greens,specs):
        from cuda_gpu import measure_triple_gpu
        return measure_triple_gpu(n,1.,.04,greens,ope_operators=specs)

    def test_standard_and_singlet_multiplets_against_projected_fock(self):
        from cpp_cpu.ed_ope import SlaterFockOracle
        for n in (4,5):
            cuts=(0,2,4)
            layers,greens=_fixture(n,cuts)
            fock=SlaterFockOracle(layers)
            specs=list(standard_ope_specs(n))
            specs.extend(TripleSpinRaisingPairSinglet(f"kind{k}",1,k) for k in ([1,3] if n==4 else [1,2,3]))
            actual=self.evaluate(n,greens,specs)
            for op in specs:
                expected=fock.evaluate(cuts,op)
                for row in range(3):
                    np.testing.assert_allclose(actual[row][op.name],expected[row].real,err_msg=op.name,**TOL)

    def test_dense_complex_coincident_and_batched(self):
        from cpp_cpu.ed_ope import SlaterFockOracle
        n=2
        rng=np.random.default_rng(74)
        matrices=[(rng.normal(size=(4,4))+1j*rng.normal(size=(4,4)))/6 for _ in range(6)]
        terms=[TripleTerm(1+.25j,*matrices[:3]), TripleTerm(-.7+.2j,*matrices[3:])]
        specs=[Triple1Body(kind+comp,kind=kind,component=comp,terms=terms,s2=-1,sm=1,s1=-1)
               for kind in ("flip_diag_flip","diag_diag_diag") for comp in ("real","imag")]
        cases=[_fixture(n,cut) for cut in ((2,2,2),(0,2,4))]
        got=self.evaluate(n,np.stack([g for _,g in cases],axis=1),specs)
        for batch,cut in enumerate(((2,2,2),(0,2,4))):
            fock=SlaterFockOracle(cases[batch][0])
            for op in specs:
                target=fock.evaluate(cut,op)
                for row in range(3):
                    np.testing.assert_allclose(got[row][op.name][batch],getattr(target[row],op.component),**TOL)

    def test_wide_singlet_unfactored_wick(self):
        # The CPU test includes an independent explicit quartic Wick sum, complex
        # unequal densities, and opposing middle-edge tilts through 2**700.
        # The module checks native CPU availability at import for its own decorators.
        with patch("cpp_cpu.wrapper.load_lib",side_effect=FileNotFoundError):
            from cpp_cpu.test_ope_framework import NativeFockParity
        from cuda_gpu import measure_triple_gpu
        case=NativeFockParity()
        with patch("cpp_cpu.wrapper.measure_triple_cpp",measure_triple_gpu):
            case.test_singlet_complex_unequal_spin_density_and_extreme_blocks()
            case.test_v4_n5_ranks_one_to_three_against_sector_fock()
            case.test_graded_n6_n8_mixed_rank_23_33_and_all_splits()

    def test_exact_wedges_rank_three_and_extreme_column_scales(self):
        n,d=4,8
        # Disjoint column supports isolate a single mixed minor in Cauchy-Binet.
        a=np.diag([2.**600,2.**-600,1.,0.,0.,0.,0.,0.]).astype(complex)
        b=np.zeros_like(a)
        b[0,3]=1j; b[1,4]=.5; b[2,5]=-2j
        metric=np.diag([1.,-1.]*n)
        def edges(h):
            dual=metric@h.conj().T@metric
            return [h,h,dual,dual]
        greens=[np.zeros((d,d),complex)]*6+edges(np.zeros_like(a))+edges(b)+edges(a)
        r=self.evaluate(n,greens,[TripleSpinRaisingPure("three",3,3)])
        np.testing.assert_allclose(r[0]["three"],1.,**TOL)
        a=np.diag([1.,1.,0.,0.,0.,0.,0.,0.]).astype(complex)
        b[:]=0
        b[0,3]=2.**461; b[1,3]=2.**-461
        b[:,4]=2j*b[:,3]
        greens[10:]=edges(b)+edges(a)
        value=self.evaluate(n,greens,[TripleSpinRaisingPure("wedge",2,2)])[0]["wedge"]
        self.assertEqual(value,0.)

    def test_bad_metric_nonfinite_and_dimension(self):
        _,greens=_fixture(2,(0,2,4))
        specs=[TripleSpinRaisingPure("p")]
        for k in (8,12,16):
            g=np.array(greens)
            g[k,0,0]+=.1
            with self.assertRaises(FloatingPointError):
                self.evaluate(2,g,specs)
        g=np.array(greens)
        g[0,0,0]=np.nan
        with self.assertRaises((ValueError,FloatingPointError)):
            self.evaluate(2,g,specs)
        with self.assertRaises(ValueError):
            self.evaluate(2,greens[:-1],specs)
        with self.assertRaises(ValueError):
            self.evaluate(2,greens,CompiledTriplePlan(3,specs))

    def test_compact_raw_thinning_and_finite_theta_ward(self):
        from cuda_gpu import CudaEngine,run_cuda_gpu
        n=4
        specs=standard_ope_specs(n)
        engine=CudaEngine(n,.9,.02)
        opts=dict(ope_operators=specs,ope_triples=[(1,2,4),(4,6,7)],measure_every=2,
                  measure_offset=1,bridge_weight=.25,step=.3)
        tapes=replay_inputs(n,.9,.02,8,3,5,822)
        raw=engine.run(*tapes,warmup=1,store_raw_ope=True,**opts)
        compact=engine.run(*tapes,warmup=1,store_raw_ope=False,**opts)
        self.assertEqual(raw["raw_triples"].shape[:3],(2,3,2))
        self.assertIsNone(compact.get("raw_triples"))
        for key in ("weights","decisions","pair_sums","triple_sums"):
            np.testing.assert_array_equal(raw[key],compact[key],err_msg=key)
        exp=raw["ope_data"]["chain_weights_xf"][1]
        measured=raw["weights"][1::2]
        for key,samples in (("triple_sums","raw_triples"),("pair_sums","raw_pairs")):
            reference=np.einsum("rc,rcpjw->cpjw",measured,raw[samples])
            np.testing.assert_allclose(raw[key],np.ldexp(reference,-exp[:,None,None,None]),**TOL)
        production=dict(n=n,g=.9,theta=.16,slices=8,chains=3,warmup=1,sweeps=4,seed=896,**opts)
        full,r=run_cuda_gpu(**production,store_raw_ope=True,_return_raw=True)
        _,c=run_cuda_gpu(**production,store_raw_ope=False,_return_raw=True)
        self.assertEqual(len(r["raw_triples"]),2)
        self.assertIsNone(c.get("raw_triples"))
        np.testing.assert_array_equal(r["triple_sums"],c["triple_sums"])
        np.testing.assert_array_equal(r["pair_sums"],c["pair_sums"])
        summary=summarize_for_test(r["ope_data"])
        ward=summary["channels"]["ward_Q"]["ward_ratio"]
        for k in ("value","leave_one_out"):
            np.testing.assert_allclose(ward[k],1.,**TOL)
        self.assertIsNotNone(full)

    def test_multi_gpu_bitwise(self):
        from cuda_gpu import run_cuda_gpu
        opts=dict(n=5,g=.9,theta=.12,slices=6,chains=4,warmup=0,sweeps=2,seed=953,step=.22,
                  ope_operators=standard_ope_specs(5),ope_triples=[(1,2,3),(2,3,4)],bridge_weight=.25)
        _,a=run_cuda_gpu(**opts,_return_raw=True)
        _,b=run_cuda_gpu(**opts,devices=[0,0],chunk_chains=1,_return_raw=True)
        for key in ("triple_sums","pair_sums","weights","samples"):
            np.testing.assert_array_equal(a[key].view(np.uint64),b[key].view(np.uint64),err_msg=key)

    def test_runner_live_shard_merge(self):
        with tempfile.TemporaryDirectory() as tmp:
            args=["--out-dir",tmp,"--suite","ed_ope","--only-task","N04_ope","--warmup","0","--sweeps","1",
                  "--chains","4","--shard-count","2","--dtau-l","1","--dtau-r","1","--n-anchors","1"]
            # Short finite projection retains every normalization pair.
            actual_build=campaign.build_suite
            def short(*args,**kwargs):
                rows=actual_build(*args,**kwargs)
                for cfg in rows:
                    cfg.update(slices=8,theta=8*cfg["dt"])
                    t,p=campaign.build_time_triples(8,cfg["dtau_l"],cfg["dtau_r"],
                        n_anchors=cfg["n_anchors"],min_buffer=cfg["min_buffer"])
                    cfg.update(triples=list(map(list,t)),pairs=list(map(list,p)))
                return rows
            with patch.object(campaign,"build_suite",short):
                for stage in (["--shard-index","0"],["--shard-index","1"],["--merge-shards","--analyze"]):
                    ret=campaign.main(args+stage)
                    msg=" ".join(p.read_text() for p in Path(tmp).glob("manifest*.json"))
                    self.assertEqual(ret,0,msg)
            report=json.loads((Path(tmp)/"ope_analysis_N04_ope.json").read_text())["N04_ope"]
            np.testing.assert_allclose(report["channels"]["ward_Q"]["ward_ratio"]["value"],1.,**TOL)


def summarize_for_test(data):
    from cpp_cpu.ope import summarize_ope_correlators
    return summarize_ope_correlators(data)


if __name__=="__main__":
    unittest.main()
