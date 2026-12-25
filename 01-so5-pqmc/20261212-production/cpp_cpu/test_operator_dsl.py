"""Operator specification, layout, and native integration checks."""
import json
import math
import pickle
from pathlib import Path
import sys
import unittest
import numpy as np

_ROOT = str(Path(__file__).resolve().parents[1])
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)
from cpp_cpu.operators import (
    SpinFlip1Body, Diag1Body, SpinRaisingPure, SpinRaisingInserted,
    SpinRaisingCustomMatrix, PluginOperator, standard_operators,
    higher_order_operators, extended_high_rank_operators, parse_operator_spec, PairSingletBlock, spherical_harmonic_bands_any_l,
    operator_spec, operator_plan_fingerprint, spherical_harmonic_bands,
)
from cpp_cpu.wrapper import CompiledPlan, unpack_plan, aggregate_plan, summarize_plan_correlators
from so5_sphere_qmc.angular import spherical_harmonic_bands as reference_bands


class OperatorDSLTests(unittest.TestCase):
    def test_presets_and_cli(self):
        self.assertEqual(parse_operator_spec('t6'), SpinRaisingPure('t6', 6))
        self.assertEqual(parse_operator_spec('pure:x:6'), SpinRaisingPure('x', 6))
        self.assertEqual(parse_operator_spec('inserted:x:3:2'), SpinRaisingInserted('x', 3, 2))
        for n in range(1, 9):
            standard = standard_operators(n)
            higher = higher_order_operators(n)
            extended = extended_high_rank_operators(n)
            self.assertEqual(higher[:len(standard)], standard)
            self.assertTrue(set(x.name for x in higher) <= set(x.name for x in extended))
            if n >= 6:
                self.assertTrue({'t6','dt5','hook_41','ddt3'} <= {x.name for x in extended})

    def test_harmonics(self):
        for n in (1,2,3,8,24):
            bands = spherical_harmonic_bands(n, max(2,n-1))
            ref = reference_bands(n)
            for ell in range(3):
                for (m,v), (_,w) in zip(bands[ell], ref[ell]):
                    np.testing.assert_allclose(v,w,atol=3e-14)
            lp=np.diag(np.sqrt(np.arange(1,n)*np.arange(n-1,0,-1)),-1)
            for ell in range(n):
                expected=n*math.prod((n-k)/(n+k) for k in range(1,ell+1))
                for m,v in bands[ell]:
                    self.assertAlmostEqual(float(v@v)/expected,1.,places=12)
                    if m<ell:
                        y=np.diag(v,-m)
                        ladder=(lp@y-y@lp)/math.sqrt((ell-m)*(ell+m+1))
                        np.testing.assert_allclose(ladder,np.diag(bands[ell][m+1][1],-m-1),atol=2e-14)

    def test_serialization(self):
        a=np.arange(36).reshape(6,6)+1j*np.eye(6)
        op=SpinRaisingCustomMatrix('cross',3,a,2*a,component='imag')
        restored=parse_operator_spec(json.loads(json.dumps(operator_spec(op))))
        self.assertEqual(operator_plan_fingerprint([op]),operator_plan_fingerprint([restored]))
        self.assertEqual(op,pickle.loads(pickle.dumps(op)))
        self.assertNotEqual(operator_plan_fingerprint([op],n=3),operator_plan_fingerprint([op],n=4))
        a[:]=0
        self.assertNotEqual(np.max(np.abs(op.A_L)),0)

    def test_validation(self):
        for build in (lambda: SpinRaisingPure('',3),lambda: SpinRaisingPure('x',True),
                      lambda: SpinRaisingInserted('x',3,-1),lambda: SpinFlip1Body('x',valley=np.ones((3,3))),
                      lambda: Diag1Body('x',spin_sign=True),lambda: SpinFlip1Body('x',avg_spatial=1),
                      lambda: SpinRaisingCustomMatrix('x',3,np.eye(5)),
                      lambda: PluginOperator('x',999),lambda: PluginOperator('x',1000,(1,),(2,))):
            with self.assertRaises(ValueError): build()
        with self.assertRaises(ValueError): CompiledPlan(3,[SpinRaisingPure('x',3)]*2)
        with self.assertRaises(ValueError): CompiledPlan(3,[Diag1Body('x',avg_spatial=True)])

    def test_stable_rank_two(self):
        p=CompiledPlan(3,[SpinRaisingPure('tensor_T',2),SpinRaisingInserted('dT',2)])
        self.assertTrue(all(d.legacy_slot==-1 for d in p.descriptors))
        p=CompiledPlan(3,standard_operators(3))
        self.assertTrue(any(d.legacy_slot==8 for d in p.descriptors))

    def test_plugin_layout(self):
        specs=[PluginOperator('six_fermion',1000,rank=3),PluginOperator('block',1001,(2,2),(2,))]
        p=CompiledPlan(3,specs)
        self.assertEqual(p.width,5)
        raw=np.arange(15.).reshape(3,5)
        self.assertEqual(unpack_plan(raw,p)['block'].shape,(3,2,2))
        self.assertEqual(unpack_plan(raw,p,True)['block'].shape,(3,2))
        self.assertNotIn('six_fermion',unpack_plan(raw,p,True))
        parsed=[parse_operator_spec(json.loads(json.dumps(operator_spec(x)))) for x in specs]
        self.assertEqual(p.fingerprint,CompiledPlan(3,parsed).fingerprint)
        corr=np.ones((2,2,1,3,5))
        out=aggregate_plan(corr,np.ones((2,2)),[(1,2)],{1:[(1,2)]},3,p)
        self.assertEqual(out['means_2pt']['block'].shape,(2,1,2,2))

    def test_large_l(self):
        for n in (64,96):
            bands=spherical_harmonic_bands_any_l(n,n-1)
            for ell,modes in bands.items():
                norm=n*math.prod((n-k)/(n+k) for k in range(1,ell+1))
                for m,v in modes:
                    self.assertLess(abs(v@v/norm-1),2e-13)
                    if m<ell:
                        up=np.sqrt(np.arange(1,n)*np.arange(n-1,0,-1))
                        expected=(up[m:]*v[:-1]-v[1:]*up[:n-m-1])/math.sqrt((ell-m)*(ell+m+1))
                        np.testing.assert_allclose(expected,modes[m+1][1],atol=1e-14,rtol=2e-12)
            for ell in range(3):
                for (_,a),(_,b) in zip(bands[ell],reference_bands(n)[ell]):
                    np.testing.assert_allclose(a,b,atol=1e-14,rtol=0)

    def test_matrix_interning(self):
        p=CompiledPlan(6,[SpinRaisingInserted('a',3),SpinRaisingInserted('b',4),SpinRaisingCustomMatrix('c',3,np.eye(12)),SpinRaisingCustomMatrix('d',4,np.eye(12))])
        self.assertEqual(p.descriptors[0].left_matrix,p.descriptors[1].left_matrix)
        self.assertEqual(p.descriptors[2].left_matrix,p.descriptors[2].right_matrix)
        self.assertEqual(p.descriptors[2].left_matrix,p.descriptors[3].left_matrix)
        self.assertEqual(CompiledPlan(6,standard_operators(6)).native.nmatrices,0)
        self.assertEqual(len(extended_high_rank_operators(64)),len(higher_order_operators(64))+4)
        self.assertEqual(parse_operator_spec('ins:dt5:5:1:tz'),SpinRaisingInserted('dt5',5,1,'tau_z'))
        self.assertEqual(parse_operator_spec('hook_41').rank,4)
        self.assertEqual(parse_operator_spec('ddt3').L,2)
        p=CompiledPlan(6,standard_operators(6,avg_spatial=False))
        self.assertTrue(all(d.avg_spatial==0 for d in p.descriptors if d.opcode in (1,2,5,6)))

    def test_plan_summary_blocks(self):
        times=np.arange(4)*.1
        block=np.stack([np.exp(-times[:,None,None])*np.eye(2)*(1+c*.01) for c in range(4)])
        data={'taus':times,'singlet_labels':['a','b'],'chain_weights':np.ones(4),
              'means_2pt':{'renamed':block,'plugin':block},'means_1pt_t2':{'renamed':np.zeros((4,4,2))},'means_1pt_t1':{'renamed':np.zeros((4,4,2))}}
        result=summarize_plan_correlators(data,[PairSingletBlock('renamed'),PluginOperator('plugin',1000,(2,2))])
        self.assertIn('renamed',result['channels'])
        self.assertIn('C_matrix',result['channels']['renamed'])
        self.assertIn('plugin[0,1]',result['channels'])
        self.assertEqual(set(data['means_2pt']),{'renamed','plugin'})

    def test_native_arbitrary_l_onebody(self):
        from cpp_cpu.wrapper import measure_pair_cpp
        n=6;d=2*n;rng=np.random.default_rng(193)
        greens=[rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)) for _ in range(8)]
        valley=np.array([[1+.2j,.3-.7j],[.2j,-.8]])
        for avg in (False,True):
            op=SpinFlip1Body('L4',4,valley,avg_spatial=avg)
            measured=measure_pair_cpp(n,1.,.04,greens,operators=[op])[0]['L4']
            expected=0j
            modes=spherical_harmonic_bands(n,4)[4]
            for m,v in (modes if avg else modes[:1]):
                y=np.diag(v,-m)
                for spatial in ([y,y.T] if m else [y]):
                    a=np.kron(spatial,valley)
                    expected+=np.trace(a.conj().T@greens[7]@a@greens[4])+np.trace(a.conj().T@greens[6]@a@greens[5])
            expected=expected.real/(9 if avg else 1)
            np.testing.assert_allclose(measured,expected,atol=1e-11,rtol=1e-12)

    def test_native_parallel_named_block(self):
        from so5_sphere_qmc.parallel import run_parallel
        result=run_parallel(n=3,g=1.,theta=.24,slices=6,warmup=1,sweeps=2,chains=4,
            seed=742,step=.2,engine='cpp',workers=1,correlator_tau_steps=[0,1],
            operators=[PairSingletBlock('custom_pair')])
        self.assertIn('custom_pair',result['correlators']['channels'])
        self.assertIn('C_matrix',result['correlators']['channels']['custom_pair'])

    def test_native_generator_and_precedence(self):
        from cpp_cpu.wrapper import _cached_engine, measure_pair_cpp
        engine=_cached_engine(3,1.,.04,.9,True,True,(op for op in [SpinRaisingPure('only',3)]))
        self.assertEqual([op.name for op in engine.plan.operators],['only'])
        # The registered demo's native width must agree with the Python shape.
        with self.assertRaises(FloatingPointError):
            measure_pair_cpp(3,1.,.04,[np.zeros((6,6))]*8,
                operators=[PluginOperator('bad_shape',1000,(2,),rank=3)])

    def test_native_summary_preserves_reference(self):
        from unittest.mock import patch
        from cpp_cpu.wrapper import Engine, replay_inputs
        from so5_sphere_qmc.correlators import summarize_correlators
        inputs=replay_inputs(3,1.,.04,8,4,4,182)
        opts=dict(warmup=1,step=.2,tau_steps=[0,1,2],bridge_weight=.25)
        old=Engine(3,1.,.04).run(*inputs,**opts)['correlator_data']
        higher=Engine(3,1.,.04,higher_order=True).run(*inputs,**opts)['correlator_data']
        direct=summarize_correlators(old)
        with patch('so5_sphere_qmc.correlators.summarize_correlators',wraps=summarize_correlators) as call:
            actual=summarize_plan_correlators(old,standard_operators(3))
            self.assertEqual(call.call_count,1)
        np.testing.assert_equal(actual,direct)
        extra=summarize_plan_correlators(higher,higher_order_operators(3))
        for name in direct['channels']:
            np.testing.assert_equal(extra['channels'][name],direct['channels'][name])
        self.assertEqual(extra['self_calibrated']['alpha_qmc'],direct['self_calibrated']['alpha_qmc'])
        for name,value in direct['self_calibrated']['dimensions'].items():
            np.testing.assert_equal(extra['self_calibrated']['dimensions'][name],value)

    def test_reserved_plugin_names_do_not_calibrate(self):
        times=np.arange(4)*.1
        values=np.stack([np.exp(-times)*(1+c*.01) for c in range(4)])
        names=['current_J','phi_perp','phi_para','singlet_S']
        specs=[PluginOperator(name,1000) for name in names]
        data={'n':3,'taus':times,'singlet_labels':['a','b'],'chain_weights':np.ones(4),
              'means_2pt':{name:values for name in names}}
        result=summarize_plan_correlators(data,specs)
        self.assertEqual(set(result['channels']),set(names))
        self.assertIsNone(result['self_calibrated']['alpha_qmc'])
        self.assertIsNone(result['A_phi'])
        for channel in result['channels'].values():
            self.assertIn('raw plugin',channel['curve_kind'])

    def test_native_per_channel_width_rejected(self):
        import ctypes as ct
        from cpp_cpu.wrapper import Engine,ptr
        engine=Engine(3,1.,.04,operators=[SpinRaisingPure('scalar',3),PairSingletBlock()])
        engine.plan.descriptors[0].width=2
        engine.plan.descriptors[1].width=3
        self.assertEqual(engine.plan.width,5)
        greens=np.zeros((8,6,6),dtype=np.complex128)
        output=np.empty((3,5))
        with self.assertRaisesRegex(FloatingPointError,'channel width mismatch'):
            engine.lib.dq_measure_pair_plan(ct.byref(engine.tables),ct.byref(engine.plan.native),ptr(greens),ptr(output))


if __name__=='__main__':
    unittest.main()
