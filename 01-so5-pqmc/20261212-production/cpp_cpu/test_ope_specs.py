"""Portable declarative OPE, geometry and chain-correlated analysis tests."""
import json
import math
from pathlib import Path
import sys
import unittest
import numpy as np

_ROOT = str(Path(__file__).resolve().parents[1])
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from cpp_cpu.ope import (Triple1Body,TripleTerm,TripleSpinRaisingPure,
    TripleSpinRaisingPairSinglet,TriplePluginOperator,CompiledTriplePlan,
    parse_triple_spec,triple_spec,triple_plan_fingerprint,wigner_3j,
    clebsch_gordan,harmonic_matrix,build_triple_terms,build_time_triples,
    required_pairs_for_triples,normalization_pairs,standard_ope_specs,
    required_two_point_operators,aggregate_ope,summarize_ope_correlators)
from cpp_cpu.operators import OneBodyCustomMatrix,operator_spec,parse_operator_spec
from cpp_cpu.ope_analysis import _cross_stats,_norm_ratio


class OPESpecTests(unittest.TestCase):
    def test_portable_reduction_handles_extreme_anchor_norms(self):
        from unittest.mock import patch
        largest = np.finfo(float).max
        raw = np.full((2, 2, 2, 3, 1), largest)
        weights = np.array([[1., 0.], [1., 0.]])
        raw[:, 1] = np.nan
        plan = CompiledTriplePlan(1, [TripleSpinRaisingPure('p')])
        with patch('cpp_cpu.wrapper.load_lib', side_effect=FileNotFoundError):
            data = aggregate_ope(raw, weights, [(0,1,2), (1,2,3)], plan=plan, slices=3)
        np.testing.assert_equal(data['means_3pt']['p'], [[largest], [np.nan]])

    def test_roundtrip_and_fingerprint(self):
        a=np.array([[1,2j],[3,4]],complex)
        op=Triple1Body('x',terms=[(1+2j,a,a,a)],component='imag')
        restored=parse_triple_spec(json.dumps(triple_spec(op)))
        self.assertEqual(op,restored)
        self.assertEqual(triple_plan_fingerprint([op],n=1),triple_plan_fingerprint([restored],n=1))
        a[0,0]=9
        self.assertNotEqual(op.terms[0].late[0][0],9)
        other=Triple1Body('x',terms=[(1+2j,a,a,a)],component='imag')
        self.assertNotEqual(triple_plan_fingerprint([op],n=1),triple_plan_fingerprint([other],n=1))
        terms=build_triple_terms(1,op)
        np.testing.assert_array_equal(terms[0][1],np.asarray(op.terms[0].late).conj().T)
        reordered=Triple1Body('x',terms=[(op.terms[0].late,op.terms[0].mid,op.terms[0].early,1+2j)],component='imag')
        self.assertEqual(op,reordered)
        dense=OneBodyCustomMatrix('d',a,kind='flip')
        self.assertEqual(parse_operator_spec(operator_spec(dense)),dense)

    def test_exact_angular(self):
        self.assertAlmostEqual(wigner_3j(1,1,0,0,0,0),-1/math.sqrt(3))
        self.assertAlmostEqual(clebsch_gordan(.5,.5,.5,-.5,0,0),1/math.sqrt(2))
        self.assertEqual(wigner_3j(2,2,1,0,0,0),0)
        self.assertAlmostEqual(wigner_3j(100,100,0,0,0,0),1/math.sqrt(201))
        for L in range(6):
            for M in range(1,L+1):
                np.testing.assert_allclose(harmonic_matrix(7,L,-M),(-1)**M*harmonic_matrix(7,L,M).conj().T)
        for J in range(5):
            for M in range(-J,J+1):
                norm=sum(clebsch_gordan(2,a,2,b,J,M)**2 for a in range(-2,3) for b in range(-2,3))
                self.assertAlmostEqual(norm,1)

    def test_compile(self):
        for n in (1,2,3,5):
            specs=standard_ope_specs(n)
            p=CompiledTriplePlan(n,specs)
            self.assertEqual(p.native.width,p.width)
            self.assertEqual(len(p.descriptors),len(specs))
            self.assertEqual(p.native.nterms,len(p.terms))
            self.assertEqual(p.fingerprint,triple_plan_fingerprint(specs,n=n))
        op=Triple1Body('high',L2=3,Lm=2,L1=1,valley2='tau_y',valleym='tau_x',valley1='identity')
        p=CompiledTriplePlan(5,[op]); terms=build_triple_terms(5,op)
        self.assertEqual(p.width,1+2*len(terms))
        self.assertAlmostEqual(sum(abs(t[0])**2 for t in terms),1)
        self.assertTrue(all(t[1].shape==(10,10) for t in terms))
        required=required_two_point_operators([op],5)
        self.assertEqual(sum('__norm_2_' in s.name for s in required),7)
        self.assertEqual(sum('__norm_m_' in s.name for s in required),10)
        self.assertTrue(all(isinstance(s,OneBodyCustomMatrix) for s in required))
        with self.assertRaises(ValueError): TripleSpinRaisingPure('x',conjugate_sign=-1)
        with self.assertRaises(ValueError): TripleSpinRaisingPairSinglet('x',conjugate_sign=-1)
        self.assertEqual(Triple1Body('x').conjugate_sign,-1)
        v=np.array([[1,2j],[3,4]],complex)
        term=build_triple_terms(2,Triple1Body('nonhermitian',valley2=v))[0]
        np.testing.assert_allclose(term[1],np.kron(np.eye(2),v.conj().T))

    def test_geometry(self):
        triples,pairs=build_time_triples(32,[2,3],[1,4],n_anchors=3,min_buffer=2)
        for a,b,c in triples:
            self.assertTrue({(a,b),(b,c),(a,c)}<=set(pairs))
            assoc=normalization_pairs((a,b,c),32)
            self.assertTrue(all(p in pairs for p in assoc.values()))
            self.assertEqual(assoc['early'][1]-assoc['early'][0],2*(b-a))
            self.assertEqual(assoc['late'][1]-assoc['late'][0],2*(c-b))
        self.assertIsNone(normalization_pairs((0,4,8),8)['early'])
        self.assertTrue((0,8) in required_pairs_for_triples([(0,4,8)],8))
        triples,pairs=build_time_triples(8,[0],[0])
        self.assertEqual(triples,[(4,4,4)])
        self.assertIn((4,4),pairs)

    def test_independent_chain_product(self):
        a=np.array([1,2,3,4])+1j*np.array([3,2,1,0]); b=np.array([4,3,2,1])-1j
        w=np.array([1,2,4,8.])
        full,loo=_cross_stats(a,b,np.frexp(w))
        def brute(ids):
            return sum(w[i]*w[j]*a[i]*b[j] for i in ids for j in ids if i!=j)/sum(w[i]*w[j] for i in ids for j in ids if i!=j)
        self.assertAlmostEqual(full.item(),brute(range(4)))
        for c in range(4): self.assertAlmostEqual(loo[c],brute([i for i in range(4) if i!=c]))

    def test_termwise_and_anchorwise_subtraction(self):
        eye=np.eye(2)
        op=Triple1Body('x',terms=[(1,eye,eye,eye),(2,eye,eye,eye)],sm=1)
        p=CompiledTriplePlan(1,[op]); triples=[(2,3,4),(4,5,6)]
        raw=np.zeros((1,4,2,3,p.width)); raw[:,:,:,0,0]=30
        for k in range(2):
            raw[:,:,k,1,1]=1+k; raw[:,:,k,2,1]=3+k
            raw[:,:,k,1,3]=5+k; raw[:,:,k,2,3]=7+k
        data=aggregate_ope(raw,np.ones((1,4)),triples,plan=p,slices=8,dt=.1)
        result=summarize_ope_correlators(data)['channels']['x']
        expected=np.mean([30-(1*3+2*5*7),30-(2*4+2*6*8)])
        self.assertAlmostEqual(result['connected']['value'][0],expected)
        self.assertEqual(result['connected']['se'][0],0)
        self.assertFalse(result['normalization_available'][0])

    def test_ratio_and_correlated_jackknife(self):
        op=TripleSpinRaisingPure('pure',1,1); p=CompiledTriplePlan(1,[op])
        raw=np.zeros((2,4,1,3,1)); raw[:,:,:,0,0]=24; raw[:,:,:,2,0]=12
        pairs=[(2,4),(4,6),(3,5)]
        pair_data=dict(pairs=pairs,means_2pt={'ope_pure_r2':np.full((4,3),4.),'ope_pure_r1':np.full((4,3),9.)},means_1pt_t2={},means_1pt_t1={})
        data=aggregate_ope(raw,np.ones((2,4)),[(3,4,5)],plan=p,slices=8,dt=.1,pair_data=pair_data)
        result=summarize_ope_correlators(data)['channels']['pure']
        self.assertAlmostEqual(result['ratio']['value'][0],24/math.sqrt(4*9*9))
        self.assertEqual(result['ratio']['se'][0],0)
        self.assertNotIn('ward_ratio',result)
        override=summarize_ope_correlators(data,ward_charge=2)['channels']['pure']
        self.assertAlmostEqual(override['ward_ratio']['value'][0],1)

    def test_ward_gate(self):
        op=Triple1Body('ward',valleym='identity'); p=CompiledTriplePlan(1,[op])
        raw=np.zeros((1,3,1,3,p.width)); raw[:,:,:,0,0]=8; raw[:,:,:,2,0]=4
        data=aggregate_ope(raw,np.ones((1,3)),[(1,2,3)],plan=p,slices=4,dt=1)
        result=summarize_ope_correlators(data)['channels']['ward']
        self.assertEqual(result['ward_ratio']['value'],[1.])
        self.assertIn('neutral projection sector',result['ward_calibration'])

    def test_extended_weight_accumulation(self):
        p=CompiledTriplePlan(1,[TripleSpinRaisingPure('p')])
        raw=np.ones((4,3,1,3,1)); weights=np.full((4,3),np.finfo(float).max/2)
        data=aggregate_ope(raw,weights,[(1,2,3)],plan=p,slices=4,dt=1)
        self.assertTrue(np.isinf(data['chain_weights']).all())
        np.testing.assert_allclose(data['raw_means_by_triple'],1)
        result=summarize_ope_correlators(data)['channels']['p']
        self.assertEqual(result['raw']['value'],[1.])

    def test_correlated_ratio_replicates_and_supplied_midpoint(self):
        op=TripleSpinRaisingPure('p'); p=CompiledTriplePlan(1,[op])
        raw=np.zeros((1,4,1,3,1)); raw[0,:,0,0,0]=[2,3,5,7]
        late=np.array([1,2,3,4.]); early=np.array([4,5,6,7.])
        pair_data=dict(pairs=[(2,4),(4,6),(3,5)],means_2pt={
            'ope_pure_r2':np.repeat(late[:,None],3,axis=1),
            'ope_pure_r1':np.repeat(early[:,None],3,axis=1)})
        data=aggregate_ope(raw,np.ones((1,4)),[(3,4,5)],plan=p,slices=8,dt=1,pair_data=pair_data)
        result=summarize_ope_correlators(data)['channels']['p']['ratio']
        expected=[np.delete([2,3,5,7],k).mean()/(np.sqrt(np.delete(late,k).mean())*np.delete(early,k).mean()) for k in range(4)]
        np.testing.assert_allclose(np.asarray(result['leave_one_out'])[:,0],expected)
        supplied=summarize_ope_correlators(data,midpoint_normalization='supplied',midpoint_amplitudes={'p':9.})['channels']['p']['ratio']
        self.assertAlmostEqual(supplied['value'][0],np.mean([2,3,5,7])/math.sqrt(late.mean()*early.mean()*9))
        self.assertAlmostEqual(float(_norm_ratio(1e300,1e300,1e300,1e300)),1e-150)

    def test_fitted_midpoint_and_single_chain(self):
        p=CompiledTriplePlan(1,[TripleSpinRaisingPure('p')])
        raw=np.zeros((1,1,1,3,1)); raw[...,0,0]=12
        pairs=[(2,4),(4,6),(3,5),(2,6)]
        midpoint=9*np.exp(-np.array([2,2,2,4.]))
        pd=dict(pairs=pairs,means_2pt={'ope_pure_r2':np.full((1,4),4.),'ope_pure_r1':midpoint[None]})
        data=aggregate_ope(raw,np.ones((1,1)),[(3,4,5)],plan=p,slices=8,dt=1,pair_data=pd)
        result=summarize_ope_correlators(data,midpoint_normalization='fitted')['channels']['p']
        self.assertAlmostEqual(result['midpoint_fit_amplitude']['value'],9)
        self.assertAlmostEqual(result['ratio']['value'][0],12/math.sqrt(4*midpoint[0]*9))
        self.assertTrue(np.isnan(result['ratio']['se'][0]))

    def test_plugin_shapes(self):
        p=CompiledTriplePlan(1,[TriplePluginOperator('array',1000,(2,2))])
        raw=np.zeros((1,3,1,3,p.width)); raw[:,:,:,0,:]=[1,2,3,4]
        data=aggregate_ope(raw,np.ones((1,3)),[(1,2,3)],plan=p,slices=4,dt=1)
        result=summarize_ope_correlators(data)['channels']['array']
        self.assertEqual(data['means_3pt']['array'].shape,(3,1,2,2))
        np.testing.assert_array_equal(result['raw']['value'],[[[1,2],[3,4]]])
        self.assertNotIn('connected',result)
        self.assertFalse(result['normalization_available'])


if __name__=='__main__': unittest.main()
