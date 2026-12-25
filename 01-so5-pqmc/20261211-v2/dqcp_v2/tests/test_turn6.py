"""Independent tests for midpoint bridge and local pCN scan."""
import unittest
import numpy as np
from numpy.testing import assert_allclose
from dqcp_v2 import sampler,propagator,model,parallel,correlators,high_precision


class SlicePCNTests(unittest.TestCase):
    def test_bridge_decimal_independent_log_determinants(self):
        p=propagator.Strang2Sym(2,1.,.04);rng=np.random.default_rng(52)
        b=np.array([p.layer(rng.normal(size=(1,p.n_fields)))[0] for _ in range(5)])
        r=high_precision.bridge_decimal_check(b,model.trial_frames(2)[0])
        self.assertEqual(r['status'],'EMPIRICALLY_VERIFIED_HIGH_PREC')
        self.assertLess(max(r['log_component_discrepancy']),1e-11)

    def test_random_weight_ratio_and_cross_chain_subtraction(self):
        physical=np.array([1.,2.,3.,4.]);bridge=np.array([3.,1.,2.,5.]);target=physical+.25*bridge
        a=np.array([1.,3.,8.,-2.]);importance=physical/target
        assert_allclose(np.sum(target*importance*a)/np.sum(target*importance),np.sum(physical*a)/np.sum(physical))
        w=np.array([1.,2.,3.,4.]);one=np.array([1.,3.,8.,-2.]);two=np.array([4.,6.,7.,9.])
        r=correlators.connected_whole_chain((w*two)[:,None,None,None],(w*one)[:,None,None],w,((0,0),),deterministic_weights=False)
        cross=sum(w[i]*w[j]*one[i]*one[j] for i in range(4) for j in range(4) if i!=j)/sum(w[i]*w[j] for i in range(4) for j in range(4) if i!=j)
        assert_allclose(r['connected'][0,0,0],np.dot(w,two)/w.sum()-cross)
        self.assertEqual(r['unbiasedness'],'not_claimed')

    def test_multiprocess_weighted_chains_are_bitwise_identical(self):
        config=dict(n=2,g=1.,dt=.04,slices=4,chain_ids=(2,9),root_seed=84,task_id='turn6',
                    pairs=((1,3),),block_length=1,warmup=1,step=.25,all_channels=True,
                    sampler='slice_pcn',bridge_weight=.25,measure_every=2)
        a=parallel.run_singlet_chains(**config,processes=1);b=parallel.run_singlet_chains(**config,processes=2)
        for x,y in zip(a['chains'],b['chains']):
            for key in ('final_fields',):assert_allclose(x[key],y[key],atol=0,rtol=0)
            for key in ('energy','m2','accept','weight'):assert_allclose(x['series'][key],y['series'][key],atol=0,rtol=0)
            for block in ('B1','B2','B3'):
                for key in ('one_numerator','two_numerator','weight_numerator'):
                    assert_allclose(x['blocks'][block][key],y['blocks'][block][key],atol=0,rtol=0)
                for key in x['channel_raw_sums'][block]:
                    assert_allclose(x['channel_raw_sums'][block][key],y['channel_raw_sums'][block][key],atol=0,rtol=0)

    def test_bridge_matrices_and_direct_determinants(self):
        rng=np.random.default_rng(611)
        for n in (2,3,4):
            p=propagator.Strang2Sym(n,1.,.04);fields=rng.normal(size=(2,4,p.n_fields))
            b=np.stack([p.layer(fields[:,i,:]) for i in range(4)])
            t=np.broadcast_to(model.trial_frames(n)[0],(2,2*n,n)).copy()
            for mode in ('orbital_rotating','uniform_xy'):
                bridges=sampler.unitary_bridges(n,.9,geometry=mode)
                for u in bridges:assert_allclose(u.conj().T@u,np.eye(2*n),atol=8e-16)
                out=sampler.bridge_log_weights(b,t,bridge_weight=.25,geometry=mode)
                ref=[]
                for u in (None,*bridges):
                    mats=b.copy()
                    if u is not None:mats[1]=u@mats[1]
                    v=t.copy()
                    for layer in mats:v=layer@v
                    ref.append(2*np.linalg.slogdet(t.conj().swapaxes(-1,-2)@v)[1])
                assert_allclose(out['log_components'],ref,atol=1e-12,rtol=1e-12)
                target=np.exp(ref[0])+.125*(np.exp(ref[1])+np.exp(ref[2]))
                assert_allclose(out['reweight'],np.exp(ref[0])/target,atol=2e-14)
            no=sampler.bridge_log_weights(b,t,bridge_weight=0.)
            assert_allclose(no['log_target'],sampler.determinant_log_weight(fields,p),atol=1e-12)
            assert_allclose(no['reweight'],1.,atol=0)

    def test_scan_recomputed_target_and_batch_invariance(self):
        for strength in (0.,.25):
            p=propagator.Strang2Sym(3,1.,.04)
            bat=sampler.SlicePCNSampler(p,6,381,'test6',(3,8),step=.25,warmup=2,bridge_weight=strength)
            singles=[sampler.SlicePCNSampler(p,6,381,'test6',(i,),step=.25,warmup=2,bridge_weight=strength) for i in (3,8)]
            for _ in range(4):
                acc=bat.sweep();sep=np.concatenate([s.sweep() for s in singles])
                assert_allclose(acc,sep,atol=0,rtol=0)
                assert_allclose(bat.fields,np.concatenate([s.fields for s in singles]),atol=0,rtol=0)
                exact=sampler.bridge_log_weights(bat.layers,bat.trial,bridge_weight=strength)
                assert_allclose(bat.log_target,exact['log_target'],atol=2e-12,rtol=2e-12)
                assert_allclose(bat.reweight,exact['reweight'],atol=2e-12,rtol=2e-12)
            steps=bat.steps.copy();bat.sweep();assert_allclose(bat.steps,steps,atol=0)

    def test_gaussian_prior_pcn_detailed_balance_identity(self):
        rng=np.random.default_rng(55);x=rng.normal(size=19);y=rng.normal(size=19);beta=.37
        def logq(a,b):return -np.sum((b-np.sqrt(1-beta**2)*a)**2)/(2*beta**2)
        # log pi0(x) q(y|x) = log pi0(y) q(x|y).
        assert_allclose(-.5*np.dot(x,x)+logq(x,y),-.5*np.dot(y,y)+logq(y,x),atol=1e-12)


if __name__=='__main__':unittest.main()
