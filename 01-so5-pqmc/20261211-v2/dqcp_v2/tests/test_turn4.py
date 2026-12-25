"""Independent tests of spin-block contractions and precision diagnostics."""
import unittest
import os
from itertools import combinations
import tempfile
from pathlib import Path
import numpy as np
from numpy.testing import assert_allclose
from dqcp_v2 import model,propagator,stabilization,correlators,high_precision,ed,operators,validate_ed,parallel


def _embed_spin(n,up,down):
    dim=4*n
    result=np.zeros((dim,dim),complex)
    iu=[4*i+j for i in range(n) for j in (0,1)]
    idn=[4*i+j for i in range(n) for j in (2,3)]
    result[np.ix_(iu,iu)]=up;result[np.ix_(idn,idn)]=down
    return result


class SpinSingletTests(unittest.TestCase):
    def test_exact_rational_status_wrapper(self):
        trial=np.array([[[1.],[0.]]],complex)
        layers=np.eye(2,dtype=complex)[None,None]
        result=stabilization.certify_unequal_exact_labeled(layers,trial,0,1)
        self.assertEqual(result['certificate_status'],'CERTIFIED_EXACT_RATIONAL')
        self.assertEqual(result['scope'],'supplied_binary64_layers_only')

    def test_singlet_diagnostic_pipeline_on_synthetic_lags(self):
        dt=.1;times=np.arange(11)*dt;pairs=tuple((0,k) for k in range(11));mix=np.array([[1.,.4],[.2,1.]])
        mat=np.array([mix@np.diag(np.exp(-np.array([1.,3.])*x))@mix.T for x in times])
        chain=np.stack([mat*(1+.01*i) for i in range(8)])
        block={'weight_numerator':np.ones(8),'one_numerator':np.zeros((8,11,2)),
               'late_one_numerator':np.zeros((8,11,2)),'two_numerator':chain}
        result=validate_ed.singlet_diagnostics({x:block for x in ('B1','B2','B3')},tuple(range(8)),pairs,dt,
                    fit_window=(.6,1.),operator_index=1,training_chain_ids=(0,1,2,3),gevp_times=(.2,.4))
        self.assertEqual(result['raw']['status'],'CONDITIONAL')
        self.assertEqual(result['gevp']['status'],'CONDITIONAL')
        self.assertAlmostEqual(result['gevp']['value'],1.,places=11)
        assert_allclose(result['paired_B3_minus_B2']['difference'],0,atol=1e-14)

    def test_spin_channels_against_full_fock(self):
        n=2;p=propagator.Strang2Sym(n,1.,.04);rng=np.random.default_rng(724)
        spin=np.array([p.layer(rng.normal(scale=.3,size=(1,p.n_fields))) for _ in range(3)])
        up,_=model.trial_frames(n);g=stabilization.unequal_time_greens_qr(spin,up[None],1,2)
        output=correlators.spin_channels_m0(n,*(g[k] for k in ('density_t2','density_t1','G_t2_t1','H_t1_t2')))
        combinations_full=list(combinations(range(4*n),2*n));basis=tuple(sum(1<<i for i in x) for x in combinations_full)
        full=[_embed_spin(n,x[0],x[0]) for x in spin]
        wedge=[np.array([[np.linalg.det(b[np.ix_(i,j)]) for j in combinations_full] for i in combinations_full]) for b in full]
        trial_bits=sum((1<<(4*i))|(1<<(4*i+3)) for i in range(n));v=np.zeros(len(basis));v[basis.index(trial_bits)]=1
        z=v@wedge[2]@wedge[1]@wedge[0]@v
        ops={}
        for name in ('phi_perp','dphi','current_J','phi_para'):
            _,a=operators.one_body_channel(n,name);ops[name]=ed.one_body_matrix(basis,basis,a)
        ops['tensor_T']=ops['phi_perp']@ops['phi_perp']
        ops['dT']=ops['phi_perp']@ops['dphi']
        for name,op in ops.items():
            exact=v@wedge[2]@op.conj().T@wedge[1]@op@wedge[0]@v/z
            assert_allclose(output['two_point'][name][0],exact,atol=2e-12,rtol=2e-12,err_msg=name)
        all_result=correlators.measure_spin_all(spin,[(1,2)],1.)
        for name in ops:
            components=all_result['spin_channels'][0]['components'][name]
            assert_allclose(components[0,components.shape[1]//2],output['two_point'][name][0],atol=2e-12)
        pair_modes=operators.pair_modes(n,0);hamiltonian=0
        for f in combinations(range(4),2):hamiltonian=hamiltonian+2*ed.pair_operator(basis,pair_modes,flavors=(f,))
        hamiltonian=hamiltonian-ed.pair_operator(basis,pair_modes)
        e=v@wedge[2]@wedge[1]@hamiltonian@wedge[0]@v/z
        assert_allclose(all_result['equal_time']['energy'][0],e,atol=4e-12)

    def test_end_to_end_singlet_smoke_is_fail_closed(self):
        with tempfile.TemporaryDirectory() as directory:
            result=validate_ed.run_singlet_smoke(n=2,g=1.,dt=.04,slices=2,chain_ids=(0,1,2),
                     root_seed=83,task_id='smoke',pairs=((0,2),),block_length=1,warmup=1,
                     step=.1,processes=2,output_dir=directory,spotcheck=True)
            self.assertEqual(result['status'],'UNRESOLVED_MISSING_FULL_CONTROLS')
            self.assertTrue(Path(directory,'raw_blocks.npz').is_file())
            self.assertTrue(Path(directory,'run_metadata.json').is_file())
            self.assertEqual(result['connected']['connected'].shape,(1,1,1))
            self.assertEqual(result['connected']['loo'].shape,(3,1,1,1))
            self.assertEqual(result['exact']['status'],'AVAILABLE_EXACT_FINITE_THETA')
            self.assertEqual(result['high_precision']['status'],'EMPIRICALLY_VERIFIED_HIGH_PREC')

    def test_parallel_chain_reproducibility(self):
        config=dict(n=2,g=1.,dt=.04,slices=2,chain_ids=(2,7),root_seed=88,task_id='turn4',
                    pairs=((0,2),),block_length=1,warmup=1,step=.1,all_channels=True)
        one=parallel.run_singlet_chains(**config,processes=1)
        two=parallel.run_singlet_chains(**config,processes=2)
        self.assertEqual(one['status'],'UNRESOLVED_LONG_PRODUCT_CERTIFICATE')
        for a,b in zip(one['chains'],two['chains']):
            assert_allclose(a['final_fields'],b['final_fields'],atol=0,rtol=0)
            for block in ('B1','B2','B3'):
                for key in ('one_numerator','two_numerator','weight_numerator'):
                    assert_allclose(a['blocks'][block][key],b['blocks'][block][key],atol=0,rtol=0)
                for key in a['channel_raw_sums'][block]:
                    assert_allclose(a['channel_raw_sums'][block][key],b['channel_raw_sums'][block][key],atol=0,rtol=0)

    def test_finite_theta_ed_observables_and_anchors(self):
        record=validate_ed.exact_equal_time(2,1.,1.2,lmax=1)
        self.assertEqual(record['status'],'AVAILABLE_EXACT_FINITE_THETA')
        self.assertEqual(len(record['S_L']),2)
        self.assertAlmostEqual(record['m2'],record['S_L'][0],places=13)
        self.assertGreaterEqual(record['energy'],record['ground_energy']-1e-12)
        result=validate_ed.exact_singlet_anchors(2,1.,1.2,[(.3,.7),(.5,.9)])
        self.assertEqual(result['relative'],(0,))
        for a in result['anchors']:
            self.assertEqual(a['connected'].shape,(1,1))
            self.assertTrue(np.isfinite(a['connected']).all())

    def test_reflected_spin_singlet_batch_partition(self):
        n=3;p=propagator.Strang2Sym(n,1.,.04);rng=np.random.default_rng(33)
        b=np.array([p.layer(rng.normal(scale=.2,size=(2,p.n_fields))) for _ in range(4)])
        result=correlators.measure_spin_singlets(b,[(0,2),(2,4)])
        separate=[correlators.measure_spin_singlets(b[:,i:i+1],[(0,2),(2,4)]) for i in range(2)]
        assert_allclose(result['one_point'],np.concatenate([x['one_point'] for x in separate]),atol=1e-12)
        assert_allclose(result['two_point'],np.concatenate([x['two_point'] for x in separate]),atol=1e-12)
        self.assertEqual(result['status'],'UNRESOLVED_LONG_PRODUCT_CERTIFICATE')

    def test_fixed_field_against_spin_factorized_full_fock(self):
        rng=np.random.default_rng(9019)
        for n in (3,4):
            p=propagator.Strang2Sym(n,1.,.04)
            layers=np.array([p.layer(rng.normal(scale=.2,size=(1,p.n_fields)))[0] for _ in range(3)])
            up,down=model.trial_frames(n)
            gu=stabilization.unequal_time_greens_qr(layers[:,None],up[None],1,2)
            fast=correlators.singlet_wick_fast(n,*(gu[k] for k in ('density_t2','density_t1','G_t2_t1','H_t1_t2')))
            occupied=list(combinations(range(2*n),n));dim=len(occupied)
            full_basis=[];sign=[]
            for ui in occupied:
                us=[4*(i//2)+i%2 for i in ui]
                for di in occupied:
                    ds=[4*(i//2)+2+i%2 for i in di]
                    full_basis.append(sum(1<<i for i in us+ds))
                    sign.append((-1)**sum(d<u for d in ds for u in us))
            signs=np.asarray(sign).reshape(dim,dim)
            wedges=[np.array([[np.linalg.det(b[np.ix_(i,j)]) for j in occupied] for i in occupied]) for b in layers]
            def propagate(v,b):
                return (signs*(b@(signs*v.reshape(dim,dim))@b.T)).reshape(-1)
            trial_bits=sum((1<<(4*i))|(1<<(4*i+3)) for i in range(n))
            psi=np.zeros(len(full_basis),complex);psi[full_basis.index(trial_bits)]=1
            r1=propagate(psi,wedges[0]);r2=propagate(r1,wedges[1]);r3=propagate(r2,wedges[2]);z=np.vdot(psi,r3)
            ops=[ed.pair_operator(full_basis,operators.pair_modes(n,k)) for k in fast['relative']]
            for i,a in enumerate(ops):
                late=np.vdot(psi,propagate(a@r2,wedges[2]))/z
                early=np.vdot(psi,propagate(propagate(a@r1,wedges[1]),wedges[2]))/z
                assert_allclose(fast['early_one_point'][0,i],early,atol=3e-12,rtol=3e-12)
                assert_allclose(fast['late_one_point'][0,i],late,atol=3e-12,rtol=3e-12)
                for j,b in enumerate(ops):
                    exact=np.vdot(psi,propagate(a@propagate(b@r1,wedges[1]),wedges[2]))/z
                    assert_allclose(fast['two_point'][0,i,j],exact,atol=3e-12,rtol=3e-12)

    def test_decimal_recomputation_and_rejection(self):
        rng=np.random.default_rng(918)
        for n in (4,5,8):
            p=propagator.Strang2Sym(n,1.,.04)
            b=np.array([p.layer(rng.normal(scale=.15,size=(1,p.n_fields)))[0] for _ in range(3)])
            result=high_precision.decimal_check(b,model.trial_frames(n)[0],1,2)
            self.assertEqual(result['status'],'EMPIRICALLY_VERIFIED_HIGH_PREC')
            self.assertLess(max(result['max_abs_discrepancy'].values()),1e-10)
            self.assertIn('not an error upper bound',result['scope'])
        bad=np.array([np.diag([1.,1e-14,1.,1.])],complex)
        result=high_precision.decimal_check(bad,model.trial_frames(2)[0],0,1)
        self.assertTrue(result['status'].startswith('UNRESOLVED'))

    def test_decimal_long_projection(self):
        rng=np.random.default_rng(1928)
        for n in (4,5,8):
            p=propagator.Strang2Sym(n,1.,.04)
            b=np.array([p.layer(rng.normal(scale=.15,size=(1,p.n_fields)))[0] for _ in range(100)])
            result=high_precision.decimal_check(b,model.trial_frames(n)[0],49,51)
            self.assertEqual(result['status'],'EMPIRICALLY_VERIFIED_HIGH_PREC')
            self.assertLess(max(result['max_abs_discrepancy'].values()),1e-10)

    @unittest.skipUnless(os.environ.get('DQCP_V2_RUN_SLOW') == '1', 'set DQCP_V2_RUN_SLOW=1 for independent N=5 eight-fermion contraction')
    def test_n5_v4_full_eight_fermion(self):
        n=5; rng=np.random.default_rng(501); p=propagator.Strang2Sym(n,1.,.04)
        layers=np.array([p.layer(rng.normal(scale=.4,size=(1,p.n_fields))) for _ in range(3)])
        up,down=model.trial_frames(n)
        gu=stabilization.unequal_time_greens_qr(layers,up[None],1,2)
        gd=stabilization.unequal_time_greens_qr(layers,down[None],1,2)
        keys=('density_t2','density_t1','G_t2_t1','H_t1_t2')
        slow=correlators.singlet_wick(n,*[_embed_spin(n,gu[k][0],gd[k][0]) for k in keys],max_term_pairs=600000)
        fast=correlators.singlet_wick_fast(n,*(gu[k] for k in keys))
        self.assertEqual(tuple(fast['relative']),(0,2,4))
        for name in ('early_one_point','late_one_point','two_point'):
            assert_allclose(fast[name][0],slow[name],atol=2e-12,rtol=2e-13,err_msg=name)

    def test_fast_vs_full_eight_fermion(self):
        rng=np.random.default_rng(331)
        for n in (2,3):
            p=propagator.Strang2Sym(n,1.,.04)
            layers=np.array([p.layer(rng.normal(scale=.4,size=(1,p.n_fields))) for _ in range(3)])
            up,down=model.trial_frames(n)
            gu=stabilization.unequal_time_greens_qr(layers,up[None],1,2)
            gd=stabilization.unequal_time_greens_qr(layers,down[None],1,2)
            assert_allclose(gd['G_t2_t1'],stabilization.dual_green(gu['H_t1_t2']),atol=1e-12)
            assert_allclose(gd['H_t1_t2'],stabilization.dual_green(gu['G_t2_t1']),atol=1e-12)
            args=[_embed_spin(n,gu[k][0],gd[k][0]) for k in ('density_t2','density_t1','G_t2_t1','H_t1_t2')]
            slow=correlators.singlet_wick(n,*args)
            fast=correlators.singlet_wick_fast(n,*(gu[k] for k in ('density_t2','density_t1','G_t2_t1','H_t1_t2')))
            for name in ('early_one_point','late_one_point','two_point'):
                assert_allclose(fast[name][0],slow[name],atol=4e-12,rtol=4e-12,err_msg=f'N={n} {name}')


if __name__=='__main__':unittest.main()
