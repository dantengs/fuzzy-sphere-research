"""Deterministic tests for the new interfaces, not a PQMC campaign."""
from itertools import combinations
import tempfile
from pathlib import Path
import unittest
import multiprocessing
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from numpy.testing import assert_allclose

from dqcp_v2 import model,propagator,stabilization,ed,operators,correlators,geometry,analysis,sampler,validate_ed


def _synthetic_target(x):
    return -.05*np.sum(x*x,axis=(1,2))


def _sampler_worker(chain_id):
    p=propagator.Strang2Sym(2,1.,.04)
    x=sampler.PCNSampler(p,3,123,'task',(chain_id,),warmup=3,log_weight=_synthetic_target)
    for _ in range(6):x.sweep()
    return x.fields[0],x.steps[0]


class TimeAndWickTests(unittest.TestCase):
    @staticmethod
    def wedge(b,occupied):
        return np.array([[np.linalg.det(b[np.ix_(i,j)]) for j in occupied] for i in occupied])

    def test_unequal_bilinear_against_fock(self):
        n=2;prop=propagator.Strang2Sym(n,1.,.04);rng=np.random.default_rng(901)
        layers=np.array([prop.layer(rng.normal(size=(1,prop.n_fields))) for _ in range(3)])
        up,down=model.trial_frames(n);u=up[None];d=down[None]
        gu=stabilization.unequal_time_greens(layers,u,1,2)
        gd=stabilization.unequal_time_greens(layers,d,1,2)
        qr=stabilization.unequal_time_greens_qr(layers,u,1,2)
        for key in ('G_t2_t1','H_t1_t2','density_t1','density_t2'):
            assert_allclose(qr[key],gu[key],atol=2e-12,rtol=2e-12)
        for t1,t2 in ((0,3),(0,2),(1,3),(1,1)):
            exact=stabilization.unequal_time_greens(layers,u,t1,t2)
            qr=stabilization.unequal_time_greens_qr(layers,u,t1,t2)
            for key in ('G_t2_t1','H_t1_t2','density_t1','density_t2'):
                assert_allclose(qr[key],exact[key],atol=2e-12,rtol=2e-12)
        assert_allclose(gd['G_t2_t1'],stabilization.dual_green(gu['H_t1_t2']),atol=2e-12)
        occ=list(combinations(range(2*n),n));basis=tuple(sum(1<<i for i in q) for q in occ)
        trial=np.zeros(len(basis),complex);trial[basis.index(5)]=1
        matrices=[self.wedge(x[0],occ) for x in layers]
        a=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4));b=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
        af=ed.one_body_matrix(basis,basis,a).toarray();bf=ed.one_body_matrix(basis,basis,b).toarray()
        num=trial.conj()@matrices[2]@af@matrices[1]@bf@matrices[0]@trial
        den=trial.conj()@matrices[2]@matrices[1]@matrices[0]@trial
        value=correlators.bilinear_two_point(a,b,gu['density_t2'],gu['density_t1'],gu['G_t2_t1'],gu['H_t1_t2'])[0]
        assert_allclose(value,num/den,atol=2e-12,rtol=2e-12)
        self.assertEqual(gu['status'],'UNRESOLVED_LONG_PRODUCT_CERTIFICATE')

    def test_eight_fermion_wick_against_full_fock(self):
        d=4;basis=tuple(range(1<<d));rng=np.random.default_rng(41)
        create=[];destroy=[]
        for i in range(d):
            c=np.zeros((len(basis),len(basis)),complex)
            for state in basis:
                if state&(1<<i):c[state^(1<<i),state]=(-1)**(bin(state&((1<<i)-1)).count('1'))
            destroy.append(c);create.append(c.conj().T)
        q,_=np.linalg.qr(rng.normal(size=(d,2))+1j*rng.normal(size=(d,2)))
        state=np.zeros(len(basis),complex)
        for occ in combinations(range(d),2):state[sum(1<<i for i in occ)]=np.linalg.det(q[list(occ),:])
        ops=[create[0],create[1],destroy[2],destroy[3],create[1],create[3],destroy[3],destroy[1]]
        matrix=np.zeros((8,8),complex)
        for i in range(8):
            for j in range(i+1,8):matrix[i,j]=state.conj()@ops[i]@ops[j]@state
        exact=state.copy()
        for op in reversed(ops):exact=op@exact
        assert_allclose(correlators.wick_ordered(matrix),state.conj()@exact,atol=1e-13)

    def test_equal_time_energy_and_structure_factor_against_fock(self):
        n=2;d=4*n;rng=np.random.default_rng(22)
        occ=list(combinations(range(d),2*n));basis=tuple(sum(1<<i for i in x) for x in occ)
        q,_=np.linalg.qr(rng.normal(size=(d,2*n))+1j*rng.normal(size=(d,2*n)))
        state=np.array([np.linalg.det(q[list(x),:]) for x in occ]);density=q@q.conj().T
        modes=operators.pair_modes(n,0);h=0
        for f in combinations(range(4),2):h=h+2*ed.pair_operator(basis,modes,flavors=(f,))
        h=h-ed.pair_operator(basis,modes)
        assert_allclose(correlators.energy_equal_time(density,n,1.),state.conj()@(h@state),atol=4e-12)
        for ell in (0,1):
            expected=0j
            flavor=np.kron(np.diag([1.,-1.]),np.diag([1.,-1.]))
            for m in range(-ell,ell+1):
                mat=np.kron(operators.spherical_harmonic(n,ell,m),flavor)
                op=ed.one_body_matrix(basis,basis,mat)
                expected+=state.conj()@(op.conj().T@op@state)
            expected/=((2*ell+1)*n*n)
            assert_allclose(correlators.structure_factor(density,n,ell),expected,atol=4e-12)

    def test_fixed_hs_singlet_wick_against_fock(self):
        n=2;dim=4*n;prop=propagator.Strang2Sym(n,1.,.04);rng=np.random.default_rng(52)
        up=[4*i+j for i in range(n) for j in (0,1)]
        down=[4*i+j for i in range(n) for j in (2,3)]
        layers=[];spin_layers=[]
        for _ in range(3):
            b=prop.layer(rng.normal(size=(1,prop.n_fields)))[0]
            spin_layers.append(b[None,:,:])
            full=np.zeros((dim,dim),complex);full[np.ix_(up,up)]=b;full[np.ix_(down,down)]=b
            layers.append(full)
        layers=np.array(layers)[:,None,:,:]
        occupied=[4*i+f for i in range(n) for f in (0,3)]
        trial=np.eye(dim,dtype=complex)[:,occupied][None,:,:]
        green=stabilization.unequal_time_greens(layers,trial,1,2)
        result=correlators.singlet_wick(n,green['density_t2'][0],green['density_t1'][0],green['G_t2_t1'][0],green['H_t1_t2'][0])
        choices=list(combinations(range(dim),2*n));basis=tuple(sum(1<<i for i in q) for q in choices)
        psi=np.zeros(len(basis),complex);psi[basis.index(sum(1<<i for i in occupied))]=1
        focks=[self.wedge(x[0],choices) for x in layers]
        v=ed.pair_operator(basis,operators.pair_modes(n,0))
        z=psi.conj()@focks[2]@focks[1]@focks[0]@psi
        exact2=psi.conj()@focks[2]@v@focks[1]@v@focks[0]@psi/z
        early=psi.conj()@focks[2]@focks[1]@v@focks[0]@psi/z
        late=psi.conj()@focks[2]@v@focks[1]@focks[0]@psi/z
        assert_allclose(result['two_point'][0,0],exact2,atol=4e-12,rtol=4e-12)
        assert_allclose(result['early_one_point'][0],early,atol=4e-12,rtol=4e-12)
        assert_allclose(result['late_one_point'][0],late,atol=4e-12,rtol=4e-12)
        _,onebody=operators.one_body_channel(n,'phi_para')
        measurement=correlators.measure_bilinears(np.array(spin_layers),[(1,2)],[onebody])
        one_fock=ed.one_body_matrix(basis,basis,onebody)
        exact=psi.conj()@focks[2]@one_fock@focks[1]@one_fock@focks[0]@psi/z
        assert_allclose(measurement['two_point'][0,0,0,0],exact,atol=4e-12,rtol=4e-12)
        self.assertEqual(measurement['unique_times'],(1,2))

    def test_channel_quantum_numbers_against_ed(self):
        from scipy.sparse.linalg import eigsh
        for n in (3,4,5):
            source,h=ed.hamiltonian(n,1.);_,v=eigsh(h,k=1,which='SA',tol=1e-12);v=v[:,0]
            vacp=ed.particle_hole_parity(source,source,n);p0=float(np.vdot(v,vacp@v).real)
            sym={}
            for delta in (0,1,2):
                basis=ed.sector_basis(n,delta)
                sym[delta]=(ed.angular_momentum_squared(basis,n),ed.so5_casimir(basis,n),ed.particle_hole_parity(basis,basis,n))
            for name in ('phi_perp','phi_para','dphi','ddphi','current_J','dJ','tensor_T','dT'):
                spec,op=operators.sector_channel(n,name)
                delta=0 if name=='phi_para' else 2 if name in ('tensor_T','dT') else 1
                state=op@v;norm=np.linalg.norm(state)
                self.assertGreater(norm,1e-9,name);state/=norm
                l,c,p=sym[delta]
                self.assertLess(np.linalg.norm(l@state-spec.spin_L*(spec.spin_L+1)*state),1e-9,name)
                self.assertLess(np.linalg.norm(c@state-spec.casimir*state),1e-9,name)
                praw=p0*spec.parity*((-1)**spec.spin_L)
                self.assertLess(np.linalg.norm(p@state-praw*state),1e-9,name)
            if n==3:
                for name in ('phi_perp','dphi','ddphi','current_J','dJ','tensor_T','dT'):
                    spec,op=operators.sector_channel(n,name,spin_direction=-1)
                    delta=-2 if name in ('tensor_T','dT') else -1
                    basis=ed.sector_basis(n,delta);state=op@v;state/=np.linalg.norm(state)
                    l=ed.angular_momentum_squared(basis,n);c=ed.so5_casimir(basis,n);p=ed.particle_hole_parity(basis,basis,n)
                    self.assertLess(np.linalg.norm(l@state-spec.spin_L*(spec.spin_L+1)*state),1e-9,name)
                    self.assertLess(np.linalg.norm(c@state-spec.casimir*state),1e-9,name)
                    self.assertLess(np.linalg.norm(p@state-p0*spec.parity*((-1)**spec.spin_L)*state),1e-9,name)

    def test_reflected_geometry(self):
        p=geometry.plan_times(.04,2.5,.05,x_max=2.,extra_x=.2,exterior_time=2.5,n_anchors=6)
        self.assertGreaterEqual(p.actual_xmax,2.2)
        for lag,pairs in zip(p.lag_steps,p.anchor_pairs):
            self.assertEqual(len(pairs),6)
            for a,b in pairs:
                self.assertEqual(b-a,lag);self.assertIn((p.slices-b,p.slices-a),pairs)
                self.assertGreaterEqual(a,p.exterior_steps);self.assertLessEqual(b,p.slices-p.exterior_steps)

    def test_exact_certificate_and_fail_closed(self):
        # A nontrivial 24-layer binary-rational path, not an identity path.
        layer=np.array([[1.,1/32],[0.,1.]],complex)
        path=np.broadcast_to(layer,(24,1,2,2)).copy()
        trial=np.array([[[1.],[0.]]],complex)
        cert=stabilization.certify_unequal_exact(path,trial,4,20,absolute_tolerance=1e-10)
        self.assertEqual(cert['certificate_status'],'CERTIFIED')
        self.assertEqual(cert['scope'],'supplied_binary64_layers_only')
        self.assertLess(max(cert['absolute_infinity_norm_bounds'].values()),1e-10)
        bad=np.array([[[[1.,0.],[0.,1e-14]]]],complex)
        self.assertNotEqual(stabilization.certify_unequal_exact(bad,trial,0,1)['certificate_status'],'CERTIFIED')
        self.assertEqual(stabilization.certify_unequal_exact(path,trial,4,20,max_slices=2)['certificate_status'],'UNRESOLVED_EXACT_RESOURCE_BOUND')
        p=propagator.Strang2Sym(2,1.,.04);rng=np.random.default_rng(122)
        hs=np.array([p.layer(rng.normal(scale=.2,size=(1,p.n_fields))) for _ in range(2)])
        certified=stabilization.certify_unequal_exact(hs,model.trial_frames(2)[0][None],0,2)
        self.assertEqual(certified['certificate_status'],'CERTIFIED')
        self.assertLess(max(certified['absolute_infinity_norm_bounds'].values()),1e-10)
        self.assertEqual(stabilization.certify_unequal_exact(np.concatenate([hs,hs]),model.trial_frames(2)[0][None],0,4)['certificate_status'],'UNRESOLVED_EXACT_RESOURCE_BOUND')

    def test_connected_cross_chain_loo(self):
        # Three independent chain means, two endpoint times and one operator.
        one=np.array([[[1.],[2.]],[[2.],[4.]],[[4.],[8.]],[[3.],[6.]]])
        two=np.ones((4,1,1,1))*12;w=np.ones(4)
        got=correlators.connected_whole_chain(two,one,w,[(0,1)],deterministic_weights=True)
        direct=sum(one[i,1,0]*one[j,0,0] for i in range(4) for j in range(4) if i!=j)/12
        assert_allclose(got['connected'][0,0,0],12-direct)
        self.assertEqual(got['loo'].shape,(4,1,1,1))
        self.assertEqual(got['vev_mode'],'cross_chain_deterministic_weights')
        weighted=correlators.connected_whole_chain(two,one,w,[(0,1)])
        self.assertEqual(weighted['unbiasedness'],'not_claimed')


class AnalysisTests(unittest.TestCase):
    def test_physical_gevp_and_gls_gates(self):
        t=np.linspace(0,2,21);mix=np.array([[1.,.4],[.2,1.]])
        mat=np.array([mix@np.diag(np.exp(-np.array([1.,3.])*x))@mix.T for x in t])
        fit=analysis.heldout_gevp(t,mat,mat.copy(),train_ids=(1,2),validation_ids=(3,4),t0=.3,td=.5,fit_window=(.7,1.7))
        self.assertEqual(fit.status,'CONDITIONAL');self.assertAlmostEqual(fit.value,1.,places=11)
        phase=np.diag([1.,1j]);cmat=np.array([phase@m@phase.conj().T for m in mat])
        complex_fit=analysis.heldout_gevp(t,cmat,cmat,train_ids=(1,),validation_ids=(2,),t0=.3,td=.5,fit_window=(.7,1.7))
        self.assertEqual(complex_fit.status,'CONDITIONAL');self.assertAlmostEqual(complex_fit.value,1.,places=11)
        ensemble=analysis.heldout_gevp_ensemble(t,np.stack([mat]*3),np.stack([mat]*3),
                                               train_ids=(1,2,3),validation_ids=(4,5,6),t0=.3,td=.5,fit_window=(.7,1.7))
        self.assertAlmostEqual(ensemble.value,1.,places=11);self.assertLess(ensemble.error,1e-12)
        with self.assertRaises(ValueError):
            analysis.heldout_gevp(t,mat,mat,train_ids=(1,2),validation_ids=(2,3),t0=.3,td=.5,fit_window=(.7,1.7))
        good=analysis.descendant_gls([1,2,1,1],np.eye(4)*.001)
        bad=analysis.descendant_gls([1,3,1,1],np.eye(4)*.001)
        self.assertEqual(good.status,'CONDITIONAL_PASS');self.assertEqual(bad.status,'UNRESOLVED_DESCENDANT_GLS')
        self.assertIsNone(bad.value)
        self.assertEqual(analysis.convergence_gate(dt_pass=True,theta_pass=True,plateau_pass=True,drift_pass=True,certificate_pass=None)['status'],'UNRESOLVED')
        self.assertEqual(analysis.compare_control(1.,1.01,.002,.002,budget=.03)['status'],'CONDITIONAL_PASS')
        self.assertEqual(analysis.compare_control(1.,1.03,.002,.002,budget=.03)['status'],'UNRESOLVED')

    def test_models_and_paired_drift(self):
        t=np.linspace(0,2,21);y=3*np.exp(-1.2*t)+.08
        fit=analysis.fit_connected(t,y,(.2,1.8),model='exp+c')
        self.assertAlmostEqual(fit.value,1.2,places=8)
        b2=np.array([[1.,2.],[2.,3.],[3.,4.],[4.,5.]])
        drift=analysis.paired_drift(b2,b2+np.array([.2,.4]),[.5,.5])
        self.assertAlmostEqual(drift.value,.3,places=13);self.assertLess(drift.error,1e-14)

    def test_ed_missing_g4_is_unresolved(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'table.csv';p.write_text('N,g,operator,E,Delta\n8,10.0,E0,1,0\n8,10.0,S,3,2\n',encoding='utf8')
            self.assertEqual(validate_ed.load_gscan(p,8,4.)['status'],'UNRESOLVED_MISSING_FIXED_G')
            self.assertEqual(validate_ed.load_gscan(p,8,10.)['status'],'AVAILABLE')
        self.assertEqual(validate_ed.compare(1,.01,1,max_abs_bias=.1,gate_status='UNRESOLVED')['status'],'UNRESOLVED')


class SamplerTests(unittest.TestCase):
    def test_physical_weight_batch_partition(self):
        p=propagator.Strang2Sym(2,1.,.04)
        together=sampler.PCNSampler(p,4,82,'physical',(0,1,2,3),warmup=2)
        a=sampler.PCNSampler(p,4,82,'physical',(0,1),warmup=2)
        b=sampler.PCNSampler(p,4,82,'physical',(2,3),warmup=2)
        for _ in range(4):
            accept=together.sweep();other=np.r_[a.sweep(),b.sweep()]
            assert_allclose(accept,other,atol=0)
            assert_allclose(together.fields,np.concatenate([a.fields,b.fields]),atol=0)
            assert_allclose(together.log_weight,np.r_[a.log_weight,b.log_weight],atol=2e-13)
        self.assertEqual(together.status,'UNRESOLVED_LONG_PRODUCT_CERTIFICATE')

    def test_rng_batch_split_and_warmup_freeze(self):
        p=propagator.Strang2Sym(2,1.,.04)
        all_=sampler.PCNSampler(p,3,123,'task',(0,1,2,3),warmup=3,log_weight=_synthetic_target)
        left=sampler.PCNSampler(p,3,123,'task',(0,1),warmup=3,log_weight=_synthetic_target)
        right=sampler.PCNSampler(p,3,123,'task',(2,3),warmup=3,log_weight=_synthetic_target)
        for _ in range(6):
            a=all_.sweep();b=np.r_[left.sweep(),right.sweep()]
            assert_allclose(a,b,atol=0);assert_allclose(all_.fields,np.concatenate([left.fields,right.fields]),atol=0)
            if all_.sweeps==3:frozen=all_.steps.copy()
        assert_allclose(all_.steps,frozen,atol=0)
        with ProcessPoolExecutor(max_workers=2,mp_context=multiprocessing.get_context('spawn')) as pool:
            separate=list(pool.map(_sampler_worker,(0,1,2,3)))
        assert_allclose(all_.fields,np.stack([x[0] for x in separate]),atol=0)
        assert_allclose(all_.steps,np.array([x[1] for x in separate]),atol=0)

    def test_accumulator_keeps_unnormalized_values(self):
        a=sampler.BlockAccumulator([7,9],2,1,1);w=np.array([2.,3.]);one=np.ones((2,2,1));two=np.ones((2,1,1,1))*4
        a.add(w,one,two);a.add(w,one,two);out=a.export()
        assert_allclose(out['weight_numerator'],[4,6]);assert_allclose(out['two_numerator'][:,0,0,0],[16,24])
        blocks=sampler.ThreeBlockAccumulator([7,9],2,1,1,2)
        for _ in range(6):blocks.add(w,one,two,late_one=2*one)
        out=blocks.export()
        for name in ('B1','B2','B3'):
            assert_allclose(out['blocks'][name]['weight_numerator'],[4,6])
            assert_allclose(out['blocks'][name]['late_one_numerator'][:,0,0],[8,12])
        with self.assertRaises(ValueError):blocks.add(w,one,two)


if __name__=='__main__':unittest.main()
