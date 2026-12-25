"""Tests for shared projector histories and angular multiplets."""
import unittest
import os
from itertools import combinations
import numpy as np
from numpy.testing import assert_allclose
from dqcp_v2 import model,propagator,stabilization,correlators,operators,ed,validate_ed,campaign_turn5


class SharedHistoryTests(unittest.TestCase):
    def test_control_gate_fails_closed_despite_matching_equal_times(self):
        r={'summary':{'equal':{'energy':{'value':1.,'se':.001},'m2':{'value':.5,'se':.001}},
                      'drift':{'energy':{'z':0.},'m2':{'z':0.}},
                      'autocorrelation':{'energy':{'status':'CONDITIONAL'},'m2':{'status':'CONDITIONAL'}}},
           'high_precision':{'status':'EMPIRICALLY_VERIFIED_HIGH_PREC'}}
        out=campaign_turn5.evaluate_controls(r,r,r)
        self.assertTrue(out['flags']['dt']);self.assertTrue(out['flags']['theta'])
        self.assertEqual(out['status'],'UNRESOLVED_REQUIRED_GATES')
        self.assertFalse(out['flags']['all_channel_plateaux'])

    @unittest.skipUnless(os.environ.get('DQCP_V2_RUN_SLOW')=='1','enable the independent N=5 Fock-space check')
    def test_n5_v4_fixed_field_full_fock_lz_sector(self):
        n=5;p=propagator.Strang2Sym(n,1.,.04);rng=np.random.default_rng(117)
        fields=np.zeros((3,1,p.n_fields))
        for k in range(len(p.stages)):
            fields[:,:,k*n*n:k*n*n+n]=rng.normal(scale=.3,size=(3,1,n))
        layers=np.array([p.layer(x)[0] for x in fields]);trial=model.trial_frames(n)[0]
        g=stabilization.unequal_time_greens_qr(layers[:,None],trial[None],1,2)
        fast=correlators.singlet_wick_fast(n,*(g[k] for k in ('density_t2','density_t1','G_t2_t1','H_t1_t2')))
        occ=list(combinations(range(2*n),n));dim=len(occ);basis=[];sign=[];coords=[]
        for ui,u in enumerate(occ):
            ua=[4*(i//2)+i%2 for i in u];lu=sum(i//2 for i in u)
            for di,d in enumerate(occ):
                if lu+sum(i//2 for i in d)!=n*(n-1):continue
                da=[4*(i//2)+2+i%2 for i in d]
                basis.append(sum(1<<i for i in ua+da));sign.append((-1)**sum(j<i for j in da for i in ua));coords.append((ui,di))
        coords=np.array(coords);sign=np.array(sign);wedges=[]
        for b in layers:
            wedges.append(np.array([[np.linalg.det(b[np.ix_(i,j)]) for j in occ] for i in occ]))
        def prop(vector,k):
            a=np.zeros((dim,dim),complex);a[coords[:,0],coords[:,1]]=sign*vector
            b=wedges[k]@a@wedges[k].T
            return sign*b[coords[:,0],coords[:,1]]
        bits=sum((1<<(4*i))|(1<<(4*i+3)) for i in range(n));v=np.zeros(len(basis));v[basis.index(bits)]=1
        r1=prop(v,0);r2=prop(r1,1);z=np.vdot(v,prop(r2,2))
        ops=[ed.pair_operator(basis,operators.pair_modes(n,k)) for k in (0,2,4)]
        for i,a in enumerate(ops):
            early=np.vdot(v,prop(prop(a@r1,1),2))/z;late=np.vdot(v,prop(a@r2,2))/z
            assert_allclose(fast['early_one_point'][0,i],early,atol=2e-11,rtol=2e-12)
            assert_allclose(fast['late_one_point'][0,i],late,atol=2e-11,rtol=2e-12)
            for j,b in enumerate(ops):
                exact=np.vdot(v,prop(a@prop(b@r1,1),2))/z
                assert_allclose(fast['two_point'][0,i,j],exact,atol=2e-11,rtol=2e-12)

    def test_vectorized_singlet_against_original_mode_loops(self):
        rng=np.random.default_rng(2290)
        for n in (4,5,8):
            p=propagator.Strang2Sym(n,1.,.04)
            layers=np.array([p.layer(rng.normal(scale=.2,size=(2,p.n_fields))) for _ in range(4)])
            t=np.broadcast_to(model.trial_frames(n)[0],(2,2*n,n)).copy()
            g=stabilization.unequal_time_greens_qr(layers,t,1,3)
            du2,du1,gu,hu=(g[k] for k in ('density_t2','density_t1','G_t2_t1','H_t1_t2'))
            eye=np.eye(2*n);dd2=eye-stabilization.dual_green(du2);dd1=eye-stabilization.dual_green(du1)
            gd=stabilization.dual_green(hu);hd=stabilization.dual_green(gu)
            groups=[]
            for k in (x for x in (0,2,4) if x<n):
                modes=[]
                for a in operators.pair_modes(n,k):
                    b=np.zeros((2*n,2*n),complex);b[::2,1::2]=a;b[1::2,::2]=a;modes.append(b)
                groups.append(modes)
            tr=lambda x:np.trace(x,axis1=-2,axis2=-1);trans=lambda x:x.swapaxes(-1,-2)
            reference=np.empty((2,len(groups),len(groups)),complex)
            for i,late in enumerate(groups):
                lu=[a.conj()@trans(dd2)@a.T for a in late];ld=[a.conj().T@trans(du2)@a for a in late]
                for j,early in enumerate(groups):
                    eu=[b.conj()@trans(dd1)@b.T for b in early];edn=[b.conj().T@trans(du1)@b for b in early]
                    value=sum(tr(x@du2) for x in lu)*sum(tr(x@du1) for x in eu)
                    for ia,a in enumerate(late):
                        for ib,b in enumerate(early):
                            value+=tr(lu[ia]@gu@eu[ib]@hu)+tr(ld[ia]@gd@edn[ib]@hd)
                            value+=np.einsum('cpq,pq->c',trans(gu)@a@gd,b.conj())*np.einsum('cpq,pq->c',hu@a.conj()@trans(hd),b)
                    reference[:,i,j]=value
            fast=correlators.singlet_wick_fast(n,du2,du1,gu,hu)
            assert_allclose(fast['two_point'],reference,rtol=4e-13,atol=4e-12)

    def test_finite_theta_grid_against_scalar_ed(self):
        n=3;g=1.;theta=1.2;t1=.3;t2=.7
        grid=validate_ed.exact_reference_grid(n,g,theta,[(t1,t2)])
        s=validate_ed.exact_singlet_anchors(n,g,theta,[(t1,t2)])
        assert_allclose(grid['singlet_connected'][0],s['anchors'][0]['connected'],atol=1e-11)
        source,h=ed.hamiltonian(n,g,0);trial=ed.trial_vector(n)
        for name,ell in (('phi_perp',0),('dphi',1),('ddphi',2),('current_J',1),('dJ',2)):
            values=[]
            for m in range(-ell,ell+1):
                target,ht=ed.hamiltonian(n,g,1,lz=m)
                _,a=operators.one_body_channel(n,name,m=m)
                op=ed.one_body_matrix(source,target,a)
                values.append(ed.finite_theta_correlator(h,ht,trial,op,op.conj().T,theta,t1,t2))
            assert_allclose(grid['channels_raw'][name][0],np.mean(values),atol=1e-11,err_msg=name)

    def test_equal_time_spin_blocks_against_four_flavor_wick(self):
        rng=np.random.default_rng(348)
        for n in (2,4,5):
            up=rng.normal(size=(2,2*n,2*n))+1j*rng.normal(size=(2,2*n,2*n))
            down=rng.normal(size=up.shape)+1j*rng.normal(size=up.shape)
            full=np.zeros((2,4*n,4*n),complex)
            iu=[4*i+j for i in range(n) for j in (0,1)];idd=[4*i+j for i in range(n) for j in (2,3)]
            full[:,np.array(iu)[:,None],np.array(iu)[None,:]]=up
            full[:,np.array(idd)[:,None],np.array(idd)[None,:]]=down
            result=correlators.equal_time_spin_blocks(up,down,n,1.)
            assert_allclose(result['energy'],correlators.energy_equal_time(full,n,1.),atol=2e-12,rtol=2e-12)
            for ell,x in enumerate(result['S_L']):
                assert_allclose(x,correlators.structure_factor(full,n,ell),atol=2e-12,rtol=2e-12)

    def test_shared_qr_matches_independent_unequal(self):
        rng=np.random.default_rng(2101);n=4;p=propagator.Strang2Sym(n,1.,.04)
        layers=np.array([p.layer(rng.normal(scale=.4,size=(2,p.n_fields))) for _ in range(12)])
        trial=np.broadcast_to(model.trial_frames(n)[0],(2,2*n,n)).copy()
        pairs=((0,0),(0,3),(0,12),(2,5),(2,9),(5,10),(7,12))
        shared=stabilization.unequal_time_greens_qr_many(layers,trial,pairs)
        for pair,actual in zip(pairs,shared['pairs']):
            ref=stabilization.unequal_time_greens_qr(layers,trial,*pair)
            for key in ('density_t1','density_t2','G_t2_t1','H_t1_t2'):
                assert_allclose(actual[key],ref[key],atol=4e-13,rtol=4e-13,err_msg=str(pair)+key)

    def test_multiplet_fixed_field_full_fock(self):
        n=2;p=propagator.Strang2Sym(n,1.,.04);rng=np.random.default_rng(735)
        layers=np.array([p.layer(rng.normal(scale=.3,size=(1,p.n_fields))) for _ in range(3)])
        up,down=model.trial_frames(n);greens=stabilization.unequal_time_greens_qr(layers,up[None],1,2)
        result=correlators.spin_channels_multiplet(n,*(greens[k] for k in ('density_t2','density_t1','G_t2_t1','H_t1_t2')))
        combos=list(combinations(range(4*n),2*n));basis=tuple(sum(1<<i for i in x) for x in combos)
        iu=[4*i+j for i in range(n) for j in (0,1)];idd=[4*i+j for i in range(n) for j in (2,3)]
        full=[]
        for layer in layers[:,0]:
            b=np.zeros((4*n,4*n),complex);b[np.ix_(iu,iu)]=layer;b[np.ix_(idd,idd)]=layer;full.append(b)
        w=[np.array([[np.linalg.det(b[np.ix_(i,j)]) for j in combos] for i in combos]) for b in full]
        bits=sum((1<<(4*i))|(1<<(4*i+3)) for i in range(n));v=np.zeros(len(basis));v[basis.index(bits)]=1
        z=v@w[2]@w[1]@w[0]@v
        spin=np.array([[0.,1.],[0.,0.]])
        def q(ell,m,valley_z=True):
            a=np.kron(operators.spherical_harmonic(n,ell,m),np.kron(spin,np.diag([1.,-1.]) if valley_z else np.eye(2)))
            return ed.one_body_matrix(basis,basis,a)
        for name,ell,zval in (('phi_perp',0,True),('dphi',1,True),('current_J',1,False),('tensor_T',0,True),('dT',1,True)):
            for j,m in enumerate(range(-ell,ell+1)):
                o=q(ell,m,zval)
                if name in ('tensor_T','dT'):o=q(0,0)@o
                exact=v@w[2]@o.conj().T@w[1]@o@w[0]@v/z
                assert_allclose(result['components'][name][0,j],exact,rtol=3e-12,atol=3e-12,err_msg=(name,m))

    def test_ell2_components_against_spin_factorized_fock(self):
        n=3;rng=np.random.default_rng(1221);p=propagator.Strang2Sym(n,1.,.04)
        layers=np.array([p.layer(rng.normal(scale=.25,size=(1,p.n_fields)))[0] for _ in range(3)])
        trial=model.trial_frames(n)[0];g=stabilization.unequal_time_greens_qr(layers[:,None],trial[None],1,2)
        out=correlators.spin_channels_multiplet(n,*(g[k] for k in ('density_t2','density_t1','G_t2_t1','H_t1_t2')))
        def make_sector(delta):
            us=list(combinations(range(2*n),n+delta));ds=list(combinations(range(2*n),n-delta));basis=[];sign=[]
            for u in us:
                ua=[4*(i//2)+i%2 for i in u]
                for d in ds:
                    da=[4*(i//2)+2+i%2 for i in d]
                    basis.append(sum(1<<i for i in ua+da));sign.append((-1)**sum(j<i for j in da for i in ua))
            sign=np.array(sign).reshape(len(us),len(ds));wedges=[]
            for b in layers:
                wu=np.array([[np.linalg.det(b[np.ix_(i,j)]) for j in us] for i in us])
                wd=np.array([[np.linalg.det(b[np.ix_(i,j)]) for j in ds] for i in ds]);wedges.append((wu,wd))
            def prop(vector,k):
                wu,wd=wedges[k];return (sign*(wu@(sign*vector.reshape(sign.shape))@wd.T)).reshape(-1)
            return basis,prop
        source,ps=make_sector(0);target,pt=make_sector(1)
        bits=sum((1<<(4*i))|(1<<(4*i+3)) for i in range(n));v=np.zeros(len(source));v[source.index(bits)]=1
        r=ps(v,0);z=np.vdot(v,ps(ps(r,1),2))
        for name in ('ddphi','dJ'):
            for j,m in enumerate(range(-2,3)):
                _,a=operators.one_body_channel(n,name,m=m);o=ed.one_body_matrix(source,target,a)
                exact=np.vdot(v,ps(o.conj().T@pt(o@r,1),2))/z
                assert_allclose(out['components'][name][0,j],exact,atol=4e-12,rtol=4e-12,err_msg=(name,m))


if __name__=='__main__':unittest.main()
