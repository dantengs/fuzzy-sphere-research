"""Deterministic tests; no sampling or PQMC-vs-ED certification implied."""
import unittest
from math import comb, sqrt
from itertools import combinations
from pathlib import Path
import ast
import numpy as np
from numpy.testing import assert_allclose
from scipy.linalg import expm
from scipy.sparse import eye
from scipy.sparse.linalg import eigsh

from dqcp_v2 import model, propagator, stabilization, operators, ed


class IndependenceTests(unittest.TestCase):
    def test_no_import_of_frozen_v1_packages(self):
        forbidden={'so5_sphere_qmc','cpp_cpu','cuda_gpu','cluster','scripts'}
        for path in Path(__file__).resolve().parents[1].rglob('*.py'):
            tree=ast.parse(path.read_text(encoding='utf8'),filename=str(path))
            for node in ast.walk(tree):
                names=([alias.name for alias in node.names] if isinstance(node,ast.Import)
                       else [node.module or ''] if isinstance(node,ast.ImportFrom) and node.level==0 else [])
                for name in names:
                    self.assertNotIn(name.split('.')[0],forbidden,f'{path}:{node.lineno}')


class ModelTests(unittest.TestCase):
    def test_cg_exact_binomial_and_normalization(self):
        for n in range(2,9):
            for total in range(2*n-1):
                coeff=[]
                for a in range(max(0,total-n+1),min(n-1,total)+1):
                    b=total-a
                    c=sqrt(comb(n-1,a)*comb(n-1,b)/comb(2*n-2,total))
                    self.assertAlmostEqual(model.contact_cg(n,a,b),c,places=13)
                    coeff.append(c*c)
                self.assertAlmostEqual(sum(coeff),1,places=13)

    def test_bands_reconstruct_dense_kernels(self):
        for n in range(2,9):
            for d,f in enumerate(model.orbital_bands(n)):
                assert_allclose(f.T@f,model.contact_kernel(n,d),rtol=2e-12,atol=2e-13)
            vertices=model.density_vertices(n)
            self.assertEqual(vertices.shape,(n*n,n,n))
            assert_allclose(vertices,vertices.conj().swapaxes(-1,-2),atol=1e-14)

    def test_trial_quantum_numbers(self):
        for n in range(2,6):
            up,down=model.trial_frames(n)
            assert_allclose(up.conj().T@up,np.eye(n))
            assert_allclose(down.conj().T@down,np.eye(n))
            self.assertEqual(np.count_nonzero(ed.trial_vector(n)),1)


class PropagatorTests(unittest.TestCase):
    def test_stages_batched_dense_and_pseudounitary(self):
        rng=np.random.default_rng(21)
        for n in (2,3,5):
            metric=np.diag(np.tile([1.,-1.],n))
            for g,stages in ((0,(0,0)),(1,(0,1,2,3,2,1,0)),(4,(1,2,3,2,1))):
                p=propagator.Strang2Sym(n,g,.04)
                self.assertEqual(p.stages,stages)
                x=rng.normal(size=(3,p.n_fields))
                batched=p.layer(x)
                single=np.concatenate([p.layer(row[None,:]) for row in x],axis=0)
                assert_allclose(batched,single,rtol=2e-13,atol=2e-13)
                oracle=np.broadcast_to(np.eye(2*n),(3,2*n,2*n)).astype(complex).copy()
                for k,(ch,h) in enumerate(zip(p.stages,p.stage_dt)):
                    orb=p.orbital_fields(x[:,k*n*n:(k+1)*n*n])
                    scale=np.sqrt(complex(-2*h*p.couplings[ch]))
                    factor=np.array([expm(scale*np.kron(a,propagator.PAULI[ch])) for a in orb])
                    assert_allclose(factor,p.factors(x)[k],rtol=2e-13,atol=2e-13)
                    oracle=oracle@factor
                assert_allclose(batched,oracle,rtol=3e-13,atol=3e-13)
                assert_allclose(batched.conj().swapaxes(-1,-2)@metric@batched,
                                np.broadcast_to(metric,batched.shape),rtol=4e-13,atol=4e-13)

    def test_invalid_inputs(self):
        for g in (-.1,4.1,float('nan')):
            with self.assertRaises(ValueError):propagator.Strang2Sym(3,g,.04)

    def test_single_field_one_body_lift_matches_fock_exponential(self):
        # This verifies each HS factor, not the interacting ensemble average.
        rng=np.random.default_rng(415);n=2
        basis=tuple(sum(1<<i for i in occupied) for occupied in combinations(range(2*n),n))
        for g in (0.,1.,4.):
            for dt in (.04,1e-5):
                p=propagator.Strang2Sym(n,g,dt)
                x=rng.normal(size=(1,p.n_fields))
                for k,(channel,h) in enumerate(zip(p.stages,p.stage_dt)):
                    orbital=p.orbital_fields(x[:,k*n*n:(k+1)*n*n])[0]
                    scale=np.sqrt(complex(-2*h*p.couplings[channel]))
                    gen=scale*np.kron(orbital,propagator.PAULI[channel])
                    fock=ed.one_body_matrix(basis,basis,gen).toarray()
                    single=expm(gen)
                    occupied=[[i for i in range(2*n) if bits & (1<<i)] for bits in basis]
                    wedge=np.array([[np.linalg.det(single[np.ix_(i,j)]) for j in occupied] for i in occupied])
                    assert_allclose(expm(fock),wedge,rtol=2e-13,atol=2e-13)

    def test_centered_hs_infinitesimal_generator_matches_ed(self):
        # The Gaussian expectation has derivative -sum(c_q O_q^2).
        # Calculate that derivative analytically in the entire N=2
        # half-filled Fock space, then restrict to the ED charge sector.
        n=2
        full=tuple(sum(1<<j for j in occ) for occ in combinations(range(4*n),2*n))
        source,den,pair=ed.contact_terms(n,0);index={bits:i for i,bits in enumerate(full)}
        inds=[index[bits] for bits in source]
        for g in (0.,1.,4.):
            coeff=(1-g/4,-g/4,-g/4,g/4)
            hs=np.zeros((len(inds),len(inds)),complex)
            for v in model.density_vertices(n):
                for c,sigma in enumerate(propagator.PAULI):
                    op=ed.one_body_matrix(full,full,np.kron(v,np.kron(np.eye(2),sigma)))
                    if c==0:op=op-2*np.trace(v)*eye(len(full))
                    hs+=coeff[c]*(op@op)[inds,:][:,inds].toarray()
            expected=(den-g*pair).toarray()-6*np.eye(len(inds))
            assert_allclose(hs,expected,atol=4e-12,rtol=4e-12)


class EDTests(unittest.TestCase):
    def test_n5_full_spectrum_in_all_spin_sectors(self):
        for delta in (-2,-1,0,1,2):
            basis,values,vectors=ed.diagonalize_sector(5,1.,delta)
            _,h=ed.hamiltonian(5,1.,delta)
            self.assertEqual(len(values),len(basis))
            self.assertLess(np.max(np.abs(h@vectors-vectors*values[None,:])),1e-11)

    def test_pair_orbital_l2_and_so5_fundamental(self):
        for n in (3,5):
            lz,lp=operators.orbital_generators(n)
            totalz=np.kron(lz,np.eye(n))+np.kron(np.eye(n),lz)
            totalp=np.kron(lp,np.eye(n))+np.kron(np.eye(n),lp)
            l2=totalp.conj().T@totalp+totalz@(totalz+np.eye(n*n))
            for relative in (k for k in (0,2,4) if k<n):
                j=n-1-relative
                for mat in operators.pair_modes(n,relative):
                    assert_allclose(l2@mat.ravel(),j*(j+1)*mat.ravel(),atol=5e-12)
        gens=operators.so5_fundamental_generators()
        self.assertEqual(gens.shape,(10,4,4))
        omega=np.zeros((4,4),complex);omega[0,3]=omega[1,2]=1;omega[3,0]=omega[2,1]=-1
        assert_allclose(gens,gens.conj().swapaxes(-1,-2),atol=1e-14)
        assert_allclose(gens@omega+omega@gens.swapaxes(-1,-2),0,atol=1e-14)
        assert_allclose(np.einsum('aij,bji->ab',gens,gens),np.eye(10)/2,atol=1e-14)
        assert_allclose(np.sum(gens@gens,axis=0),np.eye(4)*1.25,atol=1e-14)

    def test_pair_modes_orthonormal_and_match_ed_pair_interaction(self):
        for n in range(2,6):
            sets={k:operators.pair_modes(n,k) for k in (0,2,4) if k<n}
            for k,modes in sets.items():
                self.assertEqual(len(modes),2*(n-1-k)+1)
                for a in modes:
                    assert_allclose(a,a.T,atol=1e-14)
                    self.assertAlmostEqual(np.sum(a*a),1,places=13)
            basis,_,hp=ed.contact_terms(n,0)
            actual=ed.pair_operator(basis,sets[0])
            assert_allclose((actual-hp).data,0,atol=2e-12)
            for modes in sets.values():
                op=ed.pair_operator(basis,modes)
                assert_allclose((op-op.T).data,0,atol=1e-12)

    def test_sector_energies_and_hermiticity(self):
        for n in (2,3,4,5):
            for delta in (0,1,-1,2,-2):
                basis,h=ed.hamiltonian(n,1.,delta)
                self.assertEqual(len(basis),h.shape[0])
                assert_allclose((h-h.T).data,0,atol=1e-12)
        basis,values,vectors=ed.diagonalize_sector(2,1.)
        self.assertEqual(len(values),len(basis))
        assert_allclose(vectors.conj().T@vectors,np.eye(len(basis)),atol=2e-13)
        _,h=ed.hamiltonian(5,1.)
        self.assertAlmostEqual(float(eigsh(h,k=1,which='SA',return_eigenvectors=False)[0]),
                               4.9293165735242885,places=10)
        _,h=ed.hamiltonian(5,.3)
        self.assertAlmostEqual(float(eigsh(h,k=1,which='SA',return_eigenvectors=False)[0]),
                               14.207229409765159,places=10)

    def test_many_body_so5_casimir_commutes_with_h(self):
        for n in (2,3,4):
            basis,h=ed.hamiltonian(n,1.)
            c2=ed.so5_casimir(basis,n)
            l2=ed.angular_momentum_squared(basis,n)
            par=ed.particle_hole_parity(basis,basis,n)
            assert_allclose((c2-c2.conj().T).toarray(),0,atol=1e-12)
            assert_allclose((h@c2-c2@h).toarray(),0,atol=2e-12)
            assert_allclose((h@l2-l2@h).toarray(),0,atol=2e-12)
            assert_allclose((h@par-par@h).toarray(),0,atol=2e-12)
            assert_allclose((par@par).toarray(),np.eye(len(basis)),atol=1e-12)
            eigenvalues=np.linalg.eigvalsh(c2.toarray())
            self.assertGreaterEqual(eigenvalues[0],-1e-12)

    def test_n5_pair_operators_commute_with_quantum_numbers(self):
        n=5;basis,h=ed.hamiltonian(n,1.)
        c2=ed.so5_casimir(basis,n)
        l2=ed.angular_momentum_squared(basis,n)
        parity=ed.particle_hole_parity(basis,basis,n)
        for relative in (0,2,4):
            operator=ed.pair_operator(basis,operators.pair_modes(n,relative))
            for symmetry in (c2,l2,parity):
                comm=operator@symmetry-symmetry@operator
                self.assertLess(float(abs(comm.data).max()) if comm.nnz else 0.,1e-11)
        energy,vector=eigsh(h,k=1,which='SA',tol=1e-12)
        q=ed.quantum_number_residuals(vector[:,0],l2,c2,parity)
        classified=ed.classify_quantum_numbers(vector[:,0],vector[:,0],l2,c2,parity)
        self.assertEqual(classified['status'],'RESOLVED')
        self.assertEqual((classified['L'],classified['P_phys']),(0,1))
        self.assertAlmostEqual(float(energy[0]),4.9293165735242885,places=10)
        self.assertLess(max(v['residual'] for v in q.values()),1e-10)
        self.assertAlmostEqual(q['L2']['expectation'],0.,places=10)
        self.assertAlmostEqual(q['C2']['expectation'],0.,places=10)

    def test_parity_maps_spin_sectors(self):
        for n in (2,3,4):
            for delta in (-2,-1,0,1,2):
                src=ed.sector_basis(n,delta);dst=ed.sector_basis(n,delta)
                p=ed.particle_hole_parity(src,dst,n)
                inverse=ed.particle_hole_parity(dst,src,n)
                assert_allclose((inverse@p).toarray(),np.eye(len(src)),atol=1e-14)

    def test_finite_theta_arbitrary_anchors_against_dense(self):
        basis,h=ed.hamiltonian(2,1.)
        matrix=h.toarray();trial=ed.trial_vector(2)
        op=ed.pair_operator(basis,operators.pair_modes(2,0)).toarray()
        theta=1.3
        for t1,t2 in ((0,.5),(.2,.7),(.4,1.3)):
            expected=(trial@expm(-(theta-t2)*matrix)@op@expm(-(t2-t1)*matrix)@op@
                      expm(-t1*matrix)@trial)/(trial@expm(-theta*matrix)@trial)
            actual=ed.finite_theta_correlator(h,h,trial,op,op,theta,t1,t2)
            assert_allclose(actual,expected,atol=2e-12,rtol=2e-12)
            expected1=(trial@expm(-(theta-t1)*matrix)@op@expm(-t1*matrix)@trial)/(
                trial@expm(-theta*matrix)@trial)
            assert_allclose(ed.finite_theta_one_point(h,trial,op,theta,t1),expected1,atol=2e-12)

    def test_finite_theta_spin_changing_sector(self):
        n=2;source,h=ed.hamiltonian(n,1.,0);target,k=ed.hamiltonian(n,1.,1)
        spin_plus=np.array([[0.,1.],[0.,0.]])
        op=ed.one_body_matrix(source,target,np.kron(np.eye(n),np.kron(spin_plus,np.eye(2))))
        trial=ed.trial_vector(n);theta=1.1;t1=.2;t2=.8
        actual=ed.finite_theta_correlator(h,k,trial,op,op.conj().T,theta,t1,t2)
        hh=h.toarray();kk=k.toarray();aa=op.toarray()
        exact=(trial@expm(-(theta-t2)*hh)@aa.conj().T@expm(-(t2-t1)*kk)@aa@
               expm(-t1*hh)@trial)/(trial@expm(-theta*hh)@trial)
        assert_allclose(actual,exact,atol=2e-12,rtol=2e-12)
        result=ed.finite_theta_matrix(h,k,trial,[op],theta,t1,t2)
        assert_allclose(result['two_point'][0,0],exact,atol=2e-12)
        self.assertIsNone(result['early_one_point'])

    def test_finite_theta_singlet_matrix_and_endpoints(self):
        source,h=ed.hamiltonian(3,1.);trial=ed.trial_vector(3)
        ops=[ed.pair_operator(source,operators.pair_modes(3,k)) for k in (0,2)]
        result=ed.finite_theta_matrix(h,h,trial,ops,1.3,.3,.9,same_sector=True)
        for i in range(2):
            for j in range(2):
                value=ed.finite_theta_correlator(h,h,trial,ops[j],ops[i],1.3,.3,.9)
                assert_allclose(result['two_point'][i,j],value,atol=1e-12)
            assert_allclose(result['early_one_point'][i],ed.finite_theta_one_point(h,trial,ops[i],1.3,.3),atol=1e-12)


class StabilizationTests(unittest.TestCase):
    def test_batched_qr_and_cut_agreement(self):
        rng=np.random.default_rng(34);n=3;chains=4
        p=propagator.Strang2Sym(n,1.,.01)
        layers=np.array([p.layer(rng.normal(scale=.2,size=(chains,p.n_fields))) for _ in range(5)])
        trial=np.broadcast_to(model.trial_frames(n)[0],(chains,2*n,n)).copy()
        frames,vols,diag=stabilization.qr_transport(layers,trial)
        self.assertEqual(diag.status,'UNRESOLVED_LONG_PRODUCT_CERTIFICATE')
        for c in range(chains):
            one,v,_=stabilization.qr_transport(layers[:,c:c+1],trial[c:c+1])
            assert_allclose(frames[:,c],one[:,0],rtol=3e-13,atol=3e-13)
            assert_allclose(vols[c],v[0],atol=1e-13)
        greens,diagnostics=stabilization.cut_greens(layers,trial)
        self.assertLess(diagnostics.max_cut_logdet_spread,1e-11)
        assert_allclose(greens@greens,greens,atol=2e-13)
        stable,diagnostics=stabilization.stabilized_cut_greens(layers,trial)
        assert_allclose(stable,greens,atol=5e-13,rtol=5e-13)
        self.assertEqual(diagnostics.status,'UNRESOLVED_LONG_PRODUCT_CERTIFICATE')
        down=np.broadcast_to(model.trial_frames(n)[1],trial.shape).copy()
        down_g,_=stabilization.stabilized_cut_greens(layers,down)
        assert_allclose(down_g,stabilization.dual_green(np.eye(2*n)-stable),atol=5e-13)

    def test_adversarial_singular_and_illconditioned_fail_closed(self):
        trial=np.eye(4,dtype=complex)[None,:,:2]
        layers=np.eye(4,dtype=complex)[None,None,:,:]
        layers[0,0,1,1]=1e-14
        with self.assertRaises(stabilization.UnresolvedNumerics):
            stabilization.qr_transport(layers,trial)
        with self.assertRaises(stabilization.UnresolvedNumerics):
            stabilization.cut_greens(layers,trial)
        with self.assertRaises(stabilization.UnresolvedNumerics):
            stabilization.stabilized_cut_greens(layers,trial)

    def test_dual_transform(self):
        rng=np.random.default_rng(3)
        h=rng.normal(size=(2,6,6))+1j*rng.normal(size=(2,6,6))
        j=np.diag(np.tile([1.,-1.],3))
        assert_allclose(stabilization.dual_green(h),j@h.conj().swapaxes(-1,-2)@j)


if __name__ == '__main__':
    unittest.main()
