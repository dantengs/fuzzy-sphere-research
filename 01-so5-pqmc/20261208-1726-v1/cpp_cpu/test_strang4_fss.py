"""Native extended ABI parity and audited hot-loop regression checks."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import unittest
import numpy as np
from scipy.linalg import expm
from cpp_cpu.wrapper import Engine, run_chains_cpp
from so5_sphere_qmc.angular import fss_samples
from so5_sphere_qmc.banded import BandedChannels


class ExtendedParity(unittest.TestCase):
    def test_extended_ope_and_compact_exports(self):
        from cpp_cpu.ope import Triple1Body
        spec=Triple1Body('ward',valleym='identity')
        eng=Engine(3,1.,.02,propagator='strang4',fss_lmax=2)
        replay=eng.sample(4,2,1,2,seed=88,bridge_weight=.2,
                          ope_operators=[spec],ope_triples=[(1,2,3)])
        self.assertTrue(np.isfinite(replay['raw_triples']).all())
        options=dict(n=3,g=1.,theta=.08,slices=4,warmup=1,sweeps=3,chains=2,
                     rng_or_seed=89,step=.2,propagator='strang4',fss_lmax=2,
                     bridge_weight=.2,ope_operators=[spec],ope_triples=[(1,2,3)])
        full=run_chains_cpp(**options)
        compact=run_chains_cpp(**options,store_raw_ope=False)
        np.testing.assert_array_equal(full['fss_samples'],compact['fss_samples'])
        np.testing.assert_array_equal(full['samples'],compact['samples'])
        np.testing.assert_array_equal(full['weights'],compact['weights'])
        self.assertIsNone(compact['raw_triples'])

    def test_strang_mh_against_full_determinant(self):
        rng=np.random.default_rng(193)
        eng=Engine(2,1.2,.08,propagator='strang4')
        trial=np.eye(4,dtype=complex)[:,::2]
        for method in ('pcn','mala'):
            fields=rng.normal(size=(4,1,eng.ch.n_fields))
            noise=rng.normal(size=(4,4,1,eng.ch.n_fields))
            uniforms=rng.random((4,4,1))
            step=.8
            native=eng.run(fields,noise,uniforms,step=step,method=method,bridge_weight=0.)
            expected=fields.copy()
            layers=[eng.ch.assemble_layer(x) [0] for x in expected]
            def logw():
                r=trial
                for layer in layers: r=layer@r
                return 2*np.linalg.slogdet(trial.conj().T@r)[1]
            decisions=np.empty((4,4,1),np.uint8)
            for sweep in range(4):
                for t in range(4):
                    old=expected[t,0].copy(); oldlayer=layers[t]; before=logw()
                    forward=step*noise[sweep,t,0]
                    proposal=(1-.5*step**2)*old+forward if method=='mala' else np.sqrt(1-step**2)*old+forward
                    layers[t]=eng.ch.assemble_layer(proposal[None])[0]
                    correction=0.
                    if method=='mala':
                        reverse=old-(1-.5*step**2)*proposal
                        correction=.5*np.sum(old**2-proposal**2)+(np.sum(forward**2)-np.sum(reverse**2))/(2*step**2)
                    accept=np.log(uniforms[sweep,t,0])<logw()-before+correction
                    decisions[sweep,t,0]=accept
                    if accept: expected[t,0]=proposal
                    else: layers[t]=oldlayer
            np.testing.assert_array_equal(native['decisions'],decisions)
            np.testing.assert_allclose(native['final_fields'],expected,atol=2e-14,rtol=2e-14)

    def test_fss_dense_wick(self):
        rng=np.random.default_rng(191)
        for n in (2,5,13):
            for avg in (False,True):
                eng=Engine(n,1.,.015,fss_lmax=n-1,avg_spatial=avg)
                # Non-Hermitian projectors exercise full, complex Wick algebra.
                v=rng.normal(size=(2*n,2*n))+1j*rng.normal(size=(2*n,2*n))
                v+=5*np.eye(2*n)
                rho=v[:,:n]@np.linalg.inv(v)[:n,:]
                actual=eng.measure_fss(rho)
                expected=fss_samples(rho[None],lmax=n-1,avg_spatial=avg)[0]
                np.testing.assert_allclose(actual,expected,atol=3e-11,rtol=2e-11)

    def test_layers_against_dense(self):
        rng=np.random.default_rng(192)
        for n in (1,3,7):
            for g in (0.,1.3,4.):
                eng=Engine(n,g,.03,propagator='strang4')
                fields=rng.normal(size=eng.ch.n_fields)
                orbital=BandedChannels(n,0.,.5) # generator i I => divide by i
                out=np.eye(2*n,dtype=complex)
                couplings=(1-g/4,-g/4,-g/4,g/4)
                pauli=(np.eye(2),np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1]))
                for stage,c in enumerate(eng.stage_channels):
                    h=(orbital.assemble(fields[stage*n*n:(stage+1)*n*n][None])[0]/1j)[::2,::2]
                    scale=np.sqrt(complex(-2*.03*(1 if c==3 else .5)*couplings[c]))
                    out=out@expm(scale*np.kron(h,pauli[c]))
                actual=eng.layer(fields)
                np.testing.assert_allclose(actual,out,atol=2e-12,rtol=2e-12)
                j=np.diag(np.tile([1.,-1.],n))
                np.testing.assert_allclose(actual.conj().T@j@actual,j,atol=3e-12)
                self.assertEqual(eng.ch.n_fields,n*n*(2 if g==0 else 5 if g==4 else 7))

    def test_audited_replay_and_live(self):
        for propagator in ('joint','strang4'):
            for method in ('pcn','mala'):
                for g in (0.,1.,4.):
                    eng=Engine(3,g,.015,propagator=propagator,fss_lmax=2)
                    out=eng.sample(4,2,1,2,seed=33,method=method,bridge_weight=.2,tau_steps=(0,))
                    f=out['fss_samples']
                    np.testing.assert_allclose(f[...,:3],out['multipole_samples'][...,:3],atol=1e-12)
                    np.testing.assert_allclose(f[...,3:6],out['multipole_samples'][...,3:6],atol=1e-12)
                    np.testing.assert_allclose(f[...,0],out['samples'][...,1],atol=1e-12)
                    np.testing.assert_allclose(9*f[...,7],out['raw_pairs'][...,0,0,3],atol=2e-11)
                    live=run_chains_cpp(3,g,.06,4,1,2,2,55,.12,method=method,
                        propagator=propagator,fss_lmax=2,bridge_weight=.2,return_state=True)
                    self.assertEqual(live['fss_samples'].shape,(2,2,10))
                    self.assertTrue(np.isfinite(live['fss_samples']).all())

    def test_full_lmax_hot_loop(self):
        for prop in ('joint','strang4'):
            for method in ('pcn','mala'):
                out=run_chains_cpp(13,1.,.02,2,0,1,1,78,.1,method=method,
                                   propagator=prop,fss_lmax=12,bridge_weight=.1)
                self.assertEqual(out['fss_samples'].shape,(1,1,40))
                self.assertTrue(np.isfinite(out['fss_samples']).all())


if __name__=='__main__':
    unittest.main()
