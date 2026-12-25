import os
import sys
sys.dont_write_bytecode=True
os.environ['OPENBLAS_NUM_THREADS']='1'
import ctypes as ct
import unittest
from wrapper import Engine, load_lib, ptr, replay_inputs, np
from reference import compare,reference
from scipy.linalg import expm
from so5_sphere_qmc import stabilization as stab
from so5_sphere_qmc.mala import eval_bridged_log_weights_and_drift

class Parity(unittest.TestCase):
    def test_band_and_expm(self):
        rng=np.random.default_rng(313)
        for n,g in [(1,0.),(5,1.),(8,4.)]:
            engine=Engine(n,g,.04);ch=engine.ch
            fields=rng.normal(size=ch.n_fields); shape=(2*n,2*n)
            kernel=rng.normal(size=shape)+1j*rng.normal(size=shape)
            mat=np.empty_like(kernel);tr=np.empty(ch.n_fields,complex)
            engine.lib.dq_band(ct.byref(engine.tables),*map(ptr,(fields,kernel,mat,tr)))
            self.assertLess(np.max(abs(mat-ch.assemble(fields[None])[0])),1e-12)
            self.assertLess(np.max(abs(tr-ch.traces(kernel[None])[0])),1e-12)
            unit=kernel/np.linalg.norm(kernel,1)
            thresholds=(1.495585217958292e-2,.253939833006323,.9504178996162932,
                        2.097847961257068,5.371920351148152)
            cases=[mat,kernel/(2*n),2j*(kernel+kernel.conj().T),np.zeros_like(mat)]
            cases.extend(unit*(bound*side) for bound in thresholds for side in (.999,1.001))
            for bound in thresholds:
                for boundary in (np.nextafter(bound,0.),bound,np.nextafter(bound,np.inf)):
                    cases.append(np.eye(2*n,dtype=np.complex128)*(1j*boundary))
            skew=kernel-kernel.conj().T
            cases.append(skew*(24./np.linalg.norm(skew,1)))
            for argument in cases:
                out=np.empty_like(mat);engine.lib.dq_expm(2*n,ptr(argument),ptr(out))
                self.assertLess(np.max(abs(out-expm(argument))),1e-13)

    def test_radius_and_overlap(self):
        lib=load_lib();out=np.empty(1)
        for a0,a2 in [(0.,0.),(1e-8,1.),(1e-8,25e6),(1e-5,0.),(-1.,0.)]:
            try: expected=stab._certified_radius(a0,a2)
            except FloatingPointError:
                with self.assertRaises(FloatingPointError):lib.dq_radius(a0,a2,ptr(out))
            else:
                lib.dq_radius(a0,a2,ptr(out));self.assertEqual(out[0],expected)
        for val,lr,rr in [(0.,0.,0.),(1e-10,2e-10,0.),(1e-10,0.,2e-10),(1e-10,0.,0.)]:
            ov=np.array([[val]],complex)
            try:stab.check_overlap(ov,1.,lr,rr)
            except FloatingPointError:
                with self.assertRaises(FloatingPointError):lib.dq_join(1,ptr(ov),1.,lr,rr)
            else:lib.dq_join(1,ptr(ov),1.,lr,rr)

    def test_reverse_boost_and_invalid_layer(self):
        lib=load_lib();boost=expm(np.array([[0.,1.],[1.,0.]],complex));rev=np.linalg.inv(boost)
        trial=np.array([[1.],[0.]],complex)
        for layers,ok in [(np.stack([boost]*46),True),(np.stack([boost]*23+[rev]*23),False),
                          (np.stack([np.eye(2,dtype=complex)*1.01]),False)]:
            stats=np.empty((len(layers),7));q=np.empty_like(trial)
            def native():lib.dq_transport(1,len(layers),*map(ptr,(layers,trial,stats,q)))
            def python():
                stab.check_layers(layers);f=stab.FrameTransport(trial);scale=0.;expected=[]
                for layer in layers:
                    _,_,delta=f.advance(layer);scale+=delta
                    expected.append((f.radius,scale,f.gain,f.linear,f.quadratic,f.p_norm,f.s_norm))
                return f.q,np.array(expected)
            if not ok:
                for func in (native,python):
                    with self.assertRaises(FloatingPointError):func()
            else:
                native();expected,budget=python();np.testing.assert_allclose(q@q.conj().T,expected@expected.conj().T,atol=1e-13,rtol=0)
                np.testing.assert_allclose(stats[:,1],budget[:,1],rtol=0,atol=1e-12)
                self.assertTrue(np.all((stats[:,0]>0)&(stats[:,0]<1e-5)))
                np.testing.assert_allclose(stats[:,0],budget[:,0],rtol=.03,atol=1e-15)

    def test_bridge_weyl_and_active_inverse(self):
        eng=Engine(1,1.,.1);trial=np.array([[1.],[0.]],complex);layer=np.eye(2,dtype=complex)
        fields=np.zeros(eng.ch.n_fields);logs=np.empty(2);drift=np.empty_like(fields)
        for value,lr,pref in [(0.,1e-10,-100.),(1e-300,1e-10,-100.),(1e-12,1e-10,-100.),(1e-12,0.,-100.),(0.,0.,np.log(1e9)),(1e-8,0.,50.)]:
            lb=np.stack([trial,np.array([[value],[np.sqrt(1.-value**2)]],complex)]);rb=np.stack([trial,trial]);params=np.array([[0.,0.,0.],[pref,lr,0.]])
            for mala in (False,True):
                def native():eng.lib.dq_target(ct.byref(eng.tables),2,mala,*map(ptr,(fields,layer,lb,rb,params,logs,drift)))
                try:
                    ref=eval_bridged_log_weights_and_drift(fields[None],eng.ch,trial[None],trial[None],layer[None],bridge_terms=[(lb[1:],rb[1:],pref,lr,0.)],left_radius=0.,right_radius=0.,want_drift=mala)
                except FloatingPointError:
                    with self.assertRaises(FloatingPointError):native()
                else:
                    native();np.testing.assert_allclose(logs,np.array(ref[:2]).ravel(),atol=1e-12,rtol=0)
                    if mala:np.testing.assert_allclose(drift,ref[2][0],atol=1e-12,rtol=0)

    def test_replay(self):
        for n,chains,method,bw in [(5,1,'pcn',.25),(5,4,'mala',.25),(3,8,'pcn',0.),(5,1,'mala',0.)]:
            with self.subTest(n=n,chains=chains,method=method,bw=bw):
                inp=replay_inputs(n,1.,.04,6,chains,3,824);options=dict(method=method,bridge_weight=bw,tau_steps=[0,1,2],step=.35)
                actual=Engine(n,1.,.04).run(*inp,**options);expected=reference(n,1.,.04,*inp,audit=True,**options)
                compare(actual,expected)
                for stop in (1,2):
                    prefix=(inp[0],inp[1][:stop],inp[2][:stop]);compare(Engine(n,1.,.04).run(*prefix,**options),reference(n,1.,.04,*prefix,audit=True,**options))

    def test_unaveraged_pairs(self):
        from wrapper import unpack
        from so5_sphere_qmc.correlators import PropagatorCache,CorrelatorEstimator
        from so5_sphere_qmc.mala import _batched_expm
        n=5;eng=Engine(n,1.,.04);inp=replay_inputs(n,1.,.04,6,1,1,993)
        actual=eng.run(*inp,tau_steps=[0,1,2,3],n_anchors=3)
        layers=np.stack([_batched_expm(eng.ch.assemble(field)) for field in actual['final_fields']])
        cache=PropagatorCache(layers);est=CorrelatorEstimator(n,1.)
        for idx,(start,end) in enumerate(actual['pairs']):
            expected=est.evaluate_pair(cache.displaced_pair(start,end))
            for part,target in enumerate(expected):
                measured=unpack(actual['raw_pairs'][0,:,idx,part],n,part!=0)
                self.assertEqual(measured.keys(),target.keys())
                for name in target:
                    np.testing.assert_allclose(measured[name],target[name],atol=1e-12,rtol=0.,err_msg=f'{name}/{start}/{end}/{part}')

    def test_adaptation(self):
        for method in ('pcn','mala'):
            inp=replay_inputs(2,1.,.04,2,4,22,712);opts=dict(method=method,warmup=20,auto_tune_step=True,step=.25)
            actual=Engine(2,1.,.04).run(*inp,**opts);expected=reference(2,1.,.04,*inp,**opts,audit=True);compare(actual,expected)
            np.testing.assert_array_equal(actual['steps'][11:],np.broadcast_to(actual['steps'][11],actual['steps'][11:].shape))

    def test_live_zero_alloc_and_measure_schedule(self):
        from wrapper import run_chains_cpp
        from so5_sphere_qmc.resources import PhaseTimer
        for method in ('pcn', 'mala'):
            for offset, sweeps, exp_cnt in ((0, 5, 3), (1, 5, 2), (1, 1, 0)):
                timer = PhaseTimer()
                out = run_chains_cpp(
                    5, 1.0, 0.4, 10, 22, sweeps, 2, 9101 + offset, 0.25,
                    method=method, backend='banded', multipoles=True,
                    correlator_tau_steps=[0, 2], measure_every=2, measure_offset=offset,
                    n_anchors=1, min_buffer=0, auto_tune_step=True,
                    bridge_weight=0.25, return_state=True, timer=timer,
                )
                self.assertEqual(out['samples'].shape, (sweeps, 2, 2))
                self.assertEqual(out['multipole_samples'].shape, (sweeps, 2, 6))
                self.assertEqual(out['weights'].shape, (sweeps, 2))
                self.assertTrue(np.all(np.isfinite(out['samples'])))
                self.assertTrue(np.all(np.isfinite(out['weights'])) and np.all(out['weights'] > 0))
                self.assertIn('cpp_sweep', timer.to_dict())
                if exp_cnt == 0:
                    self.assertIsNone(out['correlator_data'])
                else:
                    cd = out['correlator_data']
                    self.assertEqual(cd['count'], exp_cnt)
                    for req in (
                        'n', 'theta', 'slices', 'dt', 'n_anchors', 'min_buffer',
                        'min_exterior_buffer_tau', 'taus', 'tau_steps', 'unique_times',
                        'step_map', 'singlet_labels', 'chain_weights', 'chain_weights_xf',
                        'means_2pt', 'means_1pt_t2', 'means_1pt_t1', 'means_1pt_by_time',
                    ):
                        self.assertIn(req, cd)

    def test_parallel_cpp_checkpoint_resume_and_shards(self):
        import tempfile
        from pathlib import Path
        from so5_sphere_qmc.parallel import merge_shard_files, run_parallel
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            common = dict(
                n=5, g=1.0, theta=0.4, slices=10, warmup=22, chains=4, step=0.30,
                method='pcn', backend='banded', engine='cpp', workers=2,
                multipoles=True, correlator_tau_steps=[0, 2], measure_every=2,
                n_anchors=1, min_buffer=0, auto_tune_step=True, bridge_weight=0.25,
            )
            full = run_parallel(sweeps=6, seed=4242, batch_sweeps=3, **common)
            self.assertEqual(full['engine'], 'cpp')
            self.assertGreater(full['resources']['unit_costs']['slice_update_ms_per_chain'], 0.0)
            self.assertGreater(full['resources']['unit_costs']['correlator_ms_per_tau_per_chain'], 0.0)

            ckpt = tmp / 'ckpt'
            run_parallel(sweeps=3, seed=4242, batch_sweeps=3, checkpoint_dir=ckpt, **common)
            resumed = run_parallel(
                sweeps=6, seed=4242, batch_sweeps=3, checkpoint_dir=ckpt, resume=True, **common
            )
            self.assertEqual(resumed['energy'], full['energy'])
            self.assertEqual(resumed['m2'], full['m2'])
            self.assertEqual(resumed['acceptance'], full['acceptance'])
            np.testing.assert_array_equal(
                resumed['correlators']['channels']['phi_perp']['C'],
                full['correlators']['channels']['phi_perp']['C'],
            )

            # Fail-closed when resuming a cpp checkpoint with python engine
            py_common = dict(common, engine='python')
            with self.assertRaises(ValueError):
                run_parallel(
                    sweeps=6, seed=4242, batch_sweeps=3, checkpoint_dir=ckpt, resume=True, **py_common
                )

            # Shard export, merge, and fail-closed cross-engine guard
            s1, s2 = tmp / 's1.pkl.gz', tmp / 's2.pkl.gz'
            sp = tmp / 'sp.pkl.gz'
            run_parallel(sweeps=4, seed=5001, shard_export_path=s1, **common)
            run_parallel(sweeps=4, seed=5002, shard_export_path=s2, **common)
            merged = merge_shard_files([s1, s2])
            self.assertEqual(merged['chains'], 8)
            self.assertEqual(merged['engine'], 'cpp')
            self.assertTrue(np.isfinite(merged['energy']))

            run_parallel(sweeps=4, seed=5003, shard_export_path=sp, **py_common)
            with self.assertRaises(ValueError):
                merge_shard_files([s1, sp])

    def test_bridge_near_node_binary128_fallback(self):
        import math
        from so5_sphere_qmc.afqmc import _left_bases_and_scales, _make_unitary_bridges
        from so5_sphere_qmc.mala import _batched_expm

        n, g, dt, length = 1, 1.0, 0.25, 64
        trial = np.array([[[1.0], [0.0]]], dtype=complex)
        vp = np.array([1.0, 1.0], dtype=complex) / math.sqrt(2.0)
        vm = np.array([1.0, -1.0], dtype=complex) / math.sqrt(2.0)

        # Bridge near-node where bare stays certified in binary64, binary64 bridge transport
        # loses strict Banach contraction, and the certified binary128 bridge fallback succeeds
        # with zero heap allocations inside the sweep loop (verified under DQCP_AUDIT_NEW=1).
        for delta in (1e-8, 1e-7):
            th0 = math.pi / 2.0 - delta
            eng = Engine(n, g, dt, bridge_theta0=th0)
            fields = np.zeros((length, 1, eng.ch.n_fields), dtype=np.float64)
            fields[:, 0, 1] = 2.0
            layers = np.stack([_batched_expm(eng.ch.assemble(fields[t])) for t in range(length)], axis=0)
            bridges = _make_unitary_bridges(n, th0)
            bare_left, _, _ = _left_bases_and_scales(layers, trial, None)
            self.assertLess(float(bare_left.radii[0][0]), 1e-12)
            with self.assertRaises(FloatingPointError):
                _left_bases_and_scales(layers, trial, bridges)

            noise = np.zeros((1, length, 1, eng.ch.n_fields), dtype=np.float64)
            uniforms = np.full((1, length, 1), 0.5, dtype=np.float64)
            for method in ('pcn', 'mala'):
                out = eng.run(fields.copy(), noise, uniforms, step=1e-6, method=method, bridge_weight=0.25)
                a_val = float(eng.ch.assemble(fields[0])[0][0, 1].real)
                decay = math.exp(-2.0 * (length // 2) * a_val)
                ratios = []
                for u in bridges:
                    num = (np.vdot(vp, u @ vp)
                           + decay * (np.vdot(vp, u @ vm) + np.vdot(vm, u @ vp))
                           + (decay * decay) * np.vdot(vm, u @ vm))
                    ratios.append(abs(num / (1.0 + decay * decay)) ** 2)
                expected_w = 1.0 / (1.0 + 0.125 * (ratios[0] + ratios[1]))
                self.assertLess(abs(float(out['weights'][0, 0]) - expected_w), 1e-13)

        # Extreme exact-node amplification exceeding binary128 must still fail closed.
        eng_bad = Engine(n, g, dt, bridge_theta0=math.pi / 2.0)
        fields_bad = np.zeros((160, 1, eng_bad.ch.n_fields), dtype=np.float64)
        fields_bad[:, 0, 1] = 2.0
        with self.assertRaisesRegex(FloatingPointError, 'no strict Banach contraction'):
            eng_bad.run(
                fields_bad,
                np.zeros((1, 160, 1, eng_bad.ch.n_fields)),
                np.full((1, 160, 1), 0.5),
                step=1e-6, method='pcn', bridge_weight=0.25,
            )

if __name__=='__main__':unittest.main()
