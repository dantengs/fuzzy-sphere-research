"""Independent propagator, detailed-balance and persistence acceptance tests."""
import tempfile
import unittest
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from scipy.linalg import expm

from .afqmc import _trial, run_chains_raw
from .banded import BandedChannels, Strang4Channels, make_channels
from .mala import determinant_force, eval_bridged_log_weights_and_drift, propose
from .parallel import run_parallel, merge_shard_files, _accumulate_fss_exact, _pool_fss_exact


class Strang4Tests(unittest.TestCase):
    def test_exact_batch_chain_cancellation(self):
        from .angular import summarize_fss
        samples = np.ones((3,3,7))
        samples[:,:,1] = [[2.**400,-2.**400,0.], [2.**200,-2.**200,0.], [1.,0.,0.]]
        weights = np.ones((3,3))
        states = []
        for chain in range(3):
            state = None
            for sweep in range(3):
                state = _accumulate_fss_exact(samples[sweep:sweep+1,chain:chain+1],
                                              weights[sweep:sweep+1,chain:chain+1],state)
            states.append(state)
        exact = _pool_fss_exact(states)
        out = summarize_fss(None,lmax=1,already_chain_means=True,exact_dyadic=exact)
        self.assertEqual(out["s_para"][1],1/9)
        from cluster.fss_g_cal_analysis import chain_data, weighted_means
        rep = weighted_means(chain_data(out),np.array([0,1,2]))
        self.assertEqual(rep["s_para"][1],1/9)

    def test_j_and_dense_factor_oracle(self):
        rng = np.random.default_rng(94121)
        for n in range(2, 6):
            j = np.diag(np.tile([1., -1.], n))
            for g in (0., .95, 2., 4.):
                ch = Strang4Channels(n, g, .05)
                fields = rng.normal(size=(3, ch.n_fields))
                factors = ch.factors(fields)
                self.assertEqual(ch.n_fields, n*n*(2 if g == 0 else 5 if g == 4 else 7))
                oracle = np.broadcast_to(np.eye(2*n), (3, 2*n, 2*n)).copy().astype(complex)
                for k, (stage, factor) in enumerate(zip(ch._stages, factors)):
                    args = stage.assemble(fields[:, k*n*n:(k+1)*n*n])
                    assert_allclose(factor, np.stack([expm(a) for a in args]), atol=8e-14, rtol=8e-14)
                    assert_allclose(factor.conj().swapaxes(-1, -2) @ j @ factor,
                                    np.broadcast_to(j, factor.shape), atol=8e-14, rtol=8e-14)
                    oracle = oracle @ np.stack([expm(a) for a in args])
                layer = ch.assemble_layer(fields)
                assert_allclose(layer, oracle, atol=2e-13, rtol=2e-13)
                assert_allclose(layer.conj().swapaxes(-1, -2) @ j @ layer,
                                np.broadcast_to(j, layer.shape), atol=3e-13, rtol=3e-13)

    def test_half_steps_are_distinct_coordinates(self):
        n, dt = 3, .04
        ch = Strang4Channels(n, .95, dt)
        self.assertEqual(ch.stage_channels, (0, 1, 2, 3, 2, 1, 0))
        self.assertEqual(ch.stage_dt, (dt/2, dt/2, dt/2, dt, dt/2, dt/2, dt/2))
        x = np.zeros((1, ch.n_fields))
        base = ch.factors(x)
        for stage in range(7):
            changed = x.copy()
            changed[0, stage*n*n] = .3
            parts = ch.factors(changed)
            for k in range(7):
                if k != stage:
                    assert_array_equal(parts[k], base[k])
                else:
                    self.assertGreater(np.max(abs(parts[k]-base[k])), 1e-4)

    def test_exact_chain_rule_and_bound(self):
        rng = np.random.default_rng(703)
        for g in (0., .95, 4.):
            ch = Strang4Channels(2, g, .06)
            x = rng.normal(scale=.3, size=(1, ch.n_fields))
            trial = _trial(2, 1)
            force = determinant_force(x, ch, trial, trial, ch.assemble_layer(x), exact=True)
            for i in range(ch.n_fields):
                dx = np.zeros_like(x); dx[0, i] = 2e-6
                def logdet(y):
                    ov = trial.conj().swapaxes(-1, -2) @ ch.assemble_layer(y) @ trial
                    return 2*np.linalg.slogdet(ov)[1][0]
                actual = (logdet(x+dx)-logdet(x-dx))/(4e-6)
                self.assertAlmostEqual(force[0, i], actual, delta=2e-8)
            for st in ch._stages:
                generators = st.assemble(np.eye(st.n_fields))
                self.assertLessEqual(np.linalg.norm(generators, ord=2, axis=(-2,-1)).max(),
                                     ch.generator_norm_bound*(1+1e-14))

    def test_prior_drift_mh_detailed_balance(self):
        rng = np.random.default_rng(493)
        ch = Strang4Channels(2, .95, .05)
        x = rng.normal(size=(2, ch.n_fields))
        trial = _trial(2, 2)
        old = ch.assemble_layer(x)
        step = np.array([.21, .48])
        y, _, correction, (_, lx), (_, ly) = propose(
            x, ch, trial, trial, old, step, rng, return_log_weights=True)
        _, _, drift = eval_bridged_log_weights_and_drift(x, ch, trial, trial, old)
        assert_array_equal(drift, -x)
        def logq(a, b):
            return -.5*np.sum((b-(1-.5*step[:,None]**2)*a)**2, axis=1)/step**2
        px = lx - .5*np.sum(x*x, axis=1)
        py = ly - .5*np.sum(y*y, axis=1)
        forward = ly-lx+correction
        reverse = px-py+logq(x,y)-logq(y,x)
        assert_allclose(forward, -reverse, atol=2e-13)
        assert_allclose(px+logq(x,y)+np.minimum(0,forward),
                        py+logq(y,x)+np.minimum(0,reverse), atol=2e-13)

    def test_default_joint_unchanged(self):
        args = dict(n=2,g=.95,theta=.1,slices=2,warmup=1,sweeps=2,chains=2,
                    rng_or_seed=92,step=.2,return_state=True)
        a = run_chains_raw(**args)
        b = run_chains_raw(**args, propagator="joint")
        self.assertEqual(set(a), set(b))
        for key in ("samples","weights","final_fields","accepts"):
            assert_array_equal(a[key], b[key])
        self.assertIsInstance(make_channels(2,.95,.05), BandedChannels)

    def test_midpoint_opt_in_pcn_and_mala(self):
        for method in ("pcn", "mala"):
            out = run_chains_raw(2,.95,.1,2,2,3,2,80,.2,method=method,
                                 propagator="strang4",fss_lmax=1,return_state=True,
                                 bridge_weight=.2)
            self.assertEqual(out["fss_samples"].shape, (3,2,7))
            self.assertEqual(out["final_fields"].shape, (2,2,28))
            assert_allclose(out["samples"][:,:,1],out["fss_samples"][:,:,0],atol=2e-13)
            self.assertTrue(np.isfinite(out["fss_samples"]).all())

    def test_checkpoint_resume_and_shard_extensions(self):
        args = dict(n=2,g=.95,theta=.1,slices=2,warmup=1,chains=2,seed=94,
                    step=.2,method="pcn",workers=1,multipoles=False,
                    propagator="strang4",fss_lmax=1,auto_tune_step=False,
                    monitor_interval=.01,batch_sweeps=2)
        with tempfile.TemporaryDirectory() as td:
            checkpoint = Path(td)/"checkpoint"
            run_parallel(**args,sweeps=2,checkpoint_dir=checkpoint)
            resumed = run_parallel(**args,sweeps=4,checkpoint_dir=checkpoint,resume=True,
                                   shard_export_path=Path(td)/"one.gz")
            direct = run_parallel(**args,sweeps=4)
            self.assertEqual(resumed["fss_chain_means"], direct["fss_chain_means"])
            bad = {**args, "propagator":"joint"}
            with self.assertRaisesRegex(ValueError,"propagator"):
                run_parallel(**bad,sweeps=4,checkpoint_dir=checkpoint,resume=True)
            run_parallel(**{**args,"seed":95},sweeps=4,shard_export_path=Path(td)/"two.gz")
            merged = merge_shard_files([Path(td)/"one.gz",Path(td)/"two.gz"])
            self.assertEqual(merged["propagator"],"strang4")
            self.assertEqual(len(merged["fss_chain_means"]["weights"]),4)

    def test_corrupt_exact_checkpoint_rejected(self):
        args = dict(n=2,g=.95,theta=.1,slices=2,warmup=1,sweeps=2,chains=2,seed=194,
                    step=.2,method="pcn",workers=1,multipoles=False,
                    propagator="strang4",fss_lmax=1,auto_tune_step=False,monitor_interval=.01)
        with tempfile.TemporaryDirectory() as td:
            run_parallel(**args,checkpoint_dir=td)
            path = Path(td)/"chunk_0000.npz"
            with np.load(path,allow_pickle=False) as saved:
                payload = {key: saved[key].copy() for key in saved.files}
            payload["fss_exact_weight_exponent"] += 1
            np.savez(path,**payload)
            with self.assertRaisesRegex(ValueError,"exact FSS integrity"):
                run_parallel(**args,checkpoint_dir=td,resume=True)


if __name__ == "__main__":
    unittest.main()
