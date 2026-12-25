"""Joint measurement schedule, plugin ABI and public OPE summary regressions."""
import os
from pathlib import Path
import sys
import unittest

import numpy as np

_ROOT = str(Path(__file__).resolve().parents[1])
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from cpp_cpu.ope import (CompiledTriplePlan, Triple1Body, TriplePluginOperator,
                         TripleSpinRaisingPure, summarize_ope_correlators)
from cpp_cpu.wrapper import Engine, measure_triple_cpp, run_chains_cpp
from so5_sphere_qmc._xfloat import xf_div, xf_is_canonical, xf_sum_products, xf_sum_vec, xf_to_float


class OpeIntegration(unittest.TestCase):
    def test_native_weighted_reduction_against_exact_dyadics(self):
        from cpp_cpu.ope_analysis import reduce_weighted_xf
        from cpp_cpu.wrapper import load_lib
        self.assertTrue(hasattr(load_lib(), 'dq_reduce_weighted_xf'))
        rng = np.random.default_rng(8321)
        samples, chains, stride = 31, 6, 259
        weights = rng.uniform(.1, 1., (samples, chains))
        values = rng.normal(size=(samples, chains, stride))
        large = np.finfo(float).max
        tiny = np.nextafter(0., 1.)
        weights[:, 1] = large / 2
        values[:, 1, 0] = 1.
        weights[:, 2] = 0.
        values[:, 2] = np.nan
        weights[:, 3] = 0.
        weights[:3, 3] = [large, tiny, large]
        values[:3, 3] = np.array([large, tiny, -large])[:, None]
        values[1, 3, 1::2] = -tiny
        weights[:, 4] = 0.
        weights[:3, 4] = 1.
        values[:3, 4, :3] = [[1., 1., 1.], [2.**-53, 2.**-53, 2.**-53],
                              [0., tiny, -tiny]]  # exact tie, just above, just below
        weights[:, 5] = 0.
        weights[:2, 5] = [1. + 2.**-52, 1.]
        values[:2, 5] = np.array([1. - 2.**-52, -1.])[:, None]
        wm, we, ym, ye, means = reduce_weighted_xf(values, weights)
        self.assertGreater(we[1], 1024)
        self.assertEqual(means[1, 0], 1.)
        self.assertEqual((ym[5, 0], ye[5, 0]), (-.5, -103))
        for chain, w in enumerate(weights.T):
            total = xf_sum_vec(w)
            self.assertEqual((wm[chain], we[chain]), total)
            for col in range(stride):
                moment = xf_sum_products(w, values[:, chain, col])
                self.assertTrue(xf_is_canonical(ym[chain, col], ye[chain, col]))
                self.assertEqual((ym[chain, col], ye[chain, col]), moment)
                expected = xf_to_float(xf_div(moment, total)) if total[0] else np.nan
                np.testing.assert_equal(means[chain, col], expected)

    def test_native_reduction_partial_last_tile(self):
        from cpp_cpu.ope_analysis import reduce_weighted_xf
        stride = 8195
        rng = np.random.default_rng(921)
        values = rng.uniform(-1., 1., (11, 2, stride))
        weights = rng.uniform(.2, 1.4, (11, 2))
        _, _, ym, ye, _ = reduce_weighted_xf(values, weights)
        for chain in range(2):
            for idx in (0, 8191, 8192, 8194):
                self.assertEqual((ym[chain, idx], ye[chain, idx]),
                                 xf_sum_products(weights[:, chain], values[:, chain, idx]))
        wm, we, ym, ye, means = reduce_weighted_xf(values[:0], weights[:0])
        for arr in (wm, we, ym, ye):
            np.testing.assert_array_equal(arr, np.zeros_like(arr))
        self.assertTrue(np.isnan(means).all())

    def test_live_exports_optional_pair_numerators(self):
        from unittest.mock import patch
        from cpp_cpu.wrapper import _OpeMeasurement, ptr
        from cpp_cpu.ope_analysis import reduce_weighted_xf
        opts = dict(n=2, g=1., theta=.24, slices=6, warmup=1, sweeps=4, chains=2,
                    rng_or_seed=515, step=.3, bridge_weight=.15,
                    ope_operators=[TripleSpinRaisingPure('p')], ope_triples=[(1, 3, 4)])
        expected = []
        def capture(values, weights, **kwargs):
            reduced = reduce_weighted_xf(values, weights)
            if kwargs.get('numerators') is False:
                expected.extend(reduced[2:4])
            return reduced
        with patch('cpp_cpu.ope_analysis.reduce_weighted_xf', capture):
            run_chains_cpp(**opts)
        actual = []
        allocate = _OpeMeasurement.allocate_accum
        def keep_pair_sums(joint, chains, npairs):
            args = list(allocate(joint, chains, npairs))
            shape = joint.pair_reduced[-1].shape
            actual.extend([np.empty(shape), np.empty(shape, np.int64)])
            args[5:7] = map(ptr, actual)
            return tuple(args)
        with patch.object(_OpeMeasurement, 'allocate_accum', keep_pair_sums):
            run_chains_cpp(**opts, store_raw_ope=False)
        self.assertEqual(len(expected), 2)
        np.testing.assert_array_equal(actual[0], expected[0])
        np.testing.assert_array_equal(actual[1], expected[1])

    def test_native_reduction_rejects_invalid_samples(self):
        from cpp_cpu.wrapper import load_lib, ptr
        reducer = load_lib().dq_reduce_weighted_xf
        for w, y in ((-1., 0.), (np.nan, 1.), (np.inf, 2.), (1., np.nan), (1., -np.inf)):
            buffers = [np.array([w]), np.array([y]), np.empty(1), np.empty(1, np.int64),
                       np.empty(1), np.empty(1, np.int64), np.empty(1)]
            with self.subTest(weight=w, value=y), self.assertRaises(FloatingPointError):
                reducer(1, 1, 1, *map(ptr, buffers))

    def test_compact_live_matches_raw_joint_measurement(self):
        from unittest.mock import patch
        from cpp_cpu.ope import standard_ope_specs
        opts = dict(n=3, g=1., theta=.32, slices=8, warmup=2, chains=3,
                    rng_or_seed=219, step=.4, bridge_weight=.2, return_state=True,
                    ope_operators=standard_ope_specs(3), ope_triples=[(2, 3, 4), (4, 5, 6)],
                    correlator_tau_steps=[1, 2], multipoles=True)
        for sweeps, every, offset in ((5, 1, 0), (6, 3, 1), (1, 3, 1)):
            with self.subTest(sweeps=sweeps, every=every, offset=offset):
                schedule = dict(sweeps=sweeps, measure_every=every, measure_offset=offset)
                raw = run_chains_cpp(**opts, **schedule)
                with patch('cpp_cpu.wrapper._OpeMeasurement.allocate',
                           side_effect=AssertionError('allocated a sweep-sized triple buffer')):
                    compact = run_chains_cpp(**opts, **schedule, store_raw_ope=False)
                self.assertIsNone(compact['raw_triples'])
                self.assertEqual(set(raw), set(compact))
                for key in raw.keys() - {'wall_seconds', 'raw_triples'}:
                    np.testing.assert_equal(compact[key], raw[key], err_msg=str(key))
                if compact['ope_data'] is not None:
                    np.testing.assert_equal(summarize_ope_correlators(compact['ope_data']),
                                            summarize_ope_correlators(raw['ope_data']))
                else:
                    self.assertEqual(len(raw['raw_triples']), 0)

    def test_joint_thinning_and_correlated_summary(self):
        ward = Triple1Body('ward', valleym='identity')
        plan = CompiledTriplePlan(3, [ward, TripleSpinRaisingPure('phi_phi_T', 1, 1)])
        triples = [(2, 3, 4), (4, 5, 6)]
        opts = dict(n=3, g=1., theta=.32, slices=8, warmup=2, sweeps=8, chains=4,
                    rng_or_seed=7681, step=.45, bridge_weight=.25, return_state=True,
                    ope_operators=plan, ope_triples=triples)
        all_sweeps = run_chains_cpp(**opts)
        thin = run_chains_cpp(**opts, measure_every=3, measure_offset=1)
        for key in ('final_fields', 'samples', 'weights', 'accepts'):
            np.testing.assert_array_equal(thin[key], all_sweeps[key])
        np.testing.assert_array_equal(thin['raw_triples'], all_sweeps['raw_triples'][2::3])
        data = thin['ope_data']
        self.assertEqual(data['count'], 2)
        summary = summarize_ope_correlators(data)['channels']
        ward_ratio = summary['ward']['ward_ratio']
        np.testing.assert_allclose(ward_ratio['leave_one_out'], 1., rtol=0., atol=1e-14)
        self.assertTrue(np.isfinite(summary['phi_phi_T']['ratio']['value']).all())
        missing = run_chains_cpp(**dict(opts, sweeps=1), measure_every=3, measure_offset=1)
        self.assertEqual(missing['raw_triples'].shape[0], 0)
        self.assertIsNone(missing['ope_data'])

    def test_direct_rejects_bad_middle_edge(self):
        n, d = 2, 4
        rho = np.diag([1., 0.] * n)
        other = np.eye(d) - rho
        greens = [rho, other] * 3 + [rho, other, other, rho] * 3
        plan = [TripleSpinRaisingPure('p', 1, 1)]
        out = measure_triple_cpp(n, 1., .04, greens, ope_operators=plan)[0]
        self.assertAlmostEqual(out['p'], 2.)
        for offset in (8, 12, 16):
            bad = list(greens)
            bad[offset] = bad[offset] + .01
            with self.assertRaisesRegex(FloatingPointError, 'J H'):
                measure_triple_cpp(n, 1., .04, bad, ope_operators=plan)

    @unittest.skipUnless(os.environ.get('DQCP_AUDIT_NEW') == '1', 'requires the audit fixture')
    def test_singlet_pair_workspace_tracks_rank_by_kind(self):
        from cpp_cpu.ope import TripleSpinRaisingPairSinglet
        n = 3
        rho = np.diag([1., 0.] * n)
        other = np.eye(2*n) - rho
        greens = [rho, other] * 3 + [rho, other, other, rho] * 3
        probe = TriplePluginOperator('capacity', 147960012, output_shape=(4,))
        s1 = TripleSpinRaisingPairSinglet('v0', 1, 0)
        s2 = TripleSpinRaisingPairSinglet('v2', 2, 1)
        for specs, expected in (([s1], [0,0,0,0]), ([s1,s2], [0,(2*n)**2,0,0])):
            three, mid, _ = measure_triple_cpp(n, 1., .04, greens, ope_operators=specs+[probe])
            np.testing.assert_array_equal(three['capacity'], expected)
            np.testing.assert_array_equal(mid['capacity'], expected)

    @unittest.skipUnless(os.environ.get('DQCP_AUDIT_NEW') == '1',
                         'test plugin is linked into the allocation-audited library')
    def test_registered_vector_plugin(self):
        n = 2
        op = TriplePluginOperator('density_norm', 147960011, output_shape=(2,))
        rho = np.diag([1., 0.] * n)
        other = np.eye(2*n) - rho
        greens = [rho, other] * 3 + [rho, other, other, rho] * 3
        three, mid, outer = measure_triple_cpp(n, 1., .04, greens, ope_operators=[op])
        np.testing.assert_array_equal(mid[op.name], [2., 2.])
        np.testing.assert_array_equal(outer[op.name], [2., 2.])
        np.testing.assert_array_equal(three[op.name], [4., 4.])
        replay = Engine(n, 1., .04).sample(8, 3, 1, 2, seed=9,
                                           ope_operators=[op], ope_triples=[(2, 4, 6)])
        raw = replay['raw_triples']
        np.testing.assert_array_equal(raw[..., 0, :], raw[..., 1, :] * raw[..., 2, :])
        report = summarize_ope_correlators(replay['ope_data'])['channels'][op.name]
        self.assertEqual(np.shape(report['raw']['value']), (1, 2))
