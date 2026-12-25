"""Midpoint bridge weights and exactly shared local-sweep prefixes."""
import os
import unittest
from unittest.mock import patch

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

from dqcp_v2.model import trial_frames
from dqcp_v2.propagator import Strang2Sym
from dqcp_v2.sampler import SlicePCNSampler, bridge_log_weights
from dqcp_v2.stabilization import UnresolvedNumerics


class BridgeQRTest(unittest.TestCase):
    def test_midpoint_qr_count_and_fixed_fields(self):
        rng = np.random.default_rng(2157)
        p = Strang2Sym(3, 1., .04)
        trial = np.stack([trial_frames(3)[0]] * 2)
        for slices in (2, 7, 8):
            layers = np.stack([p.layer(rng.normal(size=(2, p.n_fields))) for _ in range(slices)])
            for geometry in ('orbital_rotating', 'uniform_xy'):
                results = {}
                for mode, expected in [('reference', 3 * slices), ('shared', slices)]:
                    with patch.object(np.linalg, 'qr', wraps=np.linalg.qr) as qr:
                        results[mode] = bridge_log_weights(layers, trial, geometry=geometry, bridge_qr=mode)
                    self.assertEqual(qr.call_count, expected)
                for key in ('log_components', 'log_target', 'reweight'):
                    assert_allclose(results['shared'][key], results['reference'][key], rtol=2e-13, atol=2e-13)

    def test_replay_acceptance_and_backward_frames(self):
        p = Strang2Sym(3, 1., .04)
        for slices in (2, 7, 8):
            for strength in (0., .25):
                settings = dict(step=.4, collective_step=.35, bridge_weight=strength, warmup=2)
                ref = SlicePCNSampler(p, slices, 754, 'bridge', (4, 7), bridge_qr='reference', **settings)
                opt = SlicePCNSampler(p, slices, 754, 'bridge', (4, 7), bridge_qr='shared', **settings)
                for (q, v), (rq, rv) in zip(opt._backward_histories(), ref._backward_histories()):
                    assert_array_equal(q, rq)
                    assert_array_equal(v, rv)
                for _ in range(6):
                    assert_array_equal(opt.sweep(), ref.sweep())
                    assert_array_equal(opt.steps, ref.steps)
                    assert_array_equal(opt.collective_steps, ref.collective_steps)
                    assert_array_equal(opt.fields, ref.fields)
                    assert_array_equal(opt.layers, ref.layers)
                    assert_allclose(opt.log_target, ref.log_target, rtol=2e-13, atol=2e-13)
                    assert_allclose(opt.reweight, ref.reweight, rtol=2e-13, atol=2e-13)

    def test_shared_qr_preserves_failure_of_singular_central_overlap(self):
        # The unbridged path maps the occupied trial frame into the empty one.
        trial = trial_frames(2)[0][None]
        layers = np.tile(np.eye(4, dtype=complex), (4, 1, 1, 1))
        layers[1, 0] = np.eye(4)[[1, 0, 3, 2]]
        for mode in ('shared', 'reference'):
            with self.assertRaises(UnresolvedNumerics):
                bridge_log_weights(layers, trial, bridge_qr=mode)

    def test_midpoint_overlap_failure_recovers_only_affected_chain(self):
        # Both halves are J-pseudounitary. Counterpropagating normalized
        # frames have overlap sech(32) at the midpoint of the first chain.
        # The one-sided terminal overlap is still resolved.
        sigma_x = np.array([[0., 1.], [1., 0.]])
        boosts = [np.kron(np.eye(2), np.cosh(1.)*np.eye(2) + sign*np.sinh(1.)*sigma_x)
                  for sign in (-1., 1.)]
        hard = np.repeat(boosts, 16, axis=0)
        easy = np.repeat(np.eye(4)[None], len(hard), axis=0)
        layers = np.stack([hard, easy], axis=1)
        trial = np.stack([trial_frames(2)[0]] * 2)
        shared = bridge_log_weights(layers, trial, bridge_qr='shared')
        assert_array_equal(shared['reference_fallback'], [True, False])
        reference = bridge_log_weights(layers[:,:1], trial[:1], bridge_qr='reference')
        midpoint = bridge_log_weights(layers[:,1:], trial[1:], bridge_qr='shared')
        for key in ('log_components', 'log_target', 'reweight'):
            expected = np.concatenate((reference[key], midpoint[key]), axis=-1)
            assert_array_equal(shared[key], expected)

    def test_mode_is_read_at_construction_and_can_be_overridden(self):
        p = Strang2Sym(2, 1., .04)
        with patch.dict(os.environ, DQCP_V2_BRIDGE_QR='reference'):
            self.assertEqual(SlicePCNSampler(p, 3, 0, 'qr', (0,)).bridge_qr, 'reference')
            self.assertEqual(SlicePCNSampler(p, 3, 0, 'qr', (0,), bridge_qr='shared').bridge_qr, 'shared')
        with self.assertRaises(ValueError):
            SlicePCNSampler(p, 3, 0, 'qr', (0,), bridge_qr='typo')
