"""Certified radii must survive sampler, bridge, and correlator call paths."""

import unittest
from unittest.mock import patch

import numpy as np

from . import afqmc, correlators, mala
from .banded import BandedChannels
from .resources import PhaseTimer
from .stabilization import check_overlap, overlap_error


class CertifiedCutTests(unittest.TestCase):
    def test_actual_asymmetric_radii_control_cut_resolution(self):
        overlap = np.array([[[1.e-10]], [[1.e-6]]], dtype=complex)
        check_overlap(overlap, 1.0, np.zeros(2), np.zeros(2))
        with self.assertRaisesRegex(FloatingPointError, "unresolved occupied"):
            check_overlap(overlap, 1.0, np.array([2.e-10, 0.0]), np.zeros(2))
        with self.assertRaisesRegex(FloatingPointError, "unresolved occupied"):
            check_overlap(overlap, 1.0, np.zeros(2), np.array([2.e-10, 0.0]))
        delta = overlap_error(1, 1.0, 2.e-10, 3.e-10)
        with self.assertRaises(FloatingPointError):
            check_overlap(np.array([[delta]]), 1.0, 2.e-10, 3.e-10)

    def test_legacy_cache_is_rebuilt_and_certified_cache_is_reused(self):
        layers = np.broadcast_to(np.eye(4), (4, 2, 4, 4)).astype(complex).copy()
        baseline = correlators.PropagatorCache(layers)
        # A plain list has no provenance for its transport error, so its
        # supplied contents must not bypass certification of the real layers.
        plain_left = [np.zeros_like(q) for q in baseline.l_up]
        plain_right = ([np.zeros_like(q) for q in baseline.q_up], baseline.t_up)
        with patch.object(correlators, "_right_qr_spin", wraps=correlators._right_qr_spin) as build:
            rebuilt = correlators.PropagatorCache(layers, left_up=plain_left,
                                                  right_qr_up=plain_right)
        self.assertEqual(build.call_count, 2)
        np.testing.assert_allclose(rebuilt.equal_time(2)[0], baseline.equal_time(2)[0])
        reused = correlators.PropagatorCache(layers, left_up=baseline.l_up,
                                             right_qr_up=(baseline.q_up, baseline.t_up))
        self.assertIs(reused.l_up, baseline.l_up)
        self.assertIs(reused.q_up, baseline.q_up)
        self.assertEqual(len(rebuilt.l_up.radii), 5)

    def test_cached_unrequested_cut_checks_its_supplied_radius(self):
        layers = np.broadcast_to(np.eye(2), (4, 1, 2, 2)).astype(complex).copy()
        baseline = correlators.PropagatorCache(layers)
        frames = [q.copy() for q in baseline.l_up]
        frames[1] = np.array([[[1.e-6], [np.sqrt(1 - 1.e-12)]]], dtype=complex)
        radii = [np.zeros(1) for _ in frames]
        left = correlators._FrameStack(frames, radii)
        # This cut is resolvable with exact incoming frames.
        correlators.PropagatorCache(layers, left_up=left,
                                    right_qr_up=(baseline.q_up, baseline.t_up))
        left.radii[1] = np.array([2.e-6])
        # Fail during cache construction even if a future pair skips cut 1.
        with self.assertRaisesRegex(FloatingPointError, "unresolved occupied"):
            correlators.PropagatorCache(layers, left_up=left,
                                        right_qr_up=(baseline.q_up, baseline.t_up))

    def test_active_chain_subset_preserves_cached_radius_values(self):
        layers = np.broadcast_to(np.eye(4), (4, 3, 4, 4)).astype(complex).copy()
        cache = correlators.PropagatorCache(layers)
        for stack in (cache.l_up, cache.q_up):
            stack.radii = [np.array([1.e-12, 2.e-12, 3.e-12]) for _ in stack]
        accumulator = correlators.CorrelatorAccumulator(2, 1.0, 4, 0.05, [0, 2])
        original = correlators.PropagatorCache
        seen = []

        def inspected(sub_layers, **kwargs):
            self.assertEqual(sub_layers.shape[1], 1)
            for stack in (kwargs["left_up"], kwargs["right_qr_up"][0]):
                self.assertEqual(len(stack.radii), 5)
                for radius in stack.radii:
                    np.testing.assert_array_equal(radius, [2.e-12])
            seen.append(True)
            return original(sub_layers, **kwargs)

        with patch.object(correlators, "PropagatorCache", side_effect=inspected):
            accumulator.accumulate(layers, left_up=cache.l_up,
                                   right_qr_up=(cache.q_up, cache.t_up),
                                   weights=np.array([0.0, 1.0, 0.0]))
        self.assertEqual(seen, [True])

    def test_pcn_and_mala_supply_each_bare_and_bridge_radius(self):
        original = mala.eval_bridged_log_weights_and_drift
        for method in ("pcn", "mala"):
            for timed in (False, True):
                with self.subTest(method=method, timed=timed):
                    seen = []

                    def inspected(*args, **kwargs):
                        self.assertIsNotNone(kwargs.get("left_radius"))
                        self.assertIsNotNone(kwargs.get("right_radius"))
                        terms = kwargs.get("bridge_terms")
                        self.assertEqual(len(terms), 2)
                        for term in terms:
                            self.assertEqual(len(term), 5)
                            self.assertEqual(np.shape(term[3]), (2,))
                            self.assertEqual(np.shape(term[4]), (2,))
                        seen.append((np.array(kwargs["left_radius"]),
                                     np.array(kwargs["right_radius"])))
                        return original(*args, **kwargs)

                    with patch.object(afqmc, "eval_bridged_log_weights_and_drift", side_effect=inspected), \
                            patch.object(mala, "eval_bridged_log_weights_and_drift", side_effect=inspected):
                        raw = afqmc.run_chains_raw(
                            2, 1.0, 0.08, 4, 0, 1, 2, 681, 0.05,
                            method=method, bridge_weight=0.2,
                            timer=PhaseTimer() if timed else None,
                        )
                    self.assertEqual(len(seen), 8)
                    self.assertTrue(any(np.any(lr > 0) for lr, rr in seen))
                    self.assertTrue(any(np.any(rr > 0) for lr, rr in seen))
                    self.assertTrue(np.all(np.isfinite(raw["samples"])))

    def test_active_unresolved_bridge_cannot_enter_force_inverse(self):
        channels = BandedChannels(1, 1.0, 0.1)
        fields = np.zeros((1, channels.n_fields))
        layers = np.eye(2, dtype=complex)[None]
        trial = np.array([[[1.0], [0.0]]], dtype=complex)

        def evaluate(value, radius, want_drift=True):
            bridge = np.array([[[value], [np.sqrt(1 - value ** 2)]]], dtype=complex)
            return mala.eval_bridged_log_weights_and_drift(
                fields, channels, trial, trial, layers,
                left_radius=0.0, right_radius=0.0, want_drift=want_drift,
                bridge_terms=[(bridge, trial, -100.0, radius, 0.0)],
            )

        # A small, resolved cut remains usable; near-node does not mean singular.
        self.assertTrue(np.all(np.isfinite(evaluate(1.e-12, 0.0)[2])))
        # Its weight is negligible, but an active force inverse is unresolved.
        self.assertTrue(np.all(np.isfinite(evaluate(1.e-12, 1.e-10, False)[1])))
        with self.assertRaisesRegex(FloatingPointError, "unresolved occupied"):
            evaluate(1.e-12, 1.e-10)
        # Exact-zero and underflowed weights never enter the inverse.
        for value in (0.0, 1.e-300):
            ell0, total, drift = evaluate(value, 1.e-10)
            np.testing.assert_array_equal(total, ell0)
            self.assertTrue(np.all(np.isfinite(drift)))

    def test_standalone_bridge_inputs_match_explicit_zero_radii(self):
        channels = BandedChannels(1, 1.0, 0.1)
        fields = np.zeros((1, channels.n_fields))
        layers = np.eye(2, dtype=complex)[None]
        trial = np.array([[[1.0], [0.0]]], dtype=complex)
        bridge = np.array([[[0.0], [1.0]]], dtype=complex)
        args = (fields, channels, trial, trial, layers)
        # A genuinely certified exact node is safe and contributes no force.
        certified = mala.eval_bridged_log_weights_and_drift(
            *args, bridge_terms=[(bridge, trial, 0.0, 0.0, 0.0)],
            left_radius=0.0, right_radius=0.0,
        )
        self.assertTrue(np.all(np.isfinite(certified[2])))
        # Three-entry standalone calls specify concrete matrices; production
        # transport callers are separately required to provide five entries.
        standalone = mala.eval_bridged_log_weights_and_drift(
            *args, bridge_terms=[(bridge, trial, 0.0)],
            left_radius=0.0, right_radius=0.0,
        )
        for value, reference in zip(standalone, certified):
            np.testing.assert_array_equal(value, reference)


if __name__ == "__main__":
    unittest.main()
