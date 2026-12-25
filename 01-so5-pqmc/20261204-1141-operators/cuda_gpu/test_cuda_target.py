"""CUDA primitive parity; run after building the native backend.

No GPU operation is emulated. Missing native CUDA support is a test failure.
"""
import os
import sys
import unittest

sys.dont_write_bytecode = True
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from scipy.linalg import expm
try:
    from .wrapper import CudaEngine
except ImportError:
    from wrapper import CudaEngine
from so5_sphere_qmc.banded import BandedChannels
from so5_sphere_qmc.mala import eval_bridged_log_weights_and_drift


def assert_absolute(actual, expected, err_msg=""):
    actual, expected = np.asarray(actual), np.asarray(expected)
    np.testing.assert_equal(actual.shape, expected.shape, err_msg=err_msg)
    error = np.abs(actual-expected)
    np.testing.assert_array_less(error, np.full_like(error, 1e-12), err_msg=err_msg)

class TargetPrimitives(unittest.TestCase):
    def test_band_duality_and_expm(self):
        rng = np.random.default_rng(313)
        for n, coupling in ((1, 0.), (5, 1.), (16, 4.), (17, 1.)):
            engine = CudaEngine(n, coupling, .04)
            channels = BandedChannels(n, coupling, .04)
            fields = rng.normal(size=(3, channels.n_fields))
            kernels = rng.normal(size=(3, 2*n, 2*n)) + 1j*rng.normal(size=(3, 2*n, 2*n))
            assembled, traces = engine.band(fields, kernels)
            assert_absolute(assembled, channels.assemble(fields))
            assert_absolute(traces, channels.traces(kernels))
            pairing = np.einsum("bij,bji->b", kernels, assembled)
            assert_absolute(pairing, np.einsum("bf,bf->b", fields, traces))
            # Independent batch scales exercise per-chain squaring counts.
            arguments = kernels / (2*n)
            arguments[0] *= 0
            arguments[1] *= 2
            arguments[2] = 4j*(arguments[2] + arguments[2].conj().T)
            actual = engine.expm(arguments)
            expected = np.stack([expm(a) for a in arguments])
            assert_absolute(actual, expected)

    def test_target_batched_and_shared_right(self):
        rng = np.random.default_rng(178)
        for n in (1, 5, 17):
            engine = CudaEngine(n, 1., .04)
            channels = BandedChannels(n, 1., .04)
            batch, terms = 3, 3
            fields = .25*rng.normal(size=(batch, channels.n_fields))
            layer = np.stack([expm(x) for x in channels.assemble(fields)])
            trial = np.eye(2*n, dtype=complex)[:, ::2]
            right = np.broadcast_to(trial, (terms, batch, 2*n, n)).copy()
            left = right.copy()
            for t in range(1, terms):
                for b in range(batch):
                    skew = .01*(rng.normal(size=(2*n, 2*n)) + 1j*rng.normal(size=(2*n, 2*n)))
                    left[t, b] = expm(skew-skew.conj().T) @ trial
            params = np.zeros((terms, batch, 3))
            params[1:, :, 0] = np.array([[-1.], [-2.]])
            for mala in (False, True):
                logs, drift = engine.target(fields, layer, left, right, params, mala=mala)
                bridges = [(left[t], right[t], params[t, :, 0], params[t, :, 1], params[t, :, 2])
                           for t in range(1, terms)]
                expected = eval_bridged_log_weights_and_drift(
                    fields, channels, left[0], right[0], layer, bridge_terms=bridges,
                    want_drift=mala, left_radius=0., right_radius=0.)
                assert_absolute(logs, np.stack(expected[:2], axis=-1))
                if mala:
                    assert_absolute(drift, expected[2])

    def test_weyl_and_positive_probability_inversion(self):
        engine = CudaEngine(1, 1., .1)
        channels = BandedChannels(1, 1., .1)
        trial = np.array([[1.], [0.]], complex)
        layer = np.eye(2, dtype=complex)
        fields = np.zeros(channels.n_fields)
        cases = ((0., 1e-10, -100.), (1e-300, 1e-10, -100.),
                 (1e-12, 1e-10, -100.), (1e-12, 0., -100.),
                 (0., 0., np.log(1e9)), (1e-8, 0., 50.))
        for value, radius, pref in cases:
            left = np.stack([trial, np.array([[value], [np.sqrt(1-value*value)]], complex)])
            right = np.stack([trial, trial])
            params = np.array([[0., 0., 0.], [pref, radius, 0.]])
            for mala in (False, True):
                with self.subTest(value=value, radius=radius, pref=pref, mala=mala):
                    try:
                        expected = eval_bridged_log_weights_and_drift(
                            fields[None], channels, trial[None], trial[None], layer[None],
                            bridge_terms=[(left[1:], right[1:], pref, radius, 0.)],
                            left_radius=0., right_radius=0., want_drift=mala)
                    except FloatingPointError:
                        with self.assertRaises(FloatingPointError):
                            engine.target(fields, layer, left, right, params, mala=mala)
                    else:
                        logs, drift = engine.target(fields, layer, left, right, params, mala=mala)
                        assert_absolute(np.ravel(logs), np.ravel(expected[:2]))
                        if mala:
                            assert_absolute(np.ravel(drift), expected[2][0])

    def test_target_requires_nontrivial_lu_pivots(self):
        n = 5
        engine = CudaEngine(n, 1., .04)
        channels = BandedChannels(n, 1., .04)
        trial = np.eye(2*n, dtype=complex)[:, ::2]
        # The occupied overlap is a permutation with four initial zero pivots.
        left = trial[:, [1, 2, 3, 4, 0]]
        fields = np.zeros(channels.n_fields)
        layer = np.eye(2*n, dtype=complex)
        expected = eval_bridged_log_weights_and_drift(
            fields[None], channels, left[None], trial[None], layer[None],
            left_radius=0., right_radius=0., want_drift=True)
        logs, drift = engine.target(fields, layer, left[None], trial[None],
                                    np.zeros((1, 3)), mala=True)
        assert_absolute(np.ravel(logs), np.ravel(expected[:2]))
        assert_absolute(np.ravel(drift), expected[2][0])

    def test_bare_unresolved_and_nonfinite_rejected(self):
        engine = CudaEngine(1, 1., .1)
        fields = np.zeros(BandedChannels(1, 1., .1).n_fields)
        right = np.array([[[1.], [0.]]], complex)
        for value, radius in ((0., 0.), (1e-10, 2e-10)):
            left = np.array([[[value], [np.sqrt(1-value*value)]]], complex)
            with self.assertRaises(FloatingPointError):
                engine.target(fields, np.eye(2, dtype=complex), left, right,
                              np.array([[0., radius, 0.]]), mala=False)
        for value in (np.nan, np.inf):
            matrix = np.eye(2, dtype=complex)
            matrix[0, 0] = value
            with self.assertRaises((FloatingPointError, ValueError)):
                engine.expm(matrix)


if __name__ == "__main__":
    unittest.main()
