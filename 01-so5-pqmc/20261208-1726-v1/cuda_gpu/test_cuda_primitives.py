"""Native CUDA transport/certificate/SVD parity; absence of CUDA is a failure.

Run from the repository root with ``python -B cuda_gpu/test_cuda_primitives.py``.
Reference calculations are test oracles only, never execution fallbacks.
"""
import os
import sys
import unittest

sys.dont_write_bytecode = True
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
from scipy.linalg import expm
if __package__:
    from .wrapper import CudaEngine
else:
    from wrapper import CudaEngine
from so5_sphere_qmc import stabilization as stab


class TransportPrimitives(unittest.TestCase):
    def test_outward_radius_and_strict_rejection(self):
        engine = CudaEngine(1, 1., .1)
        for a0, a2 in ((0., 0.), (1e-8, 1.), (1e-9, 2e7),
                       (1e-8, 25e6), (1e-5, 0.), (-1., 0.),
                       (np.nan, 1.), (1., np.inf)):
            with self.subTest(a0=a0, a2=a2):
                try:
                    expected = stab._certified_radius(a0, a2)
                except FloatingPointError:
                    with self.assertRaises(FloatingPointError):
                        engine.radius(a0, a2)
                else:
                    actual = float(np.asarray(engine.radius(a0, a2)))
                    self.assertEqual(actual, float(expected))
        a0 = np.array([0., 1e-9, 1e-8])
        a2 = np.array([0., 1., 2.])
        np.testing.assert_array_equal(engine.radius(a0, a2), stab._certified_radius(a0, a2))

    def test_weyl_operand_scale_and_both_radii(self):
        engine = CudaEngine(1, 1., .1)
        for value, scale, left, right in ((0., 1., 0., 0.),
                (1e-10, 1., 2e-10, 0.), (1e-10, 1., 0., 2e-10),
                (1e-10, 1., 0., 0.), (1e-10, 1e6, 0., 0.),
                (1., -1., 0., 0.), (1., 1., -1., 0.)):
            overlap = np.array([[value]], complex)
            try:
                stab.check_overlap(overlap, scale, left, right)
            except FloatingPointError:
                with self.assertRaises(FloatingPointError):
                    engine.join(overlap, scale, left, right)
            else:
                engine.join(overlap, scale, left, right)
        threshold = 32*np.finfo(float).eps
        for multiplier in (.5, 2.):
            overlap = np.array([[threshold*multiplier]], complex)
            if multiplier < 1:
                with self.assertRaises(FloatingPointError):
                    engine.join(overlap, 1., 0., 0.)
            else:
                engine.join(overlap, 1., 0., 0.)

    def test_boost_reversal_and_bad_layer_fail_closed(self):
        engine = CudaEngine(1, 1., .1)
        trial = np.array([[1.], [0.]], complex)
        boost = expm(np.array([[0., 1.], [1., 0.]], complex))
        reverse = np.linalg.inv(boost)
        hard = expm(np.array([[0., 4.], [4., 0.]], complex))
        cases = ((np.stack([boost]*46), True),
                 (np.stack([boost]*23+[reverse]*23), False),
                 (np.stack([hard]*4+[np.linalg.inv(hard)]*4), False),
                 (np.stack([1.01*np.eye(2, dtype=complex)]), False))
        for layers, succeeds in cases:
            def reference():
                stab.check_layers(layers)
                frame = stab.FrameTransport(trial.copy())
                values = []
                total = 0.
                for layer in layers:
                    _, _, delta = frame.advance(layer)
                    total += delta
                    values.append([frame.radius, total, frame.p_norm, frame.s_norm,
                                   frame.gain, frame.linear, frame.quadratic, delta])
                return np.array(values), frame.q
            if succeeds:
                expected, q = reference()
                actual, measured = engine.transport(layers, trial)
                np.testing.assert_allclose(actual[:, 1], expected[:, 1], atol=2e-12, rtol=0)
                np.testing.assert_allclose(actual[:, 0], expected[:, 0], atol=2e-15, rtol=.05)
                np.testing.assert_allclose(measured@measured.conj().T, q@q.conj().T,
                                           atol=2e-13, rtol=0)
            else:
                with self.assertRaises(FloatingPointError):
                    reference()
                with self.assertRaises(FloatingPointError):
                    engine.transport(layers, trial)

    def test_deep_generic_transport_shared_and_cublas(self):
        rng = np.random.default_rng(9617)
        for n, length in ((1, 40), (12, 400), (16, 230), (17, 24)):
            engine = CudaEngine(n, 1., .02)
            batch, m = 2, 2*n
            trial = np.stack([np.linalg.qr(rng.normal(size=(m, n)) +
                                1j*rng.normal(size=(m, n)))[0] for _ in range(batch)])
            metric = np.tile([1., -1.], n)
            layers = np.empty((length, batch, m, m), complex)
            for t in range(length):
                for b in range(batch):
                    h = rng.normal(size=(m, m)) + 1j*rng.normal(size=(m, m))
                    h = (h+h.conj().T)*(.012/np.sqrt(m))
                    layers[t, b] = expm(1j*metric[:, None]*h)
            actual, frame = engine.transport(layers, trial)
            self.assertEqual(actual.shape, (length, batch, 8))
            self.assertTrue(np.all(np.isfinite(actual)))
            self.assertTrue(np.all((actual[..., 0]>0)&(actual[..., 0]<1e-5)))
            self.assertTrue(np.all(np.diff(actual[..., 4], axis=0)>=0))
            for b in range(batch):
                state = stab.FrameTransport(trial[b].copy())
                total = 0.
                for t in range(length):
                    _, _, delta = state.advance(layers[t, b])
                    total += delta
                    np.testing.assert_allclose(actual[t, b, 1], total, atol=2e-11, rtol=0)
                np.testing.assert_allclose(frame[b]@frame[b].conj().T,
                    state.q@state.q.conj().T, atol=8e-12, rtol=0)
                np.testing.assert_allclose(actual[-1, b, 0], state.radius, rtol=.15, atol=1e-13)
                # A positive-real-pivot QR gives a unique occupied frame.
                q = trial[b].copy()
                for t in range(length):
                    q, r = np.linalg.qr(layers[t, b]@q)
                    pivot = np.diag(r)
                    q *= (pivot/abs(pivot))[None, :]
                np.testing.assert_allclose(frame[b], q, atol=8e-12, rtol=0)


class SVDPrimitives(unittest.TestCase):
    def test_complex_spectra_across_shared_boundary(self):
        rng = np.random.default_rng(8164)
        for n in (1, 2, 3, 5, 8, 12, 16, 17, 24, 32, 33, 48, 49, 64):
            engine = CudaEngine(n, 1., .02)
            a = rng.normal(size=(4, n, n)) + 1j*rng.normal(size=(4, n, n))
            a[1] = np.eye(n)*(2+3j)
            a[2] = 0
            a[3] = np.diag(np.geomspace(1., 1e-14, n))*np.exp(.37j)
            actual = engine.svdvals(a)
            expected = np.linalg.svd(a, compute_uv=False)
            np.testing.assert_allclose(actual, expected, atol=1e-12, rtol=3e-12)
            self.assertTrue(np.all(actual[:, :-1]>=actual[:, 1:]))
            np.testing.assert_allclose(actual[3], expected[3], atol=0, rtol=3e-12)

    def test_tiny_huge_and_rank_deficient(self):
        rng = np.random.default_rng(32199)
        for n in (1, 7, 49):
            engine = CudaEngine(n, 1., .01)
            a = rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n))
            expected = np.linalg.svd(a, compute_uv=False)
            for magnitude in (1e-250, 1e-150, 1e150, 1e200):
                np.testing.assert_allclose(engine.svdvals(a*magnitude)/magnitude,
                                           expected, atol=5e-12, rtol=3e-12)
            if n > 1:
                a[:, -1] = a[:, 0]
                np.testing.assert_allclose(engine.svdvals(a), np.linalg.svd(a, compute_uv=False),
                                           atol=5e-12, rtol=3e-12)
        engine = CudaEngine(1, 1., .01)
        self.assertEqual(float(engine.svdvals(np.array([[3e-310+4e-310j]]))[0]), 5e-310)

    def test_relative_zero_shift_bidiagonal(self):
        n = 24
        engine = CudaEngine(n, 1., .01)
        diag = np.geomspace(1., 1e-240, n)
        a = np.diag(diag.astype(complex)) + np.diag(.25*diag[1:]*np.exp(.8j), 1)
        actual = engine.svdvals(a)
        self.assertTrue(np.all(actual>0))
        # det(A)=product(diag) is exact algebraically, even where a Gram
        # formulation would square small modes to zero.
        self.assertLess(abs(np.log(actual).sum()-np.log(diag).sum()), 2e-10)
        np.testing.assert_allclose(actual, np.linalg.svd(a, compute_uv=False), atol=0, rtol=2e-11)

    def test_nonfinite_input_rejected(self):
        engine = CudaEngine(3, 1., .01)
        for value in (np.nan, np.inf, -np.inf):
            a = np.eye(3, dtype=complex)
            a[0, 2] = value
            with self.assertRaises(FloatingPointError):
                engine.svdvals(a)


if __name__ == "__main__":
    unittest.main()
