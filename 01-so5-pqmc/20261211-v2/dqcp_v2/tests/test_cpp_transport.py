"""Native QR gates and per-slice decisions against short, direct Slater products."""
import unittest

import numpy as np
from numpy.testing import assert_allclose, assert_array_equal

from dqcp_v2 import stabilization as st
from dqcp_v2.native.runtime import resolve_measurement
from dqcp_v2.native.transport import history, local_pass
from dqcp_v2.propagator import Strang2Sym
from dqcp_v2.sampler import SlicePCNSampler


def direct_weights(sampler, path):
    """Independent short-path check, including both rotated determinant moduli."""
    terms = []
    for rotation in (None, *sampler.bridges):
        frame = sampler.trial
        for t, layer in enumerate(path):
            frame = layer @ frame
            if t == len(path)//2 - 1 and rotation is not None:
                frame = rotation @ frame
        terms.append(abs(np.linalg.det(st.adjoint(sampler.trial) @ frame))**2)
    target = terms[0] + .5 * sampler.bridge_weight * sum(terms[1:])
    return np.log(target), terms[0] / target


@unittest.skipUnless(resolve_measurement("auto") == "cpp", "requires native compute library")
class TestCppTransport(unittest.TestCase):
    def test_history_with_initial_volume_and_noncontiguous_layers(self):
        rng = np.random.default_rng(7311)
        for d, n in ((2, 1), (7, 3), (26, 13)):
            with self.subTest(d=d, n=n):
                x = rng.normal(size=(2, 5, 2, d, d))
                layers = st.adjoint((np.eye(d) + .03*(x[0] + 1j*x[1]))[::-1])
                q = np.broadcast_to(np.eye(d, n), (2, d, n))
                v = np.array([3., -5.])
                upper = []
                frames, volumes, cond, residual = history(layers, q, 1e10, 1e-11, upper,
                                                          initial_log_volume=v)
                assert_array_equal(frames[0], q)
                assert_array_equal(volumes[0], v)
                self.assertEqual(len(upper), len(layers))
                self.assertLessEqual(residual, 1e-11)
                worst = 1.
                for t, layer in enumerate(layers):
                    q, r = np.linalg.qr(layer @ q, mode="reduced")
                    v = v + np.linalg.slogdet(r)[1]
                    worst = max(worst, np.max(np.linalg.cond(r)))
                    assert_allclose(upper[t], r, atol=2e-12, rtol=2e-12)
                    assert_allclose(frames[t+1], q, atol=2e-12, rtol=2e-12)
                    assert_allclose(volumes[t+1], v, atol=2e-12, rtol=2e-12)
                assert_allclose(cond, worst, atol=2e-12, rtol=2e-12)

    def test_history_rejects_malformed_or_unresolved_inputs(self):
        q = np.eye(4, 2)[None]
        b = np.tile(np.eye(4), (2, 1, 1, 1))
        with self.assertRaises(ValueError):
            history(b[:, :, :-1], q, 1e10, 1e-11)
        with self.assertRaises(ValueError):
            history(b, q, 1e10, 1e-11, initial_log_volume=0.)
        with self.assertRaises(st.UnresolvedNumerics):
            history(b, 2*q, 1e10, 1e-11)
        for entry in (np.nan, 0., 1e-12):
            upper = []
            b[-1, 0, 1, 1] = entry
            with self.assertRaises(st.UnresolvedNumerics):
                history(b, q, 1e10, 1e-11, upper)
            self.assertEqual(upper, [])

    def test_local_pass_matches_direct_weights_without_mutation(self):
        p = Strang2Sym(3, 1., .04)
        for slices, mode, strength in ((2, "shared", .25), (5, "reference", .25),
                                       (6, "shared", .25), (5, "shared", 0.)):
            with self.subTest(slices=slices, mode=mode, strength=strength):
                sampler = SlicePCNSampler(p, slices, 641, "transport", (3, 8),
                                          bridge_weight=strength, bridge_qr=mode)
                rng = np.random.default_rng(722)
                proposed = np.stack([p.layer(rng.normal(size=(2, p.n_fields)))
                                     for _ in range(slices)])
                logu = np.log(rng.random((2, slices))).T
                original = sampler.layers.copy()
                accepted, targets, weights, near = local_pass(
                    sampler, proposed, sampler._backward_histories(), logu)
                self.assertFalse(near.any())
                assert_array_equal(sampler.layers, original)
                path = original.copy()
                for t, layer in enumerate(proposed):
                    before, _ = direct_weights(sampler, path)
                    path[t] = layer
                    after, _ = direct_weights(sampler, path)
                    take = logu[t] < after - before
                    assert_array_equal(accepted[t], take)
                    path[t, ~take] = original[t, ~take]
                    target, weight = direct_weights(sampler, path)
                    assert_allclose(targets[t], target, atol=2e-12, rtol=2e-12)
                    assert_allclose(weights[t], weight, atol=2e-12, rtol=2e-12)

    def test_local_ties_and_singular_overlap(self):
        sampler = SlicePCNSampler(Strang2Sym(2, 1., .04), 3, 9, "ties", (0,), bridge_weight=0.)
        sampler.layers[:] = np.eye(4)
        back = sampler._backward_histories()
        logu = np.array([[-np.inf], [0.], [-np.finfo(float).eps]])
        accepted, _, weights, near = local_pass(sampler, sampler.layers, back, logu)
        assert_array_equal(accepted[:, 0], [True, False, True])
        assert_array_equal(near[:, 0], [False, True, True])
        assert_array_equal(weights, np.ones_like(logu))
        with self.assertRaises(ValueError):
            local_pass(sampler, sampler.layers, back, logu.T)
        with self.assertRaises(ValueError):
            local_pass(sampler, sampler.layers, [(back[0][0][:-1], back[0][1])], logu)
        proposed = sampler.layers.copy()
        proposed[0, 0] = np.eye(4)[[1, 0, 3, 2]]
        with self.assertRaises(st.UnresolvedNumerics):
            local_pass(sampler, proposed, back, logu)
