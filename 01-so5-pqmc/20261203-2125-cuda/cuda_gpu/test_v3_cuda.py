"""Regression tests for the native v3 certificate and execution paths."""
import os
import unittest
from unittest.mock import patch

import numpy as np
from scipy.linalg import expm

from . import CudaEngine


class V3Kernels(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.engine = CudaEngine(5, 1., .04)

    def test_neumann_masks_and_strict_boundaries(self):
        # Signed permutations preserve the singular values exactly and force
        # nontrivial pivoting. A zero column remains exactly singular.
        for n in (1, 5, 16, 17, 32, 48):
            with self.subTest(n=n):
                basis = np.roll(np.eye(n, dtype=complex), 1, axis=0)
                basis *= (1j)**(np.arange(n) % 4)
                a = np.stack([basis.copy() for _ in range(5)])
                a[1, :, -1] *= 0.
                a[2, :, -1] *= 1e-12
                # Keep the positive control inside the large-N residual error budget.
                a[3, :, -1] *= 1e-11
                a[4, :, -1] *= 1e-310
                bound, fallback = self.engine.neumann(a, [0., 0., 1e-8, 1e-15, 0.])
                np.testing.assert_array_equal(fallback, [False, True, True, False, True])
                self.assertGreater(bound[0], 0.)
                self.assertTrue(np.all(bound >= 0.))
                self.assertTrue(np.all(bound <= [1., 0., 1e-12, 1e-11, 1e-310]))
                repeated, equal = self.engine.neumann(basis, bound[0])
                # A diagonal witness at equality may be tightened by the
                # full inverse. Only a strictly larger proof can avoid SVD.
                self.assertEqual(bool(equal[0]), not (repeated[0] > bound[0]))
                _, above = self.engine.neumann(basis, 1.)
                self.assertTrue(above[0])

    def test_mixed_pade_degrees(self):
        rng = np.random.default_rng(1309573)
        for n in (5, 16, 31, 32, 48):
            a = rng.normal(size=(11, n, n)) + 1j*rng.normal(size=(11, n, n))
            a -= a.conj().swapaxes(-1, -2)
            a /= np.linalg.norm(a, ord=1, axis=(1, 2))[:, None, None]
            theta = np.array([.01495585217958292, .253939833006323, .9504178996162932,
                              2.097847961257068, 5.371920351148152])
            a *= np.r_[theta*(1.-1e-12), theta*(1.+1e-12), 22.][:, None, None]
            np.testing.assert_allclose(self.engine.expm(a), np.stack([expm(x) for x in a]),
                                       atol=1e-12, rtol=0.)

    def test_graph_stream_and_cache_replay(self):
        eng = self.engine
        rng = np.random.default_rng(8403)
        shape = (6, 3, eng.ch.n_fields)
        x = .3*rng.normal(size=shape)
        noise = rng.normal(size=(4,) + shape)
        uniforms = rng.uniform(.05, .95, noise.shape[:-1])
        for method in ("pcn", "mala"):
            def run(graphs, cache):
                with patch.dict(os.environ, {"DQCUDA_GRAPHS": graphs, "DQCUDA_PCN_CACHE": cache}):
                    return eng.run(x, noise, uniforms, method=method, warmup=1, tau_steps=[0, 1],
                                   measure_every=2, measure_offset=1, bridge_weight=.25)
            baseline = run("0", "0")
            for graphs, cache in (("1", "0"), ("1", "1")):
                actual = run(graphs, cache)
                np.testing.assert_array_equal(actual["decisions"], baseline["decisions"])
                for key in ("steps", "final_fields", "samples", "weights", "raw_pairs"):
                    np.testing.assert_allclose(actual[key], baseline[key], atol=1e-12, rtol=0.,
                                               err_msg=key)

    def test_exact_cache_on_unchanging_layers(self):
        e = self.engine
        fields = np.zeros((8, 2, e.ch.n_fields))
        noise = np.zeros((2,) + fields.shape)
        uniforms = np.full(noise.shape[:-1], .5)
        with patch.dict(os.environ, {"DQCUDA_PCN_CACHE": "1", "DQCUDA_GRAPHS": "1"}):
            result = e.run(fields, noise, uniforms, method="pcn", bridge_weight=0.)
        self.assertTrue(result["decisions"].all())
        stats = result.get("certificate_counts")
        if stats is not None:
            self.assertGreater(stats["exact_cache_hits"], 0)
            self.assertEqual(stats["fallback_svd"], 0)


if __name__ == "__main__":
    unittest.main()
