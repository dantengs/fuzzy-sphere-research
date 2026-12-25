"""Independent Wick checks using the last replay state's actual fields.

Run from the repository root: python -m unittest cuda_gpu.test_measurement_parity.
No native CPU sampler is needed. These tests require the built CUDA library.
"""
import unittest
import numpy as np
from scipy.linalg import expm
from .corr_output import unpack, unpack_higher, export


class ExportLayout(unittest.TestCase):
    def test_layout_and_extended_weights(self):
        pairs = [(1, 1), (1, 2)]
        mapping = {0: [(1, 1)], 1: [(1, 2)]}
        mant = np.array([.5, .75])
        exponents = np.array([1500, -1500], dtype=np.int64)
        means = np.arange(240., dtype=float).reshape(2, 2, 60)
        points = np.arange(80., dtype=float).reshape(2, 2, 20)
        result = export(5, .1, 4, pairs, mapping, 1, 0, 3,
                        means*mant[:, None, None], points*mant[:, None, None], mant, exponents)
        np.testing.assert_array_equal(result["means_2pt"]["singlet_S"],
                                      means[..., 10:19].reshape(2, 2, 3, 3))
        np.testing.assert_array_equal(result["means_1pt_t1"]["singlet_S"], means[..., 50:53])
        np.testing.assert_array_equal(result["means_1pt_by_time"]["phi_para"], points[..., 5])
        self.assertEqual(result["unique_times"], [1, 2])
        self.assertTrue(np.isinf(result["chain_weights"][0]))
        self.assertEqual(result["chain_weights"][1], 0.)
        np.testing.assert_array_equal(result["chain_weights_xf"][1], exponents)


class MeasurementParity(unittest.TestCase):
    def test_final_state_all_channels(self):
        from .wrapper import Engine
        from so5_sphere_qmc.correlators import PropagatorCache, CorrelatorEstimator
        from so5_sphere_qmc.contact_measure import ContactMeasurement
        from so5_sphere_qmc.angular import angular_qmc, multipole_qmc
        # N=5 activates all V0/V2/V4, tensor, current, and stress channels.
        # N=1/2 additionally verify absent-channel indexing and zero bands.
        for n in (1, 2, 5):
            for avg in (False, True):
                with self.subTest(n=n, avg=avg):
                    dt, length, chains = .025, 6, 2
                    engine = Engine(n, 1., dt, avg_spatial=avg)
                    rng = np.random.default_rng(981+n)
                    initial = rng.normal(scale=.2, size=(length, chains, engine.ch.n_fields))
                    noise = rng.normal(size=(1,) + initial.shape)
                    uniforms = rng.uniform(size=(1, length, chains))
                    actual = engine.run(initial, noise, uniforms, step=.15,
                                        tau_steps=[0, 1, 2, 3], n_anchors=3,
                                        bridge_weight=.25)
                    layers = np.stack([np.stack([expm(mat) for mat in engine.ch.assemble(field)])
                                       for field in actual["final_fields"]])
                    cache = PropagatorCache(layers)
                    estimator = CorrelatorEstimator(n, 1., avg_spatial=avg)
                    # displaced_pair is the public reference source for the
                    # equal-time rho; evaluate midpoint from an identity-time pair.
                    mid = cache.displaced_pair(length//2, length//2)
                    # The reference tuple starts with rho_up_t1, rho_down_t1.
                    rho = mid[0]
                    np.testing.assert_allclose(actual["samples"][0], ContactMeasurement(n, 1.)(rho),
                                               atol=1e-12, rtol=0)
                    np.testing.assert_allclose(actual["multipole_samples"][0], multipole_qmc(rho, avg_spatial=avg),
                                               atol=1e-12, rtol=0)
                    if actual.get("angular_samples") is not None:
                        np.testing.assert_allclose(actual["angular_samples"][0], angular_qmc(rho), atol=1e-12, rtol=0)
                    for idx, (start, end) in enumerate(actual["pairs"]):
                        expected = estimator.evaluate_pair(cache.displaced_pair(start, end))
                        for part, target in enumerate(expected):
                            measured = unpack(actual["raw_pairs"][0, :, idx, part], n, part != 0)
                            self.assertEqual(measured.keys(), target.keys())
                            for name in target:
                                np.testing.assert_allclose(measured[name], target[name], atol=1e-12, rtol=0,
                                                           err_msg=f"{name}/{start}/{end}/{part}")

    def test_higher_order_all_channels(self):
        from .wrapper import Engine
        from so5_sphere_qmc.correlators import PropagatorCache, CorrelatorEstimator
        for n in (1, 2, 3, 4, 5, 8):
            for avg in (False, True):
                with self.subTest(n=n, avg=avg):
                    dt, length, chains = .025, 6, 2
                    engine = Engine(n, 1., dt, avg_spatial=avg)
                    rng = np.random.default_rng(1981 + n)
                    initial = rng.normal(scale=.2, size=(length, chains, engine.ch.n_fields))
                    noise = rng.normal(size=(1,) + initial.shape)
                    uniforms = rng.uniform(size=(1, length, chains))
                    actual = engine.run(initial, noise, uniforms, step=.15,
                                        tau_steps=[0, 1, 2, 3], n_anchors=3,
                                        bridge_weight=.25, higher_order=True)
                    layers = np.stack([np.stack([expm(mat) for mat in engine.ch.assemble(field)])
                                       for field in actual["final_fields"]])
                    cache = PropagatorCache(layers)
                    estimator = CorrelatorEstimator(n, 1., avg_spatial=avg, higher_order=True)
                    for idx, (start, end) in enumerate(actual["pairs"]):
                        expected = estimator.evaluate_pair(cache.displaced_pair(start, end))
                        measured_2pt = unpack(actual["raw_pairs"][0, :, idx, 0], n, False)
                        measured_2pt.update(unpack_higher(actual["higher_raw_pairs"][0, :, idx], n))
                        self.assertEqual(measured_2pt.keys(), expected[0].keys())
                        for name, target_vals in expected[0].items():
                            np.testing.assert_allclose(
                                measured_2pt[name], target_vals, atol=1e-11, rtol=1e-12,
                                err_msg=f"higher/{name}/N={n}/avg={avg}/{start}/{end}")


if __name__ == "__main__":
    unittest.main()
