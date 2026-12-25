"""Exercise both public proposal paths and compare matched trajectories."""

import unittest

import numpy as np

from .afqmc import run


class SamplerTests(unittest.TestCase):
    def test_banded_path_matches_dense_trajectory(self):
        for method in ("pcn", "mala"):
            with self.subTest(method=method):
                params = dict(n=3, g=1.1, theta=0.4, slices=4, warmup=2, sweeps=6,
                              chains=4, seed=937, step=0.75, method=method)
                dense = run(**params, backend="dense")
                banded = run(**params, backend="banded")
                np.testing.assert_array_equal(dense["acceptance_by_chain"], banded["acceptance_by_chain"])
                for key in ("energy_chain_means", "m2_chain_means"):
                    np.testing.assert_allclose(dense[key], banded[key], atol=3e-12, rtol=0)
