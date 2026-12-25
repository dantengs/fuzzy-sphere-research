"""Check band assembly and trace contractions against explicit complex generators."""

import unittest

import numpy as np

from .afqmc import _operators
from .banded import BandedChannels


class BandedTests(unittest.TestCase):
    def test_assembly_and_trace_pairing(self):
        rng = np.random.default_rng(262)
        for n in (1, 2, 4, 7):
            for g in (0, 0.93, 4):
                with self.subTest(n=n, g=g):
                    dt = 0.081
                    bands = BandedChannels(n, g, dt)
                    generators = _operators(n, g, dt)[2]
                    count = len(generators)
                    self.assertEqual(count, bands.n_fields)
                    fields = rng.normal(size=(4, 2*count))[:, ::2]
                    shape = (4, 4*n, 2*n)
                    kernels = (rng.normal(size=shape) + 1j*rng.normal(size=shape))[:, ::2, :]
                    self.assertFalse(fields.flags.c_contiguous)
                    self.assertFalse(kernels.flags.c_contiguous)
                    dense = np.einsum("bc,cij->bij", fields, generators)
                    trace = np.einsum("bij,cji->bc", kernels, generators)
                    np.testing.assert_allclose(bands.assemble(fields), dense, atol=3e-13)
                    np.testing.assert_allclose(bands.traces(kernels), trace, atol=3e-13)
                    np.testing.assert_allclose((fields * bands.traces(kernels)).sum(axis=1),
                                               np.einsum("bij,bji->b", kernels, dense), atol=3e-13)


if __name__ == "__main__":
    unittest.main()
