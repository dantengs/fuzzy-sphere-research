"""Compare the direct physical contact estimator to the HS-channel estimator."""

import unittest

import numpy as np

from .afqmc import _observables, _operators, _transition_density, _trial, layer_exponentials
from .contact_measure import ContactMeasurement


class ContactMeasurementTests(unittest.TestCase):
    def test_random_oblique_projectors(self):
        rng = np.random.default_rng(260537)
        chains = 5
        for n in (2, 3, 5):
            for g in (0., 1., 4.):
                with self.subTest(n=n, g=g):
                    vertices, couplings, generators = _operators(n, g, 0.065)
                    trial = _trial(n, chains)
                    layers = [layer_exponentials(
                        rng.normal(size=(chains, len(generators))), generators)
                        for _ in range(4)]
                    right = layers[1] @ layers[0] @ trial
                    left = (layers[3] @ layers[2]).conj().swapaxes(1, 2) @ trial
                    rho = _transition_density(left, right)
                    measure = ContactMeasurement(n, g)
                    actual = measure(rho)
                    expected = _observables(rho, vertices, couplings)
                    np.testing.assert_allclose(actual, expected, rtol=2e-12, atol=2e-12)
                    np.testing.assert_allclose(measure(rho[:1]), expected[:1], atol=2e-12)
                    self.assertEqual(len(measure.weights), (2*n**3+n)//3)


if __name__ == "__main__":
    unittest.main()
