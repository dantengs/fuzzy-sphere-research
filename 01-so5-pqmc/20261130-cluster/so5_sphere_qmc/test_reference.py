"""Deterministic physics checks for the small-sphere ED and projector."""

import unittest

import numpy as np

from .afqmc import DenseChannels, _observables, _operators, _trial, layer_exponentials
from .ed import exact
from .mala import determinant_force
from .model import density_vertices


def n1_quadrature_energy(slices, *, theta=1., order=10):
    """N=1, g=1 finite-step midpoint energy with deterministic Gauss–Hermite integration.

    At fixed charge the centered identity channel cancels exactly. For the
    other three fields, integrate the tensor product of the two spin blocks
    on a single slice *before* powering the transfer matrix. The retained
    two-particle basis is (up0 down1, up1 down0).
    """
    if slices < 2 or slices % 2:
        raise ValueError("slices must be positive and even")
    nodes, weights = np.polynomial.hermite_e.hermegauss(order)
    weights /= np.sqrt(2*np.pi)
    fields = np.stack(np.meshgrid(nodes, nodes, nodes, indexing="ij"), axis=-1).reshape(-1, 3)
    cube_weights = np.einsum("i,j,k->ijk", weights, weights, weights).ravel()
    _, _, generators = _operators(1, 1., theta/slices)
    layer = layer_exponentials(fields, generators[1:])
    transfer = np.einsum("t,tij,tkl->ikjl", cube_weights, layer, layer).reshape(4, 4)
    neutral = transfer[np.ix_([1, 2], [1, 2])]
    state = np.linalg.matrix_power(neutral, slices//2)[:, 0]
    h = np.array([[1., -1.], [-1., 1.]])
    return float((np.vdot(state, h @ state) / np.vdot(state, state)).real)


class ReferenceTests(unittest.TestCase):
    def test_density_modes_reconstruct_maximum_pair_spin(self):
        # Independent CG construction by repeatedly lowering |s,s> x |s,s>.
        for n in (1, 2, 3, 5):
            with self.subTest(n=n):
                lowering = np.diag(np.sqrt([i * (n - i) for i in range(1, n)]), 1)
                pair = np.zeros((n, n))
                pair[-1, -1] = 1
                projector = np.zeros((n, n, n, n))
                for step in range(2*n-1):
                    projector += np.einsum("ab,cd->abcd", pair, pair)
                    if step != 2*n-2:
                        pair = lowering @ pair + pair @ lowering.T
                        pair /= np.linalg.norm(pair)
                vertices = density_vertices(n)
                self.assertEqual(vertices.shape, (n**2, n, n))
                np.testing.assert_allclose(vertices, vertices.conj().swapaxes(1, 2), atol=1e-13)
                contact = np.einsum("qac,qbd->abcd", vertices, vertices)
                np.testing.assert_allclose(contact, projector, atol=1e-13)

    def test_audited_ground_energy(self):
        # Frozen production Tcc v0.2.7 N05/unified/calibration.csv, row 2,
        # in DQCP_audit_Nle12_20261101/data (U=1, one copy of each pair).
        result = exact(5, 0.8642902899515241, 0)
        self.assertEqual(result["dimension"], 2420)
        self.assertAlmostEqual(result["ground_energy"], 6.741381283833569, places=10)

    def test_trial_and_projection_limit(self):
        n, g = 3, 1.0
        vertices, couplings, _ = _operators(n, g, 0.1)
        trial = _trial(n, 1)
        transition = trial @ trial.conj().swapaxes(1, 2)
        values = _observables(transition, vertices, couplings)[0]
        initial = exact(n, g, 0)
        np.testing.assert_allclose(values, [initial["energy"], initial["m2"]], atol=1e-12)
        self.assertAlmostEqual(initial["m2"], 4.0)
        projected = exact(n, g, 64)
        self.assertAlmostEqual(projected["energy"], initial["ground_energy"], places=10)
        self.assertAlmostEqual(projected["m2"], initial["ground_m2"], places=10)
        self.assertIsNone(exact(1, 0, 1)["ground_m2"])  # degenerate ground sector

    def test_exact_noncommuting_force(self):
        rng = np.random.default_rng(516)
        n = 3
        _, _, generators = _operators(n, 0.97, 0.09)
        fields = rng.normal(size=(1, len(generators)))
        trial = _trial(n, 1)

        def layer():
            return layer_exponentials(rng.normal(size=fields.shape), generators)

        left = layer().conj().swapaxes(1, 2) @ trial
        right = layer() @ trial
        b = layer_exponentials(fields, generators)
        force = determinant_force(fields, DenseChannels(n, 0.97, 0.09), left, right, b, exact=True)

        def log_weight(x):
            overlap = left.conj().swapaxes(1, 2) @ layer_exponentials(x, generators) @ right
            return 2 * np.linalg.slogdet(overlap)[1][0]

        for direction in rng.normal(size=(3, len(generators))):
            direction /= np.linalg.norm(direction)
            h = 1e-5
            numeric = (log_weight(fields+h*direction) - log_weight(fields-h*direction)) / (2*h)
            self.assertAlmostEqual(float(force[0] @ direction), float(numeric), places=8)

    def test_joint_exponential_time_step_bias(self):
        target = exact(1, 1, 1)["energy"]
        energies = [n1_quadrature_energy(slices) for slices in (8, 16, 32)]
        self.assertAlmostEqual(n1_quadrature_energy(8, order=8), energies[0], places=10)
        errors = np.array(energies) - target
        self.assertGreater(errors[-1], 0.)
        ratios = errors[:-1] / errors[1:]
        self.assertTrue(np.all((ratios > 1.8) & (ratios < 2.1)))

    def test_centered_spin_blocks_give_positive_weight(self):
        rng = np.random.default_rng(9874)
        n = 3
        _, _, generators = _operators(n, 1.3, 0.07)
        fields = rng.normal(size=(5, len(generators)))
        layers = layer_exponentials(fields, generators)
        product = np.eye(2*n)
        for layer in layers:
            product = layer @ product
        metric = np.diag(np.tile([1, -1], n))
        np.testing.assert_allclose(product.conj().T @ metric @ product, metric, atol=1e-11)

        trace = np.sum(fields @ generators.trace(axis1=1, axis2=2))
        for overlap_up, overlap_down in (
                (product[::2, ::2], product[1::2, 1::2]),
                (np.eye(2*n) + product, np.eye(2*n) + product)):
            det_up = np.linalg.det(overlap_up)
            centered = np.exp(-trace) * det_up * np.linalg.det(overlap_down)
            np.testing.assert_allclose(centered, abs(det_up)**2, rtol=2e-12, atol=2e-12)


if __name__ == "__main__":
    unittest.main()
