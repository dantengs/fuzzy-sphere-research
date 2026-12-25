"""Independent 60-digit checks of deep, bridged frame certificates.

The oracle multiplies the exact binary64 layer entries in mpmath. It does
not use QR, the J identity, certificate recurrences, or stored answers.
These tests isolate transport error; they do not validate expm accuracy or
claim coverage of an equilibrated Markov chain. mpmath is required.
"""

import json
import time
import unittest

try:
    import mpmath as mp
except ImportError:
    mp = None
import numpy as np

from .afqmc import _make_unitary_bridges, _trial, run_chains_raw
from .banded import BandedChannels
from .mala import _batched_expm
from .stabilization import FrameTransport, MAX_CERTIFIED_RADIUS


def _mp_matrix(value):
    return mp.matrix(np.asarray(value).tolist())


def _array(value):
    return np.asarray(value.tolist(), dtype=complex)


@unittest.skipIf(mp is None, "mpmath not installed")
class DeepCertificateTests(unittest.TestCase):
    def test_n12_theta8_bridged_same_layers_60_digits(self):
        """Two seeded fields, both bridges, and selected-cut independent oracles."""
        n, theta, dt, length = 12, 8.0, 0.02, 400
        channels = BandedChannels(n, 1.0, dt)
        trial = _trial(n, 1)[0].copy()
        bridges = _make_unitary_bridges(n)
        # Different seeds exercise both bridge axes without duplicating the
        # substantial high-precision matrix-product cost for each seed.
        for seed, bridge_index in ((8112, 0), (8212, 1)):
            with self.subTest(seed=seed, bridge=bridge_index):
                started = time.perf_counter()
                if bridge_index == 0:
                    fields = np.random.default_rng(seed).normal(
                        size=(length, 1, channels.n_fields))
                    provenance = "seeded Gaussian fields; no sampling"
                else:
                    simulation = run_chains_raw(
                        n, 1.0, theta, length, 0, 1, 1, seed, 0.08,
                        method="mala", bridge_weight=0.25, return_state=True,
                        auto_tune_step=False,
                    )
                    fields = simulation["final_fields"]
                    provenance = "bridged MALA: zero warmup, one sweep, one chain"
                layers = np.stack([
                    _batched_expm(channels.assemble(field))[0]
                    for field in fields
                ])
                bridge = bridges[bridge_index]
                # Reference work comes first: there is no dependency on
                # production acceptance or its error estimates.
                with mp.workdps(60):
                    reference_started = time.perf_counter()
                    reference = _mp_matrix(trial)
                    snapshots = {}
                    for cut, layer in enumerate(layers, 1):
                        reference = _mp_matrix(layer) * reference
                        if cut in (100, 200, 300, 400):
                            snapshots[(cut, False)] = reference.copy()
                        if cut == length // 2:
                            reference = _mp_matrix(bridge) * reference
                            snapshots[(cut, True)] = reference.copy()
                    reference_seconds = time.perf_counter() - reference_started
                    reference_logdet = mp.log(abs(mp.det(
                        _mp_matrix(trial).H * reference)))
                    transport = FrameTransport(trial)
                    cumulative_logdet = 0.0
                    radii = []
                    errors = []
                    projector_errors = []
                    ratios = []

                    def check_cut(cut, rotated=False):
                        exact = snapshots[(cut, rotated)]
                        q = _mp_matrix(transport.q)
                        v = _mp_matrix(transport.v)
                        # This is a direct measurement of the graph error in
                        # the reported computed frame, not a recurrence.
                        graph = (v.H * exact) * ((q.H * exact) ** -1)
                        graph_error = float(np.linalg.norm(_array(graph), 2))
                        radius = float(np.max(transport.radius))
                        exact_projector = exact * ((exact.H * exact) ** -1) * exact.H
                        actual_projector = transport.q @ transport.q.conj().T
                        projector_error = float(np.linalg.norm(
                            actual_projector - _array(exact_projector), 2))
                        errors.append(graph_error)
                        projector_errors.append(projector_error)
                        ratios.append(graph_error / radius if radius else np.inf)
                        self.assertGreater(radius, 0.0)
                        self.assertLessEqual(graph_error, radius)
                        self.assertLessEqual(projector_error, radius)
                        self.assertLess(projector_error, 2e-10)

                    for cut, layer in enumerate(layers, 1):
                        _, _, increment = transport.advance(layer)
                        cumulative_logdet += float(increment)
                        radii.append(float(np.max(transport.radius)))
                        if (cut, False) in snapshots:
                            check_cut(cut)
                        if cut == length // 2:
                            transport = transport.rotated(bridge)
                            radii.append(float(np.max(transport.radius)))
                            check_cut(cut, True)
                            midpoint_q = transport.q.copy()
                            midpoint_scale = cumulative_logdet
                    actual_logdet = cumulative_logdet + np.linalg.slogdet(
                        trial.conj().T @ transport.q)[1]
                    logdet_error = abs(actual_logdet - float(reference_logdet))
                    # Boundary oblique density uses a direct arbitrary-
                    # precision overlap inverse, with no metric identities.
                    exact_density = reference * (
                        (_mp_matrix(trial).H * reference) ** -1) * _mp_matrix(trial).H
                    actual_density = transport.q @ np.linalg.solve(
                        trial.conj().T @ transport.q, trial.conj().T)
                    density_error = float(np.linalg.norm(
                        actual_density - _array(exact_density), 2))
                    # Independently propagate the bra from the other end.
                    # The midpoint density is an oblique projector and tests
                    # a join of two long, independently transported frames.
                    exact_left = _mp_matrix(trial)
                    left_transport = FrameTransport(trial)
                    left_scale = 0.0
                    for layer in layers[length // 2:][::-1]:
                        exact_left = _mp_matrix(layer).H * exact_left
                        _, _, increment = left_transport.advance(layer.conj().T)
                        left_scale += float(increment)
                        radii.append(float(np.max(left_transport.radius)))
                    exact_right = snapshots[(length // 2, True)]
                    midpoint_reference = exact_right * (
                        (exact_left.H * exact_right) ** -1) * exact_left.H
                    midpoint_overlap = left_transport.q.conj().T @ midpoint_q
                    midpoint_density = midpoint_q @ np.linalg.solve(
                        midpoint_overlap, left_transport.q.conj().T)
                    midpoint_error = float(np.linalg.norm(
                        midpoint_density - _array(midpoint_reference), 2))
                    midpoint_logdet = midpoint_scale + left_scale + np.linalg.slogdet(
                        midpoint_overlap)[1]
                    midpoint_logdet_error = abs(midpoint_logdet - float(reference_logdet))
                    metrics = dict(
                        n=n, g=1.0, theta=theta, dt=dt, layers=length, dps=60,
                        spin="up",
                        seed=seed, bridge=bridge_index,
                        provenance=provenance,
                        checked_graph_cuts=len(errors),
                        radius_max=max(radii), graph_error_max=max(errors),
                        graph_error_over_radius_max=max(ratios),
                        projector_error_max=max(projector_errors),
                        boundary_density_error=density_error,
                        midpoint_density_error=midpoint_error,
                        midpoint_logdet_abs_error=midpoint_logdet_error,
                        logdet_abs_error=logdet_error,
                        certified_threshold_headroom=MAX_CERTIFIED_RADIUS / max(radii),
                        forward_reference_seconds=reference_seconds,
                        certified_forward_steps=length + 1,
                        certified_backward_steps=length // 2,
                        total_seconds=time.perf_counter() - started,
                    )
                    print(json.dumps(metrics, sort_keys=True), flush=True)
                    self.assertLessEqual(max(radii), MAX_CERTIFIED_RADIUS / 100.0)
                    self.assertLess(logdet_error, 2e-10)
                    self.assertLess(density_error, 2e-10)
                    self.assertLess(midpoint_error, 2e-10)
                    self.assertLess(midpoint_logdet_error, 2e-10)


if __name__ == '__main__':
    unittest.main()
