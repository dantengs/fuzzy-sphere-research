"""Metropolis-adjusted whole-layer Langevin proposal for a positive projector."""

import numpy as np
from scipy.linalg import expm, expm_frechet


def determinant_force(fields, channels, left, right, layers, *, exact=False):
    """Gradient of log |D|^2, or its inexpensive endpoint approximation.

    D = det(L^dag exp(A) R). The trace pairing below is bilinear (no conjugation
    on generators). For the exact derivative, use the adjoint Frechet action
    once per chain, then contract against every field direction.
    """
    adj_left = left.conj().swapaxes(-1, -2)
    propagated = layers @ right
    overlap = adj_left @ propagated
    nonzero = np.linalg.slogdet(overlap).sign != 0
    kernels = np.zeros_like(layers)
    if np.any(nonzero):
        solved = np.linalg.solve(overlap[nonzero], adj_left[nonzero])
        if exact:
            arguments = channels.assemble(fields[nonzero])
            seeds = right[nonzero] @ solved
            kernels[nonzero] = np.stack([
                expm_frechet(a, seed, compute_expm=False) for a, seed in zip(arguments, seeds)
            ])
        else:
            kernels[nonzero] = propagated[nonzero] @ solved
    return 2 * channels.traces(kernels).real


def propose(fields, channels, left, right, old_layers, step, rng, *, timer=None):
    """Return candidate, propagator and Gaussian-prior/proposal log correction."""
    if timer is None:
        old_drift = determinant_force(fields, channels, left, right, old_layers) - fields
        half_var = step ** 2 / 2
        forward = step * rng.standard_normal(fields.shape)
        candidate = fields + half_var * old_drift + forward
        layers = expm(channels.assemble(candidate))
        new_drift = determinant_force(candidate, channels, left, right, layers) - candidate
    else:
        with timer.phase("mala_drift"):
            old_drift = determinant_force(fields, channels, left, right, old_layers) - fields
        half_var = step ** 2 / 2
        forward = step * rng.standard_normal(fields.shape)
        candidate = fields + half_var * old_drift + forward
        with timer.phase("assemble"):
            arg = channels.assemble(candidate)
        with timer.phase("expm"):
            layers = expm(arg)
        with timer.phase("mala_drift"):
            new_drift = determinant_force(candidate, channels, left, right, layers) - candidate
    reverse = fields - candidate - half_var * new_drift
    log_prior = 0.5 * np.sum(fields ** 2 - candidate ** 2, axis=1)
    log_reverse_forward = np.sum(forward ** 2 - reverse ** 2, axis=1) / (2 * step ** 2)
    return candidate, layers, log_prior + log_reverse_forward
