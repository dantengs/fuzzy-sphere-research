"""Half-filled projector AFQMC using a single joint exponential per time layer.

The two physical spins have the same one-body propagator. A particle-hole
paired trial determinant and the centered charge field leave a positive
weight equal to the squared modulus of one spin's overlap. The trial fills
valley 0 for spin up and valley 1 for spin down at every orbital.
"""

from time import perf_counter

import numpy as np
from scipy.linalg import expm

from .model import density_vertices


def _adjoint(a):
    return a.conj().swapaxes(-1, -2)


def _operators(n, g, dt):
    orbital = np.asarray(density_vertices(n), dtype=complex)
    pauli = np.array([np.eye(2), [[0, 1], [1, 0]],
                      [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    couplings = np.array([1 - g / 4, -g / 4, -g / 4, g / 4])
    # Rows ordered by spatial multipole, then valley channel.
    vertices = np.einsum("qij,kab->qkiajb", orbital, pauli).reshape(-1, 2*n, 2*n)
    couplings = np.tile(couplings, len(orbital))
    active = couplings != 0
    couplings = couplings[active]
    vertices = vertices[active]
    generators = np.sqrt(-2 * dt * couplings + 0j)[:, None, None] * vertices
    return vertices, couplings, generators


def layer_exponentials(fields, generators):
    """Exponentiate one field layer per independent chain."""
    dim = generators.shape[-1]
    sums = fields @ generators.reshape(len(generators), -1)
    return expm(sums.reshape(-1, dim, dim))


class DenseChannels:
    """Reference contractions using explicit one-body generators."""

    def __init__(self, n, g, dt):
        self.vertices, self.couplings, self.generators = _operators(n, g, dt)
        self.n_fields = len(self.generators)

    def assemble(self, fields):
        return (fields @ self.generators.reshape(self.n_fields, -1)).reshape(
            (-1,) + self.generators.shape[1:])

    def traces(self, kernels):
        return np.einsum("bij,kji->bk", kernels, self.generators)

    def measure(self, density):
        return _observables(density, self.vertices, self.couplings)


def _trial(n, chains):
    return np.broadcast_to(np.eye(2*n, dtype=complex)[:, ::2], (chains, 2*n, n))


def _left_bases(layers, trial):
    # left[t] accounts for slices t,...,L-1. Scale factors cancel in
    # determinant ratios; we orthogonalize immediately after every slice.
    left = [None] * (len(layers) + 1)
    left[-1] = trial
    for t in reversed(range(len(layers))):
        left[t] = np.linalg.qr(_adjoint(layers[t]) @ left[t+1])[0]
    return left


def _log_modulus(left, layer, right):
    overlap = _adjoint(left) @ (layer @ right)
    return np.linalg.slogdet(overlap)[1]


def _transition_density(left, right):
    lh = _adjoint(left)
    return right @ np.linalg.solve(lh @ right, lh)


def _observables(rho_up, vertices, couplings):
    """Midpoint Wick estimates in the ED normal-ordering convention."""
    dim = rho_up.shape[-1]
    n = dim // 2
    metric = np.tile([1, -1], n)
    # The spin-down right range is S times the complement of the up right
    # range, and likewise on the left. This also applies to oblique densities.
    rho_down = np.eye(dim) - metric[:, None] * _adjoint(rho_up) * metric[None, :]
    # Bound the temporary Wick-contraction buffers across independent chains.
    bytes_per_vertex = 2 * rho_up.size * rho_up.itemsize
    chunk = max(1, (32 * 1024**2) // bytes_per_vertex)
    energy = np.zeros(len(rho_up), dtype=complex)
    for first in range(0, len(vertices), chunk):
        part = slice(first, first + chunk)
        up_products = vertices[part] @ rho_up[:, None]
        down_products = vertices[part] @ rho_down[:, None]
        mean = up_products.trace(axis1=-2, axis2=-1) + down_products.trace(axis1=-2, axis2=-1)
        exchanges = (np.einsum("cqij,cqji->cq", up_products, up_products)
                     + np.einsum("cqij,cqji->cq", down_products, down_products))
        energy += (mean**2 - exchanges) @ couplings[part]
    # Gamma = tau_z * spin_z. Its one-body square is the identity.
    up_m = metric[:, None] * rho_up
    down_m = metric[:, None] * rho_down
    mean_m = (up_m - down_m).trace(axis1=-2, axis2=-1)
    exchange_m = (np.einsum("cij,cji->c", up_m, up_m)
                  + np.einsum("cij,cji->c", down_m, down_m))
    m2 = (mean_m**2 + 2*n - exchange_m) / n**2
    # Hermitian estimates are real after averaging over conjugate configurations.
    return np.stack((energy.real, m2.real), axis=-1)


def _measurement_summary(samples):
    means = samples.mean(axis=0)
    values = means.mean(axis=0)
    se = means.std(axis=0, ddof=1) / np.sqrt(len(means))
    variances = samples.reshape(-1, 2).var(axis=0, ddof=1)
    # iid SE² / measured SE² estimates the retained effective-sample fraction.
    ess = np.divide(variances, se**2, out=np.zeros_like(se), where=se > 0)
    result = {}
    for i, name in enumerate(("energy", "m2")):
        result[name] = float(values[i])
        result[name + "_se"] = float(se[i])
        result[name + "_chain_means"] = means[:, i].tolist()
        # Deterministic observables (e.g. this trial at g=0) have undefined ESS.
        result[name + "_ess_estimate"] = (
            float(min(ess[i], samples.shape[0] * len(means)))
            if variances[i] > 0 and se[i] > 0 else None)
    return result


def run(n, g, theta, slices, warmup, sweeps, chains, seed, step, method="pcn", backend="dense",
        *, angular=False):
    """Run independent chains and return midpoint means with between-chain SE.

    For pCN, step is in (0,1] and sets the fraction of independent Gaussian
    noise in each joint prior-reversible proposal. For MALA it is the
    isotropic proposal's noise standard deviation. One sweep visits every
    time layer. Measurements are taken once per sweep after warmup.
    """
    if n < 1 or not 0 <= g <= 4 or not np.isfinite(theta) or theta <= 0:
        raise ValueError("require n >= 1, 0 <= g <= 4 and finite theta > 0")
    if slices < 2 or slices % 2 or warmup < 0 or sweeps < 1 or chains < 2:
        raise ValueError("require even slices >= 2, warmup >= 0, sweeps >= 1 and chains >= 2")
    if method not in ("pcn", "mala") or not np.isfinite(step) or step <= 0:
        raise ValueError("method must be pcn or mala and step must be positive and finite")
    if method == "pcn" and step > 1:
        raise ValueError("pCN step must not exceed 1")
    if method == "mala":
        from .mala import propose

    start = perf_counter()
    rng = np.random.default_rng(seed)
    if backend == "dense":
        channels = DenseChannels(n, g, theta / slices)
        measure = channels.measure
    elif backend == "banded":
        from .banded import BandedChannels
        from .contact_measure import ContactMeasurement
        channels = BandedChannels(n, g, theta / slices)
        measure = ContactMeasurement(n, g)
    else:
        raise ValueError("backend must be dense or banded")
    fields = rng.normal(size=(slices, chains, channels.n_fields))
    layers = np.stack([expm(channels.assemble(layer)) for layer in fields])
    trial = _trial(n, chains)
    left = _left_bases(layers, trial)
    samples = np.empty((sweeps, chains, 2))
    if angular:
        from .angular import angular_qmc, summarize_angular
        angular_samples = np.empty_like(samples)
    accepts = np.zeros(chains, dtype=int)
    memory = np.sqrt(1 - step**2) if method == "pcn" else None
    for sweep in range(warmup + sweeps):
        right = trial
        for t in range(slices):
            if method == "pcn":
                proposal = memory * fields[t] + step * rng.normal(size=fields[t].shape)
                new_layer = expm(channels.assemble(proposal))
                correction = 0
            else:
                proposal, new_layer, correction = propose(
                    fields[t], channels, left[t+1], right, layers[t], step, rng)
            old_log = _log_modulus(left[t+1], layers[t], right)
            new_log = _log_modulus(left[t+1], new_layer, right)
            if not np.isfinite(old_log).all():
                raise FloatingPointError("singular or nonfinite current trial overlap")
            log_ratio = 2 * (new_log - old_log) + correction
            if np.isnan(log_ratio).any() or np.isposinf(log_ratio).any():
                raise FloatingPointError("nonfinite proposal log ratio")
            accepted = np.log(rng.random(chains)) < log_ratio
            fields[t, accepted] = proposal[accepted]
            layers[t, accepted] = new_layer[accepted]
            if sweep >= warmup:
                accepts += accepted
            right = np.linalg.qr(layers[t] @ right)[0]
            if t + 1 == slices // 2:
                midpoint_right = right
        left = _left_bases(layers, trial)
        if sweep >= warmup:
            density = _transition_density(left[slices // 2], midpoint_right)
            samples[sweep - warmup] = measure(density)
            if angular:
                angular_samples[sweep - warmup] = angular_qmc(density)
    if not np.isfinite(samples).all():
        raise FloatingPointError("nonfinite midpoint measurement")
    return dict(n=n, g=g, theta=theta, slices=slices, dt=theta / slices,
                warmup=warmup, sweeps=sweeps, chains=chains, seed=seed, step=step,
                method=method, backend=backend, acceptance=float(accepts.mean() / (sweeps*slices)),
                acceptance_by_chain=(accepts / (sweeps*slices)).tolist(),
                wall_seconds=perf_counter() - start, **_measurement_summary(samples),
                **(summarize_angular(angular_samples) if angular else {}))
