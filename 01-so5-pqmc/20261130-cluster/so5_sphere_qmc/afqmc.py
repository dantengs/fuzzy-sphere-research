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
    pauli = np.array([
        np.eye(2),
        [[0, 1], [1, 0]],
        [[0, -1j], [1j, 0]],
        [[1, 0], [0, -1]],
    ])
    couplings = np.array([1 - g / 4, -g / 4, -g / 4, g / 4])
    vertices = np.einsum("qij,kab->qkiajb", orbital, pauli).reshape(-1, 2 * n, 2 * n)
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
            (-1,) + self.generators.shape[1:]
        )

    def traces(self, kernels):
        return np.einsum("bij,kji->bk", kernels, self.generators)

    def measure(self, density):
        return _observables(density, self.vertices, self.couplings)


def _trial(n, chains):
    return np.broadcast_to(np.eye(2 * n, dtype=complex)[:, ::2], (chains, 2 * n, n))


def _left_bases(layers, trial):
    left = [None] * (len(layers) + 1)
    left[-1] = trial
    for t in reversed(range(len(layers))):
        left[t] = np.linalg.qr(_adjoint(layers[t]) @ left[t + 1])[0]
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
    rho_down = np.eye(dim) - metric[:, None] * _adjoint(rho_up) * metric[None, :]
    bytes_per_vertex = 2 * rho_up.size * rho_up.itemsize
    chunk = max(1, (32 * 1024 ** 2) // bytes_per_vertex)
    energy = np.zeros(len(rho_up), dtype=complex)
    for first in range(0, len(vertices), chunk):
        part = slice(first, first + chunk)
        up_products = vertices[part] @ rho_up[:, None]
        down_products = vertices[part] @ rho_down[:, None]
        mean = up_products.trace(axis1=-2, axis2=-1) + down_products.trace(axis1=-2, axis2=-1)
        exchanges = (
            np.einsum("cqij,cqji->cq", up_products, up_products)
            + np.einsum("cqij,cqji->cq", down_products, down_products)
        )
        energy += (mean ** 2 - exchanges) @ couplings[part]
    up_m = metric[:, None] * rho_up
    down_m = metric[:, None] * rho_down
    mean_m = (up_m - down_m).trace(axis1=-2, axis2=-1)
    exchange_m = (
        np.einsum("cij,cji->c", up_m, up_m)
        + np.einsum("cij,cji->c", down_m, down_m)
    )
    m2 = (mean_m ** 2 + 2 * n - exchange_m) / n ** 2
    return np.stack((energy.real, m2.real), axis=-1)


def _measurement_summary(samples):
    means = samples.mean(axis=0)
    values = means.mean(axis=0)
    se = means.std(axis=0, ddof=1) / np.sqrt(len(means))
    variances = samples.reshape(-1, 2).var(axis=0, ddof=1)
    ess = np.divide(variances, se ** 2, out=np.zeros_like(se), where=se > 0)
    result = {}
    for i, name in enumerate(("energy", "m2")):
        result[name] = float(values[i])
        result[name + "_se"] = float(se[i])
        result[name + "_chain_means"] = means[:, i].tolist()
        result[name + "_ess_estimate"] = (
            float(min(ess[i], samples.shape[0] * len(means)))
            if variances[i] > 0 and se[i] > 0 else None
        )
    return result


def run_chains_raw(
    n, g, theta, slices, warmup, sweeps, chains, rng_or_seed, step,
    method="pcn", backend="banded", *,
    angular=False, multipoles=False, correlator_tau_steps=None,
    measure_every=1, n_anchors=1, min_buffer=0, avg_spatial=True,
    auto_tune_step=False, initial_fields=None, return_state=False, timer=None,
):
    """Execute 1 or more chains and return raw per-chain arrays for aggregation/checkpointing."""
    if n < 1 or not 0 <= g <= 4 or not np.isfinite(theta) or theta <= 0:
        raise ValueError("require n >= 1, 0 <= g <= 4 and finite theta > 0")
    if slices < 2 or slices % 2 or warmup < 0 or sweeps < 1 or chains < 1:
        raise ValueError("require even slices >= 2, warmup >= 0, sweeps >= 1 and chains >= 1")
    if method not in ("pcn", "mala") or not np.isfinite(step) or step <= 0:
        raise ValueError("method must be pcn or mala and step must be positive and finite")
    if method == "pcn" and step > 1:
        raise ValueError("pCN step must not exceed 1")
    if measure_every < 1:
        raise ValueError("measure_every must be >= 1")
    if method == "mala":
        from .mala import propose

    start = perf_counter()
    rng = rng_or_seed if isinstance(rng_or_seed, np.random.Generator) else np.random.default_rng(rng_or_seed)
    dt = theta / slices
    cur_step = float(step)
    tune_end = int(0.6 * warmup) if (auto_tune_step and warmup >= 20) else 0
    target_acc = 0.57 if method == "mala" else 0.45

    def _init():
        if backend == "dense":
            ch = DenseChannels(n, g, dt)
            meas = ch.measure
        elif backend == "banded":
            from .banded import BandedChannels
            from .contact_measure import ContactMeasurement
            ch = BandedChannels(n, g, dt)
            meas = ContactMeasurement(n, g)
        else:
            raise ValueError("backend must be dense or banded")
        if initial_fields is not None:
            flds = np.array(initial_fields, dtype=float, copy=True)
            if flds.shape != (slices, chains, ch.n_fields):
                raise ValueError(f"initial_fields shape {flds.shape} != {(slices, chains, ch.n_fields)}")
        else:
            flds = rng.normal(size=(slices, chains, ch.n_fields))
        lyrs = np.stack([expm(ch.assemble(layer)) for layer in flds])
        tr = _trial(n, chains)
        lft = _left_bases(lyrs, tr)
        return ch, meas, flds, lyrs, tr, lft

    if timer is not None:
        with timer.phase("init"):
            channels, measure, fields, layers, trial, left = _init()
    else:
        channels, measure, fields, layers, trial, left = _init()

    samples = np.empty((sweeps, chains, 2), dtype=float)
    angular_samples = None
    if angular:
        from .angular import angular_qmc
        angular_samples = np.empty((sweeps, chains, 2), dtype=float)

    multipole_samples = None
    if multipoles:
        from .angular import multipole_qmc
        multipole_samples = np.empty((sweeps, chains, 6), dtype=float)

    corr_acc = None
    if correlator_tau_steps is not None and len(correlator_tau_steps) > 0:
        from .correlators import CorrelatorAccumulator
        corr_acc = CorrelatorAccumulator(
            n, g, slices, dt, correlator_tau_steps,
            n_anchors=n_anchors, min_buffer=min_buffer, avg_spatial=avg_spatial,
        )

    accepts = np.zeros(chains, dtype=int)

    for sweep in range(warmup + sweeps):
        memory = np.sqrt(max(0.0, 1.0 - cur_step ** 2)) if method == "pcn" else None
        right = trial
        sw_acc = 0
        record_corr_this_sweep = (
            corr_acc is not None and sweep >= warmup and ((sweep - warmup) % measure_every == 0)
        )
        if record_corr_this_sweep:
            q_up_list = [trial]
            t_up_list = []

        for t in range(slices):
            if method == "pcn":
                proposal = memory * fields[t] + cur_step * rng.normal(size=fields[t].shape)
                if timer is not None:
                    with timer.phase("assemble"):
                        arg = channels.assemble(proposal)
                    with timer.phase("expm"):
                        new_layer = expm(arg)
                else:
                    new_layer = expm(channels.assemble(proposal))
                correction = 0.0
            else:
                proposal, new_layer, correction = propose(
                    fields[t], channels, left[t + 1], right, layers[t], cur_step, rng, timer=timer
                )
            old_log = _log_modulus(left[t + 1], layers[t], right)
            new_log = _log_modulus(left[t + 1], new_layer, right)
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
            elif sweep < tune_end:
                sw_acc += int(accepted.sum())

            if timer is not None:
                with timer.phase("qr_right"):
                    q_next, r_next = np.linalg.qr(layers[t] @ right)
            else:
                q_next, r_next = np.linalg.qr(layers[t] @ right)
            right = q_next
            if record_corr_this_sweep:
                q_up_list.append(q_next)
                t_up_list.append(r_next)
            if t + 1 == slices // 2:
                midpoint_right = right

        if timer is not None:
            with timer.phase("qr_left"):
                left = _left_bases(layers, trial)
        else:
            left = _left_bases(layers, trial)

        # Robbins-Monro step adaptation strictly within first 60% of warmup
        if sweep < tune_end:
            acc_rate = sw_acc / float(chains * slices)
            gain = 0.35 / np.sqrt(sweep + 4.0)
            log_step = np.log(cur_step) + gain * (acc_rate - target_acc)
            hi_lim = 0.995 if method == "pcn" else 2.5
            cur_step = float(np.clip(np.exp(log_step), 0.03, hi_lim))

        if sweep >= warmup:
            idx = sweep - warmup
            if timer is not None:
                with timer.phase("equal_measure"):
                    density = _transition_density(left[slices // 2], midpoint_right)
                    samples[idx] = measure(density)
                    if angular:
                        angular_samples[idx] = angular_qmc(density)
                    if multipoles:
                        multipole_samples[idx] = multipole_qmc(density, avg_spatial=avg_spatial)
            else:
                density = _transition_density(left[slices // 2], midpoint_right)
                samples[idx] = measure(density)
                if angular:
                    angular_samples[idx] = angular_qmc(density)
                if multipoles:
                    multipole_samples[idx] = multipole_qmc(density, avg_spatial=avg_spatial)

            if record_corr_this_sweep:
                corr_acc.accumulate(
                    layers, left_up=left, right_qr_up=(q_up_list, t_up_list), timer=timer
                )

    if not np.isfinite(samples).all():
        raise FloatingPointError("nonfinite midpoint measurement")

    out = {
        "samples": samples,
        "angular_samples": angular_samples,
        "multipole_samples": multipole_samples,
        "correlator_data": corr_acc.export_chain_means() if corr_acc is not None else None,
        "accepts": accepts,
        "tuned_step": cur_step,
        "wall_seconds": perf_counter() - start,
    }
    if return_state:
        out["final_fields"] = fields
        out["rng_state"] = rng.bit_generator.state
    return out


def run(
    n, g, theta, slices, warmup, sweeps, chains, seed, step, method="pcn", backend="dense",
    *, angular=False, multipoles=False, correlator_tau_steps=None,
    measure_every=1, n_anchors=1, min_buffer=0, avg_spatial=True,
    auto_tune_step=False, timer=None,
):
    """Run independent chains and return midpoint means with between-chain SE."""
    if chains < 2:
        raise ValueError("require even slices >= 2, warmup >= 0, sweeps >= 1 and chains >= 2")
    raw = run_chains_raw(
        n, g, theta, slices, warmup, sweeps, chains, seed, step,
        method=method, backend=backend, angular=angular, multipoles=multipoles,
        correlator_tau_steps=correlator_tau_steps, measure_every=measure_every,
        n_anchors=n_anchors, min_buffer=min_buffer, avg_spatial=avg_spatial,
        auto_tune_step=auto_tune_step, timer=timer,
    )
    samples = raw["samples"]
    result = dict(
        n=n, g=g, theta=theta, slices=slices, dt=theta / slices,
        warmup=warmup, sweeps=sweeps, chains=chains, seed=seed,
        step=step, tuned_step=raw["tuned_step"],
        method=method, backend=backend,
        acceptance=float(raw["accepts"].mean() / (sweeps * slices)),
        acceptance_by_chain=(raw["accepts"] / (sweeps * slices)).tolist(),
        wall_seconds=raw["wall_seconds"],
        **_measurement_summary(samples),
    )
    if angular:
        from .angular import summarize_angular
        result.update(summarize_angular(raw["angular_samples"]))
    if multipoles:
        from .angular import summarize_multipoles
        result["multipoles"] = summarize_multipoles(raw["multipole_samples"])
    if raw["correlator_data"] is not None:
        from .correlators import summarize_correlators
        result["correlators"] = summarize_correlators(raw["correlator_data"])
    if timer is not None:
        result["phase_timings"] = timer.to_dict()
    return result
