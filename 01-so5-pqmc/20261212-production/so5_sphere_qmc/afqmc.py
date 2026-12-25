"""Half-filled projector AFQMC using a single joint exponential per time layer.

The two physical spins have the same one-body propagator. A particle-hole
paired trial determinant and the centered charge field leave a positive
weight equal to the squared modulus of one spin's overlap. The trial fills
valley 0 for spin up and valley 1 for spin down at every orbital.

With J = I_orb x tau_z, every layer generator satisfies A^H J + J A = 0, so
the full propagator is J-pseudo-unitary (P^H J P = J). Writing the occupied
trial columns in valley order as P T = (X; Z) gives X^H X - Z^H Z = I_N, hence
sigma_min(X) >= 1 and |D(X)| = |det X| >= 1 for all finite auxiliary fields
(there are no finite-field bare determinant nodes). Large opposing hyperbolic
boosts can still drive QR-normalized intermediate overlaps small and cause
heavy tails and amplify transverse roundoff. Full-space block QR monitors
this amplification and the absolute distance of a cut overlap to singularity. An
optional unitary two-bridge importance-sampling target (bridge_weight > 0) is
    W_tilde(X) = |D(X)|^2 + (c / 2) * (|D_1(X)|^2 + |D_2(X)|^2),
reweighted consistently by w(X) = |D(X)|^2 / W_tilde(X) (with O(1/C)
finite-sample ratio bias when bridge_weight > 0, and free of reweighting
self-normalization bias for linear observables at the default bridge_weight = 0.0
once sampled from the stationary distribution after adequate warmup).
Note: per-layer O(dt^2) Trotter/HS splitting between spin-flip and valley-flip
sectors accumulates to O(dt) over fixed physical propagation times tau / dt.
"""

from contextlib import nullcontext
from time import perf_counter

import numpy as np

from ._xfloat import (
    batch_chain_moments,
    chain_resid_norms,
    xf_div,
    xf_from_float,
    xf_hypot,
    xf_is_zero,
    xf_mul,
    xf_sum_1d,
    xf_to_float,
    xf_weighted_mean_and_loo,
)
from .mala import _batched_expm, eval_bridged_log_weights_and_drift
from .model import density_vertices
from .stabilization import FrameTransport, check_layers, check_overlap, log_volume


def _bridge_weight_log_scale(bridge_weight):
    """Constant log-shift applied to raw reweighting factors only for extreme bridge_weight > 1e100."""
    bw = float(bridge_weight)
    return float(np.log(bw)) if bw > 1e100 else 0.0


def _adjoint(a):
    return a.conj().swapaxes(-1, -2)


def _loo_sums(arr):
    """Leave-one-out sums along axis 0 via prefix + suffix.

    Avoids dominant-term subtraction cancellation for nonnegative weights;
    standard floating-point associativity still applies to large opposing signed summands.
    """
    arr = np.asarray(arr, dtype=float)
    c = arr.shape[0]
    prefix = np.zeros_like(arr)
    suffix = np.zeros_like(arr)
    if c > 1:
        prefix[1:] = np.cumsum(arr[:-1], axis=0)
        suffix[:-1] = np.cumsum(arr[:0:-1], axis=0)[::-1]
    return prefix + suffix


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
    return _batched_expm(sums.reshape(-1, dim, dim))


class DenseChannels:
    """Reference contractions using explicit one-body generators."""

    def __init__(self, n, g, dt):
        est_bytes = 4 * (n ** 2) * (2 * n) * (2 * n) * np.dtype(complex).itemsize
        if est_bytes > 512 * 1024 ** 2:
            raise ValueError(
                f"DenseChannels for N={n} requires ~{est_bytes / (1024 ** 2):.0f} MiB per table; "
                "use backend='banded'"
            )
        self.vertices, self.couplings, self.generators = _operators(n, g, dt)
        self.n_fields = len(self.generators)

    def assemble(self, fields):
        return (fields @ self.generators.reshape(self.n_fields, -1)).reshape(
            (-1,) + self.generators.shape[1:]
        )

    def traces(self, kernels):
        return np.einsum("bij,kji->bk", kernels, self.generators)

    def assemble_layer(self, fields):
        return _batched_expm(self.assemble(fields))

    @property
    def generator_norm_bound(self):
        # Match BandedChannels: ||O x P||_F / sqrt(2) == ||O||_F * ||P||_2 >= ||O x P||_2.
        return max(np.linalg.norm(gen) for gen in self.generators) / np.sqrt(2.0)

    def measure(self, density):
        return _observables(density, self.vertices, self.couplings)


def _trial(n, chains):
    return np.broadcast_to(np.eye(2 * n, dtype=complex)[:, ::2], (chains, 2 * n, n))


def _log_abs_diag_det(r):
    """Log modulus determinant of an upper-triangular QR factor R; fails loudly on rank loss."""
    return log_volume(r)


def _check_j_stability(basis, log_scale, *, sign_j=1.0, tol=1e-2):
    """Diagnostic for short products with a resolvable J Gram matrix.

    Because P^H J P = J and (P T)^H (sign_j * J) (P T) = I_N with P T = Q R_tot,
    exact propagation obeys R_tot^H (Q^H (sign_j * J) Q) R_tot = I_N, hence
    Q^H (sign_j * J) Q = (R_tot R_tot^H)^{-1} > 0 and
    log det(Q^H (sign_j * J) Q) + 2 * log|det R_tot| == 0.
    Forming G = Q^H (sign_j * J) Q in float64 incurs Weyl eigenvalue rounding up to
    delta_G = 32 * N * eps_mach, so true eigenvalues lie in [eigs - delta_G, eigs + delta_G].
    An unresolved sign can also mean that the Gram matrix itself has rounded
    to zero. The production full-space transport checks transverse gain instead.
    """
    n = basis.shape[-1]
    metric = np.tile([1.0, -1.0], n) * float(sign_j)
    gram = _adjoint(basis) @ (metric[:, None] * basis)
    gram = 0.5 * (gram + _adjoint(gram))
    if not np.all(np.isfinite(gram)):
        raise FloatingPointError("nonfinite J-metric Gram matrix in QR stabilization")
    eigs = np.linalg.eigvalsh(gram)
    if np.any(eigs <= 0.0):
        raise FloatingPointError("Euclidean QR stabilization lost J-metric positive definiteness")
    delta_g = 32.0 * max(1, n) * np.finfo(float).eps
    target = -2.0 * np.asarray(log_scale, dtype=float)
    upper = np.sum(np.log(eigs + delta_g), axis=-1)
    viol_hi = np.maximum(0.0, target - upper)
    all_above = np.all(eigs > delta_g, axis=-1)
    safe_lo = np.where(all_above[..., None], eigs - delta_g, 1.0)
    lower = np.where(all_above, np.sum(np.log(safe_lo), axis=-1), -np.inf)
    viol_lo = np.maximum(0.0, lower - target)
    drift = np.maximum(viol_hi, viol_lo)
    if not np.all(np.isfinite(drift)) or np.any(drift > tol):
        raise FloatingPointError(
            f"Euclidean QR stabilization J-metric drift {float(np.max(drift)):.3e} exceeds tolerance"
        )


def _make_unitary_bridges(n, theta0=0.9):
    """Build two deterministic 2N x 2N block-diagonal unitary valley-mixing bridges."""
    tx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
    ty = np.array([[0.0, -1j], [1j, 0.0]], dtype=complex)
    tz = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=complex)
    eye2 = np.eye(2, dtype=complex)
    th = float(theta0) / np.sqrt(float(n))
    ct, st = np.cos(th), np.sin(th)
    u1 = np.zeros((2 * n, 2 * n), dtype=complex)
    u2 = np.zeros((2 * n, 2 * n), dtype=complex)
    inv_sqrt2 = 1.0 / np.sqrt(2.0)
    for m in range(n):
        psi = 2.0 * np.pi * (m + 0.5) / float(n)
        cp, sp = np.cos(psi), np.sin(psi)
        g1 = cp * tx + sp * ty
        g2 = (-sp * tx + cp * ty + tz) * inv_sqrt2
        sl = slice(2 * m, 2 * m + 2)
        u1[sl, sl] = ct * eye2 + 1j * st * g1
        u2[sl, sl] = ct * eye2 + 1j * st * g2
    return [u1, u2]


class _BackwardFrames(list):
    """Indexed environment stack, with the certified graph radius at each cut."""

    def __init__(self, length, transport):
        super().__init__([None] * length + [transport.q])
        self.radii = [None] * length + [transport.radius]

    def advance(self, t, transport, layer):
        self[t], _, scale = transport.advance(layer)
        self.radii[t] = transport.radius
        return scale


def _left_bases_and_scales(layers, trial, bridges=None, *, verify_j=True):
    """Compute backward QR bases and accumulated log|det R| scales for bare and bridge paths."""
    slices = len(layers)
    mid = slices // 2
    chains = trial.shape[0]
    sweep = FrameTransport(trial)
    left = _BackwardFrames(slices, sweep)
    ls_left = [None] * (slices + 1)
    ls_left[-1] = np.zeros(chains, dtype=float)
    if verify_j:
        check_layers(layers)
    bridge_lefts = []
    bridge_transports = []
    for t in reversed(range(slices)):
        if bridges and t + 1 == mid:
            for u in bridges:
                branch = sweep.rotated(_adjoint(u))
                bridge_transports.append(branch)
                bridge_lefts.append((_BackwardFrames(mid, branch),
                                     [None] * mid + [ls_left[mid]]))
        layer_h = _adjoint(layers[t])
        scale = left.advance(t, sweep, layer_h)
        ls_left[t] = ls_left[t + 1] + scale
        for branch, (bases, scales) in zip(bridge_transports, bridge_lefts):
            scale = bases.advance(t, branch, layer_h)
            scales[t] = scales[t + 1] + scale
    return left, ls_left, bridge_lefts


def _left_bases(layers, trial):
    return _left_bases_and_scales(layers, trial)[0]


def _log_modulus(left, layer, right, *, left_radius=None, right_radius=None):
    propagated = layer @ right
    overlap = _adjoint(left) @ propagated
    check_overlap(overlap, np.linalg.norm(layer, axis=(-2, -1)), left_radius, right_radius)
    sign, logabs = np.linalg.slogdet(overlap)
    if np.any(sign == 0) or np.any(~np.isfinite(logabs)):
        raise FloatingPointError("singular or nonfinite overlap log-determinant in _log_modulus")
    return logabs


def _transition_density(left, right, *, left_radius=None, right_radius=None):
    lh = _adjoint(left)
    ov = lh @ right
    check_overlap(ov, 1.0, left_radius, right_radius)
    if not np.all(np.isfinite(ov)):
        raise FloatingPointError("nonfinite transition overlap matrix")
    density = right @ np.linalg.solve(ov, lh)
    if not np.all(np.isfinite(density)):
        raise FloatingPointError("nonfinite transition density")
    return density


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


def _measurement_summary(samples, weights=None):
    samples = np.asarray(samples, dtype=float)
    sweeps_n, chains_n, _ = samples.shape
    if weights is None:
        w = np.ones((sweeps_n, chains_n), dtype=float)
    else:
        w = np.asarray(weights, dtype=float)
        if w.shape != (sweeps_n, chains_n):
            raise ValueError(f"weights shape {w.shape} != {(sweeps_n, chains_n)}")
        if not np.all(np.isfinite(w)) or np.any(w < 0.0):
            raise ValueError("weights must be finite and nonnegative")

    w_m = np.empty(chains_n, dtype=float)
    w_e = np.empty(chains_n, dtype=np.int64)
    wy_m = np.empty((chains_n, 2), dtype=float)
    wy_e = np.empty((chains_n, 2), dtype=np.int64)
    w_lo_m, w_lo_e = np.empty_like(w_m), np.empty_like(w_e)
    wy_lo_m, wy_lo_e = np.empty_like(wy_m), np.empty_like(wy_e)
    chain_stats = [[None, None] for _ in range(chains_n)]
    sum_u2_norm = (0.0, 0)

    for c in range(chains_n):
        w_c = w[:, c]
        st0 = batch_chain_moments(w_c, samples[:, c, 0])
        st1 = batch_chain_moments(w_c, samples[:, c, 1])
        chain_stats[c][0] = st0
        chain_stats[c][1] = st1
        w_m[c], w_e[c] = st0["W"]
        wy_m[c, 0], wy_e[c, 0] = st0["WY"]
        wy_m[c, 1], wy_e[c, 1] = st1["WY"]
        w_lo_m[c], w_lo_e[c] = st0["W_lo"]
        wy_lo_m[c, 0], wy_lo_e[c, 0] = st0["WY_lo"]
        wy_lo_m[c, 1], wy_lo_e[c, 1] = st1["WY_lo"]
        sum_u2_norm = xf_hypot(sum_u2_norm, st0["sU2"])

    values, means, _, _, se, jk_bias, w_tot, _, _ = xf_weighted_mean_and_loo(
        w_m, w_e, wy_m, wy_e, w_lo=(w_lo_m, w_lo_e), wy_lo=(wy_lo_m, wy_lo_e)
    )

    total_n = sweeps_n * chains_n
    w_bar_xf = xf_div(w_tot, xf_from_float(total_n))
    denom_var_xf = xf_mul(xf_from_float(max(1, total_n - 1)), xf_mul(w_bar_xf, w_bar_xf))
    variances = np.zeros(2, dtype=float)
    ess = np.full(2, np.nan, dtype=float)
    for k in range(2):
        wy_tot_k = xf_sum_1d(wy_m[:, k], wy_e[:, k], lo=(wy_lo_m[:, k], wy_lo_e[:, k]))
        mu_k_xf = xf_div(wy_tot_k, w_tot)
        resid_norm_k = (0.0, 0)
        for c in range(chains_n):
            tr_k, _ = chain_resid_norms(chain_stats[c][k], mu_k_xf)
            resid_norm_k = xf_hypot(resid_norm_k, tr_k)
        var_k_xf = xf_div(xf_mul(resid_norm_k, resid_norm_k), denom_var_xf)
        variances[k] = xf_to_float(var_k_xf)
        if not xf_is_zero(var_k_xf) and np.isfinite(se[k]) and se[k] > 0.0:
            se_k_xf = xf_from_float(se[k])
            ess[k] = xf_to_float(xf_div(var_k_xf, xf_mul(se_k_xf, se_k_xf)))

    if not xf_is_zero(sum_u2_norm):
        ratio_u = xf_div(w_tot, sum_u2_norm)
        rw_ess = xf_to_float(xf_div(xf_mul(ratio_u, ratio_u), xf_from_float(total_n)))
    else:
        rw_ess = 0.0

    result = {"reweight_ess_fraction": rw_ess}
    for i, name in enumerate(("energy", "m2")):
        result[name] = float(values[i])
        result[name + "_se"] = float(se[i])
        result[name + "_jk_bias"] = float(jk_bias[i])
        result[name + "_chain_means"] = [
            (float(v) if np.isfinite(v) else None) for v in means[:, i]
        ]
        result[name + "_ess_estimate"] = (
            float(ess[i])
            if np.isfinite(ess[i]) and ess[i] > 0.0 else None
        )
    return result


def run_chains_raw(
    n, g, theta, slices, warmup, sweeps, chains, rng_or_seed, step,
    method="pcn", backend="banded", *,
    angular=False, multipoles=False, correlator_tau_steps=None,
    measure_every=1, measure_offset=0, n_anchors=1, min_buffer=0, avg_spatial=True,
    auto_tune_step=False, bridge_weight=0.0, bridge_theta0=0.9,
    initial_fields=None, initial_steps=None, return_state=False, timer=None,
    propagator="joint", fss_lmax=None,
):
    """Execute 1 or more chains and return raw per-chain arrays for aggregation/checkpointing."""
    if not isinstance(n, (int, np.integer)) or isinstance(n, bool) or n < 1:
        raise ValueError("require positive integer n >= 1")
    n = int(n)
    if not np.isfinite(g) or not 0 <= g <= 4 or not np.isfinite(theta) or theta <= 0:
        raise ValueError("require n >= 1, 0 <= g <= 4 and finite theta > 0")
    if (
        not isinstance(slices, (int, np.integer)) or isinstance(slices, bool)
        or slices < 2 or slices % 2
        or not isinstance(warmup, (int, np.integer)) or isinstance(warmup, bool) or warmup < 0
        or not isinstance(sweeps, (int, np.integer)) or isinstance(sweeps, bool) or sweeps < 1
        or not isinstance(chains, (int, np.integer)) or isinstance(chains, bool) or chains < 1
    ):
        raise ValueError("require even slices >= 2, warmup >= 0, sweeps >= 1 and chains >= 1")
    slices, warmup, sweeps, chains = int(slices), int(warmup), int(sweeps), int(chains)
    if method not in ("pcn", "mala"):
        raise ValueError("method must be pcn or mala")
    if propagator not in ("joint", "strang4"):
        raise ValueError("propagator must be joint or strang4")
    if fss_lmax is not None and (isinstance(fss_lmax, (bool, np.bool_))
            or not isinstance(fss_lmax, (int, np.integer)) or not 1 <= fss_lmax <= n - 1):
        raise ValueError("fss_lmax must be an integer in [1, n-1]")
    if initial_steps is not None:
        cur_step = np.array(initial_steps, dtype=float, copy=True)
        if cur_step.shape != (chains,):
            raise ValueError(f"initial_steps shape {cur_step.shape} != {(chains,)}")
    else:
        cur_step = np.full(chains, float(step), dtype=float)
    f_tiny = np.finfo(float).tiny
    with np.errstate(over="ignore", under="ignore"):
        step_sq = cur_step ** 2
        half_step_sq = 0.5 * step_sq
        two_step_sq = 2.0 * step_sq
    if (
        not np.all(np.isfinite(cur_step))
        or np.any(cur_step <= 0.0)
        or not np.all(np.isfinite(step_sq))
        or np.any(step_sq < f_tiny)
        or not np.all(np.isfinite(half_step_sq))
        or np.any(half_step_sq < f_tiny)
        or not np.all(np.isfinite(two_step_sq))
        or np.any(two_step_sq <= 0.0)
    ):
        raise ValueError("step must be positive, finite, and have normal float64 square")
    if method == "pcn" and np.any(cur_step > 1.0):
        raise ValueError("pCN step must not exceed 1")
    if not isinstance(measure_every, (int, np.integer)) or isinstance(measure_every, bool) or measure_every < 1:
        raise ValueError("measure_every must be an integer >= 1")
    if not isinstance(measure_offset, (int, np.integer)) or isinstance(measure_offset, bool) or measure_offset < 0:
        raise ValueError("measure_offset must be an integer >= 0")
    measure_every, measure_offset = int(measure_every), int(measure_offset)
    if not np.isfinite(bridge_weight) or bridge_weight < 0.0:
        raise ValueError("bridge_weight must be finite and >= 0")
    if not np.isfinite(bridge_theta0) or bridge_theta0 <= 0.0:
        raise ValueError("bridge_theta0 must be finite and > 0")
    if method == "mala":
        from .mala import propose

    start = perf_counter()
    rng = rng_or_seed if isinstance(rng_or_seed, np.random.Generator) else np.random.default_rng(rng_or_seed)
    dt = theta / slices
    mid = slices // 2
    tune_end = int(0.6 * warmup) if (auto_tune_step and warmup >= 20) else 0
    target_acc = 0.57 if method == "mala" else 0.45
    bridged = float(bridge_weight) > 0.0
    bridges = _make_unitary_bridges(n, bridge_theta0) if bridged else None
    # Subtract log(len(bridges)) after log(bridge_weight) to prevent subnormal halving underflow
    log_ck = float(np.log(float(bridge_weight)) - np.log(float(len(bridges)))) if bridged else -np.inf
    # Preserve exact physical w(X) = |D|^2 / W_tilde in (0, 1] for all ordinary bridge_weight;
    # apply a recorded constant log-shift only for extreme bridge_weight > 1e100 where
    # exp(f0 - ft) would otherwise underflow to subnormal/zero.
    log_w_shift = _bridge_weight_log_scale(bridge_weight)

    def _init():
        if propagator == "strang4" and backend in ("dense", "banded"):
            from .banded import Strang4Channels
            from .contact_measure import ContactMeasurement
            ch, meas = Strang4Channels(n, g, dt), ContactMeasurement(n, g)
        elif backend == "dense":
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
        lyrs = np.stack([ch.assemble_layer(layer) for layer in flds])
        tr = _trial(n, chains)
        lft, lsl, br_l = _left_bases_and_scales(lyrs, tr, bridges)
        return ch, meas, flds, lyrs, tr, lft, lsl, br_l

    if timer is not None:
        with timer.phase("init"):
            channels, measure, fields, layers, trial, left, ls_left, bridge_lefts = _init()
    else:
        channels, measure, fields, layers, trial, left, ls_left, bridge_lefts = _init()

    samples = np.empty((sweeps, chains, 2), dtype=float)
    weights_arr = np.empty((sweeps, chains), dtype=float)
    angular_samples = None
    if angular:
        from .angular import angular_qmc
        angular_samples = np.empty((sweeps, chains, 2), dtype=float)

    multipole_samples = None
    if multipoles:
        from .angular import multipole_qmc
        multipole_samples = np.empty((sweeps, chains, 6), dtype=float)

    corr_acc = None
    fss_raw = None
    if fss_lmax is not None:
        from .angular import fss_samples
        fss_raw = np.empty((sweeps, chains, 3 * (fss_lmax + 1) + 1), dtype=float)
    if correlator_tau_steps is not None and len(correlator_tau_steps) > 0:
        from .correlators import CorrelatorAccumulator
        corr_acc = CorrelatorAccumulator(
            n, g, slices, dt, correlator_tau_steps,
            n_anchors=n_anchors, min_buffer=min_buffer, avg_spatial=avg_spatial,
        )

    accepts = np.zeros(chains, dtype=int)

    for sweep in range(warmup + sweeps):
        memory = np.sqrt(np.maximum(0.0, 1.0 - cur_step ** 2))[:, None] if method == "pcn" else None
        transport = FrameTransport(trial)
        right = trial
        ls_right = np.zeros(chains, dtype=float)
        bridge_rights = None
        sw_acc = np.zeros(chains, dtype=int)
        record_corr_this_sweep = (
            corr_acc is not None
            and sweep >= warmup
            and ((sweep - warmup + measure_offset) % measure_every == 0)
        )
        if record_corr_this_sweep:
            q_up_list = _BackwardFrames(0, transport)
            t_up_list = []

        for t in range(slices):
            if bridged and t == mid:
                bridge_transports = [transport.rotated(u) for u in bridges]
                bridge_rights = [[branch.q, ls_right.copy()] for branch in bridge_transports]

            bridge_terms = None
            if bridged:
                if t < mid:
                    bridge_terms = [
                        (lfb[t + 1], right, 2.0 * (llb[t + 1] - ls_left[t + 1]) + log_ck,
                         lfb.radii[t + 1], transport.radius)
                        for lfb, llb in bridge_lefts
                    ]
                else:
                    bridge_terms = [
                        (left[t + 1], rb, 2.0 * (lrb - ls_right) + log_ck,
                         left.radii[t + 1], branch.radius)
                        for (rb, lrb), branch in zip(bridge_rights, bridge_transports)
                    ]

            if method == "pcn":
                proposal = memory * fields[t] + cur_step[:, None] * rng.normal(size=fields[t].shape)
                if timer is not None:
                    if propagator == "strang4":
                        with timer.phase("expm"):
                            new_layer = channels.assemble_layer(proposal)
                    else:
                        with timer.phase("assemble"):
                            arg = channels.assemble(proposal)
                        with timer.phase("expm"):
                            new_layer = _batched_expm(arg)
                    with timer.phase("pcn_weight"):
                        old_ell0, old_tot, _ = eval_bridged_log_weights_and_drift(
                            fields[t], channels, left[t + 1], right, layers[t],
                            bridge_terms=bridge_terms, want_drift=False,
                            left_radius=left.radii[t + 1], right_radius=transport.radius,
                        )
                        new_ell0, new_tot, _ = eval_bridged_log_weights_and_drift(
                            proposal, channels, left[t + 1], right, new_layer,
                            bridge_terms=bridge_terms, want_drift=False,
                            left_radius=left.radii[t + 1], right_radius=transport.radius,
                        )
                else:
                    new_layer = channels.assemble_layer(proposal)
                    old_ell0, old_tot, _ = eval_bridged_log_weights_and_drift(
                        fields[t], channels, left[t + 1], right, layers[t],
                        bridge_terms=bridge_terms, want_drift=False,
                        left_radius=left.radii[t + 1], right_radius=transport.radius,
                    )
                    new_ell0, new_tot, _ = eval_bridged_log_weights_and_drift(
                        proposal, channels, left[t + 1], right, new_layer,
                        bridge_terms=bridge_terms, want_drift=False,
                        left_radius=left.radii[t + 1], right_radius=transport.radius,
                    )
                correction = 0.0
            else:
                proposal, new_layer, correction, (old_ell0, old_tot), (new_ell0, new_tot) = propose(
                    fields[t], channels, left[t + 1], right, layers[t], cur_step, rng,
                    timer=timer, bridge_terms=bridge_terms, return_log_weights=True,
                    left_radius=left.radii[t + 1], right_radius=transport.radius,
                )

            if not np.isfinite(old_tot).all():
                raise FloatingPointError("singular or nonfinite current trial overlap")
            if np.isnan(new_tot).any() or np.isposinf(new_tot).any():
                raise FloatingPointError("nonfinite proposal target log weight")
            log_ratio = (new_tot - old_tot) + correction
            if np.isnan(log_ratio).any() or np.isposinf(log_ratio).any():
                raise FloatingPointError("nonfinite proposal log ratio")
            accepted = np.log(rng.random(chains)) < log_ratio
            fields[t, accepted] = proposal[accepted]
            layers[t, accepted] = new_layer[accepted]
            if sweep >= warmup:
                accepts += accepted
            elif sweep < tune_end:
                sw_acc += accepted.astype(int)

            if t == slices - 1:
                if bridged:
                    f0 = np.where(accepted, new_ell0, old_ell0)
                    ft = np.where(accepted, new_tot, old_tot)
                    if not (np.all(np.isfinite(f0)) and np.all(np.isfinite(ft))):
                        raise FloatingPointError("nonfinite final log importance weight")
                    with np.errstate(over="ignore", under="ignore"):
                        w_sweep = np.exp((f0 - ft) + log_w_shift)
                    if not np.all(np.isfinite(w_sweep)) or np.any(w_sweep < np.finfo(float).tiny):
                        raise FloatingPointError("reweighting factor underflowed to subnormal/zero or overflowed float64")
                else:
                    w_sweep = np.ones(chains, dtype=float)

            with timer.phase("qr_right") if timer is not None else nullcontext():
                q_next, r_next, scale = transport.advance(layers[t])
                if bridged and t >= mid:
                    for branch, entry in zip(bridge_transports, bridge_rights):
                        entry[0], _, branch_scale = branch.advance(layers[t])
                        entry[1] = entry[1] + branch_scale
            right = q_next
            ls_right = ls_right + scale
            if record_corr_this_sweep:
                q_up_list.append(q_next)
                q_up_list.radii.append(transport.radius)
                t_up_list.append(r_next)
            if t + 1 == mid:
                midpoint_right = right
                midpoint_radius = transport.radius
                midpoint_ls_right = ls_right.copy()

        def _verify_cross_slice():
            check_overlap(_adjoint(left[mid]) @ midpoint_right, 1.0,
                          left.radii[mid], midpoint_radius)
            check_overlap(_adjoint(trial) @ right, 1.0, 0.0, transport.radius)
            check_overlap(_adjoint(left[0]) @ trial, 1.0, left.radii[0], 0.0)
            _, ld_mid_ov = np.linalg.slogdet(_adjoint(left[mid]) @ midpoint_right)
            _, ld_end_ov = np.linalg.slogdet(_adjoint(trial) @ right)
            _, ld_zero_ov = np.linalg.slogdet(_adjoint(left[0]) @ trial)
            ld_mid = midpoint_ls_right + ls_left[mid] + ld_mid_ov
            ld_end = ls_right + ld_end_ov
            ld_zero = ls_left[0] + ld_zero_ov
            cross_err = np.maximum(np.abs(ld_mid - ld_end), np.abs(ld_mid - ld_zero))
            tolerance = np.minimum(1e-2, 64 * np.finfo(float).eps *
                                   (n * slices + np.abs(ld_mid)))
            if not np.all(np.isfinite(cross_err)) or np.any(cross_err > tolerance):
                raise FloatingPointError(
                    f"cross-slice determinant inconsistency {float(np.max(cross_err)):.3e} exceeds tolerance"
                )

        with timer.phase("qr_left") if timer is not None else nullcontext():
            left, ls_left, bridge_lefts = _left_bases_and_scales(layers, trial, bridges)
            _verify_cross_slice()

        # Independent per-chain Robbins-Monro step adaptation strictly within first 60% of warmup
        if sweep < tune_end:
            acc_rate = sw_acc / float(slices)
            gain = 0.35 / np.sqrt(sweep + 4.0)
            log_step = np.log(cur_step) + gain * (acc_rate - target_acc)
            hi_lim = 0.995 if method == "pcn" else 2.5
            cur_step = np.clip(np.exp(log_step), 0.03, hi_lim)

        if sweep >= warmup:
            idx = sweep - warmup
            if timer is not None:
                with timer.phase("equal_measure"):
                    density = _transition_density(left[mid], midpoint_right,
                                              left_radius=left.radii[mid], right_radius=midpoint_radius)
                    obs_cur = measure(density)
                    ang_cur = angular_qmc(density) if angular else None
                    mp_cur = multipole_qmc(density, avg_spatial=avg_spatial) if multipoles else None
            else:
                density = _transition_density(left[mid], midpoint_right,
                                              left_radius=left.radii[mid], right_radius=midpoint_radius)
                obs_cur = measure(density)
                ang_cur = angular_qmc(density) if angular else None
                mp_cur = multipole_qmc(density, avg_spatial=avg_spatial) if multipoles else None

            if not np.all(np.isfinite(obs_cur)):
                raise FloatingPointError("nonfinite midpoint measurement")
            if angular and not np.all(np.isfinite(ang_cur)):
                raise FloatingPointError("nonfinite angular measurement")
            if multipoles and not np.all(np.isfinite(mp_cur)):
                raise FloatingPointError("nonfinite multipole measurement")

            samples[idx] = obs_cur
            weights_arr[idx] = w_sweep
            if angular:
                angular_samples[idx] = ang_cur
            if multipoles:
                multipole_samples[idx] = mp_cur
            if fss_raw is not None:
                fss_raw[idx] = fss_samples(density, lmax=fss_lmax, avg_spatial=avg_spatial)
                if not np.isfinite(fss_raw[idx]).all():
                    raise FloatingPointError("nonfinite FSS midpoint measurement")

            if record_corr_this_sweep:
                corr_acc.accumulate(
                    layers, left_up=left, right_qr_up=(q_up_list, t_up_list),
                    weights=w_sweep, timer=timer,
                )

    out = {
        "samples": samples,
        "weights": weights_arr,
        "angular_samples": angular_samples,
        "multipole_samples": multipole_samples,
        "correlator_data": (
            corr_acc.export_chain_means()
            if (corr_acc is not None and corr_acc.count > 0) else None
        ),
        "accepts": accepts,
        "tuned_step": float(np.mean(cur_step)),
        "tuned_step_by_chain": cur_step.copy(),
        "bridge_weight": float(bridge_weight),
        "bridge_theta0": float(bridge_theta0),
        "weight_log_scale": float(log_w_shift),
        "wall_seconds": perf_counter() - start,
    }
    if return_state:
        out["final_fields"] = fields
        out["rng_state"] = rng.bit_generator.state
    if propagator != "joint":
        out["propagator"] = propagator
    if fss_raw is not None:
        out["fss_samples"] = fss_raw
        out["fss_lmax"] = int(fss_lmax)
    return out


def run(
    n, g, theta, slices, warmup, sweeps, chains, seed, step, method="pcn", backend="banded",
    *, angular=False, multipoles=False, correlator_tau_steps=None,
    measure_every=1, n_anchors=1, min_buffer=0, avg_spatial=True,
    auto_tune_step=False, bridge_weight=0.0, bridge_theta0=0.9, timer=None,
    propagator="joint", fss_lmax=None,
):
    """Run independent chains and return midpoint means with between-chain SE."""
    if not isinstance(chains, (int, np.integer)) or isinstance(chains, bool) or chains < 2:
        raise ValueError("require even slices >= 2, warmup >= 0, sweeps >= 1 and chains >= 2")
    raw = run_chains_raw(
        n, g, theta, slices, warmup, sweeps, chains, seed, step,
        method=method, backend=backend, angular=angular, multipoles=multipoles,
        correlator_tau_steps=correlator_tau_steps, measure_every=measure_every,
        n_anchors=n_anchors, min_buffer=min_buffer, avg_spatial=avg_spatial,
        auto_tune_step=auto_tune_step, bridge_weight=bridge_weight,
        bridge_theta0=bridge_theta0, timer=timer,
        propagator=propagator, fss_lmax=fss_lmax,
    )
    samples = raw["samples"]
    weights = raw["weights"]
    result = dict(
        n=int(n), g=float(g), theta=float(theta), slices=int(slices), dt=float(theta / slices),
        warmup=int(warmup), sweeps=int(sweeps), chains=int(chains), seed=seed,
        step=float(step), tuned_step=raw["tuned_step"],
        tuned_step_by_chain=raw["tuned_step_by_chain"].tolist(),
        method=method, backend=backend,
        bridge_weight=float(bridge_weight),
        bridge_theta0=float(bridge_theta0),
        acceptance=float(raw["accepts"].mean() / (sweeps * slices)),
        acceptance_by_chain=(raw["accepts"] / (sweeps * slices)).tolist(),
        wall_seconds=raw["wall_seconds"],
        **_measurement_summary(samples, weights=weights),
    )
    if angular:
        from .angular import summarize_angular
        result.update(summarize_angular(raw["angular_samples"], weights=weights))
    if multipoles:
        from .angular import summarize_multipoles
        result["multipoles"] = summarize_multipoles(raw["multipole_samples"], weights=weights)
    if correlator_tau_steps is not None and len(correlator_tau_steps) > 0:
        if raw["correlator_data"] is None:
            raise ValueError("no correlator measurements accumulated")
        from .correlators import summarize_correlators
        result["correlators"] = summarize_correlators(
            raw["correlator_data"],
            deterministic_weights=(float(bridge_weight) == 0.0),
        )
    if timer is not None:
        result["phase_timings"] = timer.to_dict()
    if propagator != "joint":
        result["propagator"] = propagator
    if fss_lmax is not None:
        from .angular import summarize_fss
        result["fss_lmax"] = int(fss_lmax)
        result["fss"] = summarize_fss(raw["fss_samples"], lmax=fss_lmax, weights=weights)
        result["fss_chain_means"] = result["fss"]["fss_chain_means"]
    return result
