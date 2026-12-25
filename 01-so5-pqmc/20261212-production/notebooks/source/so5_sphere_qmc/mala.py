"""Metropolis-adjusted whole-layer Langevin proposal for a positive projector."""

import numpy as np
from scipy.linalg import expm, expm_frechet

from .stabilization import check_overlap


def _batched_expm(arr):
    """Matrix exponential supporting batched (..., d, d) arrays across SciPy versions."""
    arr = np.asarray(arr)
    if arr.ndim <= 2:
        return expm(arr)
    try:
        return expm(arr)
    except ValueError:
        flat = arr.reshape((-1,) + arr.shape[-2:])
        return np.stack([expm(m) for m in flat], axis=0).reshape(arr.shape)


def determinant_force(fields, channels, left, right, layers, *, exact=False):
    """Gradient of log |D|^2, or its inexpensive endpoint approximation.

    D = det(L^dag exp(A) R). The trace pairing below is bilinear (no conjugation
    on generators). For the exact derivative, use the adjoint Frechet action
    once per chain, then contract against every field direction.
    """
    adj_left = left.conj().swapaxes(-1, -2)
    propagated = layers @ right
    overlap = adj_left @ propagated
    if not np.all(np.isfinite(overlap)):
        raise FloatingPointError("nonfinite overlap matrix in determinant_force")
    sign, logabs = np.linalg.slogdet(overlap)
    if np.any((sign != 0) & (~np.isfinite(logabs))):
        raise FloatingPointError("nonfinite overlap log-determinant in determinant_force")
    nonzero = sign != 0
    if np.any(nonzero):
        scale = (np.linalg.norm(left[nonzero], axis=(-2, -1)) *
                 np.linalg.norm(layers[nonzero], axis=(-2, -1)) *
                 np.linalg.norm(right[nonzero], axis=(-2, -1)))
        check_overlap(overlap[nonzero], scale)
    return _force_from_overlap(fields, channels, right, adj_left, propagated,
                               overlap, nonzero, exact)


def _force_from_overlap(fields, channels, right, adj_left, propagated, overlap, nonzero, exact):
    kernels = np.zeros((len(fields), right.shape[-2], right.shape[-2]), dtype=overlap.dtype)
    if np.any(nonzero):
        solved = np.linalg.solve(overlap[nonzero], adj_left[nonzero])
        if not np.all(np.isfinite(solved)):
            raise FloatingPointError("overflow in overlap solve inside determinant_force")
        if exact:
            arguments = channels.assemble(fields[nonzero])
            seeds = right[nonzero] @ solved
            kernels[nonzero] = np.stack([
                expm_frechet(a, seed, compute_expm=False) for a, seed in zip(arguments, seeds)
            ])
        else:
            kernels[nonzero] = propagated[nonzero] @ solved
        if not np.all(np.isfinite(kernels[nonzero])):
            raise FloatingPointError("nonfinite force kernel in determinant_force")
    force = 2 * channels.traces(kernels).real
    if not np.all(np.isfinite(force)):
        raise FloatingPointError("nonfinite determinant force")
    return force


def eval_bridged_log_weights_and_drift(
    fields, channels, left, right, layers, *, bridge_terms=None, want_drift=True
):
    """Evaluate (ell0, log_total_weight, drift) for bare or unitary-bridged target.

    Target weight relative to slice-constant QR scales is:
        W_rel(B_t) = |det(L^H B_t R)|^2 + sum_b exp(log_pref_b) * |det(L_b^H B_t R_b)|^2,
    where each bridge term contains its two frames and log prefactor. The
    sampler also supplies the sum of the frames' angular error budgets.

    Only exact singular finite overlaps (slogdet.sign == 0) map to -inf;
    numerical overflow or nonfinite arrays raise FloatingPointError instead of
    silently dropping mixture components.
    """
    if not np.all(np.isfinite(layers)):
        raise FloatingPointError("nonfinite layer exponential in target evaluation")
    adj0 = left.conj().swapaxes(-1, -2)
    propagated = layers @ right
    ov0 = adj0 @ propagated
    if not np.all(np.isfinite(ov0)):
        raise FloatingPointError("nonfinite bare overlap matrix")
    # Left and right are orthonormal environments. Measure the absolute
    # distance to a singular cut before taking either logdet or its force.
    layer_norm = np.linalg.norm(layers, axis=(-2, -1))
    check_overlap(ov0, layer_norm)
    s0, la0 = np.linalg.slogdet(ov0)
    if np.any(s0 == 0) or np.any(~np.isfinite(la0)):
        raise FloatingPointError("singular or nonfinite bare overlap determinant")
    ell0 = 2.0 * la0

    if not bridge_terms:
        if not want_drift:
            return ell0, ell0, None
        drift = _force_from_overlap(fields, channels, right, adj0, propagated, ov0, s0 != 0, False) - fields
        return ell0, ell0, drift

    ells = [ell0]
    components = [(right, adj0, propagated, ov0, s0)]
    for lb, rb, log_pref, *frame_errors in bridge_terms:
        log_pref = np.asarray(log_pref, dtype=float)
        if not np.all(np.isfinite(log_pref)):
            raise FloatingPointError("nonfinite bridge scale prefactor")
        br = layers @ rb
        adj_b = lb.conj().swapaxes(-1, -2)
        ov_b = adj_b @ br
        if not np.all(np.isfinite(ov_b)):
            raise FloatingPointError("nonfinite bridge overlap matrix")
        sigma = np.linalg.svd(ov_b, compute_uv=False)
        scale = layer_norm
        eps = np.finfo(float).eps
        near_node = sigma[:, -1] <= np.sqrt(eps) * scale
        if np.any(near_node):
            # A bridge, unlike the bare component, can have a true node.
            # Weyl bounds every perturbed singular value by s_i + delta.
            # Their product bounds |det|, the first n-1 bound ||adj(O)||.
            # Only accept an unresolved node when its possible weight and
            # endpoint-force numerator are both negligible vs. the bare target.
            n = ov_b.shape[-1]
            frame_error = np.broadcast_to(frame_errors[0] if frame_errors else 0.0, ell0.shape)
            e = frame_error[near_node]
            delta = (32 * n * eps + e + e**2) * scale[near_node]
            with np.errstate(divide="ignore"):
                upper = np.log(sigma[near_node] + delta[:, None])
                det = upper.sum(axis=1)
                cofactor = upper[:, :-1].sum(axis=1)
                offset = np.broadcast_to(log_pref, ell0.shape)[near_node] - ell0[near_node]
                weight_bound = offset + 2 * det
                force_bound = -np.inf
                if want_drift:
                    force_bound = (offset + det + cofactor +
                                   np.log(2 * n * scale[near_node] * channels.generator_norm_bound))
            if (np.any(weight_bound > np.log(eps)) or
                    np.any(force_bound > 0.5 * np.log(eps))):
                raise FloatingPointError("unresolved bridge overlap contributes to the mixture")
        sb, lab = np.linalg.slogdet(ov_b)
        if np.any((sb != 0) & (~np.isfinite(lab))):
            raise FloatingPointError("nonfinite bridge overlap log-determinant")
        ell_b = np.where(sb != 0, 2.0 * lab + log_pref, -np.inf)
        ells.append(ell_b)
        components.append((rb, adj_b, br, ov_b, sb))

    ells_arr = np.stack(ells, axis=0)
    m_max = np.max(ells_arr, axis=0)
    finite_max = np.isfinite(m_max)
    safe_m = np.where(finite_max, m_max, 0.0)
    sum_exp = np.sum(np.exp(ells_arr - safe_m[None, :]), axis=0)
    lse = np.where(finite_max, safe_m + np.log(np.where(finite_max, sum_exp, 1.0)), -np.inf)

    if not want_drift:
        return ell0, lse, None

    safe_lse = np.where(finite_max, lse, 0.0)
    pis = np.where(finite_max[None, :], np.exp(ells_arr - safe_lse[None, :]), 0.0)
    force = np.zeros_like(fields)
    # Evaluate each component strictly on chains with strictly positive mixture weight
    # so an inactive/underflowed bridge cannot overflow and poison the batch with 0 * NaN.
    for idx, (rb, adj_b, br, overlap, sign) in enumerate(components):
        active = pis[idx] > 0.0
        if np.any(active):
            force[active] += pis[idx, active, None] * _force_from_overlap(
                fields[active], channels, rb[active], adj_b[active], br[active],
                overlap[active], sign[active] != 0, False,
            )
    return ell0, lse, force - fields


def propose(
    fields, channels, left, right, old_layers, step, rng, *,
    timer=None, bridge_terms=None, return_log_weights=False,
):
    """Return candidate, propagator and Gaussian-prior/proposal log correction.

    Accepts either a scalar step or a 1D per-chain array of length len(fields).
    """
    step_arr = np.broadcast_to(np.asarray(step, dtype=float), (len(fields),))
    if not np.all(np.isfinite(step_arr)) or np.any(step_arr <= 0.0):
        raise ValueError("MALA step must be positive and finite")
    f_tiny = np.finfo(float).tiny
    with np.errstate(over="ignore", under="ignore"):
        step_sq = step_arr ** 2
        half_step_sq = 0.5 * step_sq
        two_step_sq = 2.0 * step_sq
    if (
        not np.all(np.isfinite(step_sq))
        or np.any(step_sq < f_tiny)
        or not np.all(np.isfinite(half_step_sq))
        or np.any(half_step_sq < f_tiny)
        or not np.all(np.isfinite(two_step_sq))
        or np.any(two_step_sq <= 0.0)
    ):
        raise ValueError("MALA step^2 underflows, is subnormal, or overflows float64")
    half_var = half_step_sq[:, None]

    if timer is None:
        old_ell0, old_tot, old_drift = eval_bridged_log_weights_and_drift(
            fields, channels, left, right, old_layers, bridge_terms=bridge_terms, want_drift=True
        )
        forward = step_arr[:, None] * rng.standard_normal(fields.shape)
        candidate = fields + half_var * old_drift + forward
        layers = _batched_expm(channels.assemble(candidate))
        new_ell0, new_tot, new_drift = eval_bridged_log_weights_and_drift(
            candidate, channels, left, right, layers, bridge_terms=bridge_terms, want_drift=True
        )
    else:
        with timer.phase("mala_drift"):
            old_ell0, old_tot, old_drift = eval_bridged_log_weights_and_drift(
                fields, channels, left, right, old_layers, bridge_terms=bridge_terms, want_drift=True
            )
        forward = step_arr[:, None] * rng.standard_normal(fields.shape)
        candidate = fields + half_var * old_drift + forward
        with timer.phase("assemble"):
            arg = channels.assemble(candidate)
        with timer.phase("expm"):
            layers = _batched_expm(arg)
        with timer.phase("mala_drift"):
            new_ell0, new_tot, new_drift = eval_bridged_log_weights_and_drift(
                candidate, channels, left, right, layers, bridge_terms=bridge_terms, want_drift=True
            )
    reverse = fields - candidate - half_var * new_drift
    log_prior = 0.5 * np.sum(fields ** 2 - candidate ** 2, axis=1)
    log_reverse_forward = np.sum(forward ** 2 - reverse ** 2, axis=1) / (2.0 * step_sq)
    correction = log_prior + log_reverse_forward
    if return_log_weights:
        return candidate, layers, correction, (old_ell0, old_tot), (new_ell0, new_tot)
    return candidate, layers, correction
