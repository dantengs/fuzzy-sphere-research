"""Two-layer equal-time and unequal-time Wick observables for fuzzy-sphere 3D Ising.

Reuses dqcp_v2.correlators.bilinear_one_point and adds exact 2-layer cumulant
contractions for <M^2>, <M^4> (8-fermion Binder cumulant), spherical two-point
correlator proxy Delta_sigma^proxy [arXiv:2310.19880 Eqs. (19)-(20)], equal-time
Hamiltonian expectation, and unequal-time multipole correlators.
"""

from __future__ import annotations

import numpy as np
from scipy.special import eval_legendre
from dqcp_v2.correlators import bilinear_one_point
from .stabilization import unequal_time_greens_general_many


def bilinear_moments_2layer(operator_1layer, density):
    """Exact 2-layer moments <O>, <O^2>, <O^4> on a fixed auxiliary-field path.

    derived from the single-layer free-fermion cumulant generating function
    ln det(I + D (exp(eta A) - I)), multiplied by 2 for two independent
    identical layers. Works for any 2N x 2N matrix A and transition projector D.
    """
    a = np.asarray(operator_1layer, dtype=np.complex128)
    d = np.asarray(density, dtype=np.complex128)
    if a.ndim != 2 or a.shape[0] != a.shape[1] or d.shape[-2:] != a.shape:
        raise ValueError("incompatible operator_1layer and density shapes")

    a2 = a @ a
    a3 = a2 @ a
    a4 = a2 @ a2

    da1 = d @ a
    da2 = d @ a2
    da3 = d @ a3
    da4 = d @ a4

    p2 = da1 @ da1
    p3 = p2 @ da1
    p4 = p2 @ p2

    def tr(mat):
        return np.trace(mat, axis1=-2, axis2=-1)

    k1_1 = tr(da1)
    k2_1 = tr(da2) - tr(p2)
    k3_1 = tr(da3) - 3.0 * tr(da1 @ da2) + 2.0 * tr(p3)
    k4_1 = (
        tr(da4)
        - 4.0 * tr(da1 @ da3)
        - 3.0 * tr(da2 @ da2)
        + 12.0 * tr(p2 @ da2)
        - 6.0 * tr(p4)
    )

    k1 = 2.0 * k1_1
    k2 = 2.0 * k2_1
    k3 = 2.0 * k3_1
    k4 = 2.0 * k4_1

    m1 = k1
    m2 = k2 + k1 * k1
    m4 = k4 + 4.0 * k3 * k1 + 3.0 * (k2 * k2) + 6.0 * k2 * (k1 * k1) + (k1 ** 4)
    return {"m1": m1, "m2": m2, "m4": m4}


def two_layer_bilinear_two_point(
    op_late_dag, op_early, density_late, density_early, particle_21, hole_12, *, layer_triplet=False
):
    """Evaluate <(O_late)^dag(t2) O_early(t1)>_X across 2 identical layers."""
    mu2 = bilinear_one_point(op_late_dag, density_late)
    mu1 = bilinear_one_point(op_early, density_early)
    conn1 = np.einsum(
        "ij,...jk,kl,...li->...",
        op_late_dag,
        particle_21,
        op_early,
        hole_12,
        optimize=True,
    )
    if layer_triplet:
        return 2.0 * conn1
    return 4.0 * mu2 * mu1 + 2.0 * conn1


def equal_time_energy_2layer(model, density):
    """Exact 2-layer equal-time expectation <H>_X of arXiv:2310.19880 Eq. (11)."""
    d = np.asarray(density, dtype=np.complex128)
    dim = model.dim_layer
    eye = np.eye(dim, dtype=np.complex128)
    p_hole = d
    g_part = eye - d

    total = np.full(d.shape[:-2], model.e_const_00, dtype=np.complex128)
    for idx, (ell, m) in enumerate(model.labels):
        u_l = model.u_ell[ell]
        if u_l == 0.0:
            continue
        if ell > 0:
            b0 = model.single_layer_multipole("0", ell, m)
            total = total + u_l * two_layer_bilinear_two_point(
                b0.conj().T, b0, d, d, g_part, p_hole
            )
        bz = model.single_layer_multipole("z", ell, m)
        total = total - u_l * two_layer_bilinear_two_point(
            bz.conj().T, bz, d, d, g_part, p_hole
        )

    total = total + 2.0 * model.h * bilinear_one_point(model.transverse_x_layer, d)
    return total


def equal_time_observables(model, density, *, include_energy=False):
    """Compute <M>, <M^2>, <M^4>, <n^z_{l,0}^2>, <n^x_{l,0}>, <n^x_{l,0}^2>, <n^0_{2,0}^2>."""
    d = np.asarray(density, dtype=np.complex128)
    eye = np.eye(model.dim_layer, dtype=np.complex128)
    g_part = eye - d

    mag = bilinear_moments_2layer(model.mag_z_layer, d)
    batch_shape = d.shape[:-2]

    nz_sq = np.empty(batch_shape + (model.n,), dtype=np.complex128)
    for ell in range(model.n):
        bz = model.single_layer_multipole("z", ell, 0)
        nz_sq[..., ell] = two_layer_bilinear_two_point(bz, bz, d, d, g_part, d)

    max_l_spec = min(model.n, 3)
    nx_one = np.empty(batch_shape + (max_l_spec,), dtype=np.complex128)
    nx_sq = np.empty(batch_shape + (max_l_spec,), dtype=np.complex128)
    for ell in range(max_l_spec):
        bx = model.single_layer_multipole("x", ell, 0)
        nx_one[..., ell] = 2.0 * bilinear_one_point(bx, d)
        nx_sq[..., ell] = two_layer_bilinear_two_point(bx, bx, d, d, g_part, d)

    if model.n >= 3:
        b0_2 = model.single_layer_multipole("0", 2, 0)
        n0_20_sq = two_layer_bilinear_two_point(b0_2, b0_2, d, d, g_part, d)
    else:
        n0_20_sq = np.zeros(batch_shape, dtype=np.complex128)

    out = {
        "m1": mag["m1"],
        "m2": mag["m2"],
        "m4": mag["m4"],
        "nz_l0_sq": nz_sq,
        "nx_l0_one": nx_one,
        "nx_l0_sq": nx_sq,
        "n0_20_sq": n0_20_sq,
    }
    if include_energy:
        out["energy"] = equal_time_energy_2layer(model, d)
    return out


def delta_sigma_proxy_from_cl(cl):
    """Closed-form Delta_sigma^proxy = 2 f''(pi) / f(pi) [arXiv:2310.19880 Eq. (20)]."""
    c = np.asarray(cl, dtype=np.float64)
    n = c.shape[-1]
    ell = np.arange(n, dtype=np.float64)
    signs = np.where((np.arange(n) % 2) != 0, -1.0, 1.0)
    w_denom = (2.0 * ell + 1.0) * signs
    w_numer = (2.0 * ell + 1.0) * (-signs) * ell * (ell + 1.0)
    denom = c @ w_denom
    numer = c @ w_numer
    return numer / denom


def angular_correlator_f_theta(cl, thetas):
    """Evaluate f(theta) = sum_{l=0}^{2s} ((2l+1)/(4*pi)) P_l(cos theta) <n^z_{l,0}^2> [Eq. (19)]."""
    c = np.asarray(cl, dtype=np.float64)
    th = np.asarray(thetas, dtype=np.float64)
    n = c.shape[-1]
    ell = np.arange(n, dtype=np.float64)
    p_lt = eval_legendre(ell[:, None], np.cos(th)[None, :])
    weights = ((2.0 * ell + 1.0) / (4.0 * np.pi))[:, None] * p_lt
    return c @ weights


def spectrum_channel_specs(model):
    """Return ordered list of (name, single_layer_matrix_2Nx2N, is_layer_triplet)."""
    specs = []
    for ell in range(min(model.n, 3)):
        specs.append((f"nz_{ell}0", model.single_layer_multipole("z", ell, 0), False))
    for ell in range(min(model.n, 3)):
        specs.append((f"nx_{ell}0", model.single_layer_multipole("x", ell, 0), False))
    for ell in range(1, min(model.n, 3)):
        specs.append((f"n0_{ell}0", model.single_layer_multipole("0", ell, 0), False))
    # Layer-triplet control channels from Appendix C (sigma^z tau^z, sigma^x tau^z at l=0)
    specs.append(("triplet_z_00", model.single_layer_multipole("z", 0, 0), True))
    specs.append(("triplet_x_00", model.single_layer_multipole("x", 0, 0), True))
    return tuple(specs)


def measure_unequal_time_spectrum(model, layers, dual_layers, pairs):
    """Evaluate unequal-time correlators <O(t2) O(t1)>_X and endpoint <O(t)>_X."""
    shared = unequal_time_greens_general_many(
        layers, dual_layers, model.trial, model.trial_perp, pairs
    )
    specs = spectrum_channel_specs(model)
    n_chains = layers.shape[1]
    n_pairs = len(pairs)
    n_ops = len(specs)

    two = np.empty((n_chains, n_pairs, n_ops), dtype=np.complex128)
    early_one = np.empty((n_chains, n_pairs, n_ops), dtype=np.complex128)
    late_one = np.empty((n_chains, n_pairs, n_ops), dtype=np.complex128)

    for p_idx, g in enumerate(shared["pairs"]):
        d1 = g["density_t1"]
        d2 = g["density_t2"]
        g21 = g["G_t2_t1"]
        h12 = g["H_t1_t2"]
        for o_idx, (_name, op_mat, is_triplet) in enumerate(specs):
            two[:, p_idx, o_idx] = two_layer_bilinear_two_point(
                op_mat.conj().T, op_mat, d2, d1, g21, h12, layer_triplet=is_triplet
            )
            if is_triplet:
                early_one[:, p_idx, o_idx] = 0.0
                late_one[:, p_idx, o_idx] = 0.0
            else:
                early_one[:, p_idx, o_idx] = 2.0 * bilinear_one_point(op_mat, d1)
                late_one[:, p_idx, o_idx] = 2.0 * bilinear_one_point(op_mat.conj().T, d2)

    return {
        "channel_names": tuple(s[0] for s in specs),
        "pairs": tuple(pairs),
        "two_point": two,
        "early_one": early_one,
        "late_one": late_one,
        "midpoint_density": shared["densities"][len(layers) // 2],
        "log_weight": shared["log_weight"],
        "phase_2layer": shared["phase_2layer"],
        "max_condition": shared["diagnostics"].max_condition,
    }
