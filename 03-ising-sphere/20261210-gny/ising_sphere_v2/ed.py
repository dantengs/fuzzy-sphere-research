"""Exact many-body Fock-space reference for the spherical chiral Ising model.

Supports n_cut = 1 (N_0 = 2, D = 4, dim = 6) and n_cut = 2 (N_0 = 6, D = 12,
dim = 924), reproducing the exact-diagonalization benchmark in Fig. S1 of
Liao & Meng, arXiv:2611.37075 (E = -10.021432, S_0 = 0.849332 at N_0 = 6,
g = 15.1, t_proj = 0.6).
"""

from itertools import combinations
import numpy as np
from scipy.linalg import expm
from .model import SphericalIsingModel, get_cached_model


def half_filled_basis(dim):
    """Sorted bitmasks of half-filled states with N_0 = dim // 2 fermions."""
    if dim % 2 != 0 or dim > 16:
        raise ValueError("exact dense Fock ED restricted to even dim <= 16")
    n0 = dim // 2
    return tuple(sum(1 << i for i in comb) for comb in combinations(range(dim), n0))


def bilinear_fock_matrix(basis, one_body):
    """Many-body matrix of f^dag @ one_body @ f in the supplied bitmask basis."""
    m = np.asarray(one_body, dtype=np.complex128)
    dim_mb = len(basis)
    idx_map = {bits: k for k, bits in enumerate(basis)}
    out = np.zeros((dim_mb, dim_mb), dtype=np.complex128)
    nz = np.argwhere(np.abs(m) > 1e-15)
    for col, st in enumerate(basis):
        for i_raw, j_raw in nz:
            i, j = int(i_raw), int(j_raw)
            val = m[i, j]
            if i == j:
                if (st >> i) & 1:
                    out[col, col] += val
            elif ((st >> j) & 1) and not ((st >> i) & 1):
                s1 = bin(st & ((1 << j) - 1)).count("1")
                st_after = st ^ (1 << j)
                s2 = bin(st_after & ((1 << i) - 1)).count("1")
                sign = -1.0 if ((s1 + s2) & 1) else 1.0
                row = idx_map[st_after | (1 << i)]
                out[row, col] += sign * val
    return out


def fock_lift_one_body(basis, b_mat):
    """Lift single-particle matrix B to N_0-fermion exterior power wedge^{N_0} B.

    For any invertible one-body B = exp(M), exp(f^dag M f) acts on the N_0-particle
    subspace as the N_0-th compound matrix (minors of B).
    """
    b = np.asarray(b_mat, dtype=np.complex128)
    d = b.shape[0]
    orbs = [tuple(i for i in range(d) if (st >> i) & 1) for st in basis]
    dim_mb = len(basis)
    out = np.empty((dim_mb, dim_mb), dtype=np.complex128)
    for r, rows in enumerate(orbs):
        sub_r = b[rows, :]
        for c, cols in enumerate(orbs):
            out[r, c] = np.linalg.det(sub_r[:, cols])
    return out


def build_ed_system(n_cut, g, *, v=1.0):
    """Construct exact half-filled Hamiltonians (mass and centered-density forms) and operators."""
    model = get_cached_model(n_cut, v=v) if not isinstance(n_cut, SphericalIsingModel) else n_cut
    basis = half_filled_basis(model.dim)
    dim_mb = len(basis)
    t_full, a_full = model.full_vertices()

    h0 = bilinear_fock_matrix(basis, np.diag(model.kinetic_diag))
    q_ops = [bilinear_fock_matrix(basis, aq) for aq in a_full]
    p_bar_ops = [
        bilinear_fock_matrix(basis, tq - (np.trace(tq) / model.dim) * np.eye(model.dim))
        for tq in t_full
    ]

    u0 = float(g) / (model.radius ** 2)
    h_mass = h0.copy()
    for qq in q_ops:
        h_mass -= 0.5 * u0 * (qq @ qq)

    c0 = float(g) * model.n0 / (4.0 * np.pi)
    h_dens = h0 - c0 * np.eye(dim_mb)
    for pq in p_bar_ops[1:]:
        h_dens += 0.5 * u0 * (pq @ pq)

    # Free-sea trial state: all negative-energy orbitals (N0..2*N0-1) occupied
    trial_bits = sum(1 << i for i in range(model.n0, model.dim))
    psi_trial = np.zeros(dim_mb, dtype=np.complex128)
    psi_trial[basis.index(trial_bits)] = 1.0

    # Shell contrast operators Z_k [Eq. (S34)]
    z_ops = []
    for k in range(1, model.n_cut + 1):
        z_one = np.zeros(model.dim, dtype=np.float64)
        for idx, (s, k_orb, _, _, _, _) in enumerate(model.orbitals):
            if k_orb == k:
                z_one[idx] = (-1.0 if s == +1 else 1.0) / (2.0 * k)
        z_ops.append(bilinear_fock_matrix(basis, np.diag(z_one)))

    return {
        "model": model,
        "basis": basis,
        "H0": h0,
        "H_mass": h_mass,
        "H_dens": h_dens,
        "fierz_max_diff": float(np.max(np.abs(h_mass - h_dens))),
        "Q_ops": q_ops,
        "P_bar_ops": p_bar_ops,
        "Z_ops": z_ops,
        "trial_vector": psi_trial,
        "C0": c0,
    }


def exact_projected_observables(n_cut, g, *, t_proj=0.6, theta=None, v=1.0):
    """Compute exact continuous-time projected observables <O>_Theta [Eq. (5)]."""
    sys = build_ed_system(n_cut, g, v=v)
    model = sys["model"]
    theta_val = float(t_proj * model.radius) if theta is None else float(theta)
    if theta_val < 0:
        raise ValueError("theta must be nonnegative")

    h = 0.5 * (sys["H_mass"] + sys["H_mass"].conj().T)
    evals, evecs = np.linalg.eigh(h)
    shift = evals[0]
    coeffs = evecs.conj().T @ sys["trial_vector"]
    psi_half = evecs @ (np.exp(-0.5 * theta_val * (evals - shift)) * coeffs)
    norm2 = float(np.vdot(psi_half, psi_half).real)

    energy = float(np.vdot(psi_half, h @ psi_half).real / norm2)
    energy_dens = float(np.vdot(psi_half, sys["H_dens"] @ psi_half).real / norm2)

    s_ell = np.zeros(2 * model.n_cut, dtype=np.float64)
    q_idx = 0
    for ell in range(2 * model.n_cut):
        acc = 0.0
        for _ in range(-ell, ell + 1):
            q_psi = sys["Q_ops"][q_idx] @ psi_half
            acc += float(np.vdot(q_psi, q_psi).real / norm2)
            q_idx += 1
        s_ell[ell] = acc / (2 * ell + 1)

    z_k = np.array(
        [float(np.vdot(psi_half, z_op @ psi_half).real / norm2) for z_op in sys["Z_ops"]],
        dtype=np.float64,
    )
    r_mass = float(1.0 - s_ell[1] / s_ell[0])
    return {
        "n_cut": model.n_cut,
        "N0": model.n0,
        "R": model.radius,
        "g": float(g),
        "Theta": theta_val,
        "t_proj": theta_val / model.radius,
        "energy": energy,
        "energy_dens": energy_dens,
        "fierz_max_diff": sys["fierz_max_diff"],
        "S_ell": s_ell,
        "S0": float(s_ell[0]),
        "S1": float(s_ell[1]),
        "r_mass": r_mass,
        "Z_k": z_k,
        "Z1": float(z_k[0]),
        "ground_energy": float(evals[0]),
    }
