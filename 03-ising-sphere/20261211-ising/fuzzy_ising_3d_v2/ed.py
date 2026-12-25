"""Exact 4-flavor Fock-space diagonalization for small-N fuzzy-sphere 3D Ising.

Supports N=2 (dim 36 in N1=N2=2; dim 70 full half-filled), N=3 (dim 400 in
N1=N2=3; dim 924 full half-filled), and N=4 (dim 4,900 sparse in N1=N2=4).
Also maps single-layer Slater determinants into 2-layer Fock space via
Cauchy-Binet determinants to validate 8-fermion <M^4> Wick contractions and
stabilized unequal-time Green functions to machine precision.
"""

from __future__ import annotations

from itertools import combinations
import numpy as np
from scipy.sparse import csr_matrix, eye as sp_eye, kron as sp_kron
from scipy.sparse.linalg import eigsh
from .observables import delta_sigma_proxy_from_cl, spectrum_channel_specs


def _popcount(x):
    return bin(int(x)).count("1")


def single_layer_fock_basis(n):
    """Return sorted occupation tuples and bitmasks for N fermions in 2N modes."""
    dim_1body = 2 * n
    occs = tuple(combinations(range(dim_1body), n))
    masks = tuple(sum(1 << idx for idx in occ) for occ in occs)
    mask_to_idx = {m: i for i, m in enumerate(masks)}
    return occs, masks, mask_to_idx


def single_layer_bilinear_fock(n, mat_1layer):
    """Build sparse d1 x d1 matrix of sum_{i,j} mat[i,j] c^dag_i c_j on N-fermion sector."""
    a = np.asarray(mat_1layer, dtype=np.complex128)
    _occs, masks, mask_to_idx = single_layer_fock_basis(n)
    d1 = len(masks)
    dim_1body = 2 * n
    rows = []
    cols = []
    vals = []

    nz_pairs = [
        (int(i), int(j), complex(a[i, j]))
        for i in range(dim_1body)
        for j in range(dim_1body)
        if abs(a[i, j]) > 1e-15
    ]

    for col_idx, mask in enumerate(masks):
        acc = {}
        for i, j, amp in nz_pairs:
            if not ((mask >> j) & 1):
                continue
            sign_j = -1.0 if (_popcount(mask & ((1 << j) - 1)) % 2 != 0) else 1.0
            mid_mask = mask ^ (1 << j)
            if (mid_mask >> i) & 1:
                continue
            sign_i = -1.0 if (_popcount(mid_mask & ((1 << i) - 1)) % 2 != 0) else 1.0
            new_mask = mid_mask | (1 << i)
            row_idx = mask_to_idx[new_mask]
            acc[row_idx] = acc.get(row_idx, 0.0j) + amp * sign_i * sign_j
        for row_idx, val in acc.items():
            if abs(val) > 1e-15:
                rows.append(row_idx)
                cols.append(col_idx)
                vals.append(val)

    return csr_matrix((vals, (rows, cols)), shape=(d1, d1), dtype=np.complex128)


def two_layer_bilinear_fock(n, mat_1layer, *, layer_triplet=False):
    """Build sparse d1^2 x d1^2 2-layer bilinear O^(1) +/- O^(2) on (N1=N, N2=N)."""
    op1 = single_layer_bilinear_fock(n, mat_1layer)
    id1 = sp_eye(op1.shape[0], format="csr", dtype=np.complex128)
    if layer_triplet:
        return (sp_kron(op1, id1, format="csr") - sp_kron(id1, op1, format="csr")).tocsr()
    return (sp_kron(op1, id1, format="csr") + sp_kron(id1, op1, format="csr")).tocsr()


def build_hamiltonian_2layer_fock(model):
    """Build exact sparse 4-flavor Hamiltonian [Eq. (11)] in (N1=N, N2=N) sector."""
    n = model.n
    d1 = len(single_layer_fock_basis(n)[1])
    dim = d1 * d1
    h_mat = csr_matrix((dim, dim), dtype=np.complex128)

    for ell in range(n):
        u_l = model.u_ell[ell]
        if abs(u_l) <= 1e-15:
            continue
        for m in range(-ell, ell + 1):
            n0_op = two_layer_bilinear_fock(n, model.single_layer_multipole("0", ell, m))
            nz_op = two_layer_bilinear_fock(n, model.single_layer_multipole("z", ell, m))
            h_mat = h_mat + u_l * ((n0_op.conj().T @ n0_op) - (nz_op.conj().T @ nz_op))

    hx_op = two_layer_bilinear_fock(n, model.transverse_x_layer)
    h_mat = h_mat + model.h * hx_op
    h_mat = 0.5 * (h_mat + h_mat.conj().T)
    return h_mat.tocsr()


def build_hamiltonian_full_half_filled(model):
    """Build full comb(4N, 2N) half-filled Fock Hamiltonian (for N=2,3 layer-sector check)."""
    n = model.n
    if n > 3:
        raise ValueError("full comb(4N, 2N) check is intended for N <= 3")
    dim_modes = 4 * n  # layer 0: 0..2N-1, layer 1: 2N..4N-1
    occs = tuple(combinations(range(dim_modes), 2 * n))
    masks = tuple(sum(1 << idx for idx in occ) for occ in occs)
    mask_to_idx = {m: i for i, m in enumerate(masks)}
    d_full = len(masks)

    def lift_2layer(mat_1layer):
        a = np.asarray(mat_1layer, dtype=np.complex128)
        full_1body = np.block(
            [
                [a, np.zeros_like(a)],
                [np.zeros_like(a), a],
            ]
        )
        rows, cols, vals = [], [], []
        nz = [
            (i, j, complex(full_1body[i, j]))
            for i in range(dim_modes)
            for j in range(dim_modes)
            if abs(full_1body[i, j]) > 1e-15
        ]
        for c_idx, mask in enumerate(masks):
            acc = {}
            for i, j, amp in nz:
                if not ((mask >> j) & 1):
                    continue
                sj = -1.0 if (_popcount(mask & ((1 << j) - 1)) % 2 != 0) else 1.0
                mid = mask ^ (1 << j)
                if (mid >> i) & 1:
                    continue
                si = -1.0 if (_popcount(mid & ((1 << i) - 1)) % 2 != 0) else 1.0
                r_idx = mask_to_idx[mid | (1 << i)]
                acc[r_idx] = acc.get(r_idx, 0.0j) + amp * si * sj
            for r_idx, v in acc.items():
                if abs(v) > 1e-15:
                    rows.append(r_idx)
                    cols.append(c_idx)
                    vals.append(v)
        return csr_matrix((vals, (rows, cols)), shape=(d_full, d_full), dtype=np.complex128)

    h_full = csr_matrix((d_full, d_full), dtype=np.complex128)
    for ell in range(n):
        u_l = model.u_ell[ell]
        for m in range(-ell, ell + 1):
            n0 = lift_2layer(model.single_layer_multipole("0", ell, m))
            nz = lift_2layer(model.single_layer_multipole("z", ell, m))
            h_full = h_full + u_l * ((n0.conj().T @ n0) - (nz.conj().T @ nz))
    h_full = h_full + model.h * lift_2layer(model.transverse_x_layer)
    return 0.5 * (h_full + h_full.conj().T)


def slater_frame_to_2layer_fock(n, frame_2n_by_n):
    """Map single-layer 2N x N matrix Q to 2-layer Fock vector |psi(Q)> x |psi(Q)>."""
    q = np.asarray(frame_2n_by_n, dtype=np.complex128)
    occs, _masks, _map = single_layer_fock_basis(n)
    psi1 = np.array([np.linalg.det(q[list(occ), :]) for occ in occs], dtype=np.complex128)
    return np.kron(psi1, psi1)


def solve_ed_benchmark(model, *, tau_grid=None, n_eigs_sparse=48):
    """Compute exact ground-state observables, gaps, and imaginary-time correlators."""
    n = model.n
    h_mat = build_hamiltonian_2layer_fock(model)
    dim = h_mat.shape[0]

    if dim <= 1024:
        evals, evecs = np.linalg.eigh(h_mat.toarray())
    else:
        k_keep = min(int(n_eigs_sparse), dim - 2)
        evals, evecs = eigsh(h_mat, k=k_keep, which="SA", tol=1e-12)
        order = np.argsort(evals.real)
        evals = evals.real[order]
        evecs = evecs[:, order]

    e0 = float(evals[0])
    gs = evecs[:, 0]

    mag_op = two_layer_bilinear_fock(n, model.mag_z_layer)
    v1 = mag_op @ gs
    v2 = mag_op @ v1
    m2 = float(np.vdot(v1, v1).real)
    m4 = float(np.vdot(v2, v2).real)
    u4 = float(1.0 - m4 / (3.0 * m2 * m2))

    cl = np.zeros(n, dtype=np.float64)
    for ell in range(n):
        nz_op = two_layer_bilinear_fock(n, model.single_layer_multipole("z", ell, 0))
        vz = nz_op @ gs
        cl[ell] = float(np.vdot(vz, vz).real)
    delta_proxy = float(delta_sigma_proxy_from_cl(cl))

    specs = spectrum_channel_specs(model)
    channel_gaps = {}
    channel_correlators = {}
    taus = np.asarray([] if tau_grid is None else tau_grid, dtype=np.float64)

    for name, op_1layer, is_triplet in specs:
        op_fock = two_layer_bilinear_fock(n, op_1layer, layer_triplet=is_triplet)
        acted = op_fock @ gs
        overlaps_sq = np.abs(evecs.conj().T @ acted) ** 2
        # Exclude vacuum n=0 (and any degenerate state within 1e-10 of e0) when finding excited gap
        exc_mask = (evals - e0 > 1e-9) & (overlaps_sq > 1e-10)
        if np.any(exc_mask):
            first_idx = int(np.flatnonzero(exc_mask)[0])
            channel_gaps[name] = float(evals[first_idx] - e0)
        else:
            channel_gaps[name] = None

        if len(taus) > 0 and dim <= 1024:
            # Exact connected spectral sum sum_{n>=1} |<n|O|0>|^2 e^{-tau(E_n - E_0)}
            exc_all = evals - e0 > 1e-11
            de = evals[exc_all] - e0
            w2 = overlaps_sq[exc_all]
            corr = np.sum(w2[:, None] * np.exp(-de[:, None] * taus[None, :]), axis=0)
            channel_correlators[name] = corr.tolist()

    return {
        "n": n,
        "h": model.h,
        "hilbert_dim_2layer": dim,
        "e0": e0,
        "m2": m2,
        "m4": m4,
        "u4": u4,
        "nz_l0_sq": cl.tolist(),
        "delta_sigma_proxy": delta_proxy,
        "channel_gaps": channel_gaps,
        "tau_grid": taus.tolist(),
        "channel_connected_correlators": channel_correlators,
    }
