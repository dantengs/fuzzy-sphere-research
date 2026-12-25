"""Spherical single-cone Dirac-Ising model and centered-density vertices.

Implements Eqs. (1)-(4) and Supplemental Material Eqs. (S1)-(S21) of
Liao & Meng, arXiv:2611.37075 ("Single-Cone Chiral Ising Universality from
Quantum Monte Carlo on the Sphere").

Conventions:
- Cutoff n_cut >= 1, shells k = 1..n_cut, j = k - 1/2, m = -j..+j.
- Orbitals per energy branch: N_0 = n_cut * (n_cut + 1), total D = 2 * N_0.
- Branch ordering: all s = +1 orbitals first, then all s = -1 orbitals;
  within each branch k increases and then m increases.
- Sphere radius R = sqrt(N_0 / 2), Dirac velocity v = 1.
- Trial state Q_T = (0, I_{N_0})^T fills all negative-energy orbitals.
"""

from functools import lru_cache
import numpy as np
from scipy.sparse import csr_matrix
from scipy.special import gammaln
try:
    from scipy.special import sph_harm_y as _sph_harm_y

    def _eval_sph_harm(ell, m_val, theta_polar, phi_azimuthal):
        return _sph_harm_y(ell, m_val, theta_polar, phi_azimuthal)
except ImportError:
    from scipy.special import sph_harm as _sph_harm_legacy

    def _eval_sph_harm(ell, m_val, theta_polar, phi_azimuthal):
        return _sph_harm_legacy(m_val, ell, phi_azimuthal, theta_polar)


def _check_ncut(n_cut):
    if isinstance(n_cut, bool) or not isinstance(n_cut, (int, np.integer)) or n_cut < 1:
        raise ValueError("n_cut must be a positive integer")
    return int(n_cut)


def wigner_3j(j1, j2, j3, m1, m2, m3):
    """Exact Racah formula for integer angular momenta Wigner 3j symbols."""
    if m1 + m2 + m3 != 0:
        return 0.0
    if abs(m1) > j1 or abs(m2) > j2 or abs(m3) > j3:
        return 0.0
    if j3 < abs(j1 - j2) or j3 > j1 + j2:
        return 0.0
    t_min = max(0, j2 - j3 - m1, j1 - j3 + m2)
    t_max = min(j1 + j2 - j3, j1 - m1, j2 + m2)
    if t_min > t_max:
        return 0.0

    def lf(n):
        return gammaln(n + 1)

    log_tri = 0.5 * (
        lf(j1 + j2 - j3) + lf(j1 - j2 + j3) + lf(-j1 + j2 + j3) - lf(j1 + j2 + j3 + 1)
    )
    log_m = 0.5 * (
        lf(j1 + m1) + lf(j1 - m1)
        + lf(j2 + m2) + lf(j2 - m2)
        + lf(j3 + m3) + lf(j3 - m3)
    )
    t = np.arange(t_min, t_max + 1)
    log_den = (
        lf(t)
        + lf(j3 - j2 + t + m1)
        + lf(j3 - j1 + t - m2)
        + lf(j1 + j2 - j3 - t)
        + lf(j1 - t - m1)
        + lf(j2 - t + m2)
    )
    signs = np.where(t & 1, -1.0, 1.0)
    val = float(np.sum(signs * np.exp(log_tri + log_m - log_den)))
    phase = -1.0 if ((j1 - j2 - m3) & 1) else 1.0
    return phase * val


def orbital_table(n_cut):
    """Return tuple of (s, k, m, L_s(k), b_up, b_dn) in canonical (+, -) order."""
    n_cut = _check_ncut(n_cut)
    out = []
    for s in (+1, -1):
        for k in range(1, n_cut + 1):
            j = k - 0.5
            for idx in range(2 * k):
                m = -j + idx
                if s == +1:
                    L = k - 1
                    b_up = float(np.sqrt((j + m) / (2.0 * j)))
                    b_dn = float(np.sqrt((j - m) / (2.0 * j)))
                else:
                    L = k
                    b_up = float(np.sqrt((j - m + 1.0) / (2.0 * j + 2.0)))
                    b_dn = -float(np.sqrt((j + m + 1.0) / (2.0 * j + 2.0)))
                out.append((s, k, float(m), L, b_up, b_dn))
    return tuple(out)


def gaunt_vertices_reference(n_cut):
    """Closed-form Wigner-3j evaluation of T_q and A_q [Eqs. (S11)-(S12)].

    Used for deterministic validation against exact spherical quadrature.
    """
    n_cut = _check_ncut(n_cut)
    orbs = orbital_table(n_cut)
    D = len(orbs)
    N0 = D // 2
    q_labels = tuple((ell, mu) for ell in range(2 * n_cut) for mu in range(-ell, ell + 1))
    T_all = np.zeros((len(q_labels), D, D), dtype=np.complex128)

    for q_idx, (ell, mu) in enumerate(q_labels):
        if mu == 0:
            m_terms = ((0, 1.0 + 0.0j),)
        elif mu > 0:
            m_terms = ((mu, 1.0 / np.sqrt(2.0)), (-mu, ((-1) ** mu) / np.sqrt(2.0)))
        else:
            am = abs(mu)
            m_terms = ((am, -1j / np.sqrt(2.0)), (-am, 1j * ((-1) ** am) / np.sqrt(2.0)))

        for i_idx in range(D):
            _, _, m_i, l_i, bup_i, bdn_i = orbs[i_idx]
            for j_idx in range(i_idx, D):
                _, _, m_j, l_j, bup_j, bdn_j = orbs[j_idx]
                if ((l_i + ell + l_j) & 1) or ell < abs(l_i - l_j) or ell > l_i + l_j:
                    continue
                dm = int(round(m_i - m_j))
                if abs(dm) != abs(mu):
                    continue
                w0 = wigner_3j(l_i, ell, l_j, 0, 0, 0)
                if w0 == 0.0:
                    continue
                pref = np.sqrt((2 * l_i + 1) * (2 * ell + 1) * (2 * l_j + 1) / (4.0 * np.pi)) * w0
                val = 0.0j
                for m_val, a_coeff in m_terms:
                    if m_val != dm:
                        continue
                    for xi, b_i, b_j in ((0.5, bup_i, bup_j), (-0.5, bdn_i, bdn_j)):
                        if b_i == 0.0 or b_j == 0.0:
                            continue
                        p = int(round(m_i - xi))
                        p_p = int(round(m_j - xi))
                        if abs(p) > l_i or abs(p_p) > l_j:
                            continue
                        sign_p = -1.0 if (p & 1) else 1.0
                        val += b_i * b_j * a_coeff * sign_p * pref * wigner_3j(l_i, ell, l_j, -p, m_val, p_p)
                T_all[q_idx, i_idx, j_idx] = val
                if i_idx != j_idx:
                    T_all[q_idx, j_idx, i_idx] = np.conj(val)

    gamma = np.block([[np.zeros((N0, N0)), np.eye(N0)], [np.eye(N0), np.zeros((N0, N0))]])
    A_all = gamma @ T_all
    return T_all, A_all, q_labels


class SphericalIsingModel:
    """Precomputed spherical Dirac-Ising representation with sparse half-blocks and exact S^2 quadrature."""

    def __init__(self, n_cut, *, v=1.0):
        self.n_cut = _check_ncut(n_cut)
        if not np.isfinite(v) or v <= 0:
            raise ValueError("velocity v must be positive and finite")
        self.v = float(v)
        self.orbitals = orbital_table(self.n_cut)
        self.dim = len(self.orbitals)
        self.n0 = self.dim // 2
        self.radius = float(np.sqrt(self.n0 / 2.0))
        self.ell_max = 2 * self.n_cut - 1
        self.q_labels = tuple(
            (ell, mu) for ell in range(2 * self.n_cut) for mu in range(-ell, ell + 1)
        )
        self.n_channels = len(self.q_labels)
        self.n_active = self.n_channels - 1  # q != (0, 0)

        # Kinetic diagonal K_{IJ} = s_I v k_I / R
        k_pos = np.array([self.v * o[1] / self.radius for o in self.orbitals[: self.n0]], dtype=np.float64)
        self.k_pos = k_pos
        self.kinetic_diag = np.concatenate([k_pos, -k_pos])

        # Free-sea trial frame Q_T = (0; I_{N0})
        self.trial = np.zeros((self.dim, self.n0), dtype=np.complex128)
        self.trial[self.n0 :, :] = np.eye(self.n0)

        # J_{(k,m),(k',m')} = (-1)^{m+1/2} delta_{k,k'} delta_{m',-m} [Eq. (S21)]
        pos_orbs = self.orbitals[: self.n0]
        lookup = {(o[1], int(round(2 * o[2]))): idx for idx, o in enumerate(pos_orbs)}
        self.j_perm = np.array(
            [lookup[(o[1], int(round(-2 * o[2])))] for o in pos_orbs], dtype=np.int64
        )
        self.j_sign = np.array(
            [-1.0 if (int(round(o[2] + 0.5)) & 1) else 1.0 for o in pos_orbs], dtype=np.float64
        )
        self.j_sign_outer = self.j_sign[:, None] * self.j_sign[None, :]

        # Shell masks for Z_k [Eq. (S34)]
        self.shell_k_indices = tuple(
            np.flatnonzero(np.array([o[1] == k for o in pos_orbs]))
            for k in range(1, self.n_cut + 1)
        )

        # Exact Gauss-Legendre x Fourier quadrature on S^2 (exact through degree 4*n_cut - 1 >= 4*n_cut - 2)
        n_theta = 2 * self.n_cut
        n_phi = 4 * self.n_cut
        cos_t, w_t = np.polynomial.legendre.leggauss(n_theta)
        thetas = np.arccos(cos_t)
        phis = np.linspace(0.0, 2.0 * np.pi, n_phi, endpoint=False)
        tt, pp = np.meshgrid(thetas, phis, indexing="ij")
        weights = (w_t[:, None] * np.full((1, n_phi), 2.0 * np.pi / n_phi)).ravel()
        th = tt.ravel()
        ph = pp.ravel()
        m_grid = len(weights)
        self.n_quad = m_grid
        self.quad_weights = weights

        nx = np.sin(th) * np.cos(ph)
        ny = np.sin(th) * np.sin(ph)
        nz = np.cos(th)

        def yc(ell, m_val):
            if abs(m_val) > ell:
                return np.zeros(m_grid, dtype=np.complex128)
            return _eval_sph_harm(ell, m_val, th, ph)

        # Spinor grid matrices U (M, 2, D) and V = (n . sigma) U (M, 2, D)
        u_grid = np.zeros((m_grid, 2, self.dim), dtype=np.complex128)
        for idx, (_, _, m_val, l_orb, bup, bdn) in enumerate(self.orbitals):
            if bup != 0.0:
                u_grid[:, 0, idx] = bup * yc(l_orb, int(round(m_val - 0.5)))
            if bdn != 0.0:
                u_grid[:, 1, idx] = bdn * yc(l_orb, int(round(m_val + 0.5)))

        v_grid = np.empty_like(u_grid)
        v_grid[:, 0, :] = nz[:, None] * u_grid[:, 0, :] + (nx - 1j * ny)[:, None] * u_grid[:, 1, :]
        v_grid[:, 1, :] = (nx + 1j * ny)[:, None] * u_grid[:, 0, :] - nz[:, None] * u_grid[:, 1, :]

        # Verify spinor orthonormality on S^2
        u_w = u_grid * np.sqrt(weights)[:, None, None]
        gram = u_w.reshape(2 * m_grid, self.dim).conj().T @ u_w.reshape(2 * m_grid, self.dim)
        if np.max(np.abs(gram - np.eye(self.dim))) > 1e-12:
            raise ArithmeticError("spinor quadrature failed orthonormality gate")

        self.u_flat = u_grid.reshape(2 * m_grid, self.dim)
        self.u_flat_dag = self.u_flat.conj().T.copy()
        self.v_flat = v_grid.reshape(2 * m_grid, self.dim)
        self.v_grid = v_grid
        self.u_grid = u_grid

        # Weighted real harmonics W_Y[q, p] = w_p * Y_q(Omega_p)
        wy = np.zeros((self.n_channels, m_grid), dtype=np.float64)
        for q_idx, (ell, mu) in enumerate(self.q_labels):
            if mu < 0:
                y_real = np.sqrt(2.0) * yc(ell, abs(mu)).imag
            elif mu == 0:
                y_real = yc(ell, 0).real
            else:
                y_real = np.sqrt(2.0) * yc(ell, mu).real
            wy[q_idx] = weights * y_real
        self.weighted_harmonics = wy

        # Construct half-block T_{q,+} = T_{q,++} + T_{q,+-} via chunked exact quadrature GEMM
        # (avoids allocating O(M * N0^2) temporary array for large n_cut >= 12)
        u_plus_branch = u_grid[:, :, : self.n0] + v_grid[:, :, : self.n0]  # shape (M, 2, N0)
        t_plus_flat = np.zeros((self.n_channels, self.n0 * self.n0), dtype=np.complex128)
        chunk_p = 128
        for p0 in range(0, m_grid, chunk_p):
            p1 = min(m_grid, p0 + chunk_p)
            up_c = u_plus_branch[p0:p1]
            pair_c = 0.5 * np.einsum("pxa,pxb->pab", up_c.conj(), up_c).reshape(
                p1 - p0, self.n0 * self.n0
            )
            t_plus_flat += wy[:, p0:p1] @ pair_c
        t_plus_all = t_plus_flat.reshape(self.n_channels, self.n0, self.n0)

        # Verify T_{00,+} = I_{N0} / sqrt(4*pi) (since T_{00,++}=I/sqrt(4pi), T_{00,+-}=0)
        t00_expected = np.eye(self.n0) / np.sqrt(4.0 * np.pi)
        if np.max(np.abs(t_plus_all[0] - t00_expected)) > 1e-12:
            raise ArithmeticError("T_{00,+} normalization check failed")

        # Active channels q = 1 .. N_q - 1 (excluding q = 00 because bar T_{00} = 0 at half filling)
        t_act = t_plus_all[1:].copy()
        # Exact Wigner-Eckart angular-momentum selection rules [main.tex Eq. (sm-mass-selection)]:
        # retain EVERY matrix element allowed by |k_I - k_J| <= ell <= k_I + k_J - 1 and
        # |m_I - m_J| = |mu| irrespective of magnitude, zeroing only analytically forbidden entries.
        active_labels = self.q_labels[1:]
        real_mask = np.array([mu >= 0 for (_, mu) in active_labels], dtype=bool)
        imag_mask = ~real_mask
        if np.max(np.abs(t_act[real_mask].imag)) > 1e-12 or np.max(np.abs(t_act[imag_mask].real)) > 1e-12:
            raise ArithmeticError("real/imaginary channel selection parity violated")

        k_pos_int = np.array([o[1] for o in pos_orbs], dtype=np.int64)
        m2_pos_int = np.array([int(round(2.0 * o[2])) for o in pos_orbs], dtype=np.int64)
        dk_abs = np.abs(k_pos_int[:, None] - k_pos_int[None, :])
        k_sum_m1 = k_pos_int[:, None] + k_pos_int[None, :] - 1
        dm_abs = np.abs(m2_pos_int[:, None] - m2_pos_int[None, :]) // 2

        ell_act = np.array([ell for (ell, _) in active_labels], dtype=np.int64)[:, None, None]
        mu_abs_act = np.array([abs(mu) for (_, mu) in active_labels], dtype=np.int64)[:, None, None]
        allowed = (dk_abs[None, :, :] <= ell_act) & (ell_act <= k_sum_m1[None, :, :]) & (
            dm_abs[None, :, :] == mu_abs_act
        )
        if np.any(~allowed) and float(np.max(np.abs(t_act[~allowed]))) > 1e-12:
            raise ArithmeticError("quadrature produced nonzero entry outside Wigner-Eckart selection rules")

        t_real_part = np.where(allowed & real_mask[:, None, None], t_act.real, 0.0)
        t_imag_part = np.where(allowed & imag_mask[:, None, None], t_act.imag, 0.0)

        self.active_labels = active_labels
        self.real_channel_indices = np.flatnonzero(real_mask)
        self.imag_channel_indices = np.flatnonzero(imag_mask)

        # Sparse CSR matrices for fast W_+ assembly and MALA force traces:
        # W_+ = alpha * ((x_real @ csr_real) + 1j * (x_imag @ csr_imag)).reshape(N0, N0)
        self.csr_real = csr_matrix(t_real_part[real_mask].reshape(len(self.real_channel_indices), self.n0 * self.n0))
        self.csr_imag = csr_matrix(t_imag_part[imag_mask].reshape(len(self.imag_channel_indices), self.n0 * self.n0))

        # Store read-only half-block T_{q,+} for tests / dense inspection
        t_clean = t_real_part + 1j * t_imag_part
        self.t_plus_all = np.concatenate([t00_expected[None, :, :], t_clean], axis=0)
        self.t_plus_all.setflags(write=False)

    def full_vertices(self):
        """Reconstruct full (N_q, 2N_0, 2N_0) T_q and A_q from T_{q,+} and J-duality."""
        n0 = self.n0
        u_gamma = np.block([[np.eye(n0), np.eye(n0)], [np.eye(n0), -np.eye(n0)]]) / np.sqrt(2.0)
        t_full = np.empty((self.n_channels, self.dim, self.dim), dtype=np.complex128)
        a_full = np.empty_like(t_full)
        for q in range(self.n_channels):
            tp = self.t_plus_all[q]
            tm = self.j_sign_outer * tp.conj()[self.j_perm[:, None], self.j_perm[None, :]]
            blk_t = np.block([[tp, np.zeros((n0, n0))], [np.zeros((n0, n0)), tm]])
            blk_a = np.block([[tp, np.zeros((n0, n0))], [np.zeros((n0, n0)), -tm]])
            t_full[q] = u_gamma @ blk_t @ u_gamma
            a_full[q] = u_gamma @ blk_a @ u_gamma
        return t_full, a_full

    def assemble_w_plus(self, x_fields, alpha):
        """Assemble N_0 x N_0 Hermitian block W_+ = alpha * sum_{q!=00} x_q T_{q,+}."""
        x = np.asarray(x_fields, dtype=np.float64)
        if x.shape != (self.n_active,) or not np.isfinite(x).all():
            raise ValueError(f"expected finite field vector of shape ({self.n_active},)")
        re_flat = x[self.real_channel_indices] @ self.csr_real
        im_flat = x[self.imag_channel_indices] @ self.csr_imag
        return (alpha * (re_flat + 1j * im_flat)).reshape(self.n0, self.n0)

    def j_conjugate_transpose(self, mat):
        """Return J @ mat.T @ J^T in O(N_0^2) without matrix multiplications."""
        return self.j_sign_outer * mat.T[self.j_perm[:, None], self.j_perm[None, :]]


@lru_cache(maxsize=2)
def get_cached_model(n_cut, v=1.0):
    """Process-local read-only cache of SphericalIsingModel."""
    return SphericalIsingModel(n_cut, v=v)
