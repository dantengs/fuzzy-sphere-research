"""Centered imaginary-density HS layer propagator [Eq. (6) and Eqs. (S20)-(S21)]."""

import numpy as np
from scipy.linalg import expm
from .model import SphericalIsingModel, get_cached_model


class CenteredDensityPropagator:
    """Single-slice transfer matrix B_t = exp(-dt K/2) exp(i W_t) exp(-dt K/2).

    Uses Eq. (S21) in the Gamma-eigenbasis to construct exp(i W_t) from a single
    N_0 x N_0 Hermitian eigendecomposition of W_+.
    Because the centered density modes do not commute, the Gaussian-averaged
    layer incurs a local O(dt^2) error and a fixed-Theta global O(dt) error.
    """

    def __init__(self, model_or_ncut, g, dt):
        if isinstance(model_or_ncut, SphericalIsingModel):
            self.model = model_or_ncut
        else:
            self.model = get_cached_model(int(model_or_ncut))
        if not np.isfinite(g) or g < 0:
            raise ValueError("coupling g must be nonnegative and finite")
        if not np.isfinite(dt) or dt <= 0:
            raise ValueError("time step dt must be positive and finite")
        self.g = float(g)
        self.dt = float(dt)
        self.n_cut = self.model.n_cut
        self.n0 = self.model.n0
        self.dim = self.model.dim
        self.n_fields = self.model.n_active
        self.u0 = self.g / (self.model.radius ** 2)
        self.alpha = float(np.sqrt(self.dt * self.u0))
        self.c0 = float(self.g * self.n0 / (4.0 * np.pi))
        self.dk = np.exp(-0.5 * self.dt * self.model.kinetic_diag)
        self.dk_inv = np.exp(+0.5 * self.dt * self.model.kinetic_diag)

    def layer(self, x_slice):
        """Build 2N_0 x 2N_0 propagator B_t for a single slice field vector (n_fields,)."""
        if self.alpha == 0.0:
            return np.diag(self.dk * self.dk).astype(np.complex128)
        wp = self.model.assemble_w_plus(x_slice, self.alpha)
        lam, vec = np.linalg.eigh(wp)
        ep = (vec * np.exp(1j * lam)) @ vec.conj().T
        em = self.model.j_conjugate_transpose(ep)
        s_blk = 0.5 * (ep + em)
        d_blk = 0.5 * (ep - em)
        n0 = self.n0
        exp_iw = np.empty((self.dim, self.dim), dtype=np.complex128)
        exp_iw[:n0, :n0] = s_blk
        exp_iw[n0:, n0:] = s_blk
        exp_iw[:n0, n0:] = d_blk
        exp_iw[n0:, :n0] = d_blk
        return (self.dk[:, None] * exp_iw) * self.dk[None, :]

    def layer_reference_expm(self, x_slice):
        """Dense 2N_0 x 2N_0 matrix exponential reference for validation."""
        x = np.asarray(x_slice, dtype=np.float64)
        if x.shape != (self.n_fields,) or not np.isfinite(x).all():
            raise ValueError("invalid slice fields")
        t_full, _ = self.model.full_vertices()
        w_full = self.alpha * np.tensordot(x, t_full[1:], axes=(0, 0))
        return (self.dk[:, None] * expm(1j * w_full)) * self.dk[None, :]

    def determinant_drift_from_factors(self, z_right, l_left):
        """Evaluate F_q(X) = -alpha Im tr[bar T_q e^{+dt K/2} rho_t e^{-dt K/2}] [Eq. (S26)].

        Here rho_t = z_right @ l_left^H with z_right = Y_t O_t^{-1} of shape (2N_0, N_0)
        and l_left of shape (2N_0, N_0), avoiding forming the full (2N_0, 2N_0) matrix.
        """
        if self.alpha == 0.0:
            return np.zeros(self.n_fields, dtype=np.float64)
        n0 = self.n0
        zt = self.dk_inv[:, None] * z_right  # e^{+dt K/2} Z
        lt = self.dk[:, None] * l_left       # (L^H e^{-dt K/2})^H = e^{-dt K/2} L
        # Transform to Gamma-eigenbasis: U_G = [[I, I], [I, -I]] / sqrt(2)
        zp = (zt[:n0] + zt[n0:])
        zm = (zt[:n0] - zt[n0:])
        lp = (lt[:n0] + lt[n0:])
        lm = (lt[:n0] - lt[n0:])
        # Diagonal Gamma-blocks (factor 1/2 from U_G * U_G):
        rpp = 0.5 * (zp @ lp.conj().T)
        rmm = 0.5 * (zm @ lm.conj().T)
        # tr(T_{q,+} rpp + T_{q,-} rmm) = tr(T_{q,+} (rpp + J rmm^T J^T))
        comb_T = (rpp + self.model.j_conjugate_transpose(rmm)).T.reshape(n0 * n0)
        # Note: T_{q,+} = R_q (real, mu>=0) or i * I_q (imag, mu<0).
        # Im(tr(R_q M)) = tr(R_q Im(M)), and Im(tr(i I_q M)) = tr(I_q Re(M))!
        force = np.empty(self.n_fields, dtype=np.float64)
        force[self.model.real_channel_indices] = -self.alpha * (self.model.csr_real @ comb_T.imag)
        force[self.model.imag_channel_indices] = -self.alpha * (self.model.csr_imag @ comb_T.real)
        if not np.isfinite(force).all():
            raise FloatingPointError("nonfinite determinant force")
        return force
