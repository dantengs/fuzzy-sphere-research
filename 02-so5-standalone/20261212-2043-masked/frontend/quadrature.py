"""Static orbitals for the LLL contact interaction (v2 convention)."""
from functools import lru_cache
import numpy as np
from scipy.special import gammaln


@lru_cache(maxsize=32)
def lll_quadrature(n):
    """Exact N x (2N-1) Gauss-Legendre x Fourier S^2 quadrature for LLL density modes.

    Returns read-only dict with:
      - u_hat: (M, N) unit orbital spinor vectors at each quadrature point (||u_hat[q]||_2 = 1)
      - rho: (M,) positive point density scales so R_q = rho[q] * u_hat[q] @ u_hat[q]^H
             reconstructs the 4-index LLL contact interaction to machine precision
      - z_cos: (M,) cos(theta) coordinates
      - phi: (M,) azimuthal angles in [0, 2*pi)
      - weights: (M,) positive S^2 quadrature weights summing to 4*pi
    """
    if type(n) is not int or n < 2:
        raise ValueError("expected integer n >= 2")
    n_theta = n
    n_phi = max(1, 2 * n - 1)
    z_nodes, w_theta = np.polynomial.legendre.leggauss(n_theta)
    phis = np.linspace(0.0, 2.0 * np.pi, n_phi, endpoint=False)
    zz, pp = np.meshgrid(z_nodes, phis, indexing="ij")
    weights = (w_theta[:, None] * np.full((1, n_phi), 2.0 * np.pi / n_phi)).ravel()
    z_flat = zz.ravel()
    p_flat = pp.ravel()
    m_pts = len(weights)

    t = np.clip(0.5 * (1.0 + z_flat), 0.0, 1.0)
    one_m_t = np.clip(0.5 * (1.0 - z_flat), 0.0, 1.0)
    c_half = np.sqrt(t)
    s_half = np.sqrt(one_m_t)
    s = 0.5 * (n - 1)
    a_idx = np.arange(n, dtype=np.float64)
    log_binom = gammaln(n) - gammaln(a_idx + 1.0) - gammaln(n - a_idx)
    binom_sqrt = np.exp(0.5 * log_binom)

    u_mag = np.empty((m_pts, n), dtype=np.float64)
    for a in range(n):
        u_mag[:, a] = binom_sqrt[a] * (c_half ** (n - 1 - a)) * (s_half ** a)
    u_hat = (u_mag * np.exp(1j * p_flat[:, None] * (a_idx[None, :] - s))).astype(np.complex128)
    rho = np.sqrt((2 * n - 1) * weights / (4.0 * np.pi)).astype(np.float64)

    norm_err = float(np.max(np.abs(np.sum(np.abs(u_hat) ** 2, axis=1) - 1.0)))
    if norm_err > 1e-12:
        raise ArithmeticError(f"LLL spinor unit-norm gate failed: {norm_err:.3e}")
    gram = (u_hat.conj().T * (rho ** 2)[None, :]) @ u_hat
    expected_diag = ((2 * n - 1) / float(n)) * np.eye(n, dtype=np.complex128)
    if float(np.max(np.abs(gram - expected_diag))) > 1e-12:
        raise ArithmeticError("LLL quadrature completeness gate failed")

    for arr in (u_hat, rho, z_flat, p_flat, weights):
        arr.setflags(write=False)
    return {
        "u_hat": u_hat,
        "rho": rho,
        "z_cos": z_flat,
        "phi": p_flat,
        "weights": weights,
        "n_points": m_pts,
    }
