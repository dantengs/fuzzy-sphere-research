"""LLL contact vertices. Orbital/flavor ordering is part of the public API.

Orbitals 0..N-1 have m=-s..s, s=(N-1)/2. The four Fock flavors
per orbital are (up,0), (up,1), (down,0), (down,1).
"""
from functools import lru_cache
import numpy as np
from scipy.special import gammaln


def _check_n(n):
    if isinstance(n, bool) or not isinstance(n, (int, np.integer)) or n < 1:
        raise ValueError("N must be a positive integer")
    return int(n)


def contact_cg(n, a, b):
    """<s,a-s;s,b-s|2s,a+b-2s>, using log factorials."""
    n = _check_n(n)
    if any(isinstance(x, bool) or not isinstance(x, (int, np.integer)) or not 0 <= x < n for x in (a, b)):
        raise ValueError("orbital indices out of range")
    def log_choose(m, k):
        return gammaln(m + 1) - gammaln(k + 1) - gammaln(m - k + 1)
    return float(np.exp((log_choose(n-1, a) + log_choose(n-1, b)
                         - log_choose(2*n-2, a+b))/2))


def contact_kernel(n, transfer):
    """K_d[i,j] = CG(i+d,j) CG(j+d,i)."""
    n = _check_n(n)
    if isinstance(transfer, bool) or not isinstance(transfer, (int, np.integer)) or not 0 <= transfer < n:
        raise ValueError("transfer out of range")
    d = int(transfer)
    width = n-d
    c = np.array([[contact_cg(n, i+d, j) for j in range(width)] for i in range(width)])
    return c*c.T


@lru_cache(maxsize=32)
def orbital_bands(n):
    """Real factors F_d with F_d.T @ F_d = K_d; total storage O(N^3)."""
    n = _check_n(n)
    out = []
    for d in range(n):
        k = contact_kernel(n, d)
        eigenvalues, vectors = np.linalg.eigh(k)
        scale = max(float(np.max(np.abs(eigenvalues))), np.finfo(float).tiny)
        if eigenvalues[0] < -64*n*np.finfo(float).eps*scale:
            raise ArithmeticError("contact kernel not positive semidefinite")
        factor = np.sqrt(np.maximum(eigenvalues, 0))[:, None]*vectors.T
        factor.setflags(write=False)
        out.append(factor)
    return tuple(out)


def density_vertices(n):
    """Dense Hermitian orbital vertices in d,row,cos/sin order, for validation."""
    n = _check_n(n)
    out = []
    for d, f in enumerate(orbital_bands(n)):
        j = np.arange(n-d)
        for row in f:
            v = np.zeros((n,n),complex)
            v[j+d,j] = row
            if d == 0:
                out.append(v)
            else:
                out.extend(((v+v.T)/np.sqrt(2), 1j*(v-v.T)/np.sqrt(2)))
    return np.asarray(out)


def trial_frames(n):
    """Occupied frames for up-valley 0 and down-valley 1, shape (2N,N)."""
    n = _check_n(n)
    eye = np.eye(2*n, dtype=complex)
    return eye[:, ::2], eye[:, 1::2]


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
    n = _check_n(n)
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
