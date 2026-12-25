"""Batched HS layers with symmetric channel ordering.

The Gaussian average of each exponential contains noncommuting density
modes. Its local error is generally O(dt**2), making the full interacting
transfer globally first order in dt. The historical class name describes
the palindromic channel ordering, not the convergence order.
"""
import os
import numpy as np
from .model import _check_n, orbital_bands, density_vertices, lll_quadrature
from .native import quadrature_layer, resolve_backend

try:
    import numba as _nb
    _HAS_NUMBA = True
except ImportError:  # pragma: no cover
    _nb = None
    _HAS_NUMBA = False

PAULI = (np.eye(2, dtype=complex), np.array([[0,1],[1,0]],complex),
         np.array([[0,-1j],[1j,0]],complex), np.diag([1.,-1.]).astype(complex))

DISCRETE3_NODES = np.array([-np.sqrt(3.0), 0.0, np.sqrt(3.0)], dtype=np.float64)
DISCRETE3_PROBS = np.array([1.0 / 6.0, 2.0 / 3.0, 1.0 / 6.0], dtype=np.float64)


class Strang2Sym:
    """Stage-major independent fields; written-order product, global O(dt)."""
    def __init__(self, n, g, dt):
        self.n = _check_n(n)
        if not np.isfinite(g) or not 0 <= g <= 4 or not np.isfinite(dt) or dt <= 0:
            raise ValueError("require 0 <= g <= 4 and dt > 0")
        self.g, self.dt = float(g), float(dt)
        self.couplings = np.array([1-g/4, -g/4, -g/4, g/4])
        self.stages = tuple(c for c in (0,1,2,3,2,1,0) if self.couplings[c] != 0)
        self.stage_dt = tuple(dt if c == 3 else dt/2 for c in self.stages)
        self.n_fields = len(self.stages)*self.n**2
        self.bands = orbital_bands(self.n)

    def orbital_fields(self, fields):
        x = np.asarray(fields, dtype=float)
        if x.ndim != 2 or x.shape[1] != self.n**2 or not np.isfinite(x).all():
            raise ValueError("fields must have shape (chains,N^2) and be finite")
        out = np.zeros((len(x),self.n,self.n), complex)
        pos = 0
        for d, f in enumerate(self.bands):
            width = self.n-d
            j = np.arange(width)
            if d == 0:
                out[:,j,j] = x[:,pos:pos+width]@f
                pos += width
            else:
                z = x[:,pos:pos+2*width].reshape(len(x),width,2)
                lower = ((z[:,:,0]+1j*z[:,:,1])@f)/np.sqrt(2)
                out[:,j+d,j] = lower
                out[:,j,j+d] = lower.conj()
                pos += 2*width
        return out

    def factors(self, fields):
        x = np.asarray(fields, dtype=float)
        if x.ndim != 2 or x.shape[1] != self.n_fields or not np.isfinite(x).all():
            raise ValueError("fields must have shape (chains,n_fields) and be finite")
        out = []
        for k, (channel, h) in enumerate(zip(self.stages,self.stage_dt)):
            orbital = self.orbital_fields(x[:,k*self.n**2:(k+1)*self.n**2])
            lam, u = np.linalg.eigh(orbital)
            adj = u.conj().swapaxes(-1,-2)
            z = np.sqrt(complex(-2*h*self.couplings[channel]))
            plus = (u*np.exp(z*lam)[:,None,:])@adj
            mat = np.zeros((len(x),2*self.n,2*self.n),complex)
            if channel == 0:
                mat[:,::2,::2] = mat[:,1::2,1::2] = plus
            elif channel == 3:
                mat[:,::2,::2] = plus
                mat[:,1::2,1::2] = plus.conj().swapaxes(-1,-2)
            else:
                minus = (u*np.exp(-z*lam)[:,None,:])@adj
                even, odd = (plus+minus)/2, (plus-minus)/2
                mat[:,::2,::2] = mat[:,1::2,1::2] = even
                mat[:,::2,1::2] = odd if channel == 1 else -1j*odd
                mat[:,1::2,::2] = odd if channel == 1 else 1j*odd
            out.append(mat)
        return out

    def layer(self, fields):
        factors = self.factors(fields)
        out = factors[0]
        for factor in factors[1:]:
            out = out@factor
        return out


def _pauli_2x2_exp(channel, coupling, half_dt, rho_q, xi):
    """Exact 2x2 valley matrix exp(sqrt(-2*half_dt*coupling) * rho_q * xi * sigma_c)."""
    if channel == 0:
        theta = np.sqrt(2.0 * half_dt * coupling) * rho_q * xi
        c = np.cos(theta) + 1j * np.sin(theta)
        z = np.zeros_like(c)
        return np.stack([np.stack([c, z], axis=-1), np.stack([z, c], axis=-1)], axis=-2)
    if channel == 3:
        theta = np.sqrt(2.0 * half_dt * coupling) * rho_q * xi
        ep = np.cos(theta) + 1j * np.sin(theta)
        em = np.conj(ep)
        z = np.zeros_like(ep)
        return np.stack([np.stack([ep, z], axis=-1), np.stack([z, em], axis=-1)], axis=-2)
    alpha = np.sqrt(-2.0 * half_dt * coupling) * rho_q * xi
    ch = np.cosh(alpha).astype(np.complex128)
    sh = np.sinh(alpha).astype(np.complex128)
    if channel == 1:
        return np.stack([np.stack([ch, sh], axis=-1), np.stack([sh, ch], axis=-1)], axis=-2)
    return np.stack([np.stack([ch, -1j * sh], axis=-1), np.stack([1j * sh, ch], axis=-1)], axis=-2)


if _HAS_NUMBA:
    @_nb.njit(cache=True)
    def _quadrature_strang2_layers_nb(fields, u_hat, rho, active_c, couplings, half_dt):
        chains = fields.shape[0]
        m_pts = u_hat.shape[0]
        n = u_hat.shape[1]
        dim = 2 * n
        n_act = active_c.shape[0]
        out = np.zeros((chains, dim, dim), dtype=np.complex128)
        for b in range(chains):
            for r in range(dim):
                out[b, r, r] = 1.0 + 0.0j

        s_c = np.empty(n_act, dtype=np.float64)
        for idx in range(n_act):
            c = active_c[idx]
            if c == 0 or c == 3:
                s_c[idx] = np.sqrt(2.0 * half_dt * couplings[c])
            else:
                s_c[idx] = np.sqrt(-2.0 * half_dt * couplings[c])

        u_conj = np.conj(u_hat)
        w0 = np.empty(dim, dtype=np.complex128)
        w1 = np.empty(dim, dtype=np.complex128)

        for b in range(chains):
            f_pos = 0
            # Forward half-steps q = 0 .. M-1 in active_c order, fused with backward q = M-1 .. 0
            for visit in range(2 * m_pts):
                if visit < m_pts:
                    q = visit
                    forward = True
                else:
                    q = 2 * m_pts - 1 - visit
                    forward = False
                rq = rho[q]
                m00 = 1.0 + 0.0j
                m01 = 0.0 + 0.0j
                m10 = 0.0 + 0.0j
                m11 = 1.0 + 0.0j
                for step_i in range(n_act):
                    idx = step_i if forward else (n_act - 1 - step_i)
                    c = active_c[idx]
                    val = s_c[idx] * rq * fields[b, f_pos]
                    f_pos += 1
                    if c == 0:
                        e = np.cos(val) + 1j * np.sin(val)
                        n00 = m00 * e; n01 = m01 * e
                        n10 = m10 * e; n11 = m11 * e
                    elif c == 3:
                        ep = np.cos(val) + 1j * np.sin(val)
                        em = np.cos(val) - 1j * np.sin(val)
                        n00 = m00 * ep; n01 = m01 * em
                        n10 = m10 * ep; n11 = m11 * em
                    elif c == 1:
                        ch = np.cosh(val)
                        sh = np.sinh(val)
                        n00 = m00 * ch + m01 * sh; n01 = m00 * sh + m01 * ch
                        n10 = m10 * ch + m11 * sh; n11 = m10 * sh + m11 * ch
                    else:
                        ch = np.cosh(val)
                        sh = np.sinh(val)
                        n00 = m00 * ch + 1j * m01 * sh; n01 = -1j * m00 * sh + m01 * ch
                        n10 = m10 * ch + 1j * m11 * sh; n11 = -1j * m10 * sh + m11 * ch
                    m00, m01, m10, m11 = n00, n01, n10, n11

                d00 = m00 - 1.0
                d01 = m01
                d10 = m10
                d11 = m11 - 1.0
                # Right-multiply out[b] by I + (u_hat[q] u_hat[q]^H) x (M_q - I_2)
                for r in range(dim):
                    s0 = 0.0 + 0.0j
                    s1 = 0.0 + 0.0j
                    for a in range(n):
                        ua = u_hat[q, a]
                        s0 += out[b, r, 2 * a] * ua
                        s1 += out[b, r, 2 * a + 1] * ua
                    w0[r] = s0 * d00 + s1 * d10
                    w1[r] = s0 * d01 + s1 * d11
                for r in range(dim):
                    y0 = w0[r]
                    y1 = w1[r]
                    for a in range(n):
                        uca = u_conj[q, a]
                        out[b, r, 2 * a] += y0 * uca
                        out[b, r, 2 * a + 1] += y1 * uca
        return out


class QuadratureStrang2:
    """True second-order O(dt^2) sign-free HS layer via LLL real-space rank-1 quadrature.

    Each quadrature point q = 0..M-1 (M = N*(2N-1)) defines an exact rank-1
    orbital projector P_q = u_hat_q u_hat_q^H with point density rho_q.
    Written-order palindromic sweep:
      forward  q = 0 .. M-1, active Pauli channels in ascending order, step dt/2
      backward q = M-1 .. 0, active Pauli channels in descending order, step dt/2
    Every factor satisfies B^dagger J B = J and yields nonnegative 4-flavor Fock
    weight |det(B_00)|^2 >= 0 after cancelling the centered c=0 scalar phase.
    """
    convergence_order = 2

    def __init__(self, n, g, dt, *, field_dist="gaussian", use_numba=None, backend=None):
        self.n = _check_n(n)
        if not np.isfinite(g) or not 0 <= g <= 4 or not np.isfinite(dt) or dt <= 0:
            raise ValueError("require 0 <= g <= 4 and dt > 0")
        if field_dist not in ("gaussian", "discrete3"):
            raise ValueError("field_dist must be 'gaussian' or 'discrete3'")
        self.g = float(g)
        self.dt = float(dt)
        self.field_dist = field_dist
        if use_numba is not None and backend is not None:
            raise ValueError("specify either backend or the legacy use_numba option")
        if use_numba is not None:
            backend = "numba" if use_numba and _HAS_NUMBA else "numpy"
        if backend is None:
            backend = os.environ.get("DQCP_V2_LAYER_BACKEND", "auto")
        self.backend, self.native_library = resolve_backend(backend, _HAS_NUMBA)
        self.use_numba = self.backend == "numba"
        self.couplings = np.array([1.0 - self.g / 4.0, -self.g / 4.0, -self.g / 4.0, self.g / 4.0], dtype=np.float64)
        self.active_channels = tuple(c for c in range(4) if self.couplings[c] != 0.0)
        self._active_arr = np.asarray(self.active_channels, dtype=np.int64)
        self.quad = lll_quadrature(self.n)
        self.u_hat = self.quad["u_hat"]
        self.rho = self.quad["rho"]
        self.n_points = self.quad["n_points"]
        self.n_fields = 2 * self.n_points * len(self.active_channels)

    def sample_prior(self, rng, shape):
        if self.field_dist == "gaussian":
            return rng.standard_normal(shape)
        return rng.choice(DISCRETE3_NODES, size=shape, p=DISCRETE3_PROBS)

    def _layer_numpy(self, x):
        chains = len(x)
        dim = 2 * self.n
        out = np.broadcast_to(np.eye(dim, dtype=np.complex128), (chains, dim, dim)).copy()
        half_dt = 0.5 * self.dt
        f_pos = 0
        n_act = len(self.active_channels)
        for visit in range(2 * self.n_points):
            q = visit if visit < self.n_points else (2 * self.n_points - 1 - visit)
            ch_order = self.active_channels if visit < self.n_points else self.active_channels[::-1]
            m2 = np.broadcast_to(np.eye(2, dtype=np.complex128), (chains, 2, 2)).copy()
            for c in ch_order:
                fac = _pauli_2x2_exp(c, self.couplings[c], half_dt, self.rho[q], x[:, f_pos])
                f_pos += 1
                m2 = m2 @ fac
            dm = m2 - np.eye(2, dtype=np.complex128)
            u_q = self.u_hat[q]
            # Project valley-0 and valley-1 columns of out onto u_q: (chains, 2N, 2)
            proj0 = out[:, :, 0::2] @ u_q
            proj1 = out[:, :, 1::2] @ u_q
            w0 = proj0 * dm[:, None, 0, 0] + proj1 * dm[:, None, 1, 0]
            w1 = proj0 * dm[:, None, 0, 1] + proj1 * dm[:, None, 1, 1]
            uc = u_q.conj()
            out[:, :, 0::2] += w0[:, :, None] * uc[None, None, :]
            out[:, :, 1::2] += w1[:, :, None] * uc[None, None, :]
        return out

    def layer(self, fields):
        x = np.asarray(fields, dtype=np.float64)
        if x.ndim != 2 or x.shape[1] != self.n_fields:
            raise ValueError(f"fields must have shape (chains, {self.n_fields})")
        if self.backend == "cpp":
            return quadrature_layer(self.native_library, self, x)
        if not np.isfinite(x).all():
            raise ValueError(f"fields must be finite with shape (chains, {self.n_fields})")
        if self.use_numba:
            return _quadrature_strang2_layers_nb(
                np.ascontiguousarray(x),
                self.u_hat,
                self.rho,
                self._active_arr,
                self.couplings,
                0.5 * self.dt,
            )
        return self._layer_numpy(x)


class ModeStrang2:
    """True second-order O(dt^2) benchmark HS layer via modewise palindromic splitting.

    Merges all N mutually commuting d=0 diagonal orbital modes into one O(N)
    diagonal exponential per channel, and splits remaining d > 0 Hermitian
    band modes individually in palindromic forward + backward half-steps dt/2.
    """
    convergence_order = 2

    def __init__(self, n, g, dt):
        self.n = _check_n(n)
        if not np.isfinite(g) or not 0 <= g <= 4 or not np.isfinite(dt) or dt <= 0:
            raise ValueError("require 0 <= g <= 4 and dt > 0")
        self.g = float(g)
        self.dt = float(dt)
        self.couplings = np.array([1.0 - self.g / 4.0, -self.g / 4.0, -self.g / 4.0, self.g / 4.0], dtype=np.float64)
        self.active_channels = tuple(c for c in range(4) if self.couplings[c] != 0.0)
        self.bands = orbital_bands(self.n)
        self.diag_factor = np.real(self.bands[0])  # (N, N), real diagonal modes

        verts = density_vertices(self.n)[self.n:]  # remaining N^2 - N off-diagonal modes
        evals = []
        evecs = []
        for v in verts:
            w, u = np.linalg.eigh(v)
            evals.append(w)
            evecs.append(u)
        self.off_evals = np.asarray(evals, dtype=np.float64) if evals else np.zeros((0, self.n))
        self.off_evecs = np.asarray(evecs, dtype=np.complex128) if evecs else np.zeros((0, self.n, self.n), dtype=np.complex128)
        self.n_off = len(verts)
        # Per half-sweep: for each active channel, N fields for merged d=0 + (N^2 - N) fields for off-diagonal = N^2
        self.n_fields = 2 * len(self.active_channels) * (self.n ** 2)

    @staticmethod
    def _embed_orbital_exp(plus, minus, channel, n):
        chains = len(plus)
        mat = np.zeros((chains, 2 * n, 2 * n), dtype=np.complex128)
        if channel == 0:
            mat[:, ::2, ::2] = mat[:, 1::2, 1::2] = plus
        elif channel == 3:
            mat[:, ::2, ::2] = plus
            mat[:, 1::2, 1::2] = minus
        else:
            even = 0.5 * (plus + minus)
            odd = 0.5 * (plus - minus)
            mat[:, ::2, ::2] = mat[:, 1::2, 1::2] = even
            mat[:, ::2, 1::2] = odd if channel == 1 else -1j * odd
            mat[:, 1::2, ::2] = odd if channel == 1 else 1j * odd
        return mat

    def _apply_step(self, out, channel, x_slice, half_dt, forward=True):
        z = np.sqrt(complex(-2.0 * half_dt * self.couplings[channel]))
        n = self.n

        def apply_diag(xd):
            diag_vals = xd @ self.diag_factor  # (chains, N)
            ep = np.exp(z * diag_vals)
            em = np.exp(-z * diag_vals)
            plus = np.zeros((len(xd), n, n), dtype=np.complex128)
            minus = np.zeros_like(plus)
            idx = np.arange(n)
            plus[:, idx, idx] = ep
            minus[:, idx, idx] = em
            return self._embed_orbital_exp(plus, minus, channel, n)

        def apply_off(m_idx, xm):
            lam = self.off_evals[m_idx][None, :]
            u = self.off_evecs[m_idx]
            uh = u.conj().T
            ep = np.exp((z * xm)[:, None] * lam)
            plus = np.einsum("ij,cj,jk->cik", u, ep, uh)
            if channel == 0:
                return self._embed_orbital_exp(plus, plus, channel, n)
            em = np.exp((-z * xm)[:, None] * lam)
            minus = np.einsum("ij,cj,jk->cik", u, em, uh)
            return self._embed_orbital_exp(plus, minus, channel, n)

        if forward:
            out = out @ apply_diag(x_slice[:, :n])
            for m_idx in range(self.n_off):
                out = out @ apply_off(m_idx, x_slice[:, n + m_idx])
        else:
            for m_idx in range(self.n_off - 1, -1, -1):
                out = out @ apply_off(m_idx, x_slice[:, n + m_idx])
            out = out @ apply_diag(x_slice[:, :n])
        return out

    def layer(self, fields):
        x = np.asarray(fields, dtype=np.float64)
        if x.ndim != 2 or x.shape[1] != self.n_fields or not np.isfinite(x).all():
            raise ValueError(f"fields must be finite with shape (chains, {self.n_fields})")
        dim = 2 * self.n
        out = np.broadcast_to(np.eye(dim, dtype=np.complex128), (len(x), dim, dim)).copy()
        half_dt = 0.5 * self.dt
        block = self.n ** 2
        pos = 0
        for c in self.active_channels:
            out = self._apply_step(out, c, x[:, pos:pos + block], half_dt, forward=True)
            pos += block
        for c in self.active_channels[::-1]:
            out = self._apply_step(out, c, x[:, pos:pos + block], half_dt, forward=False)
            pos += block
        return out


def make_propagator(kind, n, g, dt, **kwargs):
    """Factory resolving 'strang2_sym' (1st order), 'quadrature_strang2' (2nd order), or 'mode_strang2' (2nd order)."""
    if kind == "strang2_sym":
        return Strang2Sym(n, g, dt)
    if kind == "quadrature_strang2":
        return QuadratureStrang2(n, g, dt, **kwargs)
    if kind == "mode_strang2":
        return ModeStrang2(n, g, dt)
    raise ValueError(f"unknown propagator kind: {kind!r}")
