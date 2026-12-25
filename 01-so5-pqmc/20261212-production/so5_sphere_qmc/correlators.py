"""QR-stabilized unequal-time Green's functions, 9-channel spin-flip spectroscopy, and GEVP.

Uses exact pseudo-unitary duality B^H S B = S between spin-up and spin-down
propagators:
    H_sigma(t1, t2)_{i,j} = <c^dag_{j,sigma}(t2) c_{i,sigma}(t1)>
is evaluated in occupied coordinates via triangular solves. Individual
segments may expand. The full-space transport bounds transient amplification.
    G_up(t2, t1) = S H_dn(t1, t2)^H S,   G_dn(t2, t1) = S H_up(t1, t2)^H S.

Notes on estimators and symmetries:
  - Transverse vector (phi_perp, dphi, ddphi), conserved SO(5) current (current_J, dJ),
    and C2=5 tensor (tensor_T, dT) use spin-flip / spin-raising SO(5) generators whose
    1-point disconnected fluctuations vanish identically in every configuration; they
    coincide with valley-flip partners in the continuum dt -> 0 limit (per-layer
    O(dt^2) splitting accumulates to O(dt) over fixed physical lag tau = d * dt).
  - Spin-flip and spin-raising L=1, 2 channels are averaged over all (2L+1) spatial
    spherical harmonics M = -L..+L (identical ensemble mean to M=0 by exact SO(3)
    symmetry; variance reduction depends on inter-M covariance). Spin-diagonal channels
    (phi_para, dphi_para, rho_odd_L2) and stress_Tmn use M = 0.
  - Singlet S uses closed-form gammaln Hahn polynomials V0 (J=2s), V2 (J=2s-2, N>=3),
    and V4 (J=2s-4, N>=5), with fixed-vector variational GEVP evaluated on held-out
    lags tau > t_d.
  - Fitted decay rates on finite-Theta correlators are effective finite-projection
    decay rates; exterior contamination depends on trial-state sector excitations
    (not only the measured channel gap), so multi-Theta convergence checks are needed.
"""

from contextlib import nullcontext
import math

import numpy as np
from scipy.special import gammaln

from ._xfloat import (
    jackknife_mean_se as _jackknife_stats,
    xf_add,
    xf_chain_weights,
    xf_dyadic_parts,
    xf_to_float,
)
from .stabilization import FrameTransport, check_layers, check_overlap
from .angular import orbital_weights_lmax, spherical_harmonic_bands


def _adjoint(a):
    return a.conj().swapaxes(-1, -2)


def _trial_spin(n, chains, valley):
    base = np.eye(2 * n, dtype=complex)[:, valley::2]
    return np.broadcast_to(base, (chains, 2 * n, n))


class _FrameStack(list):
    """Frames and their certified graph radii at identical projector cuts."""

    def __init__(self, frames, radii):
        super().__init__(frames)
        self.radii = list(radii)


def _subset_frames(frames, active):
    if frames is None:
        return None
    subset = [frame[active] for frame in frames]
    if not hasattr(frames, "radii"):
        return subset
    return _FrameStack(subset, [np.broadcast_to(r, frame.shape[:-2])[active]
                               for frame, r in zip(frames, frames.radii)])


def _left_bases_spin(layers, trial, *, sign_j=1.0, verify_j=True):
    if verify_j:
        check_layers(layers)
    sweep = FrameTransport(trial)
    left = _FrameStack([None] * len(layers) + [trial],
                       [None] * len(layers) + [sweep.radius])
    for t in reversed(range(len(layers))):
        left[t], _, _ = sweep.advance(_adjoint(layers[t]))
        left.radii[t] = sweep.radius
    return left


def _right_qr_spin(layers, trial, *, sign_j=1.0, verify_j=True):
    if verify_j:
        check_layers(layers)
    sweep = FrameTransport(trial)
    qs, ts = _FrameStack([trial], [sweep.radius]), []
    for layer in layers:
        q, a, _ = sweep.advance(layer)
        qs.append(q)
        qs.radii.append(sweep.radius)
        ts.append(a)
    return qs, ts


class PropagatorCache:
    """Stabilized equal- and unequal-time Green's functions for a field configuration."""

    def __init__(self, layers, *, left_up=None, right_qr_up=None, timer=None, verify_j=True):
        self.layers = layers
        self.slices, self.chains, dim, _ = layers.shape
        self.n = dim // 2
        self.metric = np.tile([1.0, -1.0], self.n)
        self._timer = timer

        p_up = _trial_spin(self.n, self.chains, 0)
        p_dn = _trial_spin(self.n, self.chains, 1)

        def _build():
            if verify_j:
                check_layers(layers)
            # Older callers may supply plain lists without certificates. Rebuild
            # them from the actual layers instead of treating their error as zero.
            if right_qr_up is not None and hasattr(right_qr_up[0], "radii"):
                self.q_up, self.t_up = right_qr_up
            else:
                self.q_up, self.t_up = _right_qr_spin(layers, p_up, sign_j=1.0, verify_j=False)
            self.q_dn, self.t_dn = _right_qr_spin(layers, p_dn, sign_j=-1.0, verify_j=False)
            self.l_up = (
                left_up if left_up is not None and hasattr(left_up, "radii")
                else _left_bases_spin(layers, p_up, sign_j=1.0, verify_j=False)
            )
            self.l_dn = _left_bases_spin(layers, p_dn, sign_j=-1.0, verify_j=False)

            # Includes the conditioning of joins even when frames were supplied
            # by a sampler and when the requested pair skips the adverse cut.
            for left, right in ((self.l_up, self.q_up), (self.l_dn, self.q_dn)):
                if not (len(left) == len(right) == len(left.radii) ==
                        len(right.radii) == self.slices + 1):
                    raise ValueError("cached frames and radii must cover every projector cut")
                for l_t, q_t, lr, rr in zip(left, right, left.radii, right.radii):
                    check_overlap(_adjoint(l_t) @ q_t, 1.0, lr, rr)

        if timer is not None:
            with timer.phase("correlator_greens"):
                _build()
        else:
            _build()

        self._rho_up = {}
        self._rho_dn = {}

    @staticmethod
    def _coordinates(left, right):
        lh = _adjoint(left)
        return np.linalg.solve(lh @ right, lh)

    def equal_time(self, t):
        """Return (rho_up(t), rho_dn(t)) of shape (chains, 2n, 2n)."""
        if t not in self._rho_up:
            ru = self.q_up[t] @ self._coordinates(self.l_up[t], self.q_up[t])
            if not np.all(np.isfinite(ru)):
                raise FloatingPointError(f"nonfinite equal-time density at slice {t}")
            rd = np.eye(2 * self.n) - self.metric[:, None] * _adjoint(ru) * self.metric[None, :]
            self._rho_up[t] = ru
            self._rho_dn[t] = rd
        return self._rho_up[t], self._rho_dn[t]

    def displaced_pair(self, t1, t2):
        """Return (rho1_u, rho1_d, rho2_u, rho2_d, H_u, H_d, G_u, G_d) for t2 >= t1."""
        if not (0 <= t1 <= t2 <= self.slices):
            raise ValueError(f"invalid slice pair ({t1}, {t2}) for slices={self.slices}")
        ru1, rd1 = self.equal_time(t1)
        ru2, rd2 = self.equal_time(t2)
        if t1 == t2:
            hu = ru1
            hd = rd1
        else:
            hu = self._backward_hole(self.q_up, self.t_up, self.l_up, t1, t2)
            hd = self._backward_hole(self.q_dn, self.t_dn, self.l_dn, t1, t2)
        gu = self.metric[:, None] * _adjoint(hd) * self.metric[None, :]
        gd = self.metric[:, None] * _adjoint(hu) * self.metric[None, :]
        return ru1, rd1, ru2, rd2, hu, hd, gu, gd

    def iter_pairs(self, pairs):
        """Yield ((t1, t2), greens_tuple) grouping by t2 to share backward triangular solves."""
        by_t2 = {}
        for t1, t2 in pairs:
            by_t2.setdefault(t2, []).append(t1)
        timer = self._timer
        for t2, t1_list in sorted(by_t2.items()):
            t1_sorted = sorted(set(t1_list), reverse=True)
            t1_min = t1_sorted[-1]
            targets = set(t1_sorted)

            with timer.phase("correlator_greens") if timer is not None else nullcontext():
                ru2, rd2 = self.equal_time(t2)
                xu = self._coordinates(self.l_up[t2], self.q_up[t2])
                xd = self._coordinates(self.l_dn[t2], self.q_dn[t2])

            if t2 in targets:
                gu = self.metric[:, None] * _adjoint(rd2) * self.metric[None, :]
                gd = self.metric[:, None] * _adjoint(ru2) * self.metric[None, :]
                yield (t2, t2), (ru2, rd2, ru2, rd2, ru2, rd2, gu, gd)

            for t in reversed(range(t1_min, t2)):
                with timer.phase("correlator_greens") if timer is not None else nullcontext():
                    xu = np.linalg.solve(self.t_up[t], xu)
                    xd = np.linalg.solve(self.t_dn[t], xd)
                    if t in targets:
                        ru1, rd1 = self.equal_time(t)
                        hu = self.q_up[t] @ xu
                        hd = self.q_dn[t] @ xd
                        if not (np.isfinite(hu).all() and np.isfinite(hd).all()):
                            raise FloatingPointError("nonfinite unequal-time hole propagator")
                        gu = self.metric[:, None] * _adjoint(hd) * self.metric[None, :]
                        gd = self.metric[:, None] * _adjoint(hu) * self.metric[None, :]
                if t in targets:
                    yield (t, t2), (ru1, rd1, ru2, rd2, hu, hd, gu, gd)

    @staticmethod
    def _backward_hole(qs, ts, ls, t1, t2):
        lh = _adjoint(ls[t2])
        x = np.linalg.solve(lh @ qs[t2], lh)
        for t in reversed(range(t1, t2)):
            x = np.linalg.solve(ts[t], x)
        hole = qs[t1] @ x
        if not np.isfinite(hole).all():
            raise FloatingPointError("nonfinite unequal-time hole propagator")
        return hole


def _v0_weight_vec(n, m_sum, lo, hi):
    a = np.arange(lo, hi, dtype=float)
    b = m_sum - a
    log_num = (
        gammaln(n) - gammaln(a + 1.0) - gammaln(n - a)
        + gammaln(n) - gammaln(b + 1.0) - gammaln(n - b)
    )
    log_den = gammaln(2 * n - 1.0) - gammaln(m_sum + 1.0) - gammaln(2 * n - 1.0 - m_sum)
    vec = np.exp(0.5 * (log_num - log_den))
    return vec / np.linalg.norm(vec)


def build_pair_wavefunctions(n):
    """Build exact closed-form Hahn-orthogonal symmetric orbital pair matrices."""
    v0_modes = []
    v0_vecs = {}
    for m_sum in range(2 * n - 1):
        lo = max(0, m_sum - n + 1)
        hi = min(m_sum, n - 1) + 1
        vec = _v0_weight_vec(n, m_sum, lo, hi)
        v0_vecs[m_sum] = (lo, hi, vec)
        mat = np.zeros((n, n), dtype=float)
        idx = np.arange(lo, hi)
        mat[idx, m_sum - idx] = vec
        v0_modes.append((m_sum, lo, hi, mat))

    v2_modes = []
    v2_vecs = {}
    if n >= 3:
        for m_sum in range(2, 2 * n - 3):
            lo, hi, w0 = v0_vecs[m_sum]
            a = np.arange(lo, hi, dtype=float)
            b = m_sum - a
            d2 = (a - b) ** 2
            vec = w0 * (d2 - np.dot(w0 ** 2, d2))
            vec -= np.dot(vec, w0) * w0
            vec /= np.linalg.norm(vec)
            if vec[-1] < 0:
                vec = -vec
            v2_vecs[m_sum] = vec
            mat = np.zeros((n, n), dtype=float)
            idx = np.arange(lo, hi)
            mat[idx, m_sum - idx] = vec
            v2_modes.append((m_sum, lo, hi, mat))

    v4_modes = []
    if n >= 5:
        for m_sum in range(4, 2 * n - 5):
            lo, hi, w0 = v0_vecs[m_sum]
            w2 = v2_vecs[m_sum]
            a = np.arange(lo, hi, dtype=float)
            b = m_sum - a
            d4 = ((a - b) / max(1.0, float(n))) ** 4
            vec = w0 * d4
            for _ in range(2):
                vec -= np.dot(vec, w0) * w0
                vec -= np.dot(vec, w2) * w2
            vec /= np.linalg.norm(vec)
            if vec[-1] < 0:
                vec = -vec
            mat = np.zeros((n, n), dtype=float)
            idx = np.arange(lo, hi)
            mat[idx, m_sum - idx] = vec
            v4_modes.append((m_sum, lo, hi, mat))

    j_pair = n - 1
    m_vals = np.arange(2 * n - 1, dtype=float) - j_pair
    if n >= 2:
        stress_w = (3.0 * m_vals ** 2 - j_pair * (j_pair + 1.0)) / float(max(1, n * n))
    else:
        stress_w = np.zeros(1, dtype=float)
    return v0_modes, v2_modes, v4_modes, stress_w


from scipy.linalg import hessenberg as _scipy_hessenberg

def _elem_sym_hessenberg(mat, max_r):
    """Cancellation-free elementary symmetric polynomials e_1..e_{max_r} of mat via unitary Hessenberg."""
    d = mat.shape[0]
    h = _scipy_hessenberg(mat)
    r_max = min(max_r, d)
    pk = np.zeros((6, r_max + 1), dtype=complex)
    pk[0, 0] = 1.0
    for k in range(1, d + 1):
        prev = pk[(k - 1) % 6]
        cur = prev.copy()
        cur[1:] += h[k - 1, k - 1] * prev[:-1]
        subprod = 1.0 + 0.0j
        for i in range(k - 1, 0, -1):
            subprod *= -h[i, i - 1]
            deg = k - i + 1
            if deg > r_max:
                break
            coeff = subprod * h[i - 1, k - 1]
            cur[deg:] += coeff * pk[(i - 1) % 6, :r_max + 1 - deg]
        pk[k % 6] = cur
    out = np.zeros(max_r, dtype=complex)
    out[:r_max] = pk[d % 6, 1:r_max + 1]
    return out


def _apply_band_left(arr_blocks, offset_m, vec, *, transpose=False):
    """Apply Y (or Y^T) from the left to orbital blocks (chains, n, n, 2, 2)."""
    n = arr_blocks.shape[1]
    out_dtype = np.result_type(arr_blocks.dtype, vec.dtype)
    if offset_m == 0:
        return (vec[None, :, None, None, None] * arr_blocks).astype(out_dtype, copy=False)
    out = np.zeros(arr_blocks.shape, dtype=out_dtype)
    if not transpose:
        out[:, offset_m:, :, :, :] = vec[None, :, None, None, None] * arr_blocks[:, :n - offset_m, :, :, :]
    else:
        out[:, :n - offset_m, :, :, :] = vec[None, :, None, None, None] * arr_blocks[:, offset_m:, :, :, :]
    return out


class CorrelatorEstimator:
    """Evaluate all 9 spectroscopic unequal-time channels with zero-disconnected spin-flip estimators.

    When ``higher_order=True``, additionally evaluates 7 higher-rank zero-disconnected
    spin-raising SO(5) channels: ``hook_21`` (C2=6, L=1, N>=3), ``t3`` (C2=9, L=0, N>=3),
    ``dt3`` (C2=9, L=1, N>=4), ``hook_31`` (C2=10, L=1, N>=4), ``t4`` (C2=14, L=0, N>=4),
    ``dt4`` (C2=14, L=1, N>=5), and ``t5`` (C2=20, L=0, N>=5).
    """

    def __init__(self, n, g, *, avg_spatial=True, higher_order=False):
        self.n = int(n)
        self.g = float(g)
        self.avg_spatial = bool(avg_spatial)
        self.higher_order = bool(higher_order)
        wl = orbital_weights_lmax(self.n, lmax=2)
        self.w0 = wl[0]
        self.w1 = wl[1]
        self.w2 = wl[2]
        self.bands_by_l = spherical_harmonic_bands(self.n, lmax=2)
        self.has_l2 = self.n >= 3
        self.has_v2 = self.n >= 3
        self.has_v4 = self.n >= 5
        self.has_stress = self.n >= 2

        v0_modes, v2_modes, v4_modes, stress_w = build_pair_wavefunctions(self.n)
        self.v0_modes = v0_modes
        self.v2_modes = v2_modes
        self.v4_modes = v4_modes
        self.stress_w = stress_w

        self.n_v0 = len(v0_modes)
        self.n_v2 = len(v2_modes)
        self.n_v4 = len(v4_modes)
        all_modes = v0_modes + v2_modes + v4_modes
        self.k_modes = len(all_modes)

        self._p_val = np.zeros((self.k_modes, self.n), dtype=float)
        self._b_for_a = np.zeros((self.k_modes, self.n), dtype=np.intp)
        for k_i, (m_sum, lo, hi, mat) in enumerate(all_modes):
            for a in range(lo, hi):
                self._p_val[k_i, a] = mat[a, m_sum - a]
                self._b_for_a[k_i, a] = m_sum - a

        self._v0_slices = [(lo, hi, mat[np.arange(hi - 1, lo - 1, -1), np.arange(lo, hi)])
                           for _, lo, hi, mat in v0_modes]
        self._v2_slices = [(lo, hi, mat[np.arange(hi - 1, lo - 1, -1), np.arange(lo, hi)])
                           for _, lo, hi, mat in v2_modes]
        self._v4_slices = [(lo, hi, mat[np.arange(hi - 1, lo - 1, -1), np.arange(lo, hi)])
                           for _, lo, hi, mat in v4_modes]

        self.one_body_channels = [
            "phi_perp", "phi_para", "dphi", "dphi_para", "current_J",
        ]
        if self.has_l2:
            self.one_body_channels.extend(["ddphi", "dJ", "rho_odd_L2"])

        self.tensor_channels = ["tensor_T", "dT"]
        self.higher_channels = []
        if self.higher_order:
            if self.n >= 3:
                self.higher_channels.extend(["hook_21", "t3"])
            if self.n >= 4:
                self.higher_channels.extend(["dt3", "hook_31", "t4"])
            if self.n >= 5:
                self.higher_channels.extend(["dt4", "t5"])
        self.singlet_labels = ["H_pair"]
        if self.has_v2:
            self.singlet_labels.append("V2_pair")
        if self.has_v4:
            self.singlet_labels.append("V4_pair")

    def _spin_flip_1body(self, gu_b, gd_b, hu_b, hd_b, ell, *, use_tau_z):
        """Evaluate zero-disconnected-noise <O_spin_flip^dag(t2) O_spin_flip(t1)>_x averaged over 2L+1."""
        c = gu_b.shape[0]
        if use_tau_z:
            tz = np.array([1.0, -1.0])
            gu_m = gu_b * tz[None, None, None, :, None] * tz[None, None, None, None, :]
            gd_m = gd_b * tz[None, None, None, :, None] * tz[None, None, None, None, :]
        else:
            gu_m = gu_b
            gd_m = gd_b

        m_list = self.bands_by_l[ell] if self.avg_spatial else (self.bands_by_l[ell][0],)
        denom = float(2 * ell + 1) if self.avg_spatial else 1.0
        acc = np.zeros(c, dtype=complex)
        for offset_m, vec in m_list:
            orientations = (False,) if offset_m == 0 else (False, True)
            for trans in orientations:
                a_dn = _apply_band_left(gd_m, offset_m, vec, transpose=not trans)
                b_up = _apply_band_left(hu_b, offset_m, vec, transpose=trans)
                a_up = _apply_band_left(gu_m, offset_m, vec, transpose=not trans)
                b_dn = _apply_band_left(hd_b, offset_m, vec, transpose=trans)
                acc += np.einsum("cabvw,cbawv->c", a_dn, b_up) + np.einsum("cabvw,cbawv->c", a_up, b_dn)
        return (acc.real / denom)

    def _diag_spin_1body(self, ru1, rd1, ru2, rd2, hu, hd, gu, gd, ell, *, kind):
        """Evaluate spin-diagonal M=0 1-body channel (phi_para, dphi_para, rho_odd_L2)."""
        n = self.n
        w = (self.w0, self.w1, self.w2)[ell]
        if kind == "tau_z_opp":
            vec = np.repeat(w, 2) * np.tile([1.0, -1.0], n)
            o1 = (ru1.diagonal(axis1=1, axis2=2) - rd1.diagonal(axis1=1, axis2=2)) @ vec
            o2 = (ru2.diagonal(axis1=1, axis2=2) - rd2.diagonal(axis1=1, axis2=2)) @ vec
        elif kind == "id_same":
            vec = np.repeat(w, 2)
            o1 = (ru1.diagonal(axis1=1, axis2=2) + rd1.diagonal(axis1=1, axis2=2)) @ vec
            o2 = (ru2.diagonal(axis1=1, axis2=2) + rd2.diagonal(axis1=1, axis2=2)) @ vec
        else:
            raise ValueError(f"unknown kind {kind}")
        conn = (
            np.einsum("i,j,cij,cji->c", vec, vec, gu, hu)
            + np.einsum("i,j,cij,cji->c", vec, vec, gd, hd)
        )
        return (o2 * o1 + conn).real, o2.real, o1.real

    def _tensor_spin_raising(self, gu_b, gd_b, hu_b, hd_b, ell):
        """Zero-disconnected 4-term Wick contraction for C2=5 spin-raising T_{s+, L}."""
        c = gu_b.shape[0]
        n = self.n
        tz = np.array([1.0, -1.0])
        gu_tz = gu_b * tz[None, None, None, :, None] * tz[None, None, None, None, :]
        gd_tz = gd_b * tz[None, None, None, :, None] * tz[None, None, None, None, :]
        gu_tz_2d = gu_tz.transpose(0, 1, 3, 2, 4).reshape(c, 2 * n, 2 * n)
        gd_tz_2d = gd_tz.transpose(0, 1, 3, 2, 4).reshape(c, 2 * n, 2 * n)
        hu_2d = hu_b.transpose(0, 1, 3, 2, 4).reshape(c, 2 * n, 2 * n)
        hd_2d = hd_b.transpose(0, 1, 3, 2, 4).reshape(c, 2 * n, 2 * n)

        m_list = self.bands_by_l[ell] if self.avg_spatial else (self.bands_by_l[ell][0],)
        denom = float(2 * ell + 1) if self.avg_spatial else 1.0
        acc = np.zeros(c, dtype=complex)

        for g_tz_b, g_tz_2d, h_b, h_2d in ((gu_tz, gu_tz_2d, hd_b, hd_2d), (gd_tz, gd_tz_2d, hu_b, hu_2d)):
            m00 = g_tz_2d @ h_2d
            tr00 = m00.trace(axis1=1, axis2=2)
            if ell == 0:
                tr00_sq = np.einsum("cij,cji->c", m00, m00)
                acc += 0.5 * (2.0 * (tr00 ** 2) - 2.0 * tr00_sq)
            else:
                for offset_m, vec in m_list:
                    orientations = (False,) if offset_m == 0 else (False, True)
                    for trans in orientations:
                        yd_g = _apply_band_left(g_tz_b, offset_m, vec, transpose=not trans).transpose(0, 1, 3, 2, 4).reshape(c, 2 * n, 2 * n)
                        y_h = _apply_band_left(h_b, offset_m, vec, transpose=trans).transpose(0, 1, 3, 2, 4).reshape(c, 2 * n, 2 * n)
                        m_l0 = yd_g @ h_2d
                        m_0l = g_tz_2d @ y_h
                        m_ll = yd_g @ y_h
                        tr_l0 = m_l0.trace(axis1=1, axis2=2)
                        tr_0l = m_0l.trace(axis1=1, axis2=2)
                        tr_ll = m_ll.trace(axis1=1, axis2=2)
                        term = (
                            tr_l0 * tr_0l
                            + tr_ll * tr00
                            - np.einsum("cij,cji->c", m_ll, m00)
                            - np.einsum("cij,cji->c", m_l0, m_0l)
                        )
                        acc += 0.5 * term

        return (acc.real / denom)

    def _higher_spin_raising(self, gu_b, gd_b, hu_b, hd_b):
        """Zero-disconnected higher-rank SO(5) spin-raising channels via Newton & Jacobi identities.

        Channels (normalized by 1/r! for L=0 and 1/(r-1)! for L=1 insertions, spin-averaged):
          - t3  (C2=9,  L=0, P=-1, N>=3): e3(M)
          - t4  (C2=14, L=0, P=+1, N>=4): e4(M)
          - t5  (C2=20, L=0, P=-1, N>=5): e5(M)
          - dt3 (C2=9,  L=1, P=-1, N>=4): d2/de*de e3(M(e*, e)) with A1 = Y_1M x tau_z
          - dt4 (C2=14, L=1, P=+1, N>=5): d2/de*de e4(M(e*, e)) with A1 = Y_1M x tau_z
          - hook_21 (C2=6,  L=1, P=-1, N>=3): d2/de*de e2(M(e*, e)) with A1 = Y_1M x I_tau
          - hook_31 (C2=10, L=1, P=+1, N>=4): d2/de*de e3(M(e*, e)) with A1 = Y_1M x I_tau
        """
        c = gu_b.shape[0]
        n = self.n
        d = 2 * n
        out = {name: np.zeros(c, dtype=complex) for name in self.higher_channels}
        if not out:
            return {}

        tz = np.array([1.0, -1.0])
        gu_tz = gu_b * tz[None, None, None, :, None] * tz[None, None, None, None, :]
        gd_tz = gd_b * tz[None, None, None, :, None] * tz[None, None, None, None, :]
        gu_ltz = gu_b * tz[None, None, None, :, None]
        gd_ltz = gd_b * tz[None, None, None, :, None]
        gu_rtz = gu_b * tz[None, None, None, None, :]
        gd_rtz = gd_b * tz[None, None, None, None, :]

        def _to2d(x):
            return x.transpose(0, 1, 3, 2, 4).reshape(c, d, d)

        m_list = self.bands_by_l[1] if self.avg_spatial else (self.bands_by_l[1][0],)
        denom = float(3) if self.avg_spatial else 1.0

        for g_raw_b, g_tz_b, g_ltz_b, g_rtz_b, h_b in (
            (gu_b, gu_tz, gu_ltz, gu_rtz, hd_b),
            (gd_b, gd_tz, gd_ltz, gd_rtz, hu_b),
        ):
            g_tz_2d = _to2d(g_tz_b)
            g_ltz_2d = _to2d(g_ltz_b)
            h_2d = _to2d(h_b)

            m00 = g_tz_2d @ h_2d
            p1 = m00.trace(axis1=1, axis2=2)
            e1 = p1
            e2 = e3 = e4 = e5 = None
            if n >= 3:
                p2 = np.einsum("cij,cji->c", m00, m00)
                e2 = 0.5 * (p1 * p1 - p2)
                m00_2 = m00 @ m00
                p3 = np.einsum("cij,cji->c", m00_2, m00)
                e3 = (p1 ** 3 - 3.0 * p1 * p2 + 2.0 * p3) / 6.0
            if n >= 4:
                p4 = np.einsum("cij,cji->c", m00_2, m00_2)
                e4 = (p1 ** 4 - 6.0 * (p1 ** 2) * p2 + 8.0 * p1 * p3 + 3.0 * (p2 ** 2) - 6.0 * p4) / 24.0
            if n >= 5:
                m00_3 = m00_2 @ m00
                p5 = np.einsum("cij,cji->c", m00_3, m00_2)
                e5 = (
                    p1 ** 5
                    - 10.0 * (p1 ** 3) * p2
                    + 20.0 * (p1 ** 2) * p3
                    + 15.0 * p1 * (p2 ** 2)
                    - 30.0 * p1 * p4
                    - 20.0 * p2 * p3
                    + 24.0 * p5
                ) / 120.0
            # Guard Newton power-sum identities against near-node catastrophic cancellation
            if n >= 3:
                ap1 = np.abs(p1)
                ap2 = np.abs(p2)
                ap3 = np.abs(p3)
                need_hess = (ap1 ** 3 + 3.0 * ap1 * ap2 + 2.0 * ap3) > 1e4 * (6.0 * np.abs(e3) + 1e-30)
                if n >= 4:
                    ap4 = np.abs(p4)
                    s4 = ap1 ** 4 + 6.0 * (ap1 ** 2) * ap2 + 8.0 * ap1 * ap3 + 3.0 * (ap2 ** 2) + 6.0 * ap4
                    need_hess = need_hess | (s4 > 1e4 * (24.0 * np.abs(e4) + 1e-30))
                if n >= 5:
                    ap5 = np.abs(p5)
                    s5 = (
                        ap1 ** 5 + 10.0 * (ap1 ** 3) * ap2 + 20.0 * (ap1 ** 2) * ap3
                        + 15.0 * ap1 * (ap2 ** 2) + 30.0 * ap1 * ap4 + 20.0 * ap2 * ap3 + 24.0 * ap5
                    )
                    need_hess = need_hess | (s5 > 1e4 * (120.0 * np.abs(e5) + 1e-30))
                max_r = min(5, n)
                for ci in np.where(need_hess)[0]:
                    ev = _elem_sym_hessenberg(m00[ci], max_r)
                    e1[ci] = ev[0]
                    e2[ci] = ev[1]
                    e3[ci] = ev[2]
                    if n >= 4:
                        e4[ci] = ev[3]
                    if n >= 5:
                        e5[ci] = ev[4]
                out["t3"] += 0.5 * e3
                if n >= 4:
                    out["t4"] += 0.5 * e4
                if n >= 5:
                    out["t5"] += 0.5 * e5

            for offset_m, vec in m_list:
                orientations = (False,) if offset_m == 0 else (False, True)
                for trans in orientations:
                    y_h = _to2d(_apply_band_left(h_b, offset_m, vec, transpose=trans))

                    if n >= 4:
                        yd_g_tz = _to2d(_apply_band_left(g_tz_b, offset_m, vec, transpose=not trans))
                        m10 = yd_g_tz @ h_2d
                        m01 = g_tz_2d @ y_h
                        m11 = yd_g_tz @ y_h

                        c0 = m11.trace(axis1=1, axis2=2)
                        c1 = np.einsum("cij,cji->c", m00, m11)
                        c2 = np.einsum("cij,cji->c", m00_2, m11)
                        a0 = m10.trace(axis1=1, axis2=2)
                        a1 = np.einsum("cij,cji->c", m00, m10)
                        b0 = m01.trace(axis1=1, axis2=2)
                        b1 = np.einsum("cij,cji->c", m00, m01)
                        d00 = np.einsum("cij,cji->c", m10, m01)
                        m00_m10 = m00 @ m10
                        m00_m01 = m00 @ m01
                        d10 = np.einsum("cij,cji->c", m00_m10, m01)
                        d01 = np.einsum("cij,cji->c", m10, m00_m01)

                        dt3_term = (
                            e2 * c0 - e1 * c1 + c2
                            + e1 * (a0 * b0 - d00)
                            - (a1 * b0 + a0 * b1 - d10 - d01)
                        )
                        out["dt3"] += 0.5 * dt3_term / denom

                        if n >= 5:
                            c3 = np.einsum("cij,cji->c", m00_3, m11)
                            m00_2_m10 = m00_2 @ m10
                            m00_2_m01 = m00_2 @ m01
                            a2 = m00_2_m10.trace(axis1=1, axis2=2)
                            b2 = m00_2_m01.trace(axis1=1, axis2=2)
                            d11 = np.einsum("cij,cji->c", m00_m10, m00_m01)
                            d20 = np.einsum("cij,cji->c", m00_2_m10, m01)
                            d02 = np.einsum("cij,cji->c", m10, m00_2_m01)
                            dt4_term = (
                                e3 * c0 - e2 * c1 + e1 * c2 - c3
                                + e2 * (a0 * b0 - d00)
                                - e1 * (a1 * b0 + a0 * b1 - d10 - d01)
                                + (a2 * b0 + a1 * b1 + a0 * b2 - d20 - d11 - d02)
                            )
                            out["dt4"] += 0.5 * dt4_term / denom

                    yd_g_rtz = _to2d(_apply_band_left(g_rtz_b, offset_m, vec, transpose=not trans))
                    yd_g_raw = _to2d(_apply_band_left(g_raw_b, offset_m, vec, transpose=not trans))
                    h10 = yd_g_rtz @ h_2d
                    h01 = g_ltz_2d @ y_h
                    h11 = yd_g_raw @ y_h

                    hc0 = h11.trace(axis1=1, axis2=2)
                    hc1 = np.einsum("cij,cji->c", m00, h11)
                    ha0 = h10.trace(axis1=1, axis2=2)
                    hb0 = h01.trace(axis1=1, axis2=2)
                    hd00 = np.einsum("cij,cji->c", h10, h01)
                    h21_term = e1 * hc0 - hc1 + (ha0 * hb0 - hd00)
                    out["hook_21"] += 0.5 * h21_term / denom

                    if n >= 4:
                        hc2 = np.einsum("cij,cji->c", m00_2, h11)
                        ha1 = np.einsum("cij,cji->c", m00, h10)
                        hb1 = np.einsum("cij,cji->c", m00, h01)
                        hd10 = np.einsum("cij,cji->c", m00 @ h10, h01)
                        hd01 = np.einsum("cij,cji->c", h10, m00 @ h01)
                        h31_term = (
                            e2 * hc0 - e1 * hc1 + hc2
                            + e1 * (ha0 * hb0 - hd00)
                            - (ha1 * hb0 + ha0 * hb1 - hd10 - hd01)
                        )
                        out["hook_31"] += 0.5 * h31_term / denom

        return {k: v.real for k, v in out.items()}

    def _pair_1pt_and_meff(self, ru, rd, slices_info, mode_weights=None):
        """Compute <O>_x and M_eff_up, M_eff_dn of shape (chains, 2n, 2n) in O(N^3)."""
        c = len(ru)
        n = self.n
        ru4 = ru.reshape(c, n, 2, n, 2)
        rd4 = rd.reshape(c, n, 2, n, 2)
        meff_u = np.zeros((c, n, 2, n, 2), dtype=complex)
        meff_d = np.zeros((c, n, 2, n, 2), dtype=complex)
        one_pt = np.zeros(c, dtype=complex)

        for idx_r, (lo, hi, vec) in enumerate(slices_info):
            lam = 1.0 if mode_weights is None else float(mode_weights[idx_r])
            if lam == 0.0:
                continue
            rev_idx = np.arange(hi - 1, lo - 1, -1)
            fwd_idx = np.arange(lo, hi)
            u_sub = ru4[:, rev_idx, :, :, :][:, :, :, rev_idx, :]
            d_sub = rd4[:, rev_idx, :, :, :][:, :, :, rev_idx, :]
            wt_2d = lam * np.outer(vec, vec)
            d_fwd = rd4[:, fwd_idx, :, :, :][:, :, :, fwd_idx, :]
            one_pt += np.einsum("bd,cbvdw,cbvdw->c", wt_2d, u_sub, d_fwd[:, :, ::-1, :, ::-1])

            u_contrib = (wt_2d.T[None, :, None, :, None]
                         * u_sub.transpose(0, 3, 4, 1, 2)[:, :, ::-1, :, ::-1])
            d_contrib = (wt_2d.T[None, :, None, :, None]
                         * d_sub.transpose(0, 3, 4, 1, 2)[:, :, ::-1, :, ::-1])
            meff_u[:, lo:hi, :, lo:hi, :] += u_contrib
            meff_d[:, lo:hi, :, lo:hi, :] += d_contrib

        return one_pt, meff_u.reshape(c, 2 * n, 2 * n), meff_d.reshape(c, 2 * n, 2 * n)

    def _pair_channels(self, ru1, rd1, ru2, rd2, hu, hd, gu, gd):
        """Evaluate singlet matrix (H_pair, V2_pair[, V4_pair]) and L=2 stress tensor."""
        c = len(ru1)
        n = self.n
        k = self.k_modes

        o1_v0, mu1_v0, md1_v0 = self._pair_1pt_and_meff(ru1, rd1, self._v0_slices)
        o2_v0, mu2_v0, md2_v0 = self._pair_1pt_and_meff(ru2, rd2, self._v0_slices)
        s_ops1 = [(o1_v0, mu1_v0, md1_v0)]
        s_ops2 = [(o2_v0, mu2_v0, md2_v0)]
        s_ranges = [(0, self.n_v0)]

        if self.has_v2:
            o1_v2, mu1_v2, md1_v2 = self._pair_1pt_and_meff(ru1, rd1, self._v2_slices)
            o2_v2, mu2_v2, md2_v2 = self._pair_1pt_and_meff(ru2, rd2, self._v2_slices)
            s_ops1.append((o1_v2, mu1_v2, md1_v2))
            s_ops2.append((o2_v2, mu2_v2, md2_v2))
            s_ranges.append((self.n_v0, self.n_v0 + self.n_v2))

        if self.has_v4:
            o1_v4, mu1_v4, md1_v4 = self._pair_1pt_and_meff(ru1, rd1, self._v4_slices)
            o2_v4, mu2_v4, md2_v4 = self._pair_1pt_and_meff(ru2, rd2, self._v4_slices)
            s_ops1.append((o1_v4, mu1_v4, md1_v4))
            s_ops2.append((o2_v4, mu2_v4, md2_v4))
            s_ranges.append((self.n_v0 + self.n_v2, self.k_modes))

        if self.has_stress:
            o1_st, mu1_st, md1_st = self._pair_1pt_and_meff(
                ru1, rd1, self._v0_slices, mode_weights=self.stress_w
            )
            o2_st, mu2_st, md2_st = self._pair_1pt_and_meff(
                ru2, rd2, self._v0_slices, mode_weights=self.stress_w
            )

        gu4 = gu.reshape(c, n, 2, n, 2)
        gd4 = gd.reshape(c, n, 2, n, 2)
        hu4 = hu.reshape(c, n, 2, n, 2)
        hd4 = hd.reshape(c, n, 2, n, 2)
        p_val = self._p_val
        b_idx = self._b_for_a

        pi_gt = np.zeros((c, k, k), dtype=complex)
        pi_lt = np.zeros((c, k, k), dtype=complex)

        for v in (0, 1):
            vb = 1 - v
            for w in (0, 1):
                wb = 1 - w
                gu_vw = gu4[:, :, v, :, w]
                gd_vw = gd4[:, :, vb, :, wb]
                hu_vw = hu4[:, :, v, :, w]
                hd_vw = hd4[:, :, vb, :, wb]

                l_gt = np.ascontiguousarray(
                    (p_val[None, :, :, None] * gd_vw[:, b_idx, :]).reshape(c, k, n * n)
                )
                r_gt = np.ascontiguousarray(
                    (gu_vw[:, :, b_idx].transpose(0, 2, 1, 3) * p_val[None, :, None, :]).reshape(c, k, n * n)
                )
                pi_gt += np.matmul(l_gt, r_gt.swapaxes(-1, -2))

                l_lt = np.ascontiguousarray(
                    (p_val[None, :, :, None] * hd_vw[:, b_idx, :]).reshape(c, k, n * n)
                )
                r_lt = np.ascontiguousarray(
                    (hu_vw[:, :, b_idx].transpose(0, 2, 1, 3) * p_val[None, :, None, :]).reshape(c, k, n * n)
                )
                pi_lt += np.matmul(l_lt, r_lt.swapaxes(-1, -2))

        ladder = pi_gt * pi_lt.swapaxes(-1, -2)

        ns = len(s_ops1)
        singlet_2pt = np.empty((c, ns, ns), dtype=float)
        singlet_1pt_t2 = np.empty((c, ns), dtype=float)
        singlet_1pt_t1 = np.empty((c, ns), dtype=float)
        for a in range(ns):
            o2_a, mu2_a, md2_a = s_ops2[a]
            singlet_1pt_t2[:, a] = o2_a.real
            singlet_1pt_t1[:, a] = s_ops1[a][0].real
            mu2_gd = mu2_a @ gd
            md2_gu = md2_a @ gu
            r2_lo, r2_hi = s_ranges[a]
            for b in range(ns):
                o1_b, mu1_b, md1_b = s_ops1[b]
                p1 = o2_a * o1_b
                p2 = np.einsum("cij,cji->c", mu2_gd, mu1_b @ hd)
                p3 = np.einsum("cij,cji->c", md2_gu, md1_b @ hu)
                r1_lo, r1_hi = s_ranges[b]
                p4 = ladder[:, r2_lo:r2_hi, r1_lo:r1_hi].sum(axis=(1, 2))
                singlet_2pt[:, a, b] = (p1 + p2 + p3 + p4).real

        stress_2pt = None
        stress_1pt_t2 = None
        stress_1pt_t1 = None
        if self.has_stress:
            p1_s = o2_st * o1_st
            p2_s = np.einsum("cij,cji->c", mu2_st @ gd, mu1_st @ hd)
            p3_s = np.einsum("cij,cji->c", md2_st @ gu, md1_st @ hu)
            p4_s = np.einsum(
                "i,cij,j->c",
                self.stress_w,
                ladder[:, :self.n_v0, :self.n_v0],
                self.stress_w,
            )
            stress_2pt = (p1_s + p2_s + p3_s + p4_s).real
            stress_1pt_t2 = o2_st.real
            stress_1pt_t1 = o1_st.real

        return singlet_2pt, singlet_1pt_t2, singlet_1pt_t1, stress_2pt, stress_1pt_t2, stress_1pt_t1

    def evaluate_pair(self, greens):
        """Evaluate all 9 channels for one (t1, t2) displaced Green's function tuple."""
        ru1, rd1, ru2, rd2, hu, hd, gu, gd = greens
        c = len(ru1)
        n = self.n
        gu_b = gu.reshape(c, n, 2, n, 2).transpose(0, 1, 3, 2, 4)
        gd_b = gd.reshape(c, n, 2, n, 2).transpose(0, 1, 3, 2, 4)
        hu_b = hu.reshape(c, n, 2, n, 2).transpose(0, 1, 3, 2, 4)
        hd_b = hd.reshape(c, n, 2, n, 2).transpose(0, 1, 3, 2, 4)

        out_2pt = {}
        out_1pt_t2 = {}
        out_1pt_t1 = {}

        out_2pt["phi_perp"] = self._spin_flip_1body(gu_b, gd_b, hu_b, hd_b, 0, use_tau_z=True)
        out_2pt["dphi"] = self._spin_flip_1body(gu_b, gd_b, hu_b, hd_b, 1, use_tau_z=True)
        out_2pt["current_J"] = self._spin_flip_1body(gu_b, gd_b, hu_b, hd_b, 1, use_tau_z=False)
        if self.has_l2:
            out_2pt["ddphi"] = self._spin_flip_1body(gu_b, gd_b, hu_b, hd_b, 2, use_tau_z=True)
            out_2pt["dJ"] = self._spin_flip_1body(gu_b, gd_b, hu_b, hd_b, 2, use_tau_z=False)

        for name, ell, kind in (
            ("phi_para", 0, "tau_z_opp"),
            ("dphi_para", 1, "tau_z_opp"),
        ):
            v2, v1_t2, v1_t1 = self._diag_spin_1body(ru1, rd1, ru2, rd2, hu, hd, gu, gd, ell, kind=kind)
            out_2pt[name] = v2
            out_1pt_t2[name] = v1_t2
            out_1pt_t1[name] = v1_t1
        if self.has_l2:
            v2, v1_t2, v1_t1 = self._diag_spin_1body(ru1, rd1, ru2, rd2, hu, hd, gu, gd, 2, kind="id_same")
            out_2pt["rho_odd_L2"] = v2
            out_1pt_t2["rho_odd_L2"] = v1_t2
            out_1pt_t1["rho_odd_L2"] = v1_t1

        out_2pt["tensor_T"] = self._tensor_spin_raising(gu_b, gd_b, hu_b, hd_b, 0)
        out_2pt["dT"] = self._tensor_spin_raising(gu_b, gd_b, hu_b, hd_b, 1)
        if self.higher_order:
            out_2pt.update(self._higher_spin_raising(gu_b, gd_b, hu_b, hd_b))

        s2, s1_t2, s1_t1, st2, st1_t2, st1_t1 = self._pair_channels(
            ru1, rd1, ru2, rd2, hu, hd, gu, gd
        )
        out_2pt["singlet_S"] = s2
        out_1pt_t2["singlet_S"] = s1_t2
        out_1pt_t1["singlet_S"] = s1_t1
        if self.has_stress:
            out_2pt["stress_Tmn"] = st2
            out_1pt_t2["stress_Tmn"] = st1_t2
            out_1pt_t1["stress_Tmn"] = st1_t1

        return out_2pt, out_1pt_t2, out_1pt_t1


def _validate_tau_steps(tau_steps, slices, min_buffer):
    if isinstance(tau_steps, np.ndarray):
        if tau_steps.ndim != 1:
            raise ValueError("tau_steps must be a 1D sequence of integers")
        raw_list = tau_steps.tolist()
    else:
        raw_list = list(tau_steps)
    if len(raw_list) == 0:
        raise ValueError("tau_steps must be non-empty")
    clean = []
    for d in raw_list:
        if not isinstance(d, (int, np.integer)) or isinstance(d, bool):
            raise ValueError(f"tau step {d!r} must be an exact integer")
        d_i = int(d)
        if d_i < 0 or d_i > slices - 2 * min_buffer:
            raise ValueError(f"tau step {d_i} out of range for slices={slices}, min_buffer={min_buffer}")
        clean.append(d_i)
    if any(clean[i] >= clean[i + 1] for i in range(len(clean) - 1)):
        raise ValueError("tau_steps must be strictly ascending without duplicates")
    return clean


def build_time_pairs(slices, tau_steps, *, n_anchors=1, min_buffer=0, anchor_grid_step=None):
    """Build reflection-symmetric slice pairs (t1, t2) for each step displacement d.

    Every step d is strictly symmetric under imaginary-time reflection
    (t1, t2) <-> (slices - t2, slices - t1) so both even and odd d share
    the exact same mean midpoint slices / 2. Because strict reflection symmetry
    forces even d to have an odd pair count (including the self-reflected midpoint)
    and odd d to have an even pair count, `n_anchors` sets the target anchor span
    around the midpoint rather than a parity-violating exact pair count.
    """
    if not isinstance(slices, (int, np.integer)) or isinstance(slices, bool) or slices < 2 or slices % 2:
        raise ValueError("slices must be an even integer >= 2")
    if not isinstance(n_anchors, (int, np.integer)) or isinstance(n_anchors, bool) or n_anchors < 1:
        raise ValueError("n_anchors must be an integer >= 1")
    if not isinstance(min_buffer, (int, np.integer)) or isinstance(min_buffer, bool) or min_buffer < 0:
        raise ValueError("min_buffer must be an integer >= 0")
    slices = int(slices)
    n_anchors = int(n_anchors)
    min_buffer = int(min_buffer)
    clean_steps = _validate_tau_steps(tau_steps, slices, min_buffer)

    # An explicit common time grid gives Richardson meshes identical physical
    # insertions. Even counts on an integer midpoint omit the midpoint itself.
    if anchor_grid_step is not None:
        if (isinstance(anchor_grid_step, bool) or not isinstance(anchor_grid_step, (int, np.integer))
                or anchor_grid_step < 1):
            raise ValueError("anchor_grid_step must be a positive integer")
        stride = int(anchor_grid_step)
        if slices % stride or any(d % stride for d in clean_steps):
            raise ValueError("all lags and the total length must lie on the common anchor grid")
        mapping = {}
        for d in clean_steps:
            span = (slices - d) // stride
            center, half = divmod(span, 2)
            count = n_anchors // 2
            if half and n_anchors % 2:
                raise ValueError("an odd anchor count requires a midpoint on the common anchor grid")
            starts = [center] if n_anchors % 2 else []
            for offset in range(1, count + 1):
                starts.extend((center - offset + half, center + offset))
            pairs = [(start * stride, start * stride + d) for start in sorted(starts)]
            if pairs[0][0] < min_buffer or pairs[-1][1] > slices - min_buffer:
                raise ValueError("requested common-grid anchor count does not fit the exterior buffer")
            mapping[d] = pairs
        return sorted({pair for pairs in mapping.values() for pair in pairs}), mapping

    step_map = {}
    unique = set()
    for d in clean_steps:
        lo = min_buffer
        hi = slices - min_buffer - d
        # Integer arithmetic keeps reflection exact even above float64's exact
        # integer range. Odd lags require both central neighbors.
        t1_lo = (slices - d) // 2
        t1_hi = (slices - d + 1) // 2
        radius = min((n_anchors - 1) // 2, t1_lo - lo, hi - t1_hi)
        if radius < 0:
            raise ValueError("no reflection-symmetric insertion pairs satisfy min_buffer")
        valid_t1 = range(t1_lo - radius, t1_hi + radius + 1)
        pairs = [(t1, t1 + d) for t1 in valid_t1]
        step_map[d] = pairs
        unique.update(pairs)
    return sorted(unique), step_map


def _scaled_weighted_values(values, mantissa, exponent_shift):
    """Apply per-chain weights m * 2**shift after combining observable exponents."""
    shape = (len(mantissa),) + (1,) * (values.ndim - 1)
    ym, ye = np.frexp(values)
    return np.ldexp(ym * mantissa.reshape(shape), ye + exponent_shift.reshape(shape))


class CorrelatorAccumulator:
    """Online sweep accumulator storing importance-weighted per-chain correlator sums."""

    def __init__(self, n, g, slices, dt, tau_steps, *, n_anchors=1, min_buffer=0, avg_spatial=True, higher_order=False):
        # Validate slices, tau_steps, n_anchors, min_buffer strictly before int() conversion
        self.unique_pairs, self.step_map = build_time_pairs(
            slices, tau_steps, n_anchors=n_anchors, min_buffer=min_buffer
        )
        self.estimator = CorrelatorEstimator(n, g, avg_spatial=avg_spatial, higher_order=higher_order)
        self.n = int(n)
        self.slices = int(slices)
        self.dt = float(dt)
        self.n_anchors = int(n_anchors)
        self.min_buffer = int(min_buffer)
        self.tau_steps = sorted(self.step_map.keys())
        self.taus = [d * self.dt for d in self.tau_steps]
        self.unique_times = sorted({t for pair in self.unique_pairs for t in pair})
        self._time_idx = {t: i for i, t in enumerate(self.unique_times)}
        self.n_taus = len(self.tau_steps)
        self.n_singlet = len(self.estimator.singlet_labels)
        self.count = 0
        self._initialized = False
        self.weight_sum = None
        self.weight_exp = None
        self.sums_2pt = {}
        self.sums_1pt_t2 = {}
        self.sums_1pt_t1 = {}
        self.sums_1pt_by_time = {}

    def _init_buffers(self, chains):
        self.chains = chains
        n_u = len(self.unique_times)
        self.weight_sum = np.zeros(chains, dtype=float)
        self.weight_exp = np.full(chains, -10**9, dtype=np.int64)
        for name in (
            self.estimator.one_body_channels
            + self.estimator.tensor_channels
            + self.estimator.higher_channels
        ):
            self.sums_2pt[name] = np.zeros((chains, self.n_taus), dtype=float)
        for name in ("phi_para", "dphi_para") + (("rho_odd_L2",) if self.estimator.has_l2 else ()):
            self.sums_1pt_t2[name] = np.zeros((chains, self.n_taus), dtype=float)
            self.sums_1pt_t1[name] = np.zeros((chains, self.n_taus), dtype=float)
            self.sums_1pt_by_time[name] = np.zeros((chains, n_u), dtype=float)
        self.sums_2pt["singlet_S"] = np.zeros(
            (chains, self.n_taus, self.n_singlet, self.n_singlet), dtype=float
        )
        self.sums_1pt_t2["singlet_S"] = np.zeros((chains, self.n_taus, self.n_singlet), dtype=float)
        self.sums_1pt_t1["singlet_S"] = np.zeros((chains, self.n_taus, self.n_singlet), dtype=float)
        self.sums_1pt_by_time["singlet_S"] = np.zeros((chains, n_u, self.n_singlet), dtype=float)
        if self.estimator.has_stress:
            self.sums_2pt["stress_Tmn"] = np.zeros((chains, self.n_taus), dtype=float)
            self.sums_1pt_t2["stress_Tmn"] = np.zeros((chains, self.n_taus), dtype=float)
            self.sums_1pt_t1["stress_Tmn"] = np.zeros((chains, self.n_taus), dtype=float)
            self.sums_1pt_by_time["stress_Tmn"] = np.zeros((chains, n_u), dtype=float)
        self._initialized = True

    def accumulate(self, layers, *, left_up=None, right_qr_up=None, weights=None, timer=None):
        chains = layers.shape[1]
        if not self._initialized:
            self._init_buffers(chains)
        if weights is None:
            w = np.ones(chains, dtype=float)
        else:
            w = np.asarray(weights, dtype=float)
            if w.shape != (chains,) or not np.isfinite(w).all() or np.any(w < 0.0):
                raise ValueError("correlator weights must be finite nonnegative of shape (chains,)")

        active = np.where(w > 0.0)[0]
        if len(active) == 0:
            self.count += 1
            return

        if len(active) == chains:
            sub_layers, sub_left, sub_rqr = layers, left_up, right_qr_up
        else:
            sub_layers = layers[:, active]
            sub_left = _subset_frames(left_up, active)
            sub_rqr = (
                (_subset_frames(right_qr_up[0], active), [x[active] for x in right_qr_up[1]])
                if right_qr_up is not None else None
            )

        cache = PropagatorCache(sub_layers, left_up=sub_left, right_qr_up=sub_rqr, timer=timer)
        pair_results = {}
        for pair, greens in cache.iter_pairs(self.unique_pairs):
            if timer is not None:
                with timer.phase("correlator_wick"):
                    pair_results[pair] = self.estimator.evaluate_pair(greens)
            else:
                pair_results[pair] = self.estimator.evaluate_pair(greens)

        # Fail loudly on any nonfinite correlator measurement (never silently discard positive weights)
        for pair in self.unique_pairs:
            v2, v1_t2, v1_t1 = pair_results[pair]
            for d_map in (v2, v1_t2, v1_t1):
                for arr in d_map.values():
                    if not np.all(np.isfinite(arr)):
                        raise FloatingPointError("nonfinite unequal-time correlator measurement")

        # Normalize each chain's buffers to the exponent of its cumulative weight.
        # Applying shifts to the actual numerator retains a large observable carried
        # by a weight whose ratio alone would round to zero.
        wm, we = np.frexp(w[active])
        for i, c in enumerate(active):
            old_exp = int(self.weight_exp[c])
            total, total_exp = xf_add((self.weight_sum[c], old_exp), (wm[i], we[i]))
            if self.weight_sum[c] > 0.0 and old_exp != total_exp:
                for sums in (self.sums_2pt, self.sums_1pt_t2, self.sums_1pt_t1, self.sums_1pt_by_time):
                    for buf in sums.values():
                        buf[c] = np.ldexp(buf[c], old_exp - total_exp)
            self.weight_sum[c] = total
            self.weight_exp[c] = total_exp
        shift = we - self.weight_exp[active]

        for ti, d in enumerate(self.tau_steps):
            pairs = self.step_map[d]
            inv_m = 1.0 / len(pairs)
            for pair in pairs:
                v2, v1_t2, v1_t1 = pair_results[pair]
                for sums, measurements in (
                    (self.sums_2pt, v2), (self.sums_1pt_t2, v1_t2), (self.sums_1pt_t1, v1_t1)
                ):
                    for name, arr in measurements.items():
                        sums[name][active, ti] += _scaled_weighted_values(arr, inv_m * wm, shift)

        # Record exact per-time-slice 1-point sums once per unique slice t
        recorded_t = set()
        for t1, t2 in self.unique_pairs:
            _, v1_t2, v1_t1 = pair_results[(t1, t2)]
            if t1 not in recorded_t:
                ui = self._time_idx[t1]
                for name, arr in v1_t1.items():
                    self.sums_1pt_by_time[name][active, ui] += _scaled_weighted_values(arr, wm, shift)
                recorded_t.add(t1)
            if t2 not in recorded_t:
                ui = self._time_idx[t2]
                for name, arr in v1_t2.items():
                    self.sums_1pt_by_time[name][active, ui] += _scaled_weighted_values(arr, wm, shift)
                recorded_t.add(t2)

        self.count += 1

    def export_chain_means(self):
        if self.count == 0:
            raise ValueError("no correlator measurements accumulated")

        def _norm(d_map):
            out = {}
            for k, v in d_map.items():
                wb = self.weight_sum.reshape((self.chains,) + (1,) * (v.ndim - 1))
                out[k] = np.divide(v, wb, out=np.full_like(v, np.nan), where=wb > 0.0)
            return out

        cw_m = np.zeros(self.chains, dtype=float)
        cw_e = np.zeros(self.chains, dtype=np.int64)
        cw_float = np.zeros(self.chains, dtype=float)
        for c in range(self.chains):
            if self.weight_sum[c] > 0.0:
                ms, es = math.frexp(float(self.weight_sum[c]))
                cw_m[c] = ms
                cw_e[c] = int(self.weight_exp[c]) + es
                cw_float[c] = xf_to_float((ms, int(cw_e[c])))

        min_ext_slices = min(
            min(t1, self.slices - t2) for t1, t2 in self.unique_pairs
        )
        return {
            "n": self.n,
            "theta": float(self.slices * self.dt),
            "slices": int(self.slices),
            "dt": float(self.dt),
            "n_anchors": int(self.n_anchors),
            "min_buffer": int(self.min_buffer),
            "min_exterior_buffer_tau": float(min_ext_slices * self.dt),
            "taus": list(self.taus),
            "tau_steps": list(self.tau_steps),
            "unique_times": list(self.unique_times),
            "step_map": {int(d): [list(p) for p in pairs] for d, pairs in self.step_map.items()},
            "singlet_labels": list(self.estimator.singlet_labels),
            "count": int(self.count),
            "chain_weights": cw_float,
            "chain_weights_xf": (cw_m, cw_e),
            "means_2pt": _norm(self.sums_2pt),
            "means_1pt_t2": _norm(self.sums_1pt_t2),
            "means_1pt_t1": _norm(self.sums_1pt_t1),
            "means_1pt_by_time": _norm(self.sums_1pt_by_time),
        }


def _capped_log_weights(c_w, e_w, *, max_ratio=25.0):
    """Inverse-variance log-space weights with dynamic range capped to avoid UV dominance."""
    c_w = np.asarray(c_w, dtype=float)
    e_w = np.asarray(e_w, dtype=float)
    w_raw = (c_w / np.maximum(e_w, 1e-12 * np.maximum(np.abs(c_w), 1e-30))) ** 2
    pos = w_raw[np.isfinite(w_raw) & (w_raw > 0.0)]
    if len(pos) == 0:
        return w_raw
    w_cap = max_ratio * float(np.min(pos))
    return np.minimum(w_raw, w_cap)


def _fit_exp_amp_gap(taus, vals, weights):
    """Weighted log-linear fit log(C(tau)) = log(A) - dE * tau -> (A, dE)."""
    pos = (vals > 0) & np.isfinite(vals) & np.isfinite(weights) & (weights > 0)
    if np.sum(pos) < 2:
        return np.nan, np.nan
    t = taus[pos]
    if len(np.unique(t)) < 2 or float(np.ptp(t)) <= 1e-12:
        return np.nan, np.nan
    y = np.log(vals[pos])
    sw = np.sqrt(weights[pos])
    design = np.column_stack([np.ones(len(t)), -t])
    coeff, _, _, _ = np.linalg.lstsq(design * sw[:, None], y * sw, rcond=None)
    return float(np.exp(coeff[0])), float(coeff[1])


def _choose_channel_tau_min(
    name, taus, curve, se, base_tau_min, *,
    loo_positive=None, max_rel_se=0.25, n_orb=None, deep_lag_calibration=False,
):
    """Select consistent plateau start tau_min avoiding short-tau UV contamination."""
    if len(taus) < 6 or float(taus[-1]) < 0.35 - 1e-12:
        return float(base_tau_min)
    min_pts = 2 if len(taus) < 6 else 3
    low_spin = {
        "phi_perp", "phi_para", "dphi", "dphi_para",
        "current_J", "tensor_T", "dT", "singlet_raw",
    }
    if (
        deep_lag_calibration
        and n_orb is not None
        and isinstance(n_orb, (int, np.integer))
        and not isinstance(n_orb, bool)
        and int(n_orb) >= 1
    ):
        alpha_design = 0.20 * math.sqrt(float(n_orb))
        if float(taus[-1]) >= 1.25 * alpha_design - 1e-12:
            if name == "current_J":
                target = max(float(base_tau_min), 0.78 * alpha_design)
            elif name in ("phi_perp", "phi_para", "dphi", "dphi_para", "tensor_T", "dT", "ddphi", "dJ"):
                target = max(float(base_tau_min), 0.60 * alpha_design)
            elif name in ("singlet_raw", "singlet_diff"):
                target = max(float(base_tau_min), 0.20 if name == "singlet_raw" else 0.15)
            else:
                target = max(float(base_tau_min), 0.45 * alpha_design)
            candidates = (
                target,
                max(float(base_tau_min), 0.75 * target),
                max(float(base_tau_min), 0.20),
                max(float(base_tau_min), 0.15),
                max(float(base_tau_min), 0.10),
                float(base_tau_min),
            )
            for cand in candidates:
                win = _select_fit_window(
                    taus, curve, se, tau_min=cand, max_rel_se=max_rel_se,
                    min_points=min_pts, max_points=min_pts, loo_positive=loo_positive,
                )
                if len(win) >= min_pts:
                    return float(cand)
            return float(base_tau_min)
    if name in low_spin:
        target = 0.20 if float(taus[-1]) >= 0.45 - 1e-12 else 0.15
    else:
        target = 0.15
    target = max(float(base_tau_min), target)
    for cand in (target, max(float(base_tau_min), 0.15), max(float(base_tau_min), 0.10), float(base_tau_min)):
        win = _select_fit_window(
            taus, curve, se, tau_min=cand, max_rel_se=max_rel_se,
            min_points=min_pts, max_points=min_pts, loo_positive=loo_positive,
        )
        if len(win) >= min_pts:
            return float(cand)
    return float(base_tau_min)


def _select_fit_window(
    taus, curve, se, *, tau_min=0.05, max_rel_se=0.25, min_points=None, max_points=8, loo_positive=None
):
    """Select the earliest contiguous run of valid lags at tau >= tau_min.

    Every selected point strictly satisfies: finite positive curve, finite
    nonnegative SE, all leave-one-out replicates positive (when provided),
    and rel_se = e / c <= max_rel_se. Bad leading lags are skipped rather
    than aborting a valid contiguous run at larger tau.
    """
    if min_points is None:
        min_points = 2 if len(taus) < 6 else 3
    run = []
    for i, (t, c, e) in enumerate(zip(taus, curve, se)):
        if t < tau_min - 1e-12:
            continue
        ok = (
            np.isfinite(c) and np.isfinite(e) and c > 0.0 and e >= 0.0
            and (e / c <= max_rel_se)
            and (loo_positive is None or bool(loo_positive[i]))
        )
        if ok:
            run.append(i)
            if len(run) >= max_points:
                return run
        else:
            if len(run) >= min_points:
                return run
            run = []
    return run if len(run) >= min_points else []


def _symmetric_part(matrix):
    transpose = matrix.swapaxes(-1, -2)
    with np.errstate(over="ignore"):
        total = matrix + transpose
    return np.where(np.isinf(total), 0.5 * matrix + 0.5 * transpose, 0.5 * total)


def _log_ratio(numerator, denominator):
    """Compute a positive log ratio with a log-difference fallback at extreme scales."""
    with np.errstate(over="ignore", under="ignore", divide="ignore"):
        ratio = np.divide(numerator, denominator)
        normal = np.isfinite(ratio) & (ratio >= np.finfo(float).tiny)
        return np.where(normal, np.log(ratio), np.log(numerator) - np.log(denominator))


def _solve_gevp_vec(c_td, c_t0, reg=1e-3):
    """Solve symmetric GEVP C(t_d) v = lam C(t_0) v -> (v_star, lam_max) with v^T C(t0) v = 1."""
    ns = c_t0.shape[-1]
    if ns == 1:
        den = float(c_t0[0, 0])
        if not np.isfinite(den) or den <= 0.0 or not np.isfinite(c_td[0, 0]):
            return None, np.nan
        return np.array([1.0 / np.sqrt(den)], dtype=float), float(c_td[0, 0] / den)
    s0 = _symmetric_part(c_t0)
    sd = _symmetric_part(c_td)
    if not (np.isfinite(s0).all() and np.isfinite(sd).all()):
        return None, np.nan
    w0, u0 = np.linalg.eigh(s0)
    if w0[-1] <= 0.0:
        return None, np.nan
    keep = w0 > reg * w0[-1]
    if not np.any(keep):
        return None, np.nan
    uk = u0[:, keep]
    wk = w0[keep]
    inv_sqrt = uk / np.sqrt(wk)[None, :]
    mat = inv_sqrt.T @ sd @ inv_sqrt
    mat = _symmetric_part(mat)
    eigs, vecs = np.linalg.eigh(mat)
    v_star = inv_sqrt @ vecs[:, -1]
    if not np.isfinite(v_star).all():
        return None, np.nan
    k_max = int(np.argmax(np.abs(v_star)))
    if v_star[k_max] < 0.0:
        v_star = -v_star
    return v_star, float(eigs[-1])


def _solve_gevp(c_tau, c_t0, reg=1e-3):
    """Symmetric GEVP C(tau) v = lam C(t0) v -> largest generalized eigenvalue."""
    _, lam = _solve_gevp_vec(c_tau, c_t0, reg=reg)
    return lam


def _dyadic_ratio(numerator, denominator, exponent):
    """Round an integer ratio times a binary scale only after applying that scale."""
    if exponent >= 0:
        numerator = numerator * (1 << exponent)
    else:
        denominator = denominator * (1 << -exponent)

    def divide(n, d):
        try:
            return n / d
        except OverflowError:
            return -math.inf if n < 0 else math.inf

    return np.asarray(np.frompyfunc(divide, 2, 1)(numerator, denominator), dtype=float)


def _jk_covariance(replicates, label_key):
    """Exact dyadic scatter of delete-one estimates, rounded once for export."""
    from ._xfloat import xf_from_dyadic, xf_div, xf_from_float
    labels = list(replicates)
    if not labels:
        return {label_key: [], "matrix": [], "method": "delete_one_chain_jackknife"}
    values = np.column_stack(list(replicates.values()))
    count = len(values)
    terms, exponent = xf_dyadic_parts(*np.frexp(values))
    sums = np.sum(terms, axis=0)
    scatter = (count - 1) * (count * (terms.T @ terms) - np.outer(sums, sums))
    denom = xf_from_float(count * count)
    matrix = [[xf_to_float(xf_div(xf_from_dyadic(x, 2 * exponent), denom)) for x in row]
              for row in scatter]
    return {label_key: labels, "matrix": matrix, "method": "delete_one_chain_jackknife"}


def _local_effective_gaps(taus, curve, deletions):
    """Neighboring-log-ratio effective masses and their joint jackknife covariance."""
    mids, gaps, errors, reps = [], [], [], {}
    for i, (left, right) in enumerate(zip(taus, taus[1:])):
        step = right - left
        mids.append(float((left + right) / 2))
        a, b = curve[i:i+2]
        ja, jb = deletions[i:i+2]
        if a is None or b is None or ja is None or jb is None or min(a,b) <= 0 or np.any(ja <= 0) or np.any(jb <= 0):
            gaps.append(None)
            errors.append(None)
            continue
        gaps.append(float(-_log_ratio(b, a) / step))
        reps[i] = -_log_ratio(jb, ja) / step
        errors.append(float(_jackknife_stats(reps[i])[1]))
    return {"eff_taus": mids, "eff_gap": gaps, "eff_gap_se": errors,
            "eff_gap_covariance": _jk_covariance(reps, "indices")}


def _run_gevp(t_arr, m_full, m_loo, *, fit_tau_min, max_gap_rel_se=0.75, calibration=False, reg=1e-3):
    """Fixed-vector variational GEVP fitted strictly on held-out lags tau > t_d.

    Avoids per-tau max-eigenvalue convexity bias and excludes the training lag t_d
    from the exponential fit (reported jackknife SE remains conditional on the
    same chain ensemble and full-sample selection).
    """
    empty = {
        "t0": None, "t_d": None, "gevp_mode": "fixed_vector",
        "used_training_point_in_fit": False,
        "fit_window_taus": [], "fit_weights": [], "_win_indices": [],
        "taus": [], "lambda0": [], "lambda0_se": [],
        "eff_gap": [], "eff_gap_se": [], "gap": None, "gap_se": None, "j_gaps": None,
    }
    chains = len(m_loo)
    if len(t_arr) < 4:
        return empty
    i0 = 1 if (len(t_arr) >= 4 and t_arr[0] == 0.0) else 0
    t0 = float(t_arr[i0])

    # Solve eigenvector at reference separation id_ref and fit strictly on held-out lags tau > t_d.
    id_ref = i0 + 1
    v_full, lam_ref = _solve_gevp_vec(m_full[id_ref], m_full[i0], reg=reg)
    if (v_full is None or not np.isfinite(lam_ref) or lam_ref <= 0.0) and (i0 + 2 < len(t_arr)):
        id_ref = i0 + 2
        v_full, lam_ref = _solve_gevp_vec(m_full[id_ref], m_full[i0], reg=reg)
    if v_full is None or not np.isfinite(lam_ref) or lam_ref <= 0.0:
        empty["t0"] = t0
        return empty

    den_full = float(v_full @ m_full[i0] @ v_full)
    if not np.isfinite(den_full) or den_full <= 0.0:
        empty["t0"] = t0
        return empty

    # Require every leave-one-out block to yield a valid positive reference eigenvector
    v_loo = []
    den_loo = np.empty(chains, dtype=float)
    for ci in range(chains):
        v_c, lam_c = _solve_gevp_vec(m_loo[ci, id_ref], m_loo[ci, i0], reg=reg)
        if v_c is None or not np.isfinite(lam_c) or lam_c <= 0.0:
            empty["t0"] = t0
            empty["t_d"] = float(t_arr[id_ref])
            return empty
        if float(np.dot(v_c, v_full)) < 0.0:
            v_c = -v_c
        den_c = float(v_c @ m_loo[ci, i0] @ v_c)
        if not np.isfinite(den_c) or den_c <= 0.0:
            empty["t0"] = t0
            empty["t_d"] = float(t_arr[id_ref])
            return empty
        v_loo.append(v_c)
        den_loo[ci] = den_c

    lam_full, lam_se, lam_loo_list, gt_list, gt_src_idx, eg_list, eg_se_list = [], [], [], [], [], [], []
    for i in range(i0 + 1, len(t_arr)):
        lf = float((v_full @ m_full[i] @ v_full) / den_full)
        jl = np.array([
            float((v_loo[ci] @ m_loo[ci, i] @ v_loo[ci]) / den_loo[ci])
            for ci in range(chains)
        ])
        gt_list.append(float(t_arr[i]))
        gt_src_idx.append(int(i))
        if np.isfinite(lf) and np.all(np.isfinite(jl)):
            lam_full.append(lf)
            lam_se.append(float(_jackknife_stats(jl)[1]))
            lam_loo_list.append(jl)
            dt0 = t_arr[i] - t0
            if lf > 0.0 and np.all(jl > 0.0) and dt0 > 0.0:
                eg_list.append(float(-np.log(lf) / dt0))
                eg_se_list.append(float(_jackknife_stats(-np.log(jl) / dt0)[1]))
            else:
                eg_list.append(None)
                eg_se_list.append(None)
        else:
            lam_full.append(None)
            lam_se.append(None)
            lam_loo_list.append(None)
            eg_list.append(None)
            eg_se_list.append(None)

    td_val = float(t_arr[id_ref])
    # Strictly exclude the training lag t_d using exact integer source index (no artificial lag margin)
    oos_valid = [
        k for k, (gt, src_i, lf, ls, jl) in enumerate(
            zip(gt_list, gt_src_idx, lam_full, lam_se, lam_loo_list)
        )
        if (
            src_i > id_ref
            and gt > td_val
            and gt >= fit_tau_min - 1e-12 * max(0.0, abs(fit_tau_min))
            and lf is not None and ls is not None and jl is not None
            and lf > 0.0 and ls >= 0.0 and ls / lf < 0.35 and np.all(jl > 0.0)
        )
    ]
    valid_idx = oos_valid[:6]

    fit_g, fit_g_se, j_g_out = None, None, None
    fit_win_taus, fit_weights, win_src_indices = [], [], []
    if len(valid_idx) >= 2:
        tf = np.array([gt_list[k] for k in valid_idx])
        cf = np.array([lam_full[k] for k in valid_idx])
        wl = np.full(len(valid_idx), 1.0 / float(len(valid_idx)), dtype=float)
        _, g_est = _fit_exp_amp_gap(tf, cf, wl)
        jl_mat = np.column_stack([lam_loo_list[k] for k in valid_idx])
        j_g = np.array([_fit_exp_amp_gap(tf, jl_mat[ci], wl)[1] for ci in range(chains)])
        if np.isfinite(g_est) and g_est > 0.0 and np.all(np.isfinite(j_g)):
            g_se_est = float(_jackknife_stats(j_g)[1])
            if np.isfinite(g_se_est) and g_se_est <= max_gap_rel_se * g_est:
                fit_g = float(g_est)
                fit_g_se = g_se_est
                j_g_out = j_g
                fit_win_taus = [float(gt_list[k]) for k in valid_idx]
                fit_weights = wl.tolist()
                win_src_indices = [int(gt_src_idx[k]) for k in valid_idx]

    local = {}
    if calibration:
        # Adjacent-lag masses on a single fixed vector. Keep the original
        # reference-time effective gaps in the public GEVP record as well.
        local = {"local_effective_mass": _local_effective_gaps(gt_list, lam_full, lam_loo_list)}
    return {
        **local,
        "t0": t0, "t_d": td_val, "gevp_mode": "fixed_vector",
        "used_training_point_in_fit": False,
        "fit_window_taus": fit_win_taus, "fit_weights": fit_weights,
        "_win_indices": win_src_indices,
        "taus": gt_list, "lambda0": lam_full, "lambda0_se": lam_se,
        "eff_gap": eg_list, "eff_gap_se": eg_se_list,
        "gap": fit_g, "gap_se": fit_g_se, "j_gaps": j_g_out,
    }

def summarize_correlators(merged_chain_data, *, fit_tau_min=0.05, deterministic_weights=None,
                          calibration_diagnostics=False, return_jackknife=False):
    """Summarize channels, decay rates, amplitudes, GEVP, and dimensions.

    ``calibration_diagnostics`` opts scalar-only plans into the same deep-lag
    diagnostics and joint chain-jackknife covariances as stress GEVP plans.
    The default preserves the legacy scalar-only summary and fit windows.
    ``return_jackknife`` exports paired leave-one-chain gap replicas in input
    chain order without changing fitting or channel selection.
    """
    taus = np.asarray(merged_chain_data["taus"], dtype=float)
    if taus.ndim != 1 or len(taus) == 0 or not np.all(np.isfinite(taus)):
        raise ValueError("taus must be a non-empty finite 1D sequence")
    if len(taus) > 1 and np.any(np.diff(taus) <= 0.0):
        raise ValueError("taus must be strictly ascending without duplicates")
    n_orb = merged_chain_data.get("n")
    slices_meta = merged_chain_data.get("slices")
    dt_meta = merged_chain_data.get("dt")
    min_ext_buf = merged_chain_data.get("min_exterior_buffer_tau")
    raw_tau_steps = merged_chain_data.get("tau_steps")
    if raw_tau_steps is None:
        tau_steps = []
    else:
        ts_seq = raw_tau_steps.tolist() if isinstance(raw_tau_steps, np.ndarray) else list(raw_tau_steps)
        tau_steps = []
        for d in ts_seq:
            if not isinstance(d, (int, np.integer)) or isinstance(d, bool):
                raise ValueError(f"tau_steps entry {d!r} must be an exact integer")
            if int(d) < 0:
                raise ValueError(f"tau_steps entry {d!r} must be nonnegative")
            tau_steps.append(int(d))
        if len(tau_steps) != len(taus):
            raise ValueError(f"tau_steps length {len(tau_steps)} != taus length {len(taus)}")
        ts_arr = np.asarray(tau_steps, dtype=float)
        step_diffs = [b - a for a, b in zip(tau_steps, tau_steps[1:])]
        if any(delta <= 0 for delta in step_diffs):
            raise ValueError("tau_steps must be strictly ascending")
        if dt_meta is not None:
            dt_grid = float(dt_meta)
            if not math.isfinite(dt_grid) or dt_grid <= 0.0:
                raise ValueError(f"dt must be finite positive, got {dt_meta!r}")
        else:
            dt_grid = float(taus[-1] / ts_arr[-1]) if ts_arr[-1] > 0 else 1.0
        if not math.isfinite(dt_grid) or dt_grid <= 0.0 or not np.allclose(
            taus, ts_arr * dt_grid, rtol=1e-9, atol=0.0
        ):
            raise ValueError("supplied tau_steps are inconsistent with physical taus grid")
        # Each physical endpoint is rounded before subtraction. Allow its rounding
        # error even when both slice indices are large compared with their difference.
        if step_diffs:
            expected = np.asarray(step_diffs, dtype=float) * dt_grid
            endpoint_tol = np.finfo(float).eps * np.maximum(np.abs(taus[:-1]), np.abs(taus[1:]))
            if not np.all(np.abs(np.diff(taus) - expected) <= 1e-6 * expected + endpoint_tol):
                raise ValueError("supplied tau_steps increments are inconsistent with physical taus increments")
    m2 = {k: np.asarray(v, dtype=float) for k, v in merged_chain_data["means_2pt"].items()}
    m1_t2 = {k: np.asarray(v, dtype=float) for k, v in merged_chain_data.get("means_1pt_t2", {}).items()}
    m1_t1 = {k: np.asarray(v, dtype=float) for k, v in merged_chain_data.get("means_1pt_t1", {}).items()}
    m1_by_t = {
        k: np.asarray(v, dtype=float)
        for k, v in merged_chain_data.get("means_1pt_by_time", {}).items()
    }
    unique_times = merged_chain_data.get("unique_times")
    step_map_raw = merged_chain_data.get("step_map")
    has_exact_anchor_1pt = (
        bool(m1_by_t) and unique_times is not None and step_map_raw is not None
        and len(tau_steps) == len(taus)
    )
    time_idx = {int(t): i for i, t in enumerate(unique_times)} if has_exact_anchor_1pt else None
    step_map = ({int(k): [(int(p[0]), int(p[1])) for p in v] for k, v in step_map_raw.items()}
                if step_map_raw is not None else None)

    singlet_labels = list(merged_chain_data["singlet_labels"])
    first_key = next(iter(m2))
    chains = m2[first_key].shape[0]
    if chains < 2:
        raise ValueError("need at least 2 independent chains for jackknife error bars")

    has_explicit_weights = (
        merged_chain_data.get("chain_weights_xf") is not None
        or merged_chain_data.get("chain_weights") is not None
    )
    if merged_chain_data.get("chain_weights_xf") is not None:
        cw_m, cw_e = xf_chain_weights(merged_chain_data["chain_weights_xf"], chains)
    elif merged_chain_data.get("chain_weights") is not None:
        cw = np.asarray(merged_chain_data["chain_weights"], dtype=float)
        if cw.shape != (chains,) or not np.isfinite(cw).all() or np.any(cw < 0.0):
            raise ValueError("correlator chain_weights must be finite nonnegative of length chains")
        cw_m, cw_e = np.frexp(cw)
    else:
        cw_m = np.full(chains, 0.5, dtype=float)
        cw_e = np.ones(chains, dtype=np.int64)

    active_1d_all = cw_m > 0.0
    n_active_chains = int(np.sum(active_1d_all))
    if n_active_chains < 2:
        raise ValueError("degenerate correlator chain weights")

    # Only certify unbiasedness when weights are known deterministic (no random reweighting),
    # never inferred from realized equality of stochastic chain weights.
    if deterministic_weights is None:
        is_deterministic_weights = not has_explicit_weights
    else:
        is_deterministic_weights = bool(deterministic_weights)
    use_cross_chain_vev = chains >= 3 and n_active_chains >= 3
    if use_cross_chain_vev:
        vev_mode_label = (
            "cross_chain_unbiased" if is_deterministic_weights else "cross_chain_weighted_ratio"
        )
    else:
        vev_mode_label = "plug_in_few_chains"

    # On a common binary scale, full-minus-excluded differences are exact, even
    # when the chain being removed dominates the total by hundreds of decades.
    weights, _ = xf_dyadic_parts(cw_m, cw_e)
    sum_w = sum(weights)
    leave_w = sum_w - weights

    def _chain_axis(vector, ndim):
        return vector.reshape((chains,) + (1,) * (ndim - 1))

    def _weighted_terms(arr):
        if not np.all(np.isfinite(arr[active_1d_all])):
            raise ValueError("nonfinite correlator chain means on positive-weight chains")
        safe = np.where(_chain_axis(active_1d_all, arr.ndim), arr, 0.0)
        ints, exponent = xf_dyadic_parts(*np.frexp(safe))
        return _chain_axis(weights, arr.ndim) * ints, exponent

    def _weighted_full_loo(arr):
        terms, exponent = _weighted_terms(arr)
        total = np.sum(terms, axis=0)
        return (
            _dyadic_ratio(total, sum_w, exponent),
            _dyadic_ratio(total - terms, _chain_axis(leave_w, arr.ndim), exponent),
        )

    if use_cross_chain_vev:
        squared_weights = weights * weights
        sum_ww = sum(squared_weights)
        distinct_w = sum_w * sum_w - sum_ww
        leave_distinct_w = leave_w * leave_w - (sum_ww - squared_weights)

    def _vev_product_full_loo(a_arr, b_arr, *, outer=False):
        if not use_cross_chain_vev:
            fa, la = _weighted_full_loo(a_arr)
            fb, lb = _weighted_full_loo(b_arr)
            if outer:
                return np.outer(fa, fb), np.einsum("ci,cj->cij", la, lb)
            return fa * fb, la * lb

        wa, ea = _weighted_terms(a_arr)
        wb, eb = _weighted_terms(b_arr)
        if outer:
            wa = wa[:, :, None]
            wb = wb[:, None, :]
        # Sum all ordered products, then remove equal-chain terms. Exact integer
        # subtraction permits the same identity for every deletion in O(C) total.
        diagonal = wa * wb
        sa = np.sum(wa, axis=0)
        sb = np.sum(wb, axis=0)
        sd = np.sum(diagonal, axis=0)
        numerator = sa * sb - sd
        leave_num = (sa - wa) * (sb - wb) - (sd - diagonal)
        return (
            _dyadic_ratio(numerator, distinct_w, ea + eb),
            _dyadic_ratio(leave_num, _chain_axis(leave_distinct_w, leave_num.ndim), ea + eb),
        )

    def _window_min_ext_buf(win_indices):
        if (
            not win_indices or step_map is None or slices_meta is None
            or dt_meta is None or len(tau_steps) != len(taus)
        ):
            return min_ext_buf
        ext_list = [
            min(t1, int(slices_meta) - t2)
            for idx_w in win_indices
            for t1, t2 in step_map[int(tau_steps[idx_w])]
        ]
        return float(min(ext_list) * float(dt_meta)) if ext_list else min_ext_buf

    subtract_vev_channels = {"phi_para"}
    channels_summary = {}
    gap_jackknives = {}
    a_phi_val, a_phi_se = None, None
    max_gap_rel_se = 0.75
    legacy_vev_warning = False

    blocks = {key: meta for key, meta in merged_chain_data.get("block_metadata", {}).items()
              if meta.get("kind") == "PairStressGEVP" and key in m2 and meta.get("component") == "real"}
    calibration = bool(blocks) or bool(calibration_diagnostics)

    def fit_gevp(t, full, loo):
        return _run_gevp(t, full, loo, fit_tau_min=fit_tau_min, calibration=calibration)

    scalar_channels = dict(m2)
    for name, meta in blocks.items():
        width = len(meta["labels"])
        if m2[name].shape != (chains, len(taus), width, width) or width not in (1, 2):
            raise ValueError(f"invalid stress block shape for {name}")
        for i, basis in enumerate(("V0", "V2")[:width]):
            key = name + "_" + basis
            if key in scalar_channels:
                raise ValueError(f"duplicate stress diagonal name {key}")
            scalar_channels[key] = m2[name][..., i, i]

    for name, arr in scalar_channels.items():
        if name == "singlet_S" or name in blocks:
            continue
        full2, loo2 = _weighted_full_loo(arr)

        if name in subtract_vev_channels:
            if has_exact_anchor_1pt and name in m1_by_t:
                mt_arr = m1_by_t[name]
                disc_full = np.zeros(len(taus), dtype=float)
                disc_loo = np.zeros((chains, len(taus)), dtype=float)
                for ti, d in enumerate(tau_steps):
                    pairs = step_map[int(d)]
                    inv_m = 1.0 / len(pairs)
                    for t1, t2 in pairs:
                        i1, i2 = time_idx[t1], time_idx[t2]
                        pf, pl = _vev_product_full_loo(mt_arr[:, i2], mt_arr[:, i1], outer=False)
                        disc_full[ti] += inv_m * pf
                        disc_loo[:, ti] += inv_m * pl
                full_curve = full2 - disc_full
                loo_curve = loo2 - disc_loo
            elif name in m1_t2:
                legacy_vev_warning = True
                pf, pl = _vev_product_full_loo(m1_t2[name], m1_t1[name], outer=False)
                full_curve = full2 - pf
                loo_curve = loo2 - pl
            else:
                full_curve = full2
                loo_curve = loo2
        else:
            full_curve = full2
            loo_curve = loo2

        _, curve_se = _jackknife_stats(loo_curve)

        eff_taus, eff_gap, eff_gap_se = [], [], []
        eff_jackknives = {}
        for i in range(len(taus) - 1):
            dt_i = taus[i + 1] - taus[i]
            if dt_i <= 0:
                continue
            eff_taus.append(float(0.5 * (taus[i] + taus[i + 1])))
            if (full_curve[i] > 0 and full_curve[i + 1] > 0
                    and np.all(loo_curve[:, i] > 0) and np.all(loo_curve[:, i + 1] > 0)):
                val = float(-_log_ratio(full_curve[i + 1], full_curve[i]) / dt_i)
                j_e = -_log_ratio(loo_curve[:, i + 1], loo_curve[:, i]) / dt_i
                if calibration:
                    eff_jackknives[i] = j_e
                eff_gap.append(val)
                eff_gap_se.append(float(_jackknife_stats(j_e)[1]))
            else:
                eff_gap.append(None)
                eff_gap_se.append(None)

        loo_pos = np.all(loo_curve > 0.0, axis=0)
        t_min_ch = _choose_channel_tau_min(
            name, taus, full_curve, curve_se, fit_tau_min,
            loo_positive=loo_pos, n_orb=n_orb, deep_lag_calibration=calibration,
        )
        win = _select_fit_window(taus, full_curve, curve_se, tau_min=t_min_ch, loo_positive=loo_pos)
        gap_val, gap_se, amp_val, amp_se = None, None, None, None
        fit_weights_out = []
        if len(win) >= 2:
            t_w = taus[win]
            c_w = full_curve[win]
            # Equal weights on the strictly SNR-gated window define a mesh-independent
            # log-linear estimand (no data-dependent SE-ratio drift across Richardson meshes).
            w_log = np.full(len(win), 1.0 / float(len(win)), dtype=float)
            fit_weights_out = w_log.tolist()
            a_est, g_est = _fit_exp_amp_gap(t_w, c_w, w_log)
            j_pairs = [_fit_exp_amp_gap(t_w, loo_curve[ci, win], w_log) for ci in range(chains)]
            j_amps = np.array([p[0] for p in j_pairs])
            j_gaps = np.array([p[1] for p in j_pairs])
            if np.isfinite(g_est) and g_est > 0.0 and np.all(np.isfinite(j_gaps)):
                g_se_est = float(_jackknife_stats(j_gaps)[1])
                if np.isfinite(g_se_est) and g_se_est <= max_gap_rel_se * g_est:
                    gap_val = float(g_est)
                    gap_se = g_se_est
                    gap_jackknives[name] = (gap_val, j_gaps)
                    # Only publish amplitude & A_phi when the exponential decay gap is accepted
                    if np.isfinite(a_est) and a_est > 0.0 and np.all(np.isfinite(j_amps)) and np.all(j_amps > 0.0):
                        amp_val = float(a_est)
                        amp_se = float(_jackknife_stats(j_amps)[1])
                        if name == "phi_perp" and n_orb:
                            a_phi_val = float(np.sqrt(a_est) / float(n_orb))
                            a_phi_se = float(_jackknife_stats(np.sqrt(j_amps) / float(n_orb))[1])

        win_ext_buf = _window_min_ext_buf(win)
        # Heuristic proxy using measured channel decay rate; true exterior contamination
        # depends on trial-state sector excitations and requires multi-Theta verification.
        finite_theta_warn = (
            bool(win_ext_buf * gap_val < 2.0)
            if (gap_val is not None and win_ext_buf is not None) else None
        )
        channels_summary[name] = {
            "taus": taus.tolist(),
            "C": full_curve.tolist(),
            "C_se": curve_se.tolist(),
            "eff_taus": eff_taus,
            "eff_gap": eff_gap,
            "eff_gap_se": eff_gap_se,
            "fit_window_taus": [float(taus[i]) for i in win],
            "fit_weights": fit_weights_out,
            "window_min_exterior_buffer_tau": win_ext_buf,
            "gap": gap_val,
            "gap_se": gap_se,
            "amp": amp_val,
            "amp_se": amp_se,
            "finite_theta_warning": finite_theta_warn,
        }

        if calibration:
            channels_summary[name]["eff_gap_covariance"] = _jk_covariance(eff_jackknives, "indices")

    for name, meta in blocks.items():
        # The HS transition matrix can be neither symmetric nor real. Take
        # the real, transpose-symmetric part after reflection/ensemble pooling.
        full, loo = map(_symmetric_part, _weighted_full_loo(m2[name]))
        gevp = fit_gevp(taus, full, loo)
        j_gap = gevp.pop("j_gaps")
        window = gevp.pop("_win_indices")
        ext = _window_min_ext_buf(window)
        if j_gap is not None:
            gap_jackknives[name] = gevp["gap"], j_gap
        channels_summary[name] = {
            **meta, "taus": taus.tolist(), "C_matrix": full.tolist(),
            "C_matrix_se": _jackknife_stats(loo)[1].tolist(), "gevp_raw": gevp,
            "diagonal_channels": [name + "_" + k for k in ("V0", "V2")[:full.shape[-1]]],
            "gap_method": "gevp_full_raw", "gevp_ref_t0_tau": gevp["t0"],
            "gevp_ref_td_tau": gevp["t_d"], "fit_window_taus": gevp["fit_window_taus"],
            "fit_weights": gevp["fit_weights"], "gap": gevp["gap"], "gap_se": gevp["gap_se"],
            "window_min_exterior_buffer_tau": ext,
            "finite_theta_warning": bool(ext * gevp["gap"] < 2) if ext is not None and j_gap is not None else None,
            **gevp.get("local_effective_mass", {}),
        }
        for i, diag in enumerate(channels_summary[name]["diagonal_channels"]):
            channels_summary[diag].update(operator_block=name, stress_basis=meta["labels"][i],
                                          stress_tensor_provenance=meta)

    # Singlet matrix [H_pair, V2_pair[, V4_pair]]
    if "singlet_S" in m2:
        full_s2, loo_s2 = _weighted_full_loo(m2["singlet_S"])
        ns_mat = full_s2.shape[-1]
        if has_exact_anchor_1pt and "singlet_S" in m1_by_t:
            st_arr = m1_by_t["singlet_S"]
            disc_full = np.zeros((len(taus), ns_mat, ns_mat), dtype=float)
            disc_loo = np.zeros((chains, len(taus), ns_mat, ns_mat), dtype=float)
            for ti, d in enumerate(tau_steps):
                pairs = step_map[int(d)]
                inv_m = 1.0 / len(pairs)
                for t1, t2 in pairs:
                    i1, i2 = time_idx[t1], time_idx[t2]
                    pf, pl = _vev_product_full_loo(st_arr[:, i2, :], st_arr[:, i1, :], outer=True)
                    disc_full[ti] += inv_m * pf
                    disc_loo[:, ti] += inv_m * pl
            full_mat = full_s2 - disc_full
            loo_mat = loo_s2 - disc_loo
        else:
            legacy_vev_warning = True
            disc_full = np.zeros((len(taus), ns_mat, ns_mat), dtype=float)
            disc_loo = np.zeros((chains, len(taus), ns_mat, ns_mat), dtype=float)
            for ti in range(len(taus)):
                pf, pl = _vev_product_full_loo(
                    m1_t2["singlet_S"][:, ti, :], m1_t1["singlet_S"][:, ti, :], outer=True
                )
                disc_full[ti] = pf
                disc_loo[:, ti] = pl
            full_mat = full_s2 - disc_full
            loo_mat = loo_s2 - disc_loo
        full_mat = _symmetric_part(full_mat)
        loo_mat = _symmetric_part(loo_mat)
        _, mat_se = _jackknife_stats(loo_mat)

        # Fixed-shift pedestal differencing is mathematically valid ONLY on uniform tau grids.
        # Use exact integer step differences when tau_steps is available, else relative-only check.
        if len(tau_steps) == len(taus):
            step_diffs = np.diff(tau_steps) if len(tau_steps) >= 2 else np.array([], dtype=int)
            is_uniform_tau = (
                len(tau_steps) >= 3
                and bool(np.all(step_diffs > 0))
                and bool(np.all(step_diffs == step_diffs[0]))
            )
        else:
            diffs_tau = np.diff(taus) if len(taus) >= 2 else np.array([], dtype=float)
            is_uniform_tau = (
                len(taus) >= 3
                and bool(np.all(diffs_tau > 0.0))
                and bool(np.allclose(diffs_tau, diffs_tau[0], rtol=1e-9, atol=0.0))
            )
        anchor_stride = merged_chain_data.get("anchor_grid_step")
        grid_div = (
            int(anchor_stride)
            if (isinstance(anchor_stride, (int, np.integer)) and not isinstance(anchor_stride, bool) and int(anchor_stride) >= 1)
            else 1
        )
        if is_uniform_tau:
            shift_idx = max(1, min(3, len(taus) // 3))
            if len(taus) >= 5 and len(tau_steps) == len(taus):
                if all(int(s) % grid_div == 0 for s in tau_steps):
                    coarse_steps = [int(s) // grid_div for s in tau_steps]
                else:
                    coarse_steps = [int(s) for s in tau_steps]
                if (coarse_steps[shift_idx] - coarse_steps[0]) % 2 == 1:
                    coarse_diffs = np.diff(coarse_steps)
                    if np.all(coarse_diffs == coarse_diffs[0]) and int(coarse_diffs[0]) % 2 == 1:
                        shift_idx = max(2, shift_idx - 1)
            diff_len = max(0, len(taus) - shift_idx)
            diff_taus = taus[:diff_len]
            diff_mat_full = full_mat[:diff_len] - full_mat[shift_idx:shift_idx + diff_len]
            diff_mat_loo = loo_mat[:, :diff_len] - loo_mat[:, shift_idx:shift_idx + diff_len]
            _, diff_mat_se = _jackknife_stats(diff_mat_loo)
            diff_shift_tau = float(taus[shift_idx] - taus[0])
            diff_shift_steps = (
                int(tau_steps[shift_idx] - tau_steps[0]) if len(tau_steps) == len(taus) else None
            )
        else:
            shift_idx = None
            diff_taus = np.array([], dtype=float)
            diff_mat_full = np.empty((0, ns_mat, ns_mat), dtype=float)
            diff_mat_loo = np.empty((chains, 0, ns_mat, ns_mat), dtype=float)
            diff_mat_se = np.empty((0, ns_mat, ns_mat), dtype=float)
            diff_shift_tau = None
            diff_shift_steps = None

        def _fit_diag_op(idx_op, t_arr, m_full, m_loo, m_se, *, label="singlet_raw"):
            if len(t_arr) < 2:
                return None, None, None, [], [], []
            c_op = m_full[:, idx_op, idx_op]
            e_op = m_se[:, idx_op, idx_op]
            loo_pos_op = np.all(m_loo[:, :, idx_op, idx_op] > 0.0, axis=0)
            t_min_op = _choose_channel_tau_min(label, t_arr, c_op, e_op, fit_tau_min, loo_positive=loo_pos_op)
            win = _select_fit_window(
                t_arr, c_op, e_op, tau_min=t_min_op, max_points=6, loo_positive=loo_pos_op
            )
            if len(win) < 2:
                return None, None, None, [], [], []
            wl = np.full(len(win), 1.0 / float(len(win)), dtype=float)
            _, g_est = _fit_exp_amp_gap(t_arr[win], c_op[win], wl)
            j_g = np.array([
                _fit_exp_amp_gap(t_arr[win], m_loo[ci, win, idx_op, idx_op], wl)[1]
                for ci in range(chains)
            ])
            if np.isfinite(g_est) and g_est > 0.0 and np.all(np.isfinite(j_g)):
                g_se_est = float(_jackknife_stats(j_g)[1])
                if np.isfinite(g_se_est) and g_se_est <= max_gap_rel_se * g_est:
                    return float(g_est), g_se_est, j_g, [float(t_arr[i]) for i in win], wl.tolist(), list(win)
            return None, None, None, [], [], []

        hp_raw_g, hp_raw_se, hp_raw_j, hp_raw_win, hp_raw_w, hp_raw_idx = _fit_diag_op(
            0, taus, full_mat, loo_mat, mat_se, label="singlet_raw"
        )
        hp_diff_g, hp_diff_se, hp_diff_j, hp_diff_win, hp_diff_w, hp_diff_idx = _fit_diag_op(
            0, diff_taus, diff_mat_full, diff_mat_loo, diff_mat_se, label="singlet_diff"
        )
        v2_raw_g, v2_raw_se, v2_raw_j, v2_raw_win, v2_raw_w, v2_raw_idx = (
            _fit_diag_op(1, taus, full_mat, loo_mat, mat_se, label="singlet_raw")
            if ns_mat >= 2 else (None, None, None, [], [], [])
        )
        v2_diff_g, v2_diff_se, v2_diff_j, v2_diff_win, v2_diff_w, v2_diff_idx = (
            _fit_diag_op(1, diff_taus, diff_mat_full, diff_mat_loo, diff_mat_se, label="singlet_diff")
            if ns_mat >= 2 else (None, None, None, [], [], [])
        )

        gevp_full_raw = fit_gevp(taus, full_mat, loo_mat)
        gevp_full_diff = fit_gevp(diff_taus, diff_mat_full, diff_mat_loo)

        # Point-split low-VEV submatrix (V2_pair, V4_pair) exists ONLY for ns_mat >= 3 (N >= 5)
        has_ps = ns_mat >= 3
        if has_ps:
            gevp_ps_raw = fit_gevp(taus, full_mat[:, 1:, 1:], loo_mat[:, :, 1:, 1:])
            gevp_ps_diff = fit_gevp(diff_taus, diff_mat_full[:, 1:, 1:], diff_mat_loo[:, :, 1:, 1:])
        else:
            gevp_ps_raw = None
            gevp_ps_diff = None

        best_gap, best_se, best_j, best_src = None, None, None, None
        best_win, best_w, best_idx, best_t0, best_td = [], [], [], None, None
        candidates = []
        if has_ps:
            candidates.extend([
                ("gevp_ps_diff", gevp_ps_diff["gap"], gevp_ps_diff["gap_se"], gevp_ps_diff["j_gaps"],
                 gevp_ps_diff["fit_window_taus"], gevp_ps_diff["fit_weights"], gevp_ps_diff["_win_indices"],
                 gevp_ps_diff["t0"], gevp_ps_diff["t_d"]),
                ("gevp_ps_raw", gevp_ps_raw["gap"], gevp_ps_raw["gap_se"], gevp_ps_raw["j_gaps"],
                 gevp_ps_raw["fit_window_taus"], gevp_ps_raw["fit_weights"], gevp_ps_raw["_win_indices"],
                 gevp_ps_raw["t0"], gevp_ps_raw["t_d"]),
            ])
        candidates.extend([
            ("v2_pair_diff", v2_diff_g, v2_diff_se, v2_diff_j, v2_diff_win, v2_diff_w, v2_diff_idx, None, None),
            ("v2_pair_raw", v2_raw_g, v2_raw_se, v2_raw_j, v2_raw_win, v2_raw_w, v2_raw_idx, None, None),
            ("gevp_full_diff", gevp_full_diff["gap"], gevp_full_diff["gap_se"], gevp_full_diff["j_gaps"],
             gevp_full_diff["fit_window_taus"], gevp_full_diff["fit_weights"], gevp_full_diff["_win_indices"],
             gevp_full_diff["t0"], gevp_full_diff["t_d"]),
            ("gevp_full_raw", gevp_full_raw["gap"], gevp_full_raw["gap_se"], gevp_full_raw["j_gaps"],
             gevp_full_raw["fit_window_taus"], gevp_full_raw["fit_weights"], gevp_full_raw["_win_indices"],
             gevp_full_raw["t0"], gevp_full_raw["t_d"]),
            ("h_pair_diff", hp_diff_g, hp_diff_se, hp_diff_j, hp_diff_win, hp_diff_w, hp_diff_idx, None, None),
            ("h_pair_raw", hp_raw_g, hp_raw_se, hp_raw_j, hp_raw_win, hp_raw_w, hp_raw_idx, None, None),
        ])
        for src_name, g_v, g_e, j_arr, w_taus, w_wts, w_idx, t0_v, td_v in candidates:
            if g_v is not None and g_e is not None and g_v > 0 and (g_e / g_v < 0.6):
                best_gap, best_se, best_j, best_src = g_v, g_e, j_arr, src_name
                best_win, best_w, best_idx, best_t0, best_td = w_taus, w_wts, w_idx, t0_v, td_v
                break
        if best_gap is None:
            for src_name, g_v, g_e, j_arr, w_taus, w_wts, w_idx, t0_v, td_v in candidates:
                if g_v is not None and g_e is not None and g_v > 0:
                    best_gap, best_se, best_j, best_src = g_v, g_e, j_arr, src_name
                    best_win, best_w, best_idx, best_t0, best_td = w_taus, w_wts, w_idx, t0_v, td_v
                    break
        if best_j is not None:
            gap_jackknives["singlet_S"] = (best_gap, best_j)
        if v2_diff_j is not None:
            gap_jackknives["singlet_V2_diff"] = (v2_diff_g, v2_diff_j)

        def _strip(d):
            if d is None:
                return None
            return {k: v for k, v in d.items() if k not in ("j_gaps", "_win_indices")}

        # Use exact integer window indices directly (immune to tiny-dt float lookup collisions)
        s_win_indices = []
        for idx_m in best_idx:
            s_win_indices.append(int(idx_m))
            if best_src and best_src.endswith("_diff") and shift_idx is not None and idx_m + shift_idx < len(taus):
                s_win_indices.append(int(idx_m + shift_idx))
        s_win_ext_buf = _window_min_ext_buf(s_win_indices)

        channels_summary["singlet_S"] = {
            "labels": singlet_labels,
            "taus": taus.tolist(),
            "C_matrix": full_mat.tolist(),
            "C_matrix_se": mat_se.tolist(),
            "diff_shift_indices": int(shift_idx) if shift_idx is not None else None,
            "diff_shift_steps": diff_shift_steps,
            "diff_shift_tau": diff_shift_tau,
            "diff_taus": diff_taus.tolist(),
            "diff_C_matrix": diff_mat_full.tolist(),
            "diff_C_matrix_se": diff_mat_se.tolist(),
            "h_pair_raw_gap": hp_raw_g,
            "h_pair_raw_gap_se": hp_raw_se,
            "h_pair_diff_gap": hp_diff_g,
            "h_pair_diff_gap_se": hp_diff_se,
            "v2_pair_raw_gap": v2_raw_g,
            "v2_pair_raw_gap_se": v2_raw_se,
            "v2_pair_diff_gap": v2_diff_g,
            "v2_pair_diff_gap_se": v2_diff_se,
            "v2_pair_diff_fit_window_taus": list(v2_diff_win),
            "v2_pair_diff_fit_weights": list(v2_diff_w),
            "gevp_raw": _strip(gevp_full_raw),
            "gevp_diff": _strip(gevp_full_diff),
            "gevp_ps_raw": _strip(gevp_ps_raw),
            "gevp_ps_diff": _strip(gevp_ps_diff),
            "fit_window_taus": list(best_win),
            "fit_weights": list(best_w),
            "gevp_ref_t0_tau": best_t0,
            "gevp_ref_td_tau": best_td,
            "window_min_exterior_buffer_tau": s_win_ext_buf,
            "gap": best_gap,
            "gap_se": best_se,
            "gap_method": best_src,
            "finite_theta_warning": (
                bool(s_win_ext_buf * best_gap < 2.0)
                if (best_gap is not None and s_win_ext_buf is not None) else None
            ),
        }

        if calibration and best_src:
            if best_src.startswith("gevp_"):
                selected = {"gevp_ps_diff": gevp_ps_diff, "gevp_ps_raw": gevp_ps_raw,
                            "gevp_full_diff": gevp_full_diff, "gevp_full_raw": gevp_full_raw}[best_src]
                masses = selected.get("local_effective_mass", {})
            else:
                idx = int(best_src.startswith("v2_"))
                t, full, loo = (diff_taus, diff_mat_full, diff_mat_loo) if best_src.endswith("_diff") else (taus, full_mat, loo_mat)
                masses = _local_effective_gaps(t, full[:, idx, idx], loo[:, :, idx, idx].T)
            channels_summary["singlet_S"].update(masses)

    dimension_reps = {}
    self_calibrated = {"alpha_qmc": None, "alpha_qmc_se": None, "dimensions": {}}
    if "current_J" in gap_jackknives:
        gj, j_gj = gap_jackknives["current_J"]
        if gj > 0 and np.all(j_gj > 0):
            alpha_val = float(2.0 / gj)
            j_alpha = 2.0 / j_gj
            alpha_se = float(_jackknife_stats(j_alpha)[1])
            if np.isfinite(alpha_se) and alpha_se <= max_gap_rel_se * alpha_val:
                self_calibrated["alpha_qmc"] = alpha_val
                self_calibrated["alpha_qmc_se"] = alpha_se
                for ch_name, (g_o, j_go) in gap_jackknives.items():
                    if g_o <= 0.0:
                        continue
                    d_val = float(alpha_val * g_o)
                    j_d = j_alpha * j_go
                    d_se = float(_jackknife_stats(j_d)[1])
                    if np.isfinite(d_val) and np.isfinite(d_se) and d_val > 0.0 and d_se <= max_gap_rel_se * d_val:
                        if calibration:
                            dimension_reps[ch_name] = j_d
                        self_calibrated["dimensions"][ch_name] = {
                            "Delta": d_val,
                            "Delta_se": d_se,
                            "gap": float(g_o),
                            "gap_se": float(_jackknife_stats(j_go)[1]),
                        }

    if calibration:
        self_calibrated["dimension_covariance"] = _jk_covariance(dimension_reps, "channels")

    return {
        **({"anchor_grid_step": merged_chain_data["anchor_grid_step"]} if "anchor_grid_step" in merged_chain_data else {}),
        "taus": taus.tolist(),
        "theta": merged_chain_data.get("theta"),
        "slices": slices_meta,
        "dt": dt_meta,
        "tau_steps": [int(d) for d in tau_steps],
        "step_map": step_map_raw,
        "n_anchors": merged_chain_data.get("n_anchors"),
        "min_buffer": merged_chain_data.get("min_buffer"),
        "min_exterior_buffer_tau": min_ext_buf,
        "connected_vev_mode": vev_mode_label,
        "legacy_anchor_avg_vev_warning": bool(legacy_vev_warning),
        "A_phi": a_phi_val,
        "A_phi_se": a_phi_se,
        **({"gap_jackknife": {
            "channels": list(gap_jackknives),
            "estimates": [float(v[0]) for v in gap_jackknives.values()],
            "replicates": (np.column_stack([v[1] for v in gap_jackknives.values()]).tolist()
                           if gap_jackknives else [[] for _ in range(chains)]),
        }} if return_jackknife else {}),
        **({"gap_covariance": _jk_covariance(
            {k: v[1] for k, v in gap_jackknives.items()
             if k in channels_summary and channels_summary[k].get("gap") is not None},
            "channels")} if calibration else {}),
        "channels": channels_summary,
        "self_calibrated": self_calibrated,
    }
