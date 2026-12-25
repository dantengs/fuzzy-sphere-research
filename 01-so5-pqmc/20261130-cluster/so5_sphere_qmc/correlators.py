"""QR-stabilized unequal-time Green's functions, 9-channel spin-flip spectroscopy, and GEVP.

Uses exact pseudo-unitary duality B^H S B = S between spin-up and spin-down
propagators:
    H_sigma(t1, t2)_{i,j} = <c^dag_{j,sigma}(t2) c_{i,sigma}(t1)>
is evaluated inside the contractive N-dimensional occupied subspace via
triangular QR solves, and
    G_up(t2, t1) = S H_dn(t1, t2)^H S,   G_dn(t2, t1) = S H_up(t1, t2)^H S.

Variance reduction:
  - Transverse vector (phi, dphi, ddphi), conserved SO(5) current (current_J, dJ),
    and C2=5 tensor (tensor_T, dT) use spin-flip SO(5) generators whose 1-point
    disconnected fluctuations vanish identically in every single configuration.
  - All L=1, 2 channels are averaged over all (2L+1) spatial spherical harmonics
    M = -L..+L (identical ensemble mean to M=0 by exact SO(3) symmetry).
  - Singlet S uses closed-form gammaln Hahn polynomials V0 (J=2s), V2 (J=2s-2, N>=3),
    and V4 (J=2s-4, N>=5), prioritizing the low-VEV point-split (V2, V4) GEVP.
"""

import numpy as np
from scipy.special import gammaln

from .angular import orbital_weights_lmax, spherical_harmonic_bands


def _adjoint(a):
    return a.conj().swapaxes(-1, -2)


def _trial_spin(n, chains, valley):
    base = np.eye(2 * n, dtype=complex)[:, valley::2]
    return np.broadcast_to(base, (chains, 2 * n, n))


def _left_bases_spin(layers, trial):
    left = [None] * (len(layers) + 1)
    left[-1] = trial
    for t in reversed(range(len(layers))):
        left[t] = np.linalg.qr(_adjoint(layers[t]) @ left[t + 1])[0]
    return left


def _right_qr_spin(layers, trial):
    slices = len(layers)
    qs = [None] * (slices + 1)
    ts = [None] * slices
    qs[0] = trial
    for t in range(slices):
        q, r = np.linalg.qr(layers[t] @ qs[t])
        qs[t + 1] = q
        ts[t] = r
    return qs, ts


class PropagatorCache:
    """Stabilized equal- and unequal-time Green's functions for a field configuration."""

    def __init__(self, layers, *, left_up=None, right_qr_up=None, timer=None):
        self.layers = layers
        self.slices, self.chains, dim, _ = layers.shape
        self.n = dim // 2
        self.metric = np.tile([1.0, -1.0], self.n)

        p_up = _trial_spin(self.n, self.chains, 0)
        p_dn = _trial_spin(self.n, self.chains, 1)

        def _build():
            if right_qr_up is not None:
                self.q_up, self.t_up = right_qr_up
            else:
                self.q_up, self.t_up = _right_qr_spin(layers, p_up)
            self.q_dn, self.t_dn = _right_qr_spin(layers, p_dn)
            self.l_up = left_up if left_up is not None else _left_bases_spin(layers, p_up)
            self.l_dn = _left_bases_spin(layers, p_dn)

        if timer is not None:
            with timer.phase("correlator_greens"):
                _build()
        else:
            _build()

        self._rho_up = {}
        self._rho_dn = {}

    def equal_time(self, t):
        """Return (rho_up(t), rho_dn(t)) of shape (chains, 2n, 2n)."""
        if t not in self._rho_up:
            lhu = _adjoint(self.l_up[t])
            ru = self.q_up[t] @ np.linalg.solve(lhu @ self.q_up[t], lhu)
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
        for t2, t1_list in sorted(by_t2.items()):
            ru2, rd2 = self.equal_time(t2)
            t1_sorted = sorted(set(t1_list), reverse=True)
            t1_min = t1_sorted[-1]
            lhu = _adjoint(self.l_up[t2])
            xu = np.linalg.solve(lhu @ self.q_up[t2], lhu)
            lhd = _adjoint(self.l_dn[t2])
            xd = np.linalg.solve(lhd @ self.q_dn[t2], lhd)

            targets = set(t1_sorted)
            if t2 in targets:
                gu = self.metric[:, None] * _adjoint(rd2) * self.metric[None, :]
                gd = self.metric[:, None] * _adjoint(ru2) * self.metric[None, :]
                yield (t2, t2), (ru2, rd2, ru2, rd2, ru2, rd2, gu, gd)
            for t in reversed(range(t1_min, t2)):
                xu = np.linalg.solve(self.t_up[t], xu)
                xd = np.linalg.solve(self.t_dn[t], xd)
                if t in targets:
                    ru1, rd1 = self.equal_time(t)
                    hu = self.q_up[t] @ xu
                    hd = self.q_dn[t] @ xd
                    gu = self.metric[:, None] * _adjoint(hd) * self.metric[None, :]
                    gd = self.metric[:, None] * _adjoint(hu) * self.metric[None, :]
                    yield (t, t2), (ru1, rd1, ru2, rd2, hu, hd, gu, gd)

    @staticmethod
    def _backward_hole(qs, ts, ls, t1, t2):
        lh = _adjoint(ls[t2])
        x = np.linalg.solve(lh @ qs[t2], lh)
        for t in reversed(range(t1, t2)):
            x = np.linalg.solve(ts[t], x)
        return qs[t1] @ x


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
    """Build exact closed-form Hahn-orthogonal symmetric orbital pair matrices.

    Returns (v0_modes, v2_modes, v4_modes, stress_weights_v0):
      - v0_modes (J = 2s,     M in [0, 2n-2],     2n-1 modes)
      - v2_modes (J = 2s - 2, M in [2, 2n-4],     2n-5 modes for n >= 3)
      - v4_modes (J = 2s - 4, M in [4, 2n-6],     2n-9 modes for n >= 5)
    Zero recurrence roundoff and overflow-free via gammaln for any N.
    """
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
            # Re-orthogonalize once for 1e-16 accuracy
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
            # Degree-4 symmetric Hahn polynomial orthogonal to w0 and w2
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


def _apply_band_left(arr_blocks, offset_m, vec, *, transpose=False):
    """Apply Y (or Y^T) from the left to orbital blocks (chains, n, n, 2, 2)."""
    n = arr_blocks.shape[1]
    if offset_m == 0:
        return vec[None, :, None, None, None] * arr_blocks
    out = np.zeros_like(arr_blocks)
    if not transpose:
        out[:, offset_m:, :, :, :] = vec[None, :, None, None, None] * arr_blocks[:, :n - offset_m, :, :, :]
    else:
        out[:, :n - offset_m, :, :, :] = vec[None, :, None, None, None] * arr_blocks[:, offset_m:, :, :, :]
    return out


class CorrelatorEstimator:
    """Evaluate all 9 spectroscopic unequal-time channels with zero-disconnected spin-flip estimators."""

    def __init__(self, n, g, *, avg_spatial=True):
        self.n = int(n)
        self.g = float(g)
        self.avg_spatial = bool(avg_spatial)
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

        # Precompute compact anti-diagonal gather tables (K, n) for fast Pi_gt / Pi_lt
        self._p_val = np.zeros((self.k_modes, self.n), dtype=float)
        self._b_for_a = np.zeros((self.k_modes, self.n), dtype=np.intp)
        for k_i, (m_sum, lo, hi, mat) in enumerate(all_modes):
            for a in range(lo, hi):
                self._p_val[k_i, a] = mat[a, m_sum - a]
                self._b_for_a[k_i, a] = m_sum - a

        # Anti-diagonal slices for fast O(N^3) M_eff and 1-pt pairing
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
        self.singlet_labels = ["H_pair"]
        if self.has_v2:
            self.singlet_labels.append("V2_pair")
        if self.has_v4:
            self.singlet_labels.append("V4_pair")

    def _spin_flip_1body(self, gu_b, gd_b, hu_b, hd_b, ell, *, use_tau_z):
        """Evaluate zero-disconnected-noise <O_spin_flip^dag(t2) O_spin_flip(t1)>_x averaged over 2L+1.

        For O = sum Y_{L,M} c^dag (sigma_x x M_v) c (M_v = tau_z for vector phi, I_2 for current J):
          <O^dag(t2) O(t1)>_x = tr((Y^dag x M_v) G_dn (Y x M_v) H_up)
                              + tr((Y^dag x M_v) G_up (Y x M_v) H_dn).
        """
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
                # tr( (Y^dag @ G_dn_m) @ (Y @ H_up) ) + tr( (Y^dag @ G_up_m) @ (Y @ H_dn) )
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
        """Zero-disconnected 4-term Wick contraction for C2=5 spin-raising T_{s+, L}.

        T_{s+, L, M} = phi_{s+, 0, 0} * phi_{s+, L, M}, where phi_{s+, L, M} = c^dag_up (Y_{L,M} x tau_z) c_dn.
        Exact 4-term contraction averaged over both Delta S_z = +/-2 and all (2L+1) spatial M:
          M_ab = (Y_a^dag x tau_z) G_up (Y_b x tau_z) H_dn
          <T^dag(t2) T(t1)>_x = tr(M_L0) tr(M_0L) + tr(M_LL) tr(M_00) - tr(M_LL M_00) - tr(M_L0 M_0L).
        Matches valley-raising T_{+,L} in ensemble average by exact SO(4) symmetry of H and |T>.
        """
        c = gu_b.shape[0]
        n = self.n
        tz = np.array([1.0, -1.0])
        gu_tz = gu_b * tz[None, None, None, :, None] * tz[None, None, None, None, :]
        gd_tz = gd_b * tz[None, None, None, :, None] * tz[None, None, None, None, :]
        # Flatten (chains, 2n, 2n) helpers for Y_0 = I_n
        gu_tz_2d = gu_tz.transpose(0, 1, 3, 2, 4).reshape(c, 2 * n, 2 * n)
        gd_tz_2d = gd_tz.transpose(0, 1, 3, 2, 4).reshape(c, 2 * n, 2 * n)
        hu_2d = hu_b.transpose(0, 1, 3, 2, 4).reshape(c, 2 * n, 2 * n)
        hd_2d = hd_b.transpose(0, 1, 3, 2, 4).reshape(c, 2 * n, 2 * n)

        m_list = self.bands_by_l[ell] if self.avg_spatial else (self.bands_by_l[ell][0],)
        denom = float(2 * ell + 1) if self.avg_spatial else 1.0
        acc = np.zeros(c, dtype=complex)

        # Average both spin-raising (gu, hd) and spin-lowering (gd, hu) sectors
        for g_tz_b, g_tz_2d, h_b, h_2d in ((gu_tz, gu_tz_2d, hd_b, hd_2d), (gd_tz, gd_tz_2d, hu_b, hu_2d)):
            m00 = g_tz_2d @ h_2d  # since Y_0 = I_n
            tr00 = m00.trace(axis1=1, axis2=2)
            if ell == 0:
                tr00_sq = np.einsum("cij,cji->c", m00, m00)
                acc += 0.5 * (2.0 * (tr00 ** 2) - 2.0 * tr00_sq)
            else:
                for offset_m, vec in m_list:
                    orientations = (False,) if offset_m == 0 else (False, True)
                    for trans in orientations:
                        # Y_L^dag @ G_tz and Y_L @ H:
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

        # Compact anti-diagonal gather + C-contiguous BLAS GEMM for Pi_gt, Pi_lt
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

        # Zero-disconnected spin-flip 1-body channels (averaged over 2L+1)
        out_2pt["phi_perp"] = self._spin_flip_1body(gu_b, gd_b, hu_b, hd_b, 0, use_tau_z=True)
        out_2pt["dphi"] = self._spin_flip_1body(gu_b, gd_b, hu_b, hd_b, 1, use_tau_z=True)
        out_2pt["current_J"] = self._spin_flip_1body(gu_b, gd_b, hu_b, hd_b, 1, use_tau_z=False)
        if self.has_l2:
            out_2pt["ddphi"] = self._spin_flip_1body(gu_b, gd_b, hu_b, hd_b, 2, use_tau_z=True)
            out_2pt["dJ"] = self._spin_flip_1body(gu_b, gd_b, hu_b, hd_b, 2, use_tau_z=False)

        # Spin-diagonal 1-body channels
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

        # Zero-disconnected spin-raising C2=5 tensor channels (averaged over 2L+1)
        out_2pt["tensor_T"] = self._tensor_spin_raising(gu_b, gd_b, hu_b, hd_b, 0)
        out_2pt["dT"] = self._tensor_spin_raising(gu_b, gd_b, hu_b, hd_b, 1)

        # Two-body pairing singlet matrix (H_pair, V2_pair[, V4_pair]) + L=2 stress tensor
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


def build_time_pairs(slices, tau_steps, *, n_anchors=1, min_buffer=0):
    """Build slice pairs (t1, t2) for each integer step displacement d in tau_steps."""
    mid = slices // 2
    step_map = {}
    unique = set()
    for d in tau_steps:
        d = int(d)
        if d < 0 or d > slices - 2 * min_buffer:
            raise ValueError(f"tau step {d} out of range for slices={slices}, min_buffer={min_buffer}")
        center_t1 = mid - (d // 2)
        if n_anchors <= 1:
            pairs = [(center_t1, center_t1 + d)]
        else:
            lo = min_buffer
            hi = slices - min_buffer - d
            if hi <= lo:
                pairs = [(center_t1, center_t1 + d)]
            else:
                half_span = min((n_anchors - 1) // 2, center_t1 - lo, hi - center_t1)
                if half_span <= 0:
                    pairs = [(center_t1, center_t1 + d)]
                else:
                    shifts = np.unique(
                        np.round(np.linspace(-half_span, half_span, n_anchors)).astype(int)
                    )
                    pairs = [(int(center_t1 + s), int(center_t1 + s + d)) for s in shifts]
        step_map[d] = pairs
        unique.update(pairs)
    return sorted(unique), step_map


class CorrelatorAccumulator:
    """Online sweep accumulator storing per-chain correlator sums."""

    def __init__(self, n, g, slices, dt, tau_steps, *, n_anchors=1, min_buffer=0, avg_spatial=True):
        self.estimator = CorrelatorEstimator(n, g, avg_spatial=avg_spatial)
        self.n = int(n)
        self.slices = int(slices)
        self.dt = float(dt)
        self.tau_steps = [int(d) for d in tau_steps]
        self.taus = [d * self.dt for d in self.tau_steps]
        self.n_anchors = int(n_anchors)
        self.min_buffer = int(min_buffer)
        self.unique_pairs, self.step_map = build_time_pairs(
            self.slices, self.tau_steps, n_anchors=self.n_anchors, min_buffer=self.min_buffer
        )
        self.n_taus = len(self.tau_steps)
        self.n_singlet = len(self.estimator.singlet_labels)
        self.count = 0
        self._initialized = False
        self.sums_2pt = {}
        self.sums_1pt_t2 = {}
        self.sums_1pt_t1 = {}

    def _init_buffers(self, chains):
        self.chains = chains
        for name in self.estimator.one_body_channels + self.estimator.tensor_channels:
            self.sums_2pt[name] = np.zeros((chains, self.n_taus), dtype=float)
        for name in ("phi_para", "dphi_para") + (("rho_odd_L2",) if self.estimator.has_l2 else ()):
            self.sums_1pt_t2[name] = np.zeros((chains, self.n_taus), dtype=float)
            self.sums_1pt_t1[name] = np.zeros((chains, self.n_taus), dtype=float)
        self.sums_2pt["singlet_S"] = np.zeros(
            (chains, self.n_taus, self.n_singlet, self.n_singlet), dtype=float
        )
        self.sums_1pt_t2["singlet_S"] = np.zeros((chains, self.n_taus, self.n_singlet), dtype=float)
        self.sums_1pt_t1["singlet_S"] = np.zeros((chains, self.n_taus, self.n_singlet), dtype=float)
        if self.estimator.has_stress:
            self.sums_2pt["stress_Tmn"] = np.zeros((chains, self.n_taus), dtype=float)
            self.sums_1pt_t2["stress_Tmn"] = np.zeros((chains, self.n_taus), dtype=float)
            self.sums_1pt_t1["stress_Tmn"] = np.zeros((chains, self.n_taus), dtype=float)
        self._initialized = True

    def accumulate(self, layers, *, left_up=None, right_qr_up=None, timer=None):
        chains = layers.shape[1]
        if not self._initialized:
            self._init_buffers(chains)
        cache = PropagatorCache(layers, left_up=left_up, right_qr_up=right_qr_up, timer=timer)
        pair_results = {}
        for pair, greens in cache.iter_pairs(self.unique_pairs):
            if timer is not None:
                with timer.phase("correlator_wick"):
                    pair_results[pair] = self.estimator.evaluate_pair(greens)
            else:
                pair_results[pair] = self.estimator.evaluate_pair(greens)

        for ti, d in enumerate(self.tau_steps):
            pairs = self.step_map[d]
            inv_m = 1.0 / len(pairs)
            for pair in pairs:
                v2, v1_t2, v1_t1 = pair_results[pair]
                for name, arr in v2.items():
                    self.sums_2pt[name][:, ti] += inv_m * arr
                for name, arr in v1_t2.items():
                    self.sums_1pt_t2[name][:, ti] += inv_m * arr
                for name, arr in v1_t1.items():
                    self.sums_1pt_t1[name][:, ti] += inv_m * arr
        self.count += 1

    def export_chain_means(self):
        if self.count == 0:
            raise ValueError("no correlator measurements accumulated")
        inv_c = 1.0 / self.count
        return {
            "n": self.n,
            "taus": list(self.taus),
            "tau_steps": list(self.tau_steps),
            "singlet_labels": list(self.estimator.singlet_labels),
            "count": int(self.count),
            "means_2pt": {k: v * inv_c for k, v in self.sums_2pt.items()},
            "means_1pt_t2": {k: v * inv_c for k, v in self.sums_1pt_t2.items()},
            "means_1pt_t1": {k: v * inv_c for k, v in self.sums_1pt_t1.items()},
        }


def _jackknife_stats(jvals):
    chains = len(jvals)
    jmean = np.mean(jvals, axis=0)
    se = np.sqrt((chains - 1.0) * np.mean((jvals - jmean[None, ...]) ** 2, axis=0))
    return jmean, se


def _fit_exp_amp_gap(taus, vals, weights):
    """Weighted log-linear fit log(C(tau)) = log(A) - dE * tau -> (A, dE)."""
    pos = (vals > 0) & np.isfinite(vals) & np.isfinite(weights) & (weights > 0)
    if np.sum(pos) < 2:
        return np.nan, np.nan
    t = taus[pos]
    y = np.log(vals[pos])
    sw = np.sqrt(weights[pos])
    design = np.column_stack([np.ones(len(t)), -t])
    coeff, _, _, _ = np.linalg.lstsq(design * sw[:, None], y * sw, rcond=None)
    return float(np.exp(coeff[0])), float(coeff[1])


def _select_fit_window(taus, curve, se, *, tau_min=0.05, max_rel_se=0.25, min_points=3, max_points=8):
    idxs = []
    for i, (t, c, e) in enumerate(zip(taus, curve, se)):
        if t < tau_min - 1e-12:
            continue
        if not (np.isfinite(c) and np.isfinite(e) and c > 0):
            break
        if e / c > max_rel_se and len(idxs) >= min_points:
            break
        if e / c <= max(max_rel_se, 0.45):
            idxs.append(i)
        if len(idxs) >= max_points:
            break
    if len(idxs) < 2:
        idxs = [i for i, (t, c) in enumerate(zip(taus, curve)) if t > 1e-12 and c > 0][:3]
    return idxs


def _solve_gevp(c_tau, c_t0, reg=1e-9):
    """Symmetric GEVP C(tau) v = lam C(t0) v -> largest generalized eigenvalue."""
    ns = c_t0.shape[-1]
    if ns == 1:
        den = c_t0[0, 0]
        return float(c_tau[0, 0] / den) if den > 0 else np.nan
    s0 = 0.5 * (c_t0 + c_t0.T)
    st = 0.5 * (c_tau + c_tau.T)
    w0, u0 = np.linalg.eigh(s0)
    if w0[-1] <= 0:
        return np.nan
    keep = w0 > reg * w0[-1]
    if not np.any(keep):
        return np.nan
    uk = u0[:, keep]
    wk = w0[keep]
    inv_sqrt = uk / np.sqrt(wk)[None, :]
    mat = inv_sqrt.T @ st @ inv_sqrt
    mat = 0.5 * (mat + mat.T)
    eigs = np.linalg.eigvalsh(mat)
    return float(eigs[-1])


def summarize_correlators(merged_chain_data, *, fit_tau_min=0.05):
    """Summarize all 9 channels, extract gaps, amplitudes (A_phi), GEVP, and self-calibrated Delta."""
    taus = np.asarray(merged_chain_data["taus"], dtype=float)
    n_orb = merged_chain_data.get("n")
    m2 = {k: np.asarray(v, dtype=float) for k, v in merged_chain_data["means_2pt"].items()}
    m1_t2 = {k: np.asarray(v, dtype=float) for k, v in merged_chain_data["means_1pt_t2"].items()}
    m1_t1 = {k: np.asarray(v, dtype=float) for k, v in merged_chain_data["means_1pt_t1"].items()}
    singlet_labels = list(merged_chain_data["singlet_labels"])

    first_key = next(iter(m2))
    chains = m2[first_key].shape[0]
    if chains < 2:
        raise ValueError("need at least 2 independent chains for jackknife error bars")

    subtract_vev_channels = {"phi_para"}
    channels_summary = {}
    gap_jackknives = {}
    a_phi_val, a_phi_se = None, None

    for name, arr in m2.items():
        if name == "singlet_S":
            continue
        sum2 = np.sum(arr, axis=0)
        loo2 = (sum2[None, :] - arr) / (chains - 1.0)
        full2 = sum2 / chains

        if name in subtract_vev_channels and name in m1_t2:
            a2 = m1_t2[name]
            a1 = m1_t1[name]
            s_a2 = np.sum(a2, axis=0)
            s_a1 = np.sum(a1, axis=0)
            loo_a2 = (s_a2[None, :] - a2) / (chains - 1.0)
            loo_a1 = (s_a1[None, :] - a1) / (chains - 1.0)
            full_curve = full2 - (s_a2 / chains) * (s_a1 / chains)
            loo_curve = loo2 - loo_a2 * loo_a1
        else:
            full_curve = full2
            loo_curve = loo2

        _, curve_se = _jackknife_stats(loo_curve)

        eff_taus, eff_gap, eff_gap_se = [], [], []
        for i in range(len(taus) - 1):
            dt_i = taus[i + 1] - taus[i]
            if dt_i <= 0:
                continue
            eff_taus.append(float(0.5 * (taus[i] + taus[i + 1])))
            if (full_curve[i] > 0 and full_curve[i + 1] > 0
                    and np.all(loo_curve[:, i] > 0) and np.all(loo_curve[:, i + 1] > 0)):
                val = float(-np.log(full_curve[i + 1] / full_curve[i]) / dt_i)
                j_e = -np.log(loo_curve[:, i + 1] / loo_curve[:, i]) / dt_i
                eff_gap.append(val)
                eff_gap_se.append(float(_jackknife_stats(j_e)[1]))
            else:
                eff_gap.append(None)
                eff_gap_se.append(None)

        # Slightly later tau_min for low-gap phi_perp / phi_para if long window available
        t_min_ch = fit_tau_min
        if name in ("phi_perp", "phi_para") and len(taus) >= 6 and taus[-1] >= 0.4:
            t_min_ch = max(fit_tau_min, 0.10)
        win = _select_fit_window(taus, full_curve, curve_se, tau_min=t_min_ch)
        gap_val, gap_se, amp_val, amp_se = None, None, None, None
        if len(win) >= 2:
            t_w = taus[win]
            c_w = full_curve[win]
            e_w = curve_se[win]
            w_log = (c_w / np.maximum(e_w, 1e-12 * np.abs(c_w))) ** 2
            a_est, g_est = _fit_exp_amp_gap(t_w, c_w, w_log)
            j_pairs = [_fit_exp_amp_gap(t_w, loo_curve[ci, win], w_log) for ci in range(chains)]
            j_amps = np.array([p[0] for p in j_pairs])
            j_gaps = np.array([p[1] for p in j_pairs])
            if np.isfinite(g_est) and np.all(np.isfinite(j_gaps)):
                gap_val = float(g_est)
                gap_se = float(_jackknife_stats(j_gaps)[1])
                gap_jackknives[name] = (gap_val, j_gaps)
            if np.isfinite(a_est) and np.all(np.isfinite(j_amps)):
                amp_val = float(a_est)
                amp_se = float(_jackknife_stats(j_amps)[1])
                if name == "phi_perp" and n_orb and a_est > 0 and np.all(j_amps > 0):
                    a_phi_val = float(np.sqrt(a_est) / float(n_orb))
                    a_phi_se = float(_jackknife_stats(np.sqrt(j_amps) / float(n_orb))[1])

        channels_summary[name] = {
            "taus": taus.tolist(),
            "C": full_curve.tolist(),
            "C_se": curve_se.tolist(),
            "eff_taus": eff_taus,
            "eff_gap": eff_gap,
            "eff_gap_se": eff_gap_se,
            "fit_window_taus": [float(taus[i]) for i in win],
            "gap": gap_val,
            "gap_se": gap_se,
            "amp": amp_val,
            "amp_se": amp_se,
        }

    # Singlet matrix [H_pair, V2_pair[, V4_pair]]
    if "singlet_S" in m2:
        s2_arr = m2["singlet_S"]
        s1_t2 = m1_t2["singlet_S"]
        s1_t1 = m1_t1["singlet_S"]
        sum_s2 = np.sum(s2_arr, axis=0)
        sum_a2 = np.sum(s1_t2, axis=0)
        sum_a1 = np.sum(s1_t1, axis=0)
        loo_s2 = (sum_s2[None, ...] - s2_arr) / (chains - 1.0)
        loo_a2 = (sum_a2[None, ...] - s1_t2) / (chains - 1.0)
        loo_a1 = (sum_a1[None, ...] - s1_t1) / (chains - 1.0)

        full_mat = (sum_s2 / chains) - np.einsum("ti,tj->tij", sum_a2 / chains, sum_a1 / chains)
        loo_mat = loo_s2 - np.einsum("cti,ctj->ctij", loo_a2, loo_a1)
        full_mat = 0.5 * (full_mat + full_mat.swapaxes(-1, -2))
        loo_mat = 0.5 * (loo_mat + loo_mat.swapaxes(-1, -2))
        _, mat_se = _jackknife_stats(loo_mat)

        shift = max(1, min(3, len(taus) // 3)) if len(taus) >= 3 else 1
        diff_len = max(0, len(taus) - shift)
        diff_taus = taus[:diff_len]
        diff_mat_full = full_mat[:diff_len] - full_mat[shift:shift + diff_len]
        diff_mat_loo = loo_mat[:, :diff_len] - loo_mat[:, shift:shift + diff_len]
        _, diff_mat_se = _jackknife_stats(diff_mat_loo)

        def _fit_diag_op(idx_op, t_arr, m_full, m_loo, m_se):
            if len(t_arr) < 2:
                return None, None, None
            c_op = m_full[:, idx_op, idx_op]
            e_op = m_se[:, idx_op, idx_op]
            win = _select_fit_window(t_arr, c_op, e_op, tau_min=fit_tau_min, max_points=6)
            if len(win) < 2:
                return None, None, None
            wl = (c_op[win] / np.maximum(e_op[win], 1e-12)) ** 2
            _, g_est = _fit_exp_amp_gap(t_arr[win], c_op[win], wl)
            j_g = np.array([_fit_exp_amp_gap(t_arr[win], m_loo[ci, win, idx_op, idx_op], wl)[1] for ci in range(chains)])
            if np.isfinite(g_est) and np.all(np.isfinite(j_g)):
                return float(g_est), float(_jackknife_stats(j_g)[1]), j_g
            return None, None, None

        hp_raw_g, hp_raw_se, hp_raw_j = _fit_diag_op(0, taus, full_mat, loo_mat, mat_se)
        hp_diff_g, hp_diff_se, hp_diff_j = _fit_diag_op(0, diff_taus, diff_mat_full, diff_mat_loo, diff_mat_se)
        v2_raw_g, v2_raw_se, v2_raw_j = (
            _fit_diag_op(1, taus, full_mat, loo_mat, mat_se) if full_mat.shape[-1] >= 2 else (None, None, None)
        )
        v2_diff_g, v2_diff_se, v2_diff_j = (
            _fit_diag_op(1, diff_taus, diff_mat_full, diff_mat_loo, diff_mat_se)
            if full_mat.shape[-1] >= 2 else (None, None, None)
        )

        def _run_gevp(t_arr, m_full, m_loo):
            if len(t_arr) < 3:
                return {"t0": None, "taus": [], "lambda0": [], "lambda0_se": [],
                        "eff_gap": [], "eff_gap_se": [], "gap": None, "gap_se": None, "j_gaps": None}
            i0 = 1 if (len(t_arr) >= 3 and t_arr[0] == 0.0) else 0
            t0 = float(t_arr[i0])
            lam_full, lam_se, lam_loo_list, gt_list, eg_list, eg_se_list = [], [], [], [], [], []
            for i in range(i0 + 1, len(t_arr)):
                lf = _solve_gevp(m_full[i], m_full[i0])
                jl = np.array([_solve_gevp(m_loo[ci, i], m_loo[ci, i0]) for ci in range(chains)])
                gt_list.append(float(t_arr[i]))
                if np.isfinite(lf) and np.all(np.isfinite(jl)):
                    lam_full.append(float(lf))
                    lam_se.append(float(_jackknife_stats(jl)[1]))
                    lam_loo_list.append(jl)
                    dt0 = t_arr[i] - t0
                    if lf > 0 and np.all(jl > 0) and dt0 > 0:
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

            valid_idx = [
                k for k, (lf, ls) in enumerate(zip(lam_full, lam_se))
                if lf is not None and ls is not None and lf > 0 and ls / lf < 0.35
            ][:6]
            fit_g, fit_g_se, j_g_out = None, None, None
            if len(valid_idx) >= 2:
                tf = np.array([gt_list[k] for k in valid_idx])
                cf = np.array([lam_full[k] for k in valid_idx])
                ef = np.array([lam_se[k] for k in valid_idx])
                wl = (cf / np.maximum(ef, 1e-12)) ** 2
                _, g_est = _fit_exp_amp_gap(tf, cf, wl)
                jl_mat = np.column_stack([lam_loo_list[k] for k in valid_idx])
                j_g = np.array([_fit_exp_amp_gap(tf, jl_mat[ci], wl)[1] for ci in range(chains)])
                if np.isfinite(g_est) and np.all(np.isfinite(j_g)):
                    fit_g = float(g_est)
                    fit_g_se = float(_jackknife_stats(j_g)[1])
                    j_g_out = j_g
            elif len(valid_idx) == 1 and eg_list[valid_idx[0]] is not None:
                k0 = valid_idx[0]
                fit_g = eg_list[k0]
                fit_g_se = eg_se_list[k0]
                j_g_out = -np.log(lam_loo_list[k0]) / (gt_list[k0] - t0)

            return {
                "t0": t0, "taus": gt_list, "lambda0": lam_full, "lambda0_se": lam_se,
                "eff_gap": eg_list, "eff_gap_se": eg_se_list,
                "gap": fit_g, "gap_se": fit_g_se, "j_gaps": j_g_out,
            }

        gevp_full_raw = _run_gevp(taus, full_mat, loo_mat)
        gevp_full_diff = _run_gevp(diff_taus, diff_mat_full, diff_mat_loo)

        # Point-split low-VEV submatrix (V2_pair, V4_pair) for n >= 5 (indices 1:, 1:)
        if full_mat.shape[-1] >= 3:
            gevp_ps_raw = _run_gevp(taus, full_mat[:, 1:, 1:], loo_mat[:, :, 1:, 1:])
            gevp_ps_diff = _run_gevp(diff_taus, diff_mat_full[:, 1:, 1:], diff_mat_loo[:, :, 1:, 1:])
        else:
            gevp_ps_raw = gevp_full_raw
            gevp_ps_diff = gevp_full_diff

        # Prefer clean point-split pedestal-free GEVP (V2, V4), falling back to raw PS GEVP / V2_diff / full GEVP
        best_gap, best_se, best_j, best_src = None, None, None, None
        candidates = (
            ("gevp_ps_diff", gevp_ps_diff["gap"], gevp_ps_diff["gap_se"], gevp_ps_diff["j_gaps"]),
            ("gevp_ps_raw", gevp_ps_raw["gap"], gevp_ps_raw["gap_se"], gevp_ps_raw["j_gaps"]),
            ("v2_pair_diff", v2_diff_g, v2_diff_se, v2_diff_j),
            ("v2_pair_raw", v2_raw_g, v2_raw_se, v2_raw_j),
            ("gevp_full_diff", gevp_full_diff["gap"], gevp_full_diff["gap_se"], gevp_full_diff["j_gaps"]),
            ("gevp_full_raw", gevp_full_raw["gap"], gevp_full_raw["gap_se"], gevp_full_raw["j_gaps"]),
            ("h_pair_diff", hp_diff_g, hp_diff_se, hp_diff_j),
            ("h_pair_raw", hp_raw_g, hp_raw_se, hp_raw_j),
        )
        for src_name, g_v, g_e, j_arr in candidates:
            if g_v is not None and g_e is not None and g_v > 0 and (g_e / g_v < 0.6):
                best_gap, best_se, best_j, best_src = g_v, g_e, j_arr, src_name
                break
        if best_gap is None:
            for src_name, g_v, g_e, j_arr in candidates:
                if g_v is not None and g_e is not None and g_v > 0:
                    best_gap, best_se, best_j, best_src = g_v, g_e, j_arr, src_name
                    break
        if best_j is not None:
            gap_jackknives["singlet_S"] = (best_gap, best_j)
        if v2_diff_j is not None:
            gap_jackknives["singlet_V2_diff"] = (v2_diff_g, v2_diff_j)

        def _strip(d):
            return {k: v for k, v in d.items() if k != "j_gaps"}

        channels_summary["singlet_S"] = {
            "labels": singlet_labels,
            "taus": taus.tolist(),
            "C_matrix": full_mat.tolist(),
            "C_matrix_se": mat_se.tolist(),
            "diff_shift_steps": int(shift),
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
            "gevp_raw": _strip(gevp_full_raw),
            "gevp_diff": _strip(gevp_full_diff),
            "gevp_ps_raw": _strip(gevp_ps_raw),
            "gevp_ps_diff": _strip(gevp_ps_diff),
            "gap": best_gap,
            "gap_se": best_se,
            "gap_method": best_src,
        }

    self_calibrated = {"alpha_qmc": None, "alpha_qmc_se": None, "dimensions": {}}
    if "current_J" in gap_jackknives:
        gj, j_gj = gap_jackknives["current_J"]
        if gj > 0 and np.all(j_gj > 0):
            alpha_val = float(2.0 / gj)
            j_alpha = 2.0 / j_gj
            alpha_se = float(_jackknife_stats(j_alpha)[1])
            self_calibrated["alpha_qmc"] = alpha_val
            self_calibrated["alpha_qmc_se"] = alpha_se
            for ch_name, (g_o, j_go) in gap_jackknives.items():
                d_val = float(alpha_val * g_o)
                j_d = j_alpha * j_go
                d_se = float(_jackknife_stats(j_d)[1])
                self_calibrated["dimensions"][ch_name] = {
                    "Delta": d_val,
                    "Delta_se": d_se,
                    "gap": float(g_o),
                    "gap_se": float(_jackknife_stats(j_go)[1]),
                }

    return {
        "taus": taus.tolist(),
        "A_phi": a_phi_val,
        "A_phi_se": a_phi_se,
        "channels": channels_summary,
        "self_calibrated": self_calibrated,
    }
