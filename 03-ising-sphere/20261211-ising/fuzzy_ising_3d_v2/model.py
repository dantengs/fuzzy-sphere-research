"""Four-flavor LLL fuzzy-sphere 3D Ising model and multipole operators.

Implements Eqs. (9)-(11), (13), and (15) of Hofmann et al., arXiv:2310.19880.
Single-layer basis ordering (dimension 2N):
  indices 0..N-1   : spin up,   m = -s, -s+1, ..., +s
  indices N..2N-1  : spin down, m = -s, -s+1, ..., +s
where N = 2s + 1. The two layer flavors (+, -) have identical single-layer
Hamiltonians and auxiliary-field couplings (tau^0 = I_2).
"""

from functools import lru_cache
import math
import numpy as np
from dqcp_v2.model import _check_n


def wigner_3j_general(j1, j2, j3, m1, m2, m3):
    """Exact Racah formula for integer OR half-integer angular momenta.

    Uses exact arbitrary-precision integer binomial summation (math.comb) so
    large-N (e.g. N = 100, 2s = 99) never suffers float64 alternating-sum cancellation.
    """
    J1 = int(round(2.0 * float(j1)))
    J2 = int(round(2.0 * float(j2)))
    J3 = int(round(2.0 * float(j3)))
    M1 = int(round(2.0 * float(m1)))
    M2 = int(round(2.0 * float(m2)))
    M3 = int(round(2.0 * float(m3)))

    if any(abs(2.0 * float(x) - X) > 1e-9 for x, X in ((j1, J1), (j2, J2), (j3, J3), (m1, M1), (m2, M2), (m3, M3))):
        raise ValueError("angular momenta must be integer or half-integer")
    if J1 < 0 or J2 < 0 or J3 < 0:
        return 0.0
    if M1 + M2 + M3 != 0:
        return 0.0
    if (J1 + J2 + J3) % 2 != 0:
        return 0.0
    if (J1 - M1) % 2 != 0 or (J2 - M2) % 2 != 0 or (J3 - M3) % 2 != 0:
        return 0.0
    if abs(M1) > J1 or abs(M2) > J2 or abs(M3) > J3:
        return 0.0
    if J3 < abs(J1 - J2) or J3 > J1 + J2:
        return 0.0

    a = (J1 + J2 - J3) // 2
    b = (J1 - J2 + J3) // 2
    c = (-J1 + J2 + J3) // 2
    s_tot = (J1 + J2 + J3) // 2

    jm1_p = (J1 + M1) // 2
    jm1_m = (J1 - M1) // 2
    jm2_p = (J2 + M2) // 2
    jm2_m = (J2 - M2) // 2
    jm3_p = (J3 + M3) // 2
    jm3_m = (J3 - M3) // 2

    c1 = (J3 - J2 + M1) // 2
    c2 = (J3 - J1 - M2) // 2
    t_min = max(0, -c1, -c2)
    t_max = min(a, jm1_m, jm2_p)
    if t_min > t_max:
        return 0.0

    comb = math.comb
    s_int = 0
    for t in range(t_min, t_max + 1):
        term = comb(a, t) * comb(b, c1 + t) * comb(c, c2 + t)
        if t & 1:
            s_int -= term
        else:
            s_int += term
    if s_int == 0:
        return 0.0

    lg = math.lgamma
    log_pref = 0.5 * (
        lg(jm1_p + 1)
        + lg(jm1_m + 1)
        + lg(jm2_p + 1)
        + lg(jm2_m + 1)
        + lg(jm3_p + 1)
        + lg(jm3_m + 1)
        - lg(a + 1)
        - lg(b + 1)
        - lg(c + 1)
        - lg(s_tot + 2)
    )
    sign = -1.0 if (s_int < 0) else 1.0
    if ((J1 - J2 - M3) // 2) % 2 != 0:
        sign = -sign
    return sign * math.exp(math.log(abs(s_int)) + log_pref)


def couplings_from_pseudopotentials(n, v0=0.5564, v1=0.1):
    """Invert Eq. (7) -> Eq. (15) and compute U_l = g_0/N - l(l+1) g_1/N^2 [Eq. (10)]."""
    n = _check_n(n)
    if n < 2:
        raise ValueError("fuzzy sphere Ising requires N >= 2 (s >= 1/2)")
    v0 = float(v0)
    v1 = float(v1)
    s = 0.5 * (n - 1)
    g0 = ((4.0 * s + 1.0) / (2.0 * s + 1.0)) * v0 + ((4.0 * s - 1.0) / (2.0 * s + 1.0)) * v1
    g1 = ((4.0 * s - 1.0) / s) * v1
    ell = np.arange(n, dtype=np.float64)
    u_ell = g0 / n - (ell * (ell + 1.0) * g1) / (n * n)
    return float(g0), float(g1), u_ell


@lru_cache(maxsize=16)
def multipole_orbital_matrices(n):
    """Build real N x N orbital matrices N_{l,m} of Eq. (9) for l=0..2s, m=-l..l."""
    n = _check_n(n)
    s = 0.5 * (n - 1)
    labels = []
    mats = []
    for ell in range(n):
        w_ref = wigner_3j_general(s, ell, s, -s, 0, s)
        pref_l = n * np.sqrt((2.0 * ell + 1.0) / (4.0 * np.pi)) * w_ref
        for m in range(-ell, ell + 1):
            mat = np.zeros((n, n), dtype=np.float64)
            for i in range(n):
                j = i - m
                if 0 <= j < n:
                    m1 = -s + i
                    # 3s + m1 = 2s + (s + m1) = (N - 1) + i, always integer
                    sign = -1.0 if (((n - 1 + i) % 2) != 0) else 1.0
                    w_m = wigner_3j_general(s, ell, s, -m1, m, m1 - m)
                    mat[i, j] = pref_l * sign * w_m
            mat.setflags(write=False)
            labels.append((ell, m))
            mats.append(mat)
    arr = np.asarray(mats, dtype=np.float64)
    arr.setflags(write=False)
    return tuple(labels), arr


@lru_cache(maxsize=16)
def hermitian_hs_orbital_matrices(n):
    """Hermitian combinations A_{l,m} = 0.5*[(1+i)N_{l,m} + (1-i)(-1)^m N_{l,-m}] [Eq. (13)]."""
    labels, n_mats = multipole_orbital_matrices(n)
    index_map = {lab: idx for idx, lab in enumerate(labels)}
    a_mats = []
    for idx, (ell, m) in enumerate(labels):
        neg_idx = index_map[(ell, -m)]
        sign_m = -1.0 if ((abs(m) % 2) != 0) else 1.0
        a_lm = 0.5 * ((1.0 + 1j) * n_mats[idx] + (1.0 - 1j) * sign_m * n_mats[neg_idx])
        # Enforce exact numerical Hermiticity
        a_lm = 0.5 * (a_lm + a_lm.conj().T)
        a_lm.setflags(write=False)
        a_mats.append(a_lm)
    arr = np.asarray(a_mats, dtype=np.complex128)
    arr.setflags(write=False)
    return labels, arr


class FuzzySphereIsingModel:
    """4-flavor LLL fuzzy-sphere transverse-field Ising model [arXiv:2310.19880 Eq. (11)]."""

    def __init__(self, n, h, *, v0=0.5564, v1=0.1):
        self.n = _check_n(n)
        if self.n < 2:
            raise ValueError("N must be >= 2")
        if not np.isfinite(h):
            raise ValueError("transverse field h must be finite")
        self.s = 0.5 * (self.n - 1)
        self.h = float(h)
        self.v0 = float(v0)
        self.v1 = float(v1)
        self.dim_layer = 2 * self.n
        self.g0, self.g1, self.u_ell = couplings_from_pseudopotentials(
            self.n, v0=self.v0, v1=self.v1
        )
        self.labels, self.n_orb = multipole_orbital_matrices(self.n)
        _, self.a_orb = hermitian_hs_orbital_matrices(self.n)
        self.label_to_idx = {lab: idx for idx, lab in enumerate(self.labels)}
        self.m0_indices = tuple(self.label_to_idx[(ell, 0)] for ell in range(self.n))

        # Canonical half-filling constant from l=0, m=0 of n^0:
        # n^0_{0,0} = N_tot / sqrt(4*pi), with N_tot = 2*N in canonical half-filling.
        self.e_const_00 = float(self.u_ell[0] * ((2.0 * self.n) ** 2) / (4.0 * np.pi))

        # Trial state polarized by +h sum c^dag (sigma^x tau^0) c:
        # occupies (-sigma^x) eigenstates (|up> - |dn>)/sqrt(2) on each orbital.
        eye_n = np.eye(self.n, dtype=np.complex128)
        inv_sqrt2 = 1.0 / np.sqrt(2.0)
        self.trial = np.vstack([inv_sqrt2 * eye_n, -inv_sqrt2 * eye_n])
        self.trial_perp = np.vstack([inv_sqrt2 * eye_n, inv_sqrt2 * eye_n])
        self.trial.setflags(write=False)
        self.trial_perp.setflags(write=False)

        # Single-layer one-body matrices (2N x 2N)
        z_n = np.zeros((self.n, self.n), dtype=np.complex128)
        self.mag_z_layer = np.block([[eye_n, z_n], [z_n, -eye_n]])
        self.transverse_x_layer = np.block([[z_n, eye_n], [eye_n, z_n]])
        self.mag_z_layer.setflags(write=False)
        self.transverse_x_layer.setflags(write=False)

    def single_layer_multipole(self, kind, ell, m=0):
        """Return 2N x 2N single-layer matrix for n^a_{l,m}, kind in ('0', 'z', 'x')."""
        mat = self.n_orb[self.label_to_idx[(int(ell), int(m))]].astype(np.complex128)
        z_n = np.zeros((self.n, self.n), dtype=np.complex128)
        if kind == "0":
            return np.block([[mat, z_n], [z_n, mat]])
        if kind == "z":
            return np.block([[mat, z_n], [z_n, -mat]])
        if kind == "x":
            return np.block([[z_n, mat], [mat, z_n]])
        raise ValueError(f"unknown multipole kind: {kind!r}")
