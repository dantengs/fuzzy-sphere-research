"""Projected vector/current multipoles and exact equal-time FSS observables.

Supports longitudinal Gamma_5 = sigma_z * tau_z and transverse SO(5) vector
components. For the transverse component, the spin-flip partner Gamma_3 = sigma_x * tau_z
coincides with Gamma_1 = I * tau_x in the continuum limit dt -> 0 (where H and |trial>
share continuum SO(4) symmetry) while eliminating configuration-level disconnected
fluctuations identically. At finite Trotter/HS step dt, the single-exponential
propagator breaks exact spin-flip/valley-flip equivalence at O(dt^2) per layer,
which accumulates to O(dt) over fixed physical projection time Theta = slices * dt;
s_iso = (s_para + 4 * s_perp) / 5 is therefore a continuum-SO(5)-motivated
estimator whose discretization discrepancy vanishes as O(dt) when dt -> 0.
Spatial multipoles L=1, 2 can also be averaged over all (2L+1) magnetic components
M = -L..+L with identical ensemble mean by exact SO(3) symmetry; variance reduction
depends on inter-M covariance (up to (2L+1)x when components are weakly correlated).
"""

from functools import lru_cache
from fractions import Fraction
from math import comb, ldexp, sqrt
from types import MappingProxyType

import numpy as np

from ._xfloat import (
    _chain_terms,
    jackknife_mean_se,
    xf_chain_weights,
    xf_div,
    xf_dyadic_parts,
    xf_from_dyadic,
    xf_from_float,
    xf_signed_pairs,
    xf_to_float,
)


def _loo_sums(arr):
    """Leave-one-out sums along axis 0 via prefix + suffix.

    Avoids dominant-term subtraction cancellation for nonnegative weights;
    standard floating-point associativity still applies to large opposing signed summands.
    """
    arr = np.asarray(arr, dtype=float)
    c = arr.shape[0]
    prefix = np.zeros_like(arr)
    suffix = np.zeros_like(arr)
    if c > 1:
        prefix[1:] = np.cumsum(arr[:-1], axis=0)
        suffix[:-1] = np.cumsum(arr[:0:-1], axis=0)[::-1]
    return prefix + suffix


def orbital_weights(n):
    """Return weights (L=0, L=1) for orbitals ordered from m=-s to +s."""
    return orbital_weights_lmax(n, lmax=1)


def _hahn_seed(n, ell):
    """Rational coefficients of w_ell/sqrt(2ell+1)."""
    form = Fraction(1)
    for k in range(1, ell + 1):
        form *= Fraction(n-k, n+k)
    values = []
    for j in range(n):
        q = sum((Fraction((-1)**k * comb(ell, k) * comb(ell+k, k)
                          * comb(j, k), comb(n-1, k))
                 for k in range(min(ell, j)+1)), Fraction(0))
        values.append((-1)**ell * form*q)
    return values


def _hahn_weights(n, ell):
    return np.sqrt(2*ell+1)*np.asarray([float(v) for v in _hahn_seed(n, ell)])


def _sqrt_fraction(value):
    """Round sqrt of a positive rational without intermediate under/overflow."""
    if not value:
        return 0.
    shift = (value.numerator.bit_length()-value.denominator.bit_length())//2
    scaled = (Fraction(value.numerator, value.denominator << (2*shift)) if shift >= 0
              else Fraction(value.numerator << (-2*shift), value.denominator))
    return ldexp(sqrt(float(scaled)), shift)


def _exact_harmonic_ladder(n, ell):
    """All positive-M bands by exact finite differences of rational seeds.

    Repeated [L+,Y] gives (-Delta)^M w(j) times the square root of
    prod_{a=1}^M[(j+a)(n-j-a)/((ell-a+1)(ell+a))]. Every operation before
    the final square root is rational. This does not depend on extended
    floating-point support, which differs between Windows and Linux.
    """
    difference = _hahn_seed(n, ell)
    ratios = [Fraction(1) for _ in range(n)]
    bands = []
    for m in range(1, ell+1):
        difference = [a-b for a, b in zip(difference, difference[1:])]
        vec = np.empty(n-m)
        for j, value in enumerate(difference):
            ratios[j] *= Fraction((j+m)*(n-j-m), (ell-m+1)*(ell+m))
            magnitude = _sqrt_fraction((2*ell+1)*value*value*ratios[j])
            vec[j] = -magnitude if value < 0 else magnitude
        vec.setflags(write=False)
        bands.append((m, vec))
    return bands


def orbital_weights_lmax(n, lmax=2):
    """Return LLL spherical-harmonic weights Y_{L,0}/Y_{0,0} for L=0..lmax."""
    if not isinstance(n, (int, np.integer)) or isinstance(n, bool) or n < 1:
        raise ValueError("n must be a positive orbital count")
    if (not isinstance(lmax, (int, np.integer)) or isinstance(lmax, bool)
            or lmax < 0 or (lmax > n - 1 and lmax not in (1, 2))):
        raise ValueError("lmax must be an integer in 0..n-1 (legacy 1,2 also accepted)")
    s = (n - 1) / 2.0
    m = np.arange(n, dtype=float) - s
    rows = [np.ones(n, dtype=float)]
    if lmax >= 1:
        rows.append(np.sqrt(3.0) * m / (s + 1.0))
    if lmax >= 2:
        w2 = np.sqrt(5.0) * (3.0 * m ** 2 - s * (s + 1.0)) / ((s + 1.0) * (2.0 * s + 3.0))
        rows.append(w2)
    # Exact Hahn-polynomial coefficients, equivalent to the LLL Wigner-3j
    # integral. Rational summation avoids catastrophic cancellation at high L.
    # mean(w_L**2) = product_{k=1}^L (n-k)/(n+k).
    for ell in range(3, lmax + 1):
        rows.append(_hahn_weights(n, ell))
    return np.stack(rows)


@lru_cache(maxsize=32)
def _spherical_harmonic_bands_cached(n, lmax=2):
    wl = orbital_weights_lmax(n, lmax=lmax)
    lp = np.diag(np.sqrt([(j + 1.0) * (n - 1.0 - j) for j in range(n - 1)]), -1)
    result = {}
    for ell in range(lmax + 1):
        cur = np.diag(wl[ell])
        v0 = wl[ell].copy()
        v0.setflags(write=False)
        bands = [(0, v0)]
        if ell >= 3:
            bands.extend(_exact_harmonic_ladder(n, ell))
            result[ell] = tuple(bands)
            continue
        for m in range(min(ell, n - 1)):
            cur = (lp @ cur - cur @ lp) / np.sqrt(ell * (ell + 1.0) - m * (m + 1.0))
            vec = np.array(np.diagonal(cur, offset=-(m + 1)), dtype=float)
            vec.setflags(write=False)
            bands.append((m + 1, vec))
        result[ell] = tuple(bands)
    return result


def spherical_harmonic_bands(n, lmax=2):
    """Return defensive read-only copies of LLL spherical harmonic bands Y_{L, M}/Y_{0,0}.

    For each L in 0..lmax, returns a tuple of (offset_M, read-only vec) pairs for M = 0..L,
    where Y_{L, M}[j + M, j] = vec[j] (j = 0..n-1-M) and Y_{L, -M} = (-1)^M Y_{L, M}^T.
    All 2L+1 components satisfy tr(Y_{L,M}^dag Y_{L,M}) == tr(Y_{L,0}^2).
    """
    cached = _spherical_harmonic_bands_cached(n, lmax=lmax)
    out = {}
    for ell, bands in cached.items():
        copied = []
        for m, vec in bands:
            vc = vec.copy()
            vc.setflags(write=False)
            copied.append((m, vc))
        out[ell] = tuple(copied)
    return MappingProxyType(out)


def angular_qmc(rho_up):
    """Return the real midpoint Wick estimates (S0, S1) along Gamma_5 for each chain."""
    rho_up = np.asarray(rho_up, dtype=complex)
    if (rho_up.ndim != 3 or rho_up.shape[1] != rho_up.shape[2]
            or rho_up.shape[1] == 0 or rho_up.shape[1] % 2):
        raise ValueError("expected a batch of square up-spin densities of dimension 2*n")
    dim = rho_up.shape[-1]
    n = dim // 2
    metric = np.tile([1.0, -1.0], n)
    rho_down = np.eye(dim) - metric[:, None] * rho_up.conj().swapaxes(-1, -2) * metric
    weights = np.repeat(orbital_weights(n), 2, axis=1) * metric
    diag_up = rho_up.diagonal(axis1=-2, axis2=-1)
    diag_down = rho_down.diagonal(axis1=-2, axis2=-1)
    mean = (diag_up - diag_down) @ weights.T
    one_body = (diag_up + diag_down) @ (weights ** 2).T
    exchange = rho_up * rho_up.swapaxes(-1, -2) + rho_down * rho_down.swapaxes(-1, -2)
    two_body_exchange = np.einsum("li,cij,lj->cl", weights, exchange, weights)
    return (mean ** 2 + one_body - two_body_exchange).real / (n ** 2)


def _apply_band_2x2(rho_blocks, offset_m, vec, *, transpose=False):
    """Compute (Y @ A) where A has shape (chains, n, n, 2, 2) and Y[j+m, j] = vec[j]."""
    n = rho_blocks.shape[1]
    out_dtype = np.result_type(rho_blocks.dtype, vec.dtype)
    if offset_m == 0:
        return (vec[None, :, None, None, None] * rho_blocks).astype(out_dtype, copy=False)
    out = np.zeros(rho_blocks.shape, dtype=out_dtype)
    if not transpose:
        out[:, offset_m:, :, :, :] = vec[None, :, None, None, None] * rho_blocks[:, :n - offset_m, :, :, :]
    else:
        out[:, :n - offset_m, :, :, :] = vec[None, :, None, None, None] * rho_blocks[:, offset_m:, :, :, :]
    return out


def multipole_qmc_valley(rho_up):
    """Reference M=0 multipole estimator using Gamma_5 (para) and Gamma_1 = I x tau_x (perp)."""
    rho_up = np.asarray(rho_up, dtype=complex)
    if (rho_up.ndim != 3 or rho_up.shape[1] != rho_up.shape[2]
            or rho_up.shape[1] == 0 or rho_up.shape[1] % 2):
        raise ValueError("expected a batch of square up-spin densities of dimension 2*n")
    chains = len(rho_up)
    dim = rho_up.shape[-1]
    n = dim // 2
    metric = np.tile([1.0, -1.0], n)
    rho_down = np.eye(dim) - metric[:, None] * rho_up.conj().swapaxes(-1, -2) * metric
    wl = orbital_weights_lmax(n, lmax=2)

    w_para = np.repeat(wl, 2, axis=1) * metric
    diag_up = rho_up.diagonal(axis1=-2, axis2=-1)
    diag_down = rho_down.diagonal(axis1=-2, axis2=-1)
    mean_para = (diag_up - diag_down) @ w_para.T
    one_body = (diag_up + diag_down) @ (w_para ** 2).T
    exch_para = rho_up * rho_up.swapaxes(-1, -2) + rho_down * rho_down.swapaxes(-1, -2)
    two_exch_para = np.einsum("li,cij,lj->cl", w_para, exch_para, w_para)
    s_para = (mean_para ** 2 + one_body - two_exch_para).real / (n ** 2)

    ru = rho_up.reshape(chains, n, 2, n, 2)
    rd = rho_down.reshape(chains, n, 2, n, 2)
    idx_m = np.arange(n)
    tx_up = ru[:, idx_m, 0, idx_m, 1] + ru[:, idx_m, 1, idx_m, 0]
    tx_dn = rd[:, idx_m, 0, idx_m, 1] + rd[:, idx_m, 1, idx_m, 0]
    mean_perp = (tx_up + tx_dn) @ wl.T
    exch_u = np.einsum("cmvnw,cnwmv->cmn", ru[:, :, ::-1, :, ::-1], ru)
    exch_d = np.einsum("cmvnw,cnwmv->cmn", rd[:, :, ::-1, :, ::-1], rd)
    two_exch_perp = np.einsum("lm,cmn,ln->cl", wl, exch_u + exch_d, wl)
    s_perp = (mean_perp ** 2 + one_body - two_exch_perp).real / (n ** 2)
    return np.concatenate((s_para, s_perp), axis=-1)


def multipole_qmc(rho_up, *, avg_spatial=True):
    """Return [s0_para, s1_para, s2_para, s0_perp, s1_perp, s2_perp] per chain.

    Uses zero-disconnected-noise spin-flip Gamma_3 = sigma_x * tau_z for the
    transverse component (matching Gamma_1 in the continuum dt -> 0 limit), and
    optionally averages over all 2L+1 magnetic components M = -L..+L for L=1, 2.
    """
    rho_up = np.asarray(rho_up, dtype=complex)
    if (rho_up.ndim != 3 or rho_up.shape[1] != rho_up.shape[2]
            or rho_up.shape[1] == 0 or rho_up.shape[1] % 2):
        raise ValueError("expected a batch of square up-spin densities of dimension 2*n")
    chains = len(rho_up)
    dim = rho_up.shape[-1]
    n = dim // 2
    metric = np.tile([1.0, -1.0], n)
    eye_dim = np.eye(dim, dtype=complex)
    rho_down = eye_dim - metric[:, None] * rho_up.conj().swapaxes(-1, -2) * metric
    g_up = eye_dim - rho_up
    g_dn = eye_dim - rho_down

    ru_b = rho_up.reshape(chains, n, 2, n, 2).transpose(0, 1, 3, 2, 4)
    rd_b = rho_down.reshape(chains, n, 2, n, 2).transpose(0, 1, 3, 2, 4)
    gu_b = g_up.reshape(chains, n, 2, n, 2).transpose(0, 1, 3, 2, 4)
    gd_b = g_dn.reshape(chains, n, 2, n, 2).transpose(0, 1, 3, 2, 4)

    tz = np.array([1.0, -1.0])
    gu_tz = gu_b * tz[None, None, None, :, None] * tz[None, None, None, None, :]
    gd_tz = gd_b * tz[None, None, None, :, None] * tz[None, None, None, None, :]

    bands_by_l = spherical_harmonic_bands(n, lmax=2)
    s_para = np.zeros((chains, 3), dtype=float)
    s_perp = np.zeros((chains, 3), dtype=float)
    inv_n2 = 1.0 / (n * n)

    for ell in range(3):
        m_list = bands_by_l[ell] if avg_spatial else (bands_by_l[ell][0],)
        total_weight = float(2 * ell + 1) if avg_spatial else 1.0
        acc_para = np.zeros(chains, dtype=complex)
        acc_perp = np.zeros(chains, dtype=complex)

        for offset_m, vec in m_list:
            orientations = (False,) if offset_m == 0 else (False, True)
            for trans in orientations:
                y_dag_gd = _apply_band_2x2(gd_tz, offset_m, vec, transpose=not trans)
                y_ru = _apply_band_2x2(ru_b, offset_m, vec, transpose=trans)
                t_ud = np.einsum("cabvw,cbawv->c", y_dag_gd, y_ru)

                y_dag_gu = _apply_band_2x2(gu_tz, offset_m, vec, transpose=not trans)
                y_rd = _apply_band_2x2(rd_b, offset_m, vec, transpose=trans)
                t_du = np.einsum("cabvw,cbawv->c", y_dag_gu, y_rd)
                acc_perp += t_ud + t_du

                if offset_m == 0:
                    idx = np.arange(n)
                    diff_diag = (ru_b[:, idx, idx, 0, 0] - ru_b[:, idx, idx, 1, 1]
                                 - rd_b[:, idx, idx, 0, 0] + rd_b[:, idx, idx, 1, 1])
                    mean_o = diff_diag @ vec
                    disc = mean_o * mean_o
                else:
                    idx_lo = np.arange(n - offset_m)
                    idx_hi = idx_lo + offset_m
                    if not trans:
                        d_o = (ru_b[:, idx_lo, idx_hi, 0, 0] - ru_b[:, idx_lo, idx_hi, 1, 1]
                               - rd_b[:, idx_lo, idx_hi, 0, 0] + rd_b[:, idx_lo, idx_hi, 1, 1]) @ vec
                        d_od = (ru_b[:, idx_hi, idx_lo, 0, 0] - ru_b[:, idx_hi, idx_lo, 1, 1]
                                - rd_b[:, idx_hi, idx_lo, 0, 0] + rd_b[:, idx_hi, idx_lo, 1, 1]) @ vec
                    else:
                        d_o = (ru_b[:, idx_hi, idx_lo, 0, 0] - ru_b[:, idx_hi, idx_lo, 1, 1]
                               - rd_b[:, idx_hi, idx_lo, 0, 0] + rd_b[:, idx_hi, idx_lo, 1, 1]) @ vec
                        d_od = (ru_b[:, idx_lo, idx_hi, 0, 0] - ru_b[:, idx_lo, idx_hi, 1, 1]
                                - rd_b[:, idx_lo, idx_hi, 0, 0] + rd_b[:, idx_lo, idx_hi, 1, 1]) @ vec
                    disc = d_od * d_o

                t_uu = np.einsum("cabvw,cbawv->c", y_dag_gu, y_ru)
                t_dd = np.einsum("cabvw,cbawv->c", y_dag_gd, y_rd)
                acc_para += disc + t_uu + t_dd

        s_para[:, ell] = (acc_para.real / total_weight) * inv_n2
        s_perp[:, ell] = (acc_perp.real / total_weight) * inv_n2

    return np.concatenate((s_para, s_perp), axis=-1)


def _spin_density_blocks(rho_up):
    rho_up = np.asarray(rho_up, dtype=complex)
    if (rho_up.ndim != 3 or rho_up.shape[1] != rho_up.shape[2]
            or rho_up.shape[1] == 0 or rho_up.shape[1] % 2):
        raise ValueError("expected a batch of square up-spin densities of dimension 2*n")
    n = rho_up.shape[1] // 2
    z = np.tile([1., -1.], n)
    return rho_up, np.eye(2*n) - z[:, None]*rho_up.conj().swapaxes(-1, -2)*z


def m5_moments_qmc(rho_up):
    """Exact Gaussian transition moments of M5/n; no Hermiticity assumption.

    Cumulants follow log det[1-rho+exp(t A)rho], separately in the
    up/down blocks A=+/-tau_z. Fourth moment is not the squared Wick second.
    """
    ru, rd = _spin_density_blocks(rho_up)
    n = ru.shape[1] // 2
    z = np.tile([1., -1.], n)
    cumulants = np.zeros((4, len(ru)), dtype=complex)
    tr = lambda a: np.trace(a, axis1=-2, axis2=-1)
    for rho, sign in ((ru, 1), (rd, -1)):
        ar = sign*z[None, :, None]*rho
        ar2 = ar @ ar
        ar3 = ar2 @ ar
        cumulants[0] += tr(ar)
        cumulants[1] += tr(rho) - tr(ar2)
        cumulants[2] += tr(ar) - 3*tr(ar @ rho) + 2*tr(ar3)
        cumulants[3] += (tr(rho) - 4*tr(ar2) - 3*tr(rho @ rho)
                          + 12*tr(ar2 @ rho) - 6*tr(ar2 @ ar2))
    k1, k2, k3, k4 = cumulants
    return ((k1*k1+k2).real/n**2,
            (k1**4+6*k1*k1*k2+3*k2*k2+4*k1*k3+k4).real/n**4)


def fss_observables_qmc(rho_up, *, lmax, avg_spatial=True):
    """Equal-time multipoles of Gamma5, Gamma3 and J=sigma_x x I2.

    All spectra use <O† O>/n², matching multipole_qmc. In particular
    n²*s_curr[:,1] equals correlators.current_J at tau=0.
    """
    ru, rd = _spin_density_blocks(rho_up)
    n, chains = ru.shape[1]//2, len(ru)
    bands = spherical_harmonic_bands(n, lmax)
    gu, gd = np.eye(2*n)-ru, np.eye(2*n)-rd
    block = lambda a: a.reshape(chains, n, 2, n, 2).transpose(0, 1, 3, 2, 4)
    ru_b, rd_b, gu_b, gd_b = map(block, (ru, rd, gu, gd))
    z = np.array([1., -1.])
    gu_z = gu_b*z[None, None, None, :, None]*z[None, None, None, None, :]
    gd_z = gd_b*z[None, None, None, :, None]*z[None, None, None, None, :]
    out = {name: np.zeros((chains, lmax+1)) for name in ('s_para', 's_perp', 's_curr')}
    contract = lambda a, b: np.einsum('cabvw,cbawv->c', a, b)
    for ell in range(lmax+1):
        accum = np.zeros((3, chains), dtype=complex)
        for m, vec in (bands[ell] if avg_spatial else bands[ell][:1]):
            for trans in ((False,) if m == 0 else (False, True)):
                yu = _apply_band_2x2(ru_b, m, vec, transpose=trans)
                yd = _apply_band_2x2(rd_b, m, vec, transpose=trans)
                gu_t = _apply_band_2x2(gu_z, m, vec, transpose=not trans)
                gd_t = _apply_band_2x2(gd_z, m, vec, transpose=not trans)
                diff_dag = _apply_band_2x2(ru_b-rd_b, m, vec, transpose=not trans)
                disc = np.einsum('ciivv,v->c', yu-yd, z)*np.einsum('ciivv,v->c', diff_dag, z)
                accum[0] += disc + contract(gu_t, yu) + contract(gd_t, yd)
                accum[1] += contract(gd_t, yu) + contract(gu_t, yd)
                gu_t = _apply_band_2x2(gu_b, m, vec, transpose=not trans)
                gd_t = _apply_band_2x2(gd_b, m, vec, transpose=not trans)
                accum[2] += contract(gd_t, yu) + contract(gu_t, yd)
        denom = n*n*((2*ell+1) if avg_spatial else 1)
        for key, value in zip(out, accum):
            out[key][:, ell] = value.real/denom
    out['m2'], out['m5_pow4'] = m5_moments_qmc(ru)
    return out


def fss_samples(rho_up, *, lmax, avg_spatial=True):
    """Packed samples: para, perp, curr (L=0..lmax), then M5 fourth moment."""
    obs = fss_observables_qmc(rho_up, lmax=lmax, avg_spatial=avg_spatial)
    return np.column_stack((obs['s_para'], obs['s_perp'], obs['s_curr'], obs['m5_pow4']))


def fss_realspace(s_perp, s_curr, angles=None):
    """Addition-theorem sums in the repository's Y_LM/Y_00 normalization.

    C_phi includes L=0; C_J omits the uniform conserved charge. Finite
    lmax < N-1 is a spectral truncation, not a contact-term subtraction;
    lmax = N-1 retains the complete finite-N fuzzy-sphere spectrum.
    """
    from numpy.polynomial.legendre import legval, legder
    if angles is None:
        angles = np.array([np.pi/2, 2*np.pi/3, 7*np.pi/9, np.pi])
    angles = np.asarray(angles, dtype=float)
    p, j = np.asarray(s_perp), np.asarray(s_curr)
    if p.ndim != 1 or p.shape != j.shape:
        raise ValueError("expected matching one-dimensional multipole spectra")
    factors = 2*np.arange(len(p))+1
    cp = factors*p
    cj = factors*j
    cj = cj.copy()
    cj[0] = 0.
    phi, current = legval(np.cos(angles), cp), legval(np.cos(angles), cj)
    antipodal = legval(-1., cp)
    lambdas = {}
    for label, angle in (('pi_over_2', np.pi/2), ('2pi_over_3', 2*np.pi/3)):
        den = float(legval(np.cos(angle), cp))
        lambdas[label] = float(antipodal/den) if den != 0 and np.isfinite(den) else None
    theta = 7*np.pi/9
    val = float(legval(np.cos(theta), cj))
    derivative = -np.sin(theta)*legval(np.cos(theta), legder(cj))
    # With the uniform conserved charge removed, the singlet long-distance
    # charge-density correlator is negative. This is d ln(-C_J), not ln(C_J).
    delta = float(-np.tan(theta/2)*derivative/val) if val < 0 and np.isfinite(val) else None
    return {'angles': angles.tolist(), 'C_phi': phi.tolist(), 'C_J': current.tolist(),
            'lambda': lambdas, 'Delta_J_tilde': delta,
            'Delta_J_tilde_status': 'ok' if delta is not None else 'non_negative_C_J'}


def _fock_one_body_image(states, psi, matrix):
    """Apply c† matrix c into an unrestricted output basis (sector changes allowed)."""
    result = {}
    entries = [(int(p), int(q), matrix[p, q]) for p, q in np.argwhere(matrix != 0)]
    for bits, amplitude in zip(states, psi):
        if amplitude == 0:
            continue
        bits = int(bits)
        for p, q, value in entries:
            if not (bits >> q) & 1:
                continue
            rem = bits ^ (1 << q)
            if (rem >> p) & 1:
                continue
            target = rem | (1 << p)
            parity = bin(bits & ((1 << q)-1)).count("1") + bin(rem & ((1 << p)-1)).count("1")
            result[target] = result.get(target, 0j) + (-1 if parity % 2 else 1)*value*amplitude
    return result


def fss_observables_ed(states, state, n, lmax, *, avg_spatial=True):
    """Exact Fock reference, including output sectors outside the supplied basis."""
    psi = np.asarray(state, dtype=complex)
    if psi.shape != (len(states),):
        raise ValueError("ED ket and basis lengths differ")
    norm = float(np.vdot(psi, psi).real)
    if not np.isfinite(norm) or norm <= 0:
        raise ValueError("ED ket must have finite positive norm")
    bands = spherical_harmonic_bands(n, lmax)
    sx, tz = np.array([[0., 1.], [1., 0.]]), np.diag([1., -1.])
    flavors = (np.kron(tz, tz), np.kron(sx, tz), np.kron(sx, np.eye(2)))
    out = {}
    for name, flavor in zip(('s_para', 's_perp', 's_curr'), flavors):
        spectrum = []
        for ell in range(lmax+1):
            value = 0.
            for m, vec in (bands[ell] if avg_spatial else bands[ell][:1]):
                y = np.diag(vec, -m)
                for orb in ((y,) if m == 0 else (y, y.T)):
                    img = _fock_one_body_image(states, psi, np.kron(orb, flavor))
                    value += sum(abs(a)**2 for a in img.values())
            spectrum.append(float(value/(norm*n*n*((2*ell+1) if avg_spatial else 1))))
        out[name] = spectrum
    charges = np.array([sum((1 if f in (0, 3) else -1)*((int(b) >> (4*m+f)) & 1)
                                  for m in range(n) for f in range(4)) for b in states], dtype=float)/n
    out['m2'] = float(np.abs(psi)**2 @ charges**2/norm)
    out['m5_pow4'] = float(np.abs(psi)**2 @ charges**4/norm)
    out['u4_single'] = 1-out['m5_pow4']/(3*out['m2']**2) if out['m2'] > 0 else None
    out.update(fss_realspace(out['s_perp'], out['s_curr']))
    return out


def angular_ed(states, state, n):
    """Return (S0, S1) along Gamma_5 from the diagonal operators in the ED Fock basis."""
    psi = np.asarray(state)
    if psi.shape != (len(states),):
        raise ValueError("ED ket and basis lengths differ")
    probabilities = np.abs(psi) ** 2
    norm = probabilities.sum()
    if not np.isfinite(norm) or norm == 0:
        raise ValueError("ED ket must have finite, positive norm")
    weights = orbital_weights(n)
    charge = np.empty((len(states), n))
    for i, bits in enumerate(states):
        for m in range(n):
            occ = int(bits) >> (4 * m)
            charge[i, m] = (occ & 1) - ((occ >> 1) & 1) - ((occ >> 2) & 1) + ((occ >> 3) & 1)
    return probabilities @ ((charge @ weights.T / n) ** 2) / norm


def multipole_ed(states, state, n):
    """Return exact continuum ED dict of para, perp, iso multipoles (L=0,1,2) and ratios."""
    from scipy.sparse import coo_matrix

    psi = np.asarray(state)
    if psi.shape != (len(states),):
        raise ValueError("ED ket and basis lengths differ")
    norm = float(np.vdot(psi, psi).real)
    if not np.isfinite(norm) or norm <= 0:
        raise ValueError("ED ket must have finite, positive norm")
    psi = psi / np.sqrt(norm)
    probs = np.abs(psi) ** 2
    wl = orbital_weights_lmax(n, lmax=2)

    charge = np.empty((len(states), n), dtype=float)
    for i, bits in enumerate(states):
        for m in range(n):
            occ = int(bits) >> (4 * m)
            charge[i, m] = (occ & 1) - ((occ >> 1) & 1) - ((occ >> 2) & 1) + ((occ >> 3) & 1)
    s_para = probs @ ((charge @ wl.T / n) ** 2)

    # Full Hermitian Gamma_1 = I x tau_x operator combining raising and lowering terms
    # (exact for arbitrary states, including superpositions across valley-charge sectors).
    s_perp = np.zeros(3, dtype=float)
    all_flips = ((1, 0), (3, 2), (0, 1), (2, 3))
    for ell in range(3):
        w = wl[ell]
        rows, cols, vals = [], [], []
        rmap = {}
        for col, bits in enumerate(states):
            b_int = int(bits)
            for m in range(n):
                wm = w[m]
                if abs(wm) < 1e-15:
                    continue
                for f_fr, f_to in all_flips:
                    i_fr, i_to = 4 * m + f_fr, 4 * m + f_to
                    if ((b_int >> i_fr) & 1) and not ((b_int >> i_to) & 1):
                        b1 = b_int ^ (1 << i_fr)
                        par = bin(b_int & ((1 << i_fr) - 1)).count("1") + bin(
                            b1 & ((1 << i_to) - 1)
                        ).count("1")
                        b2 = b1 ^ (1 << i_to)
                        row = rmap.setdefault(b2, len(rmap))
                        rows.append(row)
                        cols.append(col)
                        vals.append(wm * (-1.0 if par % 2 else 1.0))
        if rmap:
            op = coo_matrix((vals, (rows, cols)), shape=(len(rmap), len(states))).tocsr()
            img = op @ psi
            s_perp[ell] = float(np.vdot(img, img).real) / (n ** 2)

    s_iso = (s_para + 4.0 * s_perp) / 5.0
    out = {}
    for ell in range(3):
        out[f"s{ell}_para"] = float(s_para[ell])
        out[f"s{ell}_perp"] = float(s_perp[ell])
        out[f"s{ell}_iso"] = float(s_iso[ell])
    out["r_para"] = float(1.0 - s_para[1] / s_para[0]) if s_para[0] > 0 else None
    out["r_perp"] = float(1.0 - s_perp[1] / s_perp[0]) if s_perp[0] > 0 else None
    out["r_iso"] = float(1.0 - s_iso[1] / s_iso[0]) if s_iso[0] > 0 else None
    out["r20_iso"] = float(1.0 - s_iso[2] / s_iso[0]) if s_iso[0] > 0 else None
    out["so5_anisotropy"] = float(s_para[0] - s_perp[0])
    out["so5_rel_anisotropy"] = float((s_para[0] - s_perp[0]) / s_iso[0]) if s_iso[0] > 0 else None
    return out


def _weighted_chain_mean_se(chain_wy, chain_weights):
    """Pooled importance-weighted mean and delete-one-chain jackknife SE."""
    return _mean_se(_ChainSums.from_xf(*np.frexp(chain_wy)),
                    _ChainSums.from_xf(*np.frexp(chain_weights)))


def _jackknife_ratio(
    num_wy, den_wy, one_minus=True, chain_weights=None, *,
    require_positive_denom=True, min_denom_sigma=2.0,
):
    """Paired ratio for ordinary finite weighted chain sums."""
    w = np.ones(len(den_wy)) if chain_weights is None else np.asarray(chain_weights, dtype=float)
    if w.shape != (len(den_wy),) or not np.isfinite(w).all() or np.any(w < 0.0):
        raise ValueError("chain_weights must be finite nonnegative of length chains")
    return _xf_jackknife_ratio(
        *np.frexp(num_wy), *np.frexp(den_wy), *np.frexp(w), one_minus=one_minus,
        require_positive_denom=require_positive_denom, min_denom_sigma=min_denom_sigma,
    )


class _ChainSums:
    """Round each chain, pooled sum and leave-one-out sum after integer reduction."""

    def __init__(self, terms, exponent, divisor=1):
        self.terms = terms
        self.exponent = exponent
        self.divisor = divisor
        def rounded(integer):
            value = xf_from_dyadic(integer, exponent)
            return value if divisor == 1 else xf_div(value, xf_from_float(divisor))

        total = sum(terms)
        self.total = rounded(total)
        self.chains = [rounded(term) for term in terms]
        self.loo = [rounded(total - term) for term in terms]

    @classmethod
    def from_xf(cls, mantissa, exponent):
        return cls(*xf_dyadic_parts(mantissa, exponent))


def _quotient(num, den):
    return xf_to_float(xf_div(num, den))


def _mean_se(wy, w):
    if w.total[0] <= 0.0:
        raise ValueError("chain_weights must have positive finite sum")
    if any(v[0] <= 0.0 for v in w.loo):
        raise ValueError("degenerate leave-one-chain importance weights")
    _, se = jackknife_mean_se([_quotient(a, b) for a, b in zip(wy.loo, w.loo)])
    return _quotient(wy.total, w.total), float(se)


def _xf_jackknife_ratio(
    num_m, num_e, den_m, den_e, w_m, w_e, one_minus=True, *,
    require_positive_denom=True, min_denom_sigma=2.0,
):
    return _ratio_from_sums(
        _ChainSums.from_xf(num_m, num_e), _ChainSums.from_xf(den_m, den_e),
        _ChainSums.from_xf(w_m, w_e), one_minus=one_minus,
        require_positive_denom=require_positive_denom, min_denom_sigma=min_denom_sigma,
    )


def _ratio_from_sums(num, den, w, *, one_minus=True, require_positive_denom=True,
                     min_denom_sigma=2.0):
    if w.total[0] <= 0.0:
        return None, None, "zero_mean_denom"
    den_active = [abs(_quotient(d, wc)) for d, wc in zip(den.chains, w.chains) if wc[0] > 0]
    den_mean = _quotient(den.total, w.total)
    tol = 8.0 * np.finfo(float).eps * max(den_active, default=0.0)
    if not np.isfinite(den_mean) or abs(den_mean) <= tol:
        return None, None, "zero_mean_denom"
    if require_positive_denom and den_mean <= 0.0:
        return None, None, "non_positive_denom"

    if any(v[0] <= 0.0 for v in w.loo):
        return None, None, "zero_leave_one_denom"
    leave_den = np.array([_quotient(d, wc) for d, wc in zip(den.loo, w.loo)])
    if not np.all(np.isfinite(leave_den)) or np.any(np.abs(leave_den) <= tol):
        return None, None, "zero_leave_one_denom"
    if require_positive_denom and np.any(leave_den <= 0.0):
        return None, None, "non_positive_leave_one_denom"
    _, den_se = jackknife_mean_se(leave_den)
    if require_positive_denom and min_denom_sigma > 0.0 and den_se > 0.0 and den_mean <= min_denom_sigma * float(den_se):
        return None, None, "unresolved_denom"

    ratio = _quotient(num.total, den.total)
    val = 1.0 - ratio if one_minus else ratio
    if not np.isfinite(ratio) or not np.isfinite(val):
        return None, None, "nonfinite_ratio"
    # Center ratios before subtracting from one to retain sub-ulp variation.
    jratios = [_quotient(n, d) for n, d in zip(num.loo, den.loo)]
    if not np.isfinite(jratios).all():
        return None, None, "nonfinite_ratio"
    _, se = jackknife_mean_se(jratios)
    if not np.isfinite(se):
        return None, None, "nonfinite_ratio"
    return val, float(se), "ok"


def _chain_w_wy(samples, *, already_chain_means, weights, chain_weights, chain_weights_xf,
                chain_weights_lo, wy_xf, wy_lo, n_cols, label):
    """Return chain weights and signed first moments on a common binary lattice."""
    arr = None if samples is None else np.asarray(samples, dtype=float)
    if already_chain_means:
        shape = np.shape(wy_xf[0]) if arr is None and wy_xf is not None else np.shape(arr)
        if len(shape) != 2 or shape[0] < 2 or shape[1] != n_cols:
            raise ValueError(f"expected (chains>=2, {n_cols}) {label} chain means")
        chains = shape[0]
    else:
        if arr is None or arr.ndim != 3 or arr.shape[0] == 0 or arr.shape[1] < 2 or arr.shape[2] != n_cols:
            raise ValueError(f"expected (sweeps>=1, chains>=2, {n_cols}) {label} samples")
        if not np.isfinite(arr).all():
            raise ValueError(f"{label} samples must be finite")
        chains = arr.shape[1]

    if chain_weights_xf is not None:
        w_m, w_e = xf_chain_weights(chain_weights_xf, chains)
    elif chain_weights is not None:
        wc = np.asarray(chain_weights, dtype=float)
        if wc.shape != (chains,) or not np.isfinite(wc).all() or np.any(wc < 0.0):
            raise ValueError("chain_weights must be finite nonnegative of length chains")
        w_m, w_e = np.frexp(wc)
    else:
        w_m, w_e = np.frexp(np.ones(chains))

    if chain_weights_lo is not None:
        chain_weights_lo = xf_signed_pairs(chain_weights_lo, (chains,), "chain_weights_lo")
    wi, we = _chain_terms(w_m, w_e, chain_weights_lo)
    if np.any(wi < 0):
        raise ValueError("chain_weights must be nonnegative")

    if wy_xf is not None:
        if not already_chain_means:
            raise ValueError("wy_xf requires already_chain_means=True")
        shape = (chains, n_cols)
        high = xf_signed_pairs(wy_xf, shape, "wy_xf")
        low = None if wy_lo is None else xf_signed_pairs(wy_lo, shape, "wy_lo")
        yi, ye = _chain_terms(*high, low)
        return _ChainSums(wi, we), yi, ye
    if wy_lo is not None:
        raise ValueError("wy_lo requires wy_xf")

    if already_chain_means:
        active = wi > 0
        if not np.isfinite(arr[active]).all():
            raise ValueError(f"{label} values must be finite on positive-weight chains")
        yi, ye = xf_dyadic_parts(*np.frexp(np.where(active[:, None], arr, 0.0)))
        return _ChainSums(wi, we), wi[:, None] * yi, we + ye

    yi, ye = xf_dyadic_parts(*np.frexp(arr))
    if weights is not None:
        w = np.asarray(weights, dtype=float)
        if w.shape != arr.shape[:2] or not np.isfinite(w).all() or np.any(w < 0.0):
            raise ValueError(f"{label} weights must be finite nonnegative of shape (sweeps, chains)")
        wi, we = xf_dyadic_parts(*np.frexp(w))
        return _ChainSums(wi.sum(axis=0), we), (wi[:, :, None] * yi).sum(axis=0), we + ye

    # Carry the common sweep count in the denominator so rounding a chain
    # mean never erases a term that survives cancellation between chains.
    return _ChainSums(wi * len(arr), we), wi[:, None] * yi.sum(axis=0), we + ye


def _chain_means(columns, w, supplied):
    rows = []
    if supplied is not None:
        supplied = np.asarray(supplied, dtype=float)
    for c, weight in enumerate(w.chains):
        if weight[0] <= 0.0:
            rows.append([None] * len(columns))
        elif supplied is not None:
            rows.append(supplied[c].tolist())
        else:
            values = [_quotient(column.chains[c], weight) for column in columns]
            rows.append([v if np.isfinite(v) else None for v in values])
    return rows


def summarize_angular(
    samples, *, already_chain_means=False, weights=None, chain_weights=None,
    chain_weights_xf=None, chain_weights_lo=None, wy_xf=None, wy_lo=None,
):
    """Summarize samples, chain means, or precomputed weighted sums.

    In chain-mean mode, wy_xf and wy_lo may supply high and low weighted sums
    as (mantissa, exponent) arrays of shape (chains, 2). With these sums,
    samples may be None. chain_weights_lo is the matching weight remainder.
    """
    w, terms, exp = _chain_w_wy(
        samples, already_chain_means=already_chain_means, weights=weights,
        chain_weights=chain_weights, chain_weights_xf=chain_weights_xf,
        chain_weights_lo=chain_weights_lo, wy_xf=wy_xf, wy_lo=wy_lo, n_cols=2, label="angular",
    )
    columns = [_ChainSums(col, exp) for col in terms.T]
    result = {}
    supplied = samples if already_chain_means and wy_xf is None else None
    chain_means = _chain_means(columns, w, supplied)
    for i, (name, wy) in enumerate(zip(("s0", "s1"), columns)):
        result[name], result[name + "_se"] = _mean_se(wy, w)
        result[name + "_chain_means"] = [row[i] for row in chain_means]
    ratio, ratio_se, status_raw = _ratio_from_sums(columns[1], columns[0], w)
    status = {
        "zero_mean_denom": "zero_mean_s0",
        "non_positive_denom": "non_positive_s0",
        "zero_leave_one_denom": "zero_leave_one_chain_s0",
        "non_positive_leave_one_denom": "non_positive_leave_one_chain_s0",
        "unresolved_denom": "unresolved_s0",
        "nonfinite_ratio": "nonfinite_ratio",
        "ok": "ok",
    }[status_raw]
    result.update(
        correlation_ratio=ratio,
        correlation_ratio_se=ratio_se,
        correlation_ratio_status=status,
    )
    return result


def summarize_multipoles(
    samples_or_chain_means, *, already_chain_means=False, weights=None, chain_weights=None,
    chain_weights_xf=None, chain_weights_lo=None, wy_xf=None, wy_lo=None,
):
    """Summarize six multipoles, accepting the weighted-sum options of summarize_angular."""
    w, terms, exp = _chain_w_wy(
        samples_or_chain_means, already_chain_means=already_chain_means, weights=weights,
        chain_weights=chain_weights, chain_weights_xf=chain_weights_xf,
        chain_weights_lo=chain_weights_lo, wy_xf=wy_xf, wy_lo=wy_lo, n_cols=6, label="multipole",
    )
    para = [_ChainSums(col, exp) for col in terms[:, :3].T]
    perp = [_ChainSums(col, exp) for col in terms[:, 3:].T]
    iso = [_ChainSums(col, exp, divisor=5) for col in (terms[:, :3] + 4 * terms[:, 3:]).T]
    result = {}
    for prefix, columns in (("para", para), ("perp", perp), ("iso", iso)):
        for ell, wy in enumerate(columns):
            key = f"s{ell}_{prefix}"
            result[key], result[key + "_se"] = _mean_se(wy, w)
        key = f"r_{prefix}"
        result[key], result[key + "_se"], result[key + "_status"] = _ratio_from_sums(columns[1], columns[0], w)

    result["r20_iso"], result["r20_iso_se"], result["r20_iso_status"] = _ratio_from_sums(iso[2], iso[0], w)
    aniso = _ChainSums(terms[:, 0] - terms[:, 3], exp)
    result["so5_anisotropy"], result["so5_anisotropy_se"] = _mean_se(aniso, w)
    key = "so5_rel_anisotropy"
    result[key], result[key + "_se"], result[key + "_status"] = _ratio_from_sums(aniso, iso[0], w, one_minus=False)
    supplied = samples_or_chain_means if already_chain_means and wy_xf is None else None
    result["multipole_chain_means"] = _chain_means(para + perp, w, supplied)
    return result


def summarize_fss(
    samples_or_chain_means, *, lmax, already_chain_means=False, weights=None,
    chain_weights=None, chain_weights_xf=None, chain_weights_lo=None,
    wy_xf=None, wy_lo=None, exact_dyadic=None,
):
    """Pooled FSS observables with paired delete-one-chain uncertainties.

    Uses the same exact binary-lattice weighted reduction as summarize_multipoles.
    Nonlinear quantities are formed after averaging; fourth moments are never
    reconstructed from averaged second moments. Chain numerator/weight high and
    low binary pairs and lossless integer dyadic terms are retained for
    whole-chain resampling. The two-term pairs alone can lose a third widely
    separated scale; the dyadic export is authoritative for exact cancellation.
    """
    if not isinstance(lmax, (int, np.integer)) or isinstance(lmax, bool) or lmax < 0:
        raise ValueError('lmax must be a nonnegative integer')
    width = lmax+1
    if exact_dyadic is not None:
        weight_terms = np.asarray([int(x) for x in exact_dyadic['weight_terms']], dtype=object)
        terms = np.asarray([[int(x) for x in row] for row in exact_dyadic['wy_terms']], dtype=object)
        if (weight_terms.ndim != 1 or len(weight_terms) < 2 or np.any(weight_terms < 0)
                or terms.shape != (len(weight_terms), 3*width+1)):
            raise ValueError('invalid FSS exact dyadic shapes or negative chain weights')
        exponent = int(exact_dyadic['wy_exponent'])
        w = _ChainSums(weight_terms, int(exact_dyadic['weight_exponent']))
    else:
        w, terms, exponent = _chain_w_wy(
            samples_or_chain_means, already_chain_means=already_chain_means, weights=weights,
            chain_weights=chain_weights, chain_weights_xf=chain_weights_xf,
            chain_weights_lo=chain_weights_lo, wy_xf=wy_xf, wy_lo=wy_lo,
            n_cols=3*width+1, label='FSS')
    columns = [_ChainSums(col, exponent) for col in terms.T]
    means_errors = [_mean_se(col, w) for col in columns]
    means = np.array([v[0] for v in means_errors])
    errors = np.array([v[1] for v in means_errors])
    replicas = np.array([[_quotient(col.loo[c], w.loo[c]) for col in columns]
                         for c in range(len(w.chains))])
    def derived(row):
        out = fss_realspace(row[width:2*width], row[2*width:3*width])
        out['u4_single'] = float(1-row[-1]/(3*row[0]**2)) if row[0] > 0 else None
        return out
    result = derived(means)
    result.update(lmax=int(lmax), m2=float(means[0]), m2_se=float(errors[0]),
                  m5_pow4=float(means[-1]), m5_pow4_se=float(errors[-1]))
    for i, key in enumerate(('s_para', 's_perp', 's_curr')):
        result[key] = means[i*width:(i+1)*width].tolist()
        result[key+'_se'] = errors[i*width:(i+1)*width].tolist()
    reps = [derived(row) for row in replicas]
    def error(values):
        if any(x is None for x in values) or not np.isfinite(values).all():
            return None
        return float(jackknife_mean_se(values)[1])
    for key in ('u4_single', 'Delta_J_tilde'):
        result[key+'_se'] = error([rep[key] for rep in reps]) if result[key] is not None else None
        result[key+'_status'] = ('ok' if result[key] is not None and result[key+'_se'] is not None
                                 else 'invalid_full_or_leave_one_chain')
    for key in ('C_phi', 'C_J'):
        result[key+'_se'] = [error([rep[key][i] for rep in reps]) for i in range(len(result[key]))]
    result['lambda_se'] = {key: error([rep['lambda'][key] for rep in reps])
                           if result['lambda'][key] is not None else None for key in result['lambda']}
    supplied = samples_or_chain_means if already_chain_means and wy_xf is None and exact_dyadic is None else None
    chain_values = np.array(_chain_means(columns, w, supplied), dtype=object)
    # Split exact integers into a rounded high term and its signed residual.
    def encode(integer_array, exp):
        arr = np.asarray(integer_array, dtype=object)
        high_m, high_e = np.zeros(arr.shape), np.zeros(arr.shape, dtype=np.int64)
        low_m, low_e = np.zeros(arr.shape), np.zeros(arr.shape, dtype=np.int64)
        for idx in np.ndindex(arr.shape):
            hm, he = xf_from_dyadic(int(arr[idx]), exp)
            hi, hie = xf_dyadic_parts(np.asarray(hm), np.asarray(he))
            base = min(exp, hie)
            residue = (int(arr[idx]) << (exp-base)) - (int(hi) << (hie-base))
            lm, le = xf_from_dyadic(residue, base)
            high_m[idx], high_e[idx], low_m[idx], low_e[idx] = hm, he, lm, le
        return [high_m.tolist(), high_e.tolist()], [low_m.tolist(), low_e.tolist()]
    wx, wl = encode(w.terms, w.exponent)
    yx, yl = encode(terms, exponent)
    chain = {key: chain_values[:, i*width:(i+1)*width].tolist()
             for i, key in enumerate(('s_para', 's_perp', 's_curr'))}
    chain.update(m2=chain_values[:, 0].tolist(), m5_pow4=chain_values[:, -1].tolist(),
                 weights=[float(xf_to_float(v)) for v in w.chains],
                 weight_xf=wx, weight_lo=wl, wy_xf=yx, wy_lo=yl,
                 weight_dyadic={'integers': np.asarray(w.terms, dtype=str).tolist(), 'exponent': int(w.exponent)},
                 wy_dyadic={'integers': np.asarray(terms, dtype=str).tolist(), 'exponent': int(exponent)},
                 exact_dyadic={'weight_terms': np.asarray(w.terms, dtype=str).tolist(),
                               'weight_exponent': int(w.exponent),
                               'wy_terms': np.asarray(terms, dtype=str).tolist(),
                               'wy_exponent': int(exponent)})
    result['fss_chain_means'] = chain
    return result
