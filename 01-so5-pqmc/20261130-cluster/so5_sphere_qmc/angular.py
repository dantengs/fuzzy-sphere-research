"""Projected vector structure factors for uniform, dipole, and quadrupole modes.

Supports longitudinal Gamma_5 = sigma_z * tau_z and transverse SO(5) vector
components. For the transverse component, the spin-flip partner Gamma_3 = sigma_x * tau_z
is related to Gamma_1 = I * tau_x by an exact SO(4) symmetry of both H and |trial>,
while eliminating configuration-level disconnected fluctuations identically.
Spatial multipoles L=1, 2 can also be averaged over all (2L+1) magnetic components
M = -L..+L for an extra (2L+1)x variance reduction with identical ensemble mean.
"""

from functools import lru_cache

import numpy as np


def orbital_weights(n):
    """Return weights (L=0, L=1) for orbitals ordered from m=-s to +s."""
    return orbital_weights_lmax(n, lmax=1)


def orbital_weights_lmax(n, lmax=2):
    """Return LLL spherical-harmonic weights Y_{L,0}/Y_{0,0} for L=0..lmax."""
    if not isinstance(n, (int, np.integer)) or isinstance(n, bool) or n < 1:
        raise ValueError("n must be a positive orbital count")
    if lmax not in (1, 2):
        raise ValueError("lmax must be 1 or 2")
    s = (n - 1) / 2.0
    m = np.arange(n, dtype=float) - s
    rows = [np.ones(n, dtype=float), np.sqrt(3.0) * m / (s + 1.0)]
    if lmax >= 2:
        w2 = np.sqrt(5.0) * (3.0 * m ** 2 - s * (s + 1.0)) / ((s + 1.0) * (2.0 * s + 3.0))
        rows.append(w2)
    return np.stack(rows)


@lru_cache(maxsize=32)
def spherical_harmonic_bands(n, lmax=2):
    """Return LLL spherical harmonic matrices Y_{L, M}/Y_{0,0} as sparse diagonal bands.

    For each L in 0..lmax, returns a tuple of (offset_M, vec) pairs for M = 0..L,
    where Y_{L, M}[j + M, j] = vec[j] (j = 0..n-1-M) and Y_{L, -M} = (-1)^M Y_{L, M}^T.
    All 2L+1 components satisfy tr(Y_{L,M}^dag Y_{L,M}) == tr(Y_{L,0}^2).
    """
    wl = orbital_weights_lmax(int(n), lmax=lmax)
    # Raising operator L_+[j+1, j] = sqrt((j+1)(n-1-j))
    lp = np.diag(np.sqrt([(j + 1.0) * (n - 1.0 - j) for j in range(n - 1)]), -1)
    result = {}
    for ell in range(lmax + 1):
        cur = np.diag(wl[ell])
        bands = [(0, wl[ell].copy())]
        for m in range(min(ell, n - 1)):
            cur = (lp @ cur - cur @ lp) / np.sqrt(ell * (ell + 1.0) - m * (m + 1.0))
            vec = np.diagonal(cur, offset=-(m + 1)).copy()
            bands.append((m + 1, vec))
        result[ell] = tuple(bands)
    return result


def angular_qmc(rho_up):
    """Return the real midpoint Wick estimates (S0, S1) along Gamma_5 for each chain."""
    rho_up = np.asarray(rho_up)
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
    c, n = rho_blocks.shape[0], rho_blocks.shape[1]
    if offset_m == 0:
        return vec[None, :, None, None, None] * rho_blocks
    out = np.zeros_like(rho_blocks)
    if not transpose:
        # (Y @ A)[j+m, col] = vec[j] * A[j, col]
        out[:, offset_m:, :, :, :] = vec[None, :, None, None, None] * rho_blocks[:, :n - offset_m, :, :, :]
    else:
        # (Y^T @ A)[j, col] = vec[j] * A[j+m, col]
        out[:, :n - offset_m, :, :, :] = vec[None, :, None, None, None] * rho_blocks[:, offset_m:, :, :, :]
    return out


def multipole_qmc_valley(rho_up):
    """Reference M=0 multipole estimator using Gamma_5 (para) and Gamma_1 = I x tau_x (perp)."""
    rho_up = np.asarray(rho_up)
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
    transverse component, and optionally averages over all 2L+1 magnetic components
    M = -L..+L for L=1, 2 (exact SO(3) x SO(4) ensemble match with ~10-20x lower variance).
    """
    rho_up = np.asarray(rho_up)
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

    # Reshape into (chains, n, n, 2, 2) orbital blocks
    ru_b = rho_up.reshape(chains, n, 2, n, 2).transpose(0, 1, 3, 2, 4)
    rd_b = rho_down.reshape(chains, n, 2, n, 2).transpose(0, 1, 3, 2, 4)
    gu_b = g_up.reshape(chains, n, 2, n, 2).transpose(0, 1, 3, 2, 4)
    gd_b = g_dn.reshape(chains, n, 2, n, 2).transpose(0, 1, 3, 2, 4)

    # Apply tau_z on right/left of spin-flip blocks: tau_z = diag(1, -1)
    tz = np.array([1.0, -1.0])
    # For any matrix W = Y x tau_z:
    # tr(W^dag A W B) = tr( (Y^dag x I) (tz A tz) (Y x I) B )
    ru_tz = ru_b * tz[None, None, None, :, None] * tz[None, None, None, None, :]
    rd_tz = rd_b * tz[None, None, None, :, None] * tz[None, None, None, None, :]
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
            # Handle M = +offset_m (and M = -offset_m if offset_m > 0)
            orientations = (False,) if offset_m == 0 else (False, True)
            for trans in orientations:
                # 1) Transverse Gamma_3 = sigma_x x tau_z (ZERO disconnected term!)
                # <O^dag O>_x = tr((Y^dag x tz) G_dn (Y x tz) rho_up) + tr((Y^dag x tz) G_up (Y x tz) rho_dn)
                # Note (Y^dag A)[a, b] and (Y B)[b, a]:
                # Let A_l = Y^dag @ G_dn_tz, B_l = Y @ rho_up -> tr(A_l @ B_l) = sum_{a,b,v,w} A_l[a,b,v,w] B_l[b,a,w,v]
                y_dag_gd = _apply_band_2x2(gd_tz, offset_m, vec, transpose=not trans)
                y_ru = _apply_band_2x2(ru_b, offset_m, vec, transpose=trans)
                t_ud = np.einsum("cabvw,cbawv->c", y_dag_gd, y_ru)

                y_dag_gu = _apply_band_2x2(gu_tz, offset_m, vec, transpose=not trans)
                y_rd = _apply_band_2x2(rd_b, offset_m, vec, transpose=trans)
                t_du = np.einsum("cabvw,cbawv->c", y_dag_gu, y_rd)
                acc_perp += t_ud + t_du

                # 2) Longitudinal Gamma_5 = sigma_z x tau_z
                # <O^dag>_x = tr((Y^dag x tz)(rho_up - rho_dn)), <O>_x = tr((Y x tz)(rho_up - rho_dn))
                # Connected: tr((Y^dag x tz) G_up (Y x tz) rho_up) + tr((Y^dag x tz) G_dn (Y x tz) rho_dn)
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
                        # O uses Y[j+m, j], so tr(Y A) = sum_j vec[j] A[j, j+m]
                        # O^dag uses Y^T[j, j+m], so tr(Y^dag A) = sum_j vec[j] A[j+m, j]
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
    """Return exact ED dict of para, perp, iso multipoles (L=0,1,2) and ratios."""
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

    s_perp = np.zeros(3, dtype=float)
    for ell in range(3):
        w = wl[ell]
        for f_src_list in (((1, 0), (3, 2)), ((0, 1), (2, 3))):
            rows, cols, vals = [], [], []
            rmap = {}
            for col, bits in enumerate(states):
                b_int = int(bits)
                for m in range(n):
                    wm = w[m]
                    if abs(wm) < 1e-15:
                        continue
                    for f_fr, f_to in f_src_list:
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
                s_perp[ell] += float(np.vdot(img, img).real) / (n ** 2)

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


def _jackknife_ratio(num_chains, den_chains, one_minus=True):
    """Paired delete-one-chain jackknife for 1 - <num>/<den> or <num>/<den>."""
    chains = len(den_chains)
    den_mean = float(np.mean(den_chains))
    num_mean = float(np.mean(num_chains))
    tol = 8.0 * np.finfo(float).eps * max(float(np.max(np.abs(den_chains))), 1e-30)
    if abs(den_mean) <= tol:
        return None, None, "zero_mean_denom"
    val = float((1.0 - num_mean / den_mean) if one_minus else (num_mean / den_mean))
    leave_den = (np.sum(den_chains) - den_chains) / (chains - 1)
    leave_num = (np.sum(num_chains) - num_chains) / (chains - 1)
    if np.any(np.abs(leave_den) <= tol):
        return val, None, "zero_leave_one_denom"
    jvals = (1.0 - leave_num / leave_den) if one_minus else (leave_num / leave_den)
    se = float(np.sqrt((chains - 1) * np.mean((jvals - np.mean(jvals)) ** 2)))
    return val, se, "ok"


def summarize_angular(samples):
    """Compute independent-chain errors and a paired delete-one-chain ratio SE."""
    samples = np.asarray(samples, dtype=float)
    if samples.ndim != 3 or samples.shape[0] == 0 or samples.shape[1] < 2 or samples.shape[2] != 2:
        raise ValueError("expected (sweeps>=1, chains>=2, 2) angular samples")
    if not np.isfinite(samples).all():
        raise ValueError("angular samples must be finite")
    means = samples.mean(axis=0)
    chains = len(means)
    total = means.mean(axis=0)
    se = means.std(axis=0, ddof=1) / np.sqrt(chains)
    result = {}
    for i, name in enumerate(("s0", "s1")):
        result[name] = float(total[i])
        result[name + "_se"] = float(se[i])
        result[name + "_chain_means"] = means[:, i].tolist()
    ratio, ratio_se, status_raw = _jackknife_ratio(means[:, 1], means[:, 0], one_minus=True)
    status = {
        "zero_mean_denom": "zero_mean_s0",
        "zero_leave_one_denom": "zero_leave_one_chain_s0",
        "ok": "ok",
    }[status_raw]
    result.update(
        correlation_ratio=ratio,
        correlation_ratio_se=ratio_se,
        correlation_ratio_status=status,
    )
    return result


def summarize_multipoles(samples_or_chain_means, *, already_chain_means=False):
    """Summarize longitudinal, transverse, and SO(5)-isotropic multipoles with jackknife SE."""
    arr = np.asarray(samples_or_chain_means, dtype=float)
    if already_chain_means:
        if arr.ndim != 2 or arr.shape[0] < 2 or arr.shape[1] != 6:
            raise ValueError("expected (chains>=2, 6) multipole chain means")
        means = arr
    else:
        if arr.ndim != 3 or arr.shape[0] == 0 or arr.shape[1] < 2 or arr.shape[2] != 6:
            raise ValueError("expected (sweeps>=1, chains>=2, 6) multipole samples")
        means = arr.mean(axis=0)
    if not np.isfinite(means).all():
        raise ValueError("multipole values must be finite")

    chains = len(means)
    s_para = means[:, 0:3]
    s_perp = means[:, 3:6]
    s_iso = (s_para + 4.0 * s_perp) / 5.0

    result = {}
    for prefix, data in (("para", s_para), ("perp", s_perp), ("iso", s_iso)):
        for ell in range(3):
            key = f"s{ell}_{prefix}"
            col = data[:, ell]
            result[key] = float(np.mean(col))
            result[key + "_se"] = float(np.std(col, ddof=1) / np.sqrt(chains))
        r_val, r_se, r_st = _jackknife_ratio(data[:, 1], data[:, 0], one_minus=True)
        result[f"r_{prefix}"] = r_val
        result[f"r_{prefix}_se"] = r_se
        result[f"r_{prefix}_status"] = r_st

    r20, r20_se, r20_st = _jackknife_ratio(s_iso[:, 2], s_iso[:, 0], one_minus=True)
    result["r20_iso"] = r20
    result["r20_iso_se"] = r20_se
    result["r20_iso_status"] = r20_st

    aniso = s_para[:, 0] - s_perp[:, 0]
    result["so5_anisotropy"] = float(np.mean(aniso))
    result["so5_anisotropy_se"] = float(np.std(aniso, ddof=1) / np.sqrt(chains))
    rel_a, rel_a_se, rel_a_st = _jackknife_ratio(aniso, s_iso[:, 0], one_minus=False)
    result["so5_rel_anisotropy"] = rel_a
    result["so5_rel_anisotropy_se"] = rel_a_se
    result["so5_rel_anisotropy_status"] = rel_a_st
    result["multipole_chain_means"] = means.tolist()
    return result
