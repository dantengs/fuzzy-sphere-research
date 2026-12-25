"""Midpoint Wick contractions, complex phase reweighting, and real-space correlators.

Implements Supplemental Material Secs. E-F [Eqs. (S29)-(S37)] and Eq. (10) /
real-space C_R(theta) reconstruction of arXiv:2611.37075.
"""

import numpy as np
from scipy.special import eval_legendre


def measure_midpoint(model, rho_x, g, *, consistency_tol=1e-10, check_density_energy=True):
    """Evaluate (S_ell)_X, E_X, and (Z_k)_X on a single midpoint density matrix rho_X.

    Convention [Eq. (S29)]: (rho_X)_{IJ} = <f_J^dag f_I>_X, matching dqcp_v2.correlators.
    Evaluates all S_ell (ell = 0..2*n_cut-1) simultaneously in O(N_0^3) via exact S^2
    quadrature, and optionally verifies E_X^mass == E_X^dens configuration-by-configuration.
    """
    rho = np.asarray(rho_x, dtype=np.complex128)
    d = model.dim
    if rho.shape != (d, d) or not np.isfinite(rho).all():
        raise ValueError(f"expected finite ({d}, {d}) midpoint density matrix")

    m_grid = model.n_quad
    wy = model.weighted_harmonics
    g_comp = np.eye(d, dtype=np.complex128) - rho

    # Memory-bounded O(N_0^3) exact spherical quadrature for all Q_{ell,mu}^2 [Eq. (S32)-(S33)]
    # Pre-multiply D x 2M right factors once (< 11 MB even at N_0 = 210), then stream p in chunks of 128!
    rho_u_dag = rho @ model.u_flat_dag        # (D, 2M)
    g_u_dag = g_comp @ model.u_flat_dag       # (D, 2M)
    m_one = np.empty(m_grid, dtype=np.complex128)
    q_conn = np.zeros(model.n_channels, dtype=np.complex128)
    wy_T = wy.T                               # (M, N_q)
    chunk_p = 128
    for p0 in range(0, m_grid, chunk_p):
        p1 = min(m_grid, p0 + chunk_p)
        vp = model.v_grid[p0:p1].reshape(2 * (p1 - p0), d)
        b_c = (vp @ rho_u_dag).reshape(p1 - p0, 2, m_grid, 2)
        a_c = (vp @ g_u_dag).reshape(p1 - p0, 2, m_grid, 2)
        # Diagonal p == q entries for 1-point m(Omega_p):
        for local_i, global_p in enumerate(range(p0, p1)):
            m_one[global_p] = b_c[local_i, 0, global_p, 0] + b_c[local_i, 1, global_p, 1]
        # Off-diagonal B_{q,b; p,a} needed for A_{p,a; q,b} * B_{q,b; p,a}:
        # Notice B_{q,b; p,a} = [V_q rho U_p^H]_{b, a}!
        up_dag_c = model.u_grid[p0:p1].reshape(2 * (p1 - p0), d).conj().T
        b_rev_c = (model.v_flat @ (rho @ up_dag_c)).reshape(m_grid, 2, p1 - p0, 2)
        conn_c = np.einsum("paqb,qbpa->pq", a_c, b_rev_c)  # (p1-p0, M)
        q_conn += np.sum(wy[:, p0:p1] * (conn_c @ wy_T).T, axis=1)

    q_one = wy @ m_one
    q_sq = q_one * q_one + q_conn

    s_ell = np.array(
        [np.mean(q_sq[ell * ell : (ell + 1) * (ell + 1)]) for ell in range(2 * model.n_cut)],
        dtype=np.complex128,
    )

    # Kinetic energy + mass interaction energy [Eqs. (3)-(4)]
    diag_rho = np.diag(rho)
    e_kin = complex(np.dot(model.kinetic_diag, diag_rho))
    u0 = float(g) / (model.radius ** 2)
    mult = 2 * np.arange(2 * model.n_cut, dtype=np.float64) + 1.0
    e_mass = e_kin - 0.5 * u0 * complex(np.dot(mult, s_ell))

    # Optional configuration-by-configuration Fierz cross-check against density energy [Eq. (S18)]
    e_dens_diff = 0.0
    if check_density_energy:
        # rho(Omega_p) = sum_xi [U_p rho U_p^dag]_{xi, xi}
        ub = ((model.u_flat @ rho) @ model.u_flat_dag).reshape(m_grid, 2, m_grid, 2)
        ua = ((model.u_flat @ g_comp) @ model.u_flat_dag).reshape(m_grid, 2, m_grid, 2)
        rho_one = np.einsum("papa->p", ub)
        rho_conn_pq = np.einsum("paqb,qbpa->pq", ua, ub)
        p_one = wy[1:] @ rho_one
        p_conn = np.sum(wy[1:] * (rho_conn_pq @ wy[1:].T).T, axis=1)
        p_sq_sum = complex(np.sum(p_one * p_one + p_conn))
        c0 = float(g) * model.n0 / (4.0 * np.pi)
        e_dens = e_kin + 0.5 * u0 * p_sq_sum - c0
        e_dens_diff = float(abs(e_mass - e_dens))
        scale = max(1.0, abs(e_mass))
        if e_dens_diff > consistency_tol * scale:
            raise FloatingPointError(
                f"Fierz E_mass vs E_dens mismatch: |diff|={e_dens_diff:.3e} (scale={scale:.3e})"
            )

    # Shell occupation contrast Z_k [Eq. (S34)]
    n0 = model.n0
    diag_pos = diag_rho[:n0]
    diag_neg = diag_rho[n0:]
    z_k = np.array(
        [
            np.sum(diag_neg[idx] - diag_pos[idx]) / (2.0 * (k_idx + 1))
            for k_idx, idx in enumerate(model.shell_k_indices)
        ],
        dtype=np.complex128,
    )

    return {
        "energy": e_mass,
        "S_ell": s_ell,
        "Z_k": z_k,
        "fierz_energy_diff": e_dens_diff,
    }


def measure_midpoint_via_dqcp_v2(model, rho_x, g):
    """Cross-validate midpoint observables using dqcp_v2.correlators.bilinear_{one,two}_point."""
    from dqcp_v2.correlators import bilinear_one_point, bilinear_two_point

    rho = np.asarray(rho_x, dtype=np.complex128)
    g_comp = np.eye(model.dim, dtype=np.complex128) - rho
    _, a_full = model.full_vertices()

    e_kin = complex(bilinear_one_point(np.diag(model.kinetic_diag), rho))
    s_ell = np.zeros(2 * model.n_cut, dtype=np.complex128)
    q_idx = 0
    for ell in range(2 * model.n_cut):
        acc = 0.0j
        for _ in range(-ell, ell + 1):
            aq = a_full[q_idx]
            acc += complex(bilinear_two_point(aq, aq, rho, rho, g_comp, rho))
            q_idx += 1
        s_ell[ell] = acc / (2 * ell + 1)

    u0 = float(g) / (model.radius ** 2)
    mult = 2 * np.arange(2 * model.n_cut, dtype=np.float64) + 1.0
    energy = e_kin - 0.5 * u0 * complex(np.dot(mult, s_ell))

    z_k = []
    for k in range(1, model.n_cut + 1):
        z_diag = np.zeros(model.dim, dtype=np.float64)
        for idx, (s, k_orb, _, _, _, _) in enumerate(model.orbitals):
            if k_orb == k:
                z_diag[idx] = (-1.0 if s == +1 else 1.0) / (2.0 * k)
        z_k.append(complex(bilinear_one_point(np.diag(z_diag), rho)))

    return {"energy": energy, "S_ell": s_ell, "Z_k": np.asarray(z_k)}


def realspace_correlator(s_ell, radius, theta_rad):
    """Reconstruct C_R(theta) = (4*pi*R^4)^{-1} sum_ell (2*ell+1) S_ell P_ell(cos theta)."""
    s = np.asarray(s_ell, dtype=np.float64)
    th = np.asarray(theta_rad, dtype=np.float64)
    cos_th = np.cos(th)
    acc = np.zeros_like(cos_th, dtype=np.float64)
    for ell in range(len(s)):
        acc = acc + (2 * ell + 1) * s[ell] * eval_legendre(ell, cos_th)
    return acc / (4.0 * np.pi * (float(radius) ** 4))


def _ratio_from_sums(phase_sum, count_sum, e_num, s_num, z_num):
    """Compute physical real parts of phase-reweighted observables [Eqs. (S36)-(S37)]."""
    if count_sum <= 0 or abs(phase_sum) <= 1e-15:
        raise FloatingPointError("vanishing count or phase denominator in reweighting")
    mean_phase = phase_sum / count_sum
    energy = (e_num / phase_sum).real
    s_ell = (s_num / phase_sum).real
    z_k = (z_num / phase_sum).real
    if s_ell[0] <= 0:
        r_mass = np.nan
    else:
        r_mass = float(1.0 - s_ell[1] / s_ell[0])
    return {
        "mean_phase_real": float(mean_phase.real),
        "mean_phase_imag": float(mean_phase.imag),
        "energy": float(energy),
        "S_ell": s_ell,
        "S0": float(s_ell[0]),
        "S1": float(s_ell[1]),
        "r_mass": float(r_mass),
        "Z_k": z_k,
        "Z1": float(z_k[0]),
    }


def reweight_chains(chain_records, *, radius=None, theta_deg_grid=None):
    """Whole-chain delete-one jackknife over independent chain numerator/phase sums.

    Follows SM Sec. F: sum complex numerators and phase denominators separately over
    bins and independent chains before taking ratios, and repeat in every delete-one
    chain replicate to retain full ratio covariance (e.g. for r_mass = 1 - S_1 / S_0).
    """
    n_chains = len(chain_records)
    if n_chains < 3:
        raise ValueError("at least 3 independent chains required for whole-chain jackknife")

    counts = np.array([float(r["count"]) for r in chain_records], dtype=np.float64)
    phases = np.array([complex(r["phase_sum"]) for r in chain_records], dtype=np.complex128)
    e_nums = np.array([complex(r["energy_sum"]) for r in chain_records], dtype=np.complex128)
    s_nums = np.array([np.asarray(r["S_ell_sum"], dtype=np.complex128) for r in chain_records])
    z_nums = np.array([np.asarray(r["Z_k_sum"], dtype=np.complex128) for r in chain_records])

    tot_count = float(np.sum(counts))
    tot_phase = complex(np.sum(phases))
    tot_e = complex(np.sum(e_nums))
    tot_s = np.sum(s_nums, axis=0)
    tot_z = np.sum(z_nums, axis=0)

    central = _ratio_from_sums(tot_phase, tot_count, tot_e, tot_s, tot_z)

    loo = []
    for i in range(n_chains):
        loo.append(
            _ratio_from_sums(
                tot_phase - phases[i],
                tot_count - counts[i],
                tot_e - e_nums[i],
                tot_s - s_nums[i],
                tot_z - z_nums[i],
            )
        )

    def jk_se(arr):
        a = np.asarray(arr, dtype=np.float64)
        mean = np.mean(a, axis=0)
        return np.sqrt((n_chains - 1.0) / n_chains * np.sum((a - mean) ** 2, axis=0))

    scalar_keys = ("mean_phase_real", "mean_phase_imag", "energy", "S0", "S1", "r_mass", "Z1")
    errors = {k: float(jk_se([rep[k] for rep in loo])) for k in scalar_keys}
    errors["S_ell"] = jk_se([rep["S_ell"] for rep in loo])
    errors["Z_k"] = jk_se([rep["Z_k"] for rep in loo])

    out = {
        "n_chains": n_chains,
        "total_measurements": int(round(tot_count)),
        "central": central,
        "se": errors,
        "loo": loo,
    }

    if radius is not None and theta_deg_grid is not None:
        th_rad = np.deg2rad(np.asarray(theta_deg_grid, dtype=np.float64))
        c_central = realspace_correlator(central["S_ell"], radius, th_rad)
        c_loo = np.array([realspace_correlator(rep["S_ell"], radius, th_rad) for rep in loo])
        out["C_R"] = {
            "theta_deg": np.asarray(theta_deg_grid, dtype=np.float64),
            "value": c_central,
            "se": jk_se(c_loo),
            "loo": c_loo,
        }
    return out
