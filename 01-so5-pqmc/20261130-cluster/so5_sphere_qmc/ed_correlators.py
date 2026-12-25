"""Exact finite-Theta and ground-state imaginary-time correlators in ED for N=1..5.

Matches every spin-flip and pairing channel of correlators.py:
  - Q12=0, N_up=N, N_dn=N (dim <= 2420 at N=5):
      phi_para, dphi_para, rho_odd_L2,
      singlet_S ([H_pair, V2_pair[, V4_pair]]), stress_Tmn (H_pair_L2).
  - Spin-flip sectors (N_up = N +/- 1, N_dn = N -/+ 1, Q12=0, Lz=0, dim <= 1820 at N=5):
      phi_perp, dphi, ddphi (sigma_x x tau_z), current_J, dJ (sigma_x x I_tau).
  - Double spin-flip sectors (N_up = N + 2, N_dn = N - 2, Q12=0, Lz=0, dim <= 650 at N=5):
      tensor_T, dT (spin-raising T_{s+,L}, matching exact SO(4)-symmetric valley-raising T_{+,L}).
"""

from collections import defaultdict
from functools import lru_cache
from itertools import combinations

import numpy as np
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.linalg import eigsh, expm_multiply

from .angular import multipole_ed, orbital_weights_lmax
from .correlators import build_pair_wavefunctions
from .ed import _contact_terms, _remove_pair
from .model import _max_spin_coefficient


@lru_cache(maxsize=24)
def _sector_basis_spin(n, delta_n_up):
    """Fixed N_up = N + delta_n_up, N_dn = N - delta_n_up, total v0 = N, Lz = 0."""
    n_up = n + delta_n_up
    n_dn = n - delta_n_up
    if n_up < 0 or n_up > 2 * n or n_dn < 0 or n_dn > 2 * n:
        return ()

    up_map = defaultdict(list)
    for modes in combinations(range(2 * n), n_up):
        v0 = sum(slot % 2 == 0 for slot in modes)
        orb_sum = sum(slot // 2 for slot in modes)
        bits = sum(1 << (4 * (slot // 2) + (slot % 2)) for slot in modes)
        up_map[v0, orb_sum].append(bits)

    dn_map = defaultdict(list)
    for modes in combinations(range(2 * n), n_dn):
        v0 = sum(slot % 2 == 0 for slot in modes)
        orb_sum = sum(slot // 2 for slot in modes)
        bits = sum(1 << (4 * (slot // 2) + 2 + (slot % 2)) for slot in modes)
        dn_map[v0, orb_sum].append(bits)

    states = []
    target_orb = n * (n - 1)
    for (v0, orb_sum), up_states in up_map.items():
        partners = dn_map.get((n - v0, target_orb - orb_sum), ())
        states.extend(up | down for up in up_states for down in partners)
    return tuple(sorted(states))


@lru_cache(maxsize=24)
def _contact_terms_spin(n, delta_n_up):
    """Build (states, h_den, h_pair) in fixed (delta_n_up, Q12=0, Lz=0) sector."""
    if delta_n_up == 0:
        return _contact_terms(n)
    if not isinstance(n, int) or isinstance(n, bool) or not 1 <= n <= 5:
        raise ValueError("ED supports integer N=1..5")
    states = _sector_basis_spin(n, delta_n_up)
    dim = len(states)
    h_den = csr_matrix((dim, dim))
    h_pair = csr_matrix((dim, dim))
    if dim == 0:
        return states, h_den, h_pair

    for orbital_sum in range(2 * n - 1):
        orbitals = []
        for a in range(max(0, orbital_sum - n + 1), min(n - 1, orbital_sum) + 1):
            b = orbital_sum - a
            orbitals.append((a, b, _max_spin_coefficient(n, a, b)))

        residual_index = {}
        factors = {}
        for f1, f2 in combinations(range(4), 2):
            rows, cols, coeffs = [], [], []
            for a, b, coeff in orbitals:
                i, j = 4 * a + f1, 4 * b + f2
                occupied = (1 << i) | (1 << j)
                for col, state in enumerate(states):
                    if state & occupied != occupied:
                        continue
                    residual, sign = _remove_pair(state, i, j)
                    row = residual_index.setdefault(residual, len(residual_index))
                    rows.append(row)
                    cols.append(col)
                    coeffs.append(coeff * sign)
            factors[f1, f2] = (rows, cols, coeffs)

        symplectic_pair = csr_matrix((len(residual_index), dim))
        for flavors, (rows, cols, coeffs) in factors.items():
            factor = coo_matrix((coeffs, (rows, cols)), shape=symplectic_pair.shape).tocsr()
            h_den += 2 * (factor.T @ factor)
            if flavors in ((0, 3), (1, 2)):
                symplectic_pair += factor
        h_pair += symplectic_pair.T @ symplectic_pair
    return states, h_den, h_pair


def _build_pair_op(states, n, modes, mode_weights=None):
    dim = len(states)
    op = csr_matrix((dim, dim))
    for idx_r, (_, _, _, mat) in enumerate(modes):
        lam = 1.0 if mode_weights is None else float(mode_weights[idx_r])
        if abs(lam) < 1e-15:
            continue
        nz = np.argwhere(np.abs(mat) > 1e-14)
        res_idx = {}
        fac_list = []
        for f1, f2 in ((0, 3), (1, 2)):
            rows, cols, coeffs = [], [], []
            for a, b in nz:
                a, b = int(a), int(b)
                coeff = float(mat[a, b])
                i, j = 4 * a + f1, 4 * b + f2
                occ = (1 << i) | (1 << j)
                for col, st in enumerate(states):
                    if st & occ != occ:
                        continue
                    r_st, sgn = _remove_pair(st, i, j)
                    row = res_idx.setdefault(r_st, len(res_idx))
                    rows.append(row)
                    cols.append(col)
                    coeffs.append(coeff * sgn)
            fac_list.append((rows, cols, coeffs))
        if not res_idx:
            continue
        sp_p = csr_matrix((len(res_idx), dim))
        for rows, cols, coeffs in fac_list:
            sp_p += coo_matrix((coeffs, (rows, cols)), shape=sp_p.shape).tocsr()
        op += lam * (sp_p.T @ sp_p)
    return op


def _build_spin_shift_op(src_states, dst_states, n, w, *, raise_up=True, use_tau_z=True):
    """Build sparse c^dag_{m,to,v} (tau_z or I)_v c_{m,fr,v} mapping src_states -> dst_states."""
    dst_idx = {b: i for i, b in enumerate(dst_states)}
    pairs = ((2, 0, 1.0), (3, 1, -1.0 if use_tau_z else 1.0)) if raise_up else (
        (0, 2, 1.0), (1, 3, -1.0 if use_tau_z else 1.0)
    )
    rows, cols, vals = [], [], []
    for col, bits in enumerate(src_states):
        for m in range(n):
            wm = float(w[m])
            if abs(wm) < 1e-15:
                continue
            for f_fr, f_to, v_sgn in pairs:
                i_fr, i_to = 4 * m + f_fr, 4 * m + f_to
                if ((bits >> i_fr) & 1) and not ((bits >> i_to) & 1):
                    b1 = bits ^ (1 << i_fr)
                    par = bin(bits & ((1 << i_fr) - 1)).count("1") + bin(b1 & ((1 << i_to) - 1)).count("1")
                    b2 = b1 ^ (1 << i_to)
                    row = dst_idx.get(b2)
                    if row is not None:
                        rows.append(row)
                        cols.append(col)
                        vals.append(wm * v_sgn * (-1.0 if par % 2 else 1.0))
    return coo_matrix((vals, (rows, cols)), shape=(len(dst_states), len(src_states))).tocsr()


def _propagate_sector(h_mat, vec, dt_val, e_shift):
    if abs(dt_val) < 1e-15:
        return vec.copy()
    shifted = h_mat.copy()
    shifted.setdiag(shifted.diagonal() - e_shift)
    return expm_multiply(-dt_val * shifted, vec)


def exact_correlators(n, g, theta, taus):
    """Compute exact finite-Theta midpoint-symmetric ED correlators for all 9 channels."""
    taus = [float(t) for t in taus]
    if any(t < 0 or t > theta + 1e-12 for t in taus):
        raise ValueError("all taus must satisfy 0 <= tau <= theta")

    states0, h_den0, h_pair0 = _contact_terms_spin(n, 0)
    h0 = h_den0 - float(g) * h_pair0
    dim0 = len(states0)

    trial_bits = sum((1 << (4 * m)) | (1 << (4 * m + 3)) for m in range(n))
    trial = np.zeros(dim0, dtype=float)
    trial[states0.index(trial_bits)] = 1.0

    if dim0 <= 2500:
        w0, v0 = np.linalg.eigh(h0.toarray())
        e0 = float(w0[0])
        ct0 = v0.T @ trial
        z_norm = float(np.sum((ct0 ** 2) * np.exp(-theta * (w0 - e0))))
        mid_ket = v0 @ (ct0 * np.exp(-0.5 * theta * (w0 - e0)))
        mid_ket /= np.linalg.norm(mid_ket)

        def prop0(vec, dt_val):
            return v0 @ (np.exp(-dt_val * (w0 - e0)) * (v0.T @ vec))
    else:
        rng = np.random.default_rng(37075)
        w0, v0 = eigsh(h0, k=2, which="SA", tol=1e-12, v0=rng.normal(size=dim0))
        e0 = float(np.min(w0))
        mid_ket = _propagate_sector(h0, trial, 0.5 * theta, e0)
        z_norm = float(np.vdot(mid_ket, mid_ket).real)
        mid_ket /= np.sqrt(z_norm)

        def prop0(vec, dt_val):
            return _propagate_sector(h0, vec, dt_val, e0)

    # Spin-flip sectors delta_n_up = +1, -1, +2, -2
    sec = {}
    for dnu in (+1, -1, +2, -2):
        sts, hd, hp = _contact_terms_spin(n, dnu)
        hm = hd - float(g) * hp
        if len(sts) == 0:
            pr = lambda vec, dt_val: vec
        elif len(sts) <= 2500:
            ws, vs = np.linalg.eigh(hm.toarray())
            pr = lambda vec, dt_val, _ws=ws, _vs=vs: _vs @ (np.exp(-dt_val * (_ws - e0)) * (_vs.T @ vec))
        else:
            pr = lambda vec, dt_val, _hm=hm: _propagate_sector(_hm, vec, dt_val, e0)
        sec[dnu] = (sts, pr)

    wl = orbital_weights_lmax(n, lmax=2)
    g5_occ = np.empty((dim0, n), dtype=float)
    chg_occ = np.empty((dim0, n), dtype=float)
    for idx_s, bits in enumerate(states0):
        for m in range(n):
            occ = bits >> (4 * m)
            o0 = occ & 1
            o1 = (occ >> 1) & 1
            o2 = (occ >> 2) & 1
            o3 = (occ >> 3) & 1
            g5_occ[idx_s, m] = o0 - o1 - o2 + o3
            chg_occ[idx_s, m] = o0 + o1 + o2 + o3

    diag_ops = {
        "phi_para": g5_occ @ wl[0],
        "dphi_para": g5_occ @ wl[1],
    }
    if n >= 3:
        diag_ops["rho_odd_L2"] = chg_occ @ wl[2]

    # Spin-flip 1-body operators (exact match to CorrelatorEstimator spin-flip channels!)
    st_p1, prop_p1 = sec[+1]
    st_m1, prop_m1 = sec[-1]
    st_p2, prop_p2 = sec[+2]
    st_m2, prop_m2 = sec[-2]

    sp_phi_p0 = _build_spin_shift_op(states0, st_p1, n, wl[0], raise_up=True, use_tau_z=True)
    sp_phi_m0 = _build_spin_shift_op(states0, st_m1, n, wl[0], raise_up=False, use_tau_z=True)
    sp_phi_p1 = _build_spin_shift_op(states0, st_p1, n, wl[1], raise_up=True, use_tau_z=True)
    sp_phi_m1 = _build_spin_shift_op(states0, st_m1, n, wl[1], raise_up=False, use_tau_z=True)
    sp_j_p1 = _build_spin_shift_op(states0, st_p1, n, wl[1], raise_up=True, use_tau_z=False)
    sp_j_m1 = _build_spin_shift_op(states0, st_m1, n, wl[1], raise_up=False, use_tau_z=False)

    spin_flip_ops = {
        "phi_perp": (sp_phi_p0, sp_phi_m0),
        "dphi": (sp_phi_p1, sp_phi_m1),
        "current_J": (sp_j_p1, sp_j_m1),
    }
    if n >= 3:
        sp_phi_p2 = _build_spin_shift_op(states0, st_p1, n, wl[2], raise_up=True, use_tau_z=True)
        sp_phi_m2 = _build_spin_shift_op(states0, st_m1, n, wl[2], raise_up=False, use_tau_z=True)
        sp_j_p2 = _build_spin_shift_op(states0, st_p1, n, wl[2], raise_up=True, use_tau_z=False)
        sp_j_m2 = _build_spin_shift_op(states0, st_m1, n, wl[2], raise_up=False, use_tau_z=False)
        spin_flip_ops["ddphi"] = (sp_phi_p2, sp_phi_m2)
        spin_flip_ops["dJ"] = (sp_j_p2, sp_j_m2)

    # Double spin-flip C2=5 tensor: average of +2 and -2 sectors
    sp_phi_p0_12 = _build_spin_shift_op(st_p1, st_p2, n, wl[0], raise_up=True, use_tau_z=True)
    sp_phi_m0_12 = _build_spin_shift_op(st_m1, st_m2, n, wl[0], raise_up=False, use_tau_z=True)
    tensor_ops = {
        "tensor_T": (sp_phi_p0_12 @ sp_phi_p0, sp_phi_m0_12 @ sp_phi_m0),
        "dT": (sp_phi_p0_12 @ sp_phi_p1, sp_phi_m0_12 @ sp_phi_m1),
    }

    # Singlet operators [H_pair, V2_pair[, V4_pair]] and Stress Tensor
    v0_modes, v2_modes, v4_modes, stress_w = build_pair_wavefunctions(n)
    singlet_ops = [h_pair0]
    singlet_labels = ["H_pair"]
    if n >= 3:
        singlet_ops.append(_build_pair_op(states0, n, v2_modes))
        singlet_labels.append("V2_pair")
    if n >= 5:
        singlet_ops.append(_build_pair_op(states0, n, v4_modes))
        singlet_labels.append("V4_pair")
    stress_op = _build_pair_op(states0, n, v0_modes, mode_weights=stress_w) if n >= 2 else None

    channels_out = {k: [] for k in list(diag_ops) + list(spin_flip_ops) + list(tensor_ops)}
    if stress_op is not None:
        channels_out["stress_Tmn"] = []
    singlet_mats = []

    for tau in taus:
        t1 = 0.5 * (theta - tau)
        t2 = 0.5 * (theta + tau)
        psi_r = prop0(trial, t1)
        psi_t2_bra = prop0(trial, t2)

        for name, diag_vec in diag_ops.items():
            o_psi = diag_vec * psi_r
            val2 = float(np.dot(o_psi, prop0(o_psi, tau)) / z_norm)
            if name == "phi_para":
                vev = float(np.dot(psi_t2_bra, o_psi) / z_norm)
                val2 -= vev * vev
            channels_out[name].append(val2)

        for name, (op_p, op_m) in spin_flip_ops.items():
            vp = op_p @ psi_r
            vm = op_m @ psi_r
            val = float((np.dot(vp, prop_p1(vp, tau)) + np.dot(vm, prop_m1(vm, tau))) / z_norm)
            channels_out[name].append(val)

        for name, (op_p2, op_m2) in tensor_ops.items():
            vp2 = op_p2 @ psi_r
            vm2 = op_m2 @ psi_r
            val = float(0.5 * (np.dot(vp2, prop_p2(vp2, tau)) + np.dot(vm2, prop_m2(vm2, tau))) / z_norm)
            channels_out[name].append(val)

        if stress_op is not None:
            vs = stress_op @ psi_r
            channels_out["stress_Tmn"].append(float(np.dot(vs, prop0(vs, tau)) / z_norm))

        ns = len(singlet_ops)
        s_vecs = [op @ psi_r for op in singlet_ops]
        s_vevs = [float(np.dot(psi_t2_bra, sv) / z_norm) for sv in s_vecs]
        s_props = [prop0(sv, tau) for sv in s_vecs]
        c_mat = np.zeros((ns, ns), dtype=float)
        for a in range(ns):
            for b in range(ns):
                c_mat[a, b] = float(np.dot(s_vecs[a], s_props[b]) / z_norm) - s_vevs[a] * s_vevs[b]
        singlet_mats.append(c_mat.tolist())

    mp = multipole_ed(states0, mid_ket, n)
    mid_energy = float(mid_ket @ (h0 @ mid_ket))
    return {
        "n": int(n),
        "g": float(g),
        "theta": float(theta),
        "taus": taus,
        "energy": mid_energy,
        "ground_energy": e0,
        "multipoles": mp,
        "channels": channels_out,
        "singlet_labels": singlet_labels,
        "singlet_S_matrix": singlet_mats,
    }
