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


def exact_correlators(n, g, theta, taus, *, time_pairs_by_tau=None, higher_order=False):
    """Compute exact continuum finite-Theta ED correlators for all 9 channels.

    When time_pairs_by_tau is omitted, evaluates the single continuously centered
    pair ((theta - tau)/2, (theta + tau)/2) for each tau. When time_pairs_by_tau
    is provided (one non-empty list of (t1, t2) pairs per tau, e.g. matching QMC's
    reflected discrete slice anchors), evaluates and averages the exact connected
    correlator over those exact insertion pairs.
    """
    if not isinstance(n, (int, np.integer)) or isinstance(n, bool) or not 1 <= n <= 5:
        raise ValueError("ED supports integer N=1..5")
    n = int(n)
    if not np.isfinite(g):
        raise ValueError("require finite coupling g")
    if not np.isfinite(theta) or float(theta) < 0.0:
        raise ValueError("require finite theta >= 0")
    theta = float(theta)
    taus = [float(t) for t in taus]
    if any((not np.isfinite(t)) or t < 0.0 or t > theta + 1e-12 * max(1.0, theta) for t in taus):
        raise ValueError("all taus must be finite and satisfy 0 <= tau <= theta")

    if time_pairs_by_tau is not None:
        if len(time_pairs_by_tau) != len(taus):
            raise ValueError("time_pairs_by_tau must match length of taus")
        validated_pairs = []
        for tau, pairs in zip(taus, time_pairs_by_tau):
            p_list = [(float(p[0]), float(p[1])) for p in pairs]
            if len(p_list) == 0:
                raise ValueError("each entry in time_pairs_by_tau must be non-empty")
            bounds_tol = 1e-12 * max(1.0, theta)
            eps = float(np.finfo(float).eps)
            for t1, t2 in p_list:
                dur_tol = 0.0 if tau == 0.0 else max(
                    1e-12 * abs(tau),
                    16.0 * eps * max(abs(t1), abs(t2), abs(tau)),
                )
                if (
                    not np.isfinite(t1) or not np.isfinite(t2)
                    or t1 < -bounds_tol or t2 > theta + bounds_tol or t2 < t1 - dur_tol
                    or abs((t2 - t1) - tau) > dur_tol
                ):
                    raise ValueError(f"invalid insertion pair ({t1}, {t2}) for tau={tau}, theta={theta}")
            validated_pairs.append(p_list)
    else:
        validated_pairs = [[(0.5 * (theta - tau), 0.5 * (theta + tau))] for tau in taus]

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
        norm_mid = float(np.linalg.norm(mid_ket))
        if not np.isfinite(z_norm) or z_norm <= 0.0 or not np.isfinite(norm_mid) or norm_mid <= 0.0:
            raise FloatingPointError("nonfinite or nonpositive ED projection norm")
        mid_ket /= norm_mid

        def prop0(vec, dt_val):
            return v0 @ (np.exp(-dt_val * (w0 - e0)) * (v0.T @ vec))
    else:
        rng = np.random.default_rng(37075)
        w0, v0 = eigsh(h0, k=2, which="SA", tol=1e-12, v0=rng.normal(size=dim0))
        e0 = float(np.min(w0))
        mid_ket = _propagate_sector(h0, trial, 0.5 * theta, e0)
        z_norm = float(np.vdot(mid_ket, mid_ket).real)
        if not np.isfinite(z_norm) or z_norm <= 0.0:
            raise FloatingPointError("nonfinite or nonpositive ED projection norm")
        mid_ket /= np.sqrt(z_norm)

        def prop0(vec, dt_val):
            return _propagate_sector(h0, vec, dt_val, e0)

    # Spin-flip sectors delta_n_up = +1, -1, +2, -2 (and up to +/-5 when higher_order=True)
    # The baseline tensor builds both rank-two maps even when the sector is empty (N=1).
    max_dnu = max(2, min(5, n)) if higher_order else 2
    dnu_list = [s * r for r in range(1, max_dnu + 1) for s in (+1, -1)]
    sec = {}
    for dnu in dnu_list:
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

    sp_phi_p0_12 = _build_spin_shift_op(st_p1, st_p2, n, wl[0], raise_up=True, use_tau_z=True)
    sp_phi_m0_12 = _build_spin_shift_op(st_m1, st_m2, n, wl[0], raise_up=False, use_tau_z=True)
    tensor_ops = {
        "tensor_T": (sp_phi_p0_12 @ sp_phi_p0, sp_phi_m0_12 @ sp_phi_m0),
        "dT": (sp_phi_p0_12 @ sp_phi_p1, sp_phi_m0_12 @ sp_phi_m1),
    }

    higher_ops = {}
    if higher_order:
        if n >= 3:
            st_p3, _ = sec[+3]
            st_m3, _ = sec[-3]
            sp_phi_p0_23 = _build_spin_shift_op(st_p2, st_p3, n, wl[0], raise_up=True, use_tau_z=True)
            sp_phi_m0_23 = _build_spin_shift_op(st_m2, st_m3, n, wl[0], raise_up=False, use_tau_z=True)
            op_p3 = sp_phi_p0_23 @ sp_phi_p0_12 @ sp_phi_p0
            op_m3 = sp_phi_m0_23 @ sp_phi_m0_12 @ sp_phi_m0
            higher_ops["hook_21"] = (2, sp_phi_p0_12 @ sp_j_p1, sp_phi_m0_12 @ sp_j_m1)
            higher_ops["t3"] = (3, op_p3 / 6.0, op_m3 / 6.0)
        if n >= 4:
            st_p4, _ = sec[+4]
            st_m4, _ = sec[-4]
            sp_phi_p0_34 = _build_spin_shift_op(st_p3, st_p4, n, wl[0], raise_up=True, use_tau_z=True)
            sp_phi_m0_34 = _build_spin_shift_op(st_m3, st_m4, n, wl[0], raise_up=False, use_tau_z=True)
            op_p4 = sp_phi_p0_34 @ op_p3
            op_m4 = sp_phi_m0_34 @ op_m3
            higher_ops["dt3"] = (3, (sp_phi_p0_23 @ sp_phi_p0_12 @ sp_phi_p1) / 2.0,
                                 (sp_phi_m0_23 @ sp_phi_m0_12 @ sp_phi_m1) / 2.0)
            higher_ops["hook_31"] = (3, (sp_phi_p0_23 @ sp_phi_p0_12 @ sp_j_p1) / 2.0,
                                     (sp_phi_m0_23 @ sp_phi_m0_12 @ sp_j_m1) / 2.0)
            higher_ops["t4"] = (4, op_p4 / 24.0, op_m4 / 24.0)
        if n >= 5:
            st_p5, _ = sec[+5]
            st_m5, _ = sec[-5]
            sp_phi_p0_45 = _build_spin_shift_op(st_p4, st_p5, n, wl[0], raise_up=True, use_tau_z=True)
            sp_phi_m0_45 = _build_spin_shift_op(st_m4, st_m5, n, wl[0], raise_up=False, use_tau_z=True)
            higher_ops["dt4"] = (4, (sp_phi_p0_34 @ sp_phi_p0_23 @ sp_phi_p0_12 @ sp_phi_p1) / 6.0,
                                 (sp_phi_m0_34 @ sp_phi_m0_23 @ sp_phi_m0_12 @ sp_phi_m1) / 6.0)
            higher_ops["t5"] = (5, (sp_phi_p0_45 @ op_p4) / 120.0, (sp_phi_m0_45 @ op_m4) / 120.0)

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

    channels_out = {k: [] for k in list(diag_ops) + list(spin_flip_ops) + list(tensor_ops) + list(higher_ops)}
    if stress_op is not None:
        channels_out["stress_Tmn"] = []
    singlet_mats = []

    ns = len(singlet_ops)
    for tau, pairs in zip(taus, validated_pairs):
        inv_m = 1.0 / len(pairs)
        acc_ch = {k: 0.0 for k in channels_out}
        acc_smat = np.zeros((ns, ns), dtype=float)

        for t1, t2 in pairs:
            dt_pair = max(0.0, t2 - t1)
            psi_r1 = prop0(trial, max(0.0, t1))
            psi_l2 = prop0(trial, max(0.0, theta - t2))
            psi_l1 = prop0(trial, max(0.0, theta - t1))
            psi_r2 = prop0(trial, max(0.0, t2))

            for name, diag_vec in diag_ops.items():
                o_r1 = diag_vec * psi_r1
                o_l2 = diag_vec * psi_l2
                val2 = float(np.dot(o_l2, prop0(o_r1, dt_pair)) / z_norm)
                if name == "phi_para":
                    vev1 = float(np.dot(psi_l1, o_r1) / z_norm)
                    vev2 = float(np.dot(psi_l2, diag_vec * psi_r2) / z_norm)
                    val2 -= vev2 * vev1
                acc_ch[name] += inv_m * val2

            for name, (op_p, op_m) in spin_flip_ops.items():
                vp_r = op_p @ psi_r1
                vp_l = op_p @ psi_l2
                vm_r = op_m @ psi_r1
                vm_l = op_m @ psi_l2
                val = float((np.dot(vp_l, prop_p1(vp_r, dt_pair)) + np.dot(vm_l, prop_m1(vm_r, dt_pair))) / z_norm)
                acc_ch[name] += inv_m * val

            for name, (op_p2, op_m2) in tensor_ops.items():
                vp2_r = op_p2 @ psi_r1
                vp2_l = op_p2 @ psi_l2
                vm2_r = op_m2 @ psi_r1
                vm2_l = op_m2 @ psi_l2
                val = float(
                    0.5 * (np.dot(vp2_l, prop_p2(vp2_r, dt_pair)) + np.dot(vm2_l, prop_m2(vm2_r, dt_pair))) / z_norm
                )
                acc_ch[name] += inv_m * val

            for name, (rank, op_pr, op_mr) in higher_ops.items():
                _, prop_pr = sec[+rank]
                _, prop_mr = sec[-rank]
                vpr_r = op_pr @ psi_r1
                vpr_l = op_pr @ psi_l2
                vmr_r = op_mr @ psi_r1
                vmr_l = op_mr @ psi_l2
                val = float(
                    0.5 * (np.dot(vpr_l, prop_pr(vpr_r, dt_pair)) + np.dot(vmr_l, prop_mr(vmr_r, dt_pair))) / z_norm
                )
                acc_ch[name] += inv_m * val

            if stress_op is not None:
                vs_r = stress_op @ psi_r1
                vs_l = stress_op @ psi_l2
                acc_ch["stress_Tmn"] += inv_m * float(np.dot(vs_l, prop0(vs_r, dt_pair)) / z_norm)

            s_r1 = [op @ psi_r1 for op in singlet_ops]
            s_l2 = [op @ psi_l2 for op in singlet_ops]
            s_r2 = [op @ psi_r2 for op in singlet_ops]
            vev1 = [float(np.dot(psi_l1, sv) / z_norm) for sv in s_r1]
            vev2 = [float(np.dot(psi_l2, sv) / z_norm) for sv in s_r2]
            s_props = [prop0(sv, dt_pair) for sv in s_r1]
            c_mat = np.zeros((ns, ns), dtype=float)
            for a in range(ns):
                for b in range(ns):
                    c_mat[a, b] = float(np.dot(s_l2[a], s_props[b]) / z_norm) - vev2[a] * vev1[b]
            acc_smat += inv_m * c_mat

        for k in channels_out:
            channels_out[k].append(float(acc_ch[k]))
        singlet_mats.append(acc_smat.tolist())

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
