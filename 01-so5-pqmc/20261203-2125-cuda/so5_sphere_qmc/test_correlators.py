"""Exact Fock-space verification of stabilized Green's functions & all 9 unequal-time channels."""

from itertools import combinations
import unittest
from unittest.mock import patch

import numpy as np
from scipy.sparse import coo_matrix, csr_matrix

from .afqmc import _operators, layer_exponentials, run
from .angular import orbital_weights_lmax, spherical_harmonic_bands
from .correlators import (
    CorrelatorAccumulator,
    CorrelatorEstimator,
    PropagatorCache,
    build_pair_wavefunctions,
    summarize_correlators,
)
from .ed import _remove_pair
from .ed_correlators import exact_correlators


def _band_to_dense(n, offset_m, vec, *, transpose=False):
    mat = np.zeros((n, n), dtype=float)
    if offset_m == 0:
        np.fill_diagonal(mat, vec)
    else:
        idx = np.arange(n - offset_m)
        if not transpose:
            mat[idx + offset_m, idx] = vec
        else:
            mat[idx, idx + offset_m] = vec
    return mat


def _spin_sector_space(n, n_up):
    """All (N_up=n_up, N_dn=2n-n_up) product states in 4n modes."""
    n_dn = 2 * n - n_up
    if n_up < 0 or n_up > 2 * n or n_dn < 0 or n_dn > 2 * n:
        return (), {}, [], [], np.array([], dtype=int), np.array([], dtype=int), np.array([], dtype=float)
    ch_u = list(combinations(range(2 * n), n_up))
    ch_d = list(combinations(range(2 * n), n_dn))
    raw = []
    for iu, cu in enumerate(ch_u):
        up_pos = [4 * (s // 2) + (s % 2) for s in cu]
        up_bits = sum(1 << p for p in up_pos)
        for idn, cd in enumerate(ch_d):
            dn_pos = [4 * (s // 2) + 2 + (s % 2) for s in cd]
            dn_bits = sum(1 << p for p in dn_pos)
            sgn = -1.0 if sum(u > d for u in up_pos for d in dn_pos) % 2 else 1.0
            raw.append((up_bits | dn_bits, iu, idn, sgn))
    raw.sort(key=lambda x: x[0])
    states = tuple(x[0] for x in raw)
    st_idx = {b: i for i, b in enumerate(states)}
    iu_arr = np.array([x[1] for x in raw], dtype=int)
    id_arr = np.array([x[2] for x in raw], dtype=int)
    sgn_arr = np.array([x[3] for x in raw], dtype=float)
    return states, st_idx, ch_u, ch_d, iu_arr, id_arr, sgn_arr


def _wedge(B, ch):
    if not ch:
        return np.zeros((0, 0), dtype=complex)
    if len(ch[0]) == 0:
        return np.ones((1, 1), dtype=complex)
    return np.array([[np.linalg.det(B[np.ix_(r, c)]) for c in ch] for r in ch], dtype=complex)


def _sector_prop(B, ch_u, ch_d, iu_arr, id_arr, sgn_arr):
    if len(iu_arr) == 0:
        return np.zeros((0, 0), dtype=complex)
    wu = _wedge(B, ch_u)
    wd = _wedge(B, ch_d)
    return (sgn_arr[:, None] * sgn_arr[None, :]) * wu[np.ix_(iu_arr, iu_arr)] * wd[np.ix_(id_arr, id_arr)]


def _fock_one_body_rect(src_states, dst_st_idx, dim_dst, mat_4n):
    """Exact 1-body operator sum_{p,q} mat_4n[p, q] c^dag_p c_q mapping src_states -> dst_states."""
    nz = np.argwhere(np.abs(mat_4n) > 1e-15)
    op = np.zeros((dim_dst, len(src_states)), dtype=complex)
    for col, bits in enumerate(src_states):
        for p, q in nz:
            p, q = int(p), int(q)
            if not ((bits >> q) & 1):
                continue
            b1 = bits ^ (1 << q)
            if (b1 >> p) & 1:
                continue
            p1 = bin(bits & ((1 << q) - 1)).count("1")
            p2 = bin(b1 & ((1 << p) - 1)).count("1")
            b2 = b1 ^ (1 << p)
            row = dst_st_idx.get(b2)
            if row is not None:
                op[row, col] += mat_4n[p, q] * (-1.0 if (p1 + p2) % 2 else 1.0)
    return op


def _fock_pair_op(states, n, modes, mode_weights=None):
    dim = len(states)
    op = csr_matrix((dim, dim))
    for idx_r, (_, _, _, mat) in enumerate(modes):
        lam = 1.0 if mode_weights is None else float(mode_weights[idx_r])
        if abs(lam) < 1e-15:
            continue
        nz = np.argwhere(np.abs(mat) > 1e-14)
        res_idx = {}
        facs = []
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
            facs.append((rows, cols, coeffs))
        if not res_idx:
            continue
        sp_p = csr_matrix((len(res_idx), dim))
        for rows, cols, coeffs in facs:
            sp_p += coo_matrix((coeffs, (rows, cols)), shape=sp_p.shape).tocsr()
        op += lam * (sp_p.T @ sp_p)
    return op.toarray()


class CorrelatorReductionTests(unittest.TestCase):
    def test_mixed_weight_scalar_matrix_and_distinct_products(self):
        a = np.array([0.0, 0.0, 1e300])
        b = np.array([1.0, 1.0, 0.0])
        one_points = np.stack([b, a], axis=1)
        data = {
            "tau_steps": [1], "taus": [1.0], "unique_times": [0, 1],
            "step_map": {1: [(0, 1)]}, "singlet_labels": ["H_pair"],
            "chain_weights": [1e160, 1e160, 1e-200],
            "means_2pt": {
                "phi_perp": a[:, None], "phi_para": np.zeros((3, 1)),
                "singlet_S": np.zeros((3, 1, 1, 1)),
            },
            "means_1pt_by_time": {"phi_para": one_points, "singlet_S": one_points[:, :, None]},
        }
        result = summarize_correlators(data)["channels"]
        np.testing.assert_allclose(result["phi_perp"]["C"], [5e-61], rtol=2e-15, atol=0)
        for value, se in (
            (result["phi_para"]["C"][0], result["phi_para"]["C_se"][0]),
            (result["singlet_S"]["C_matrix"][0][0][0], result["singlet_S"]["C_matrix_se"][0][0][0]),
        ):
            np.testing.assert_allclose(value, -1e-60, rtol=2e-15, atol=0)
            # Removing either heavy chain leaves precisely two ordered cross terms.
            # The three deleted estimates are -5e299, -5e299 and 0.
            np.testing.assert_allclose(se, 1e300 / 3.0, rtol=2e-15, atol=0)

    def test_signed_numerators_jackknife_scale_and_weight_validation(self):
        data = {"taus": [0.0], "singlet_labels": [], "means_2pt": {}}
        for scale in (1e-200, 1e200):
            data["means_2pt"]["phi_perp"] = np.array([[0.0], [2.0 * scale]])
            curve = summarize_correlators(data)["channels"]["phi_perp"]
            np.testing.assert_allclose(curve["C_se"], [scale], rtol=1e-15, atol=0)
        data["means_2pt"]["phi_perp"] = np.array([[2.0**60], [1.0], [-2.0**60]])
        curve = summarize_correlators(data)["channels"]["phi_perp"]
        self.assertEqual(curve["C"], [1.0 / 3.0])
        data["chain_weights_xf"] = ([0.5] * 3, [1.9, 1.0, 1.0])
        with self.assertRaises(ValueError):
            summarize_correlators(data)

    def test_accumulator_mixed_weight_sweeps(self):
        layers = np.broadcast_to(np.eye(2, dtype=complex), (2, 1, 2, 2))
        for sweeps in (
            [(1e160, 0.0), (1e160, 0.0), (1e-200, 1e300)],
            [(1e-200, 1e300), (1e160, 0.0), (1e160, 0.0)],
        ):
            acc = CorrelatorAccumulator(1, 0.0, 2, 0.1, [0])
            for w, y in sweeps:
                measurements = ({"phi_perp": np.array([y])}, {"phi_para": np.array([y])},
                                {"phi_para": np.array([y])})
                with patch.object(acc.estimator, "evaluate_pair", return_value=measurements):
                    acc.accumulate(layers, weights=[w])
            result = acc.export_chain_means()
            for key in ("means_2pt", "means_1pt_t2", "means_1pt_t1", "means_1pt_by_time"):
                channel = "phi_perp" if key == "means_2pt" else "phi_para"
                np.testing.assert_allclose(result[key][channel], [[5e-61]], rtol=2e-15, atol=0)

    def test_large_finite_singlet_diagonal_and_effective_gap(self):
        data = {
            "taus": [0.0], "singlet_labels": ["H_pair"],
            "means_2pt": {"singlet_S": np.full((3, 1, 1, 1), 1.7e308)},
            "means_1pt_t2": {"singlet_S": np.zeros((3, 1, 1))},
            "means_1pt_t1": {"singlet_S": np.zeros((3, 1, 1))},
        }
        matrix = summarize_correlators(data)["channels"]["singlet_S"]
        self.assertEqual(matrix["C_matrix"], [[[1.7e308]]])
        for start, end in [(1e300, 1e-300), (1e-300, 1e300)]:
            curve_data = {"taus": [0.0, 1.0], "singlet_labels": [],
                          "means_2pt": {"phi_perp": np.tile([start, end], (3, 1))}}
            curve = summarize_correlators(curve_data)["channels"]["phi_perp"]
            self.assertAlmostEqual(curve["eff_gap"][0], np.log(start) - np.log(end))
            self.assertEqual(curve["eff_gap_se"], [0.0])

    def test_time_grid_large_indices_and_exact_zero_duration(self):
        steps = np.arange(10**11, 10**11 + 3)
        data = {"tau_steps": steps, "taus": steps * 0.1, "singlet_labels": [],
                "means_2pt": {"phi_perp": np.zeros((3, 3))}}
        for dt in (None, 0.1):
            data["dt"] = dt
            self.assertEqual(summarize_correlators(data)["channels"]["phi_perp"]["C"], [0.0] * 3)
            bad_taus = data["taus"].copy()
            bad_taus[1] += 1e-3
            with self.assertRaisesRegex(ValueError, "increments"):
                summarize_correlators(dict(data, taus=bad_taus))
        with self.assertRaisesRegex(ValueError, "invalid insertion pair"):
            exact_correlators(1, 0.0, 1e12 + 1, [0.0],
                              time_pairs_by_tau=[[(1e12, 1e12 + 2.0**-10)]])


class CorrelatorTests(unittest.TestCase):
    def test_hahn_pair_wavefunctions_and_so3_invariance(self):
        for n in (2, 3, 5, 12, 48, 64):
            with self.subTest(n=n):
                v0, v2, v4, stress_w = build_pair_wavefunctions(n)
                self.assertEqual(len(v0), 2 * n - 1)
                self.assertEqual(len(v2), max(0, 2 * n - 5))
                self.assertEqual(len(v4), max(0, 2 * n - 9))
                self.assertEqual(len(stress_w), 2 * n - 1)

                by_m = {}
                for tag, modes in (("v0", v0), ("v2", v2), ("v4", v4)):
                    for m_sum, _, _, mat in modes:
                        self.assertAlmostEqual(float(np.sum(mat ** 2)), 1.0, places=13)
                        np.testing.assert_allclose(mat, mat.T, atol=1e-14)
                        by_m.setdefault(m_sum, []).append((tag, mat))
                for m_sum, items in by_m.items():
                    for i in range(len(items)):
                        for j in range(i + 1, len(items)):
                            ov = float(np.sum(items[i][1] * items[j][1]))
                            self.assertAlmostEqual(ov, 0.0, places=13)

        # Verify exact two-orbital angular momentum Casimir J(J+1) for V0, V2, V4 at N=5 (s=2)
        n = 5
        s = (n - 1) / 2.0
        m_orb = np.arange(n, dtype=float) - s
        lz_1 = np.diag(m_orb)
        lp_1 = np.diag(np.sqrt([(j + 1.0) * (n - 1.0 - j) for j in range(n - 1)]), -1)
        lm_1 = lp_1.T
        id_n = np.eye(n)
        lz_tot = np.kron(lz_1, id_n) + np.kron(id_n, lz_1)
        lp_tot = np.kron(lp_1, id_n) + np.kron(id_n, lp_1)
        lm_tot = np.kron(lm_1, id_n) + np.kron(id_n, lm_1)
        j2_op = lz_tot @ lz_tot + 0.5 * (lp_tot @ lm_tot + lm_tot @ lp_tot)

        v0, v2, v4, _ = build_pair_wavefunctions(n)
        for j_exp, modes in ((2 * s, v0), (2 * s - 2, v2), (2 * s - 4, v4)):
            eig_exp = j_exp * (j_exp + 1.0)
            for m_sum, _, _, mat in modes:
                vec = mat.ravel()
                np.testing.assert_allclose(j2_op @ vec, eig_exp * vec, atol=1e-12)
                np.testing.assert_allclose(lz_tot @ vec, (m_sum - 2 * s) * vec, atol=1e-12)

    def test_stabilized_greens_extreme_condition_number(self):
        n = 2
        rng = np.random.default_rng(7)
        _, _, gens = _operators(n, 2.5, 0.4)
        layers = np.stack([
            layer_exponentials(rng.normal(size=(1, len(gens))), gens) for _ in range(24)
        ])
        t1, t2 = 2, 22

        ch2 = list(combinations(range(2 * n), n))
        ch3 = list(combinations(range(2 * n), n + 1))

        ws2 = [_wedge(layers[t, 0], ch2) for t in range(24)]
        v_tr = np.zeros(len(ch2), dtype=complex)
        v_tr[ch2.index((0, 2))] = 1.0
        vr = v_tr.copy()
        for t in range(t1):
            vr = ws2[t] @ vr
            vr /= np.linalg.norm(vr)
        vl = v_tr.copy()
        for t in reversed(range(t2, 24)):
            vl = ws2[t].conj().T @ vl
            vl /= np.linalg.norm(vl)
        u21 = np.eye(len(ch2), dtype=complex)
        u3 = np.eye(len(ch3), dtype=complex)
        for t in range(t1, t2):
            u21 = ws2[t] @ u21
            u3 = _wedge(layers[t, 0], ch3) @ u3

        def cdag(j):
            m = np.zeros((len(ch3), len(ch2)))
            for col, c in enumerate(ch2):
                if j in c:
                    continue
                nc = tuple(sorted(c + (j,)))
                sgn = -1.0 if sum(x < j for x in c) % 2 else 1.0
                m[ch3.index(nc), col] = sgn
            return m

        denom = np.vdot(vl, u21 @ vr)
        g_fock = np.array([
            [np.vdot(cdag(i) @ vl, u3 @ (cdag(j) @ vr)) / denom for j in range(2 * n)]
            for i in range(2 * n)
        ])

        cache = PropagatorCache(layers)
        _, _, _, _, _, _, gu, _ = cache.displaced_pair(t1, t2)
        np.testing.assert_allclose(gu[0], g_fock, atol=2e-13)

    def test_all_nine_channels_exact_fock_n2_and_n3(self):
        sz = np.array([[1.0, 0.0], [0.0, -1.0]])
        sp = np.array([[0.0, 1.0], [0.0, 0.0]])
        sm = np.array([[0.0, 0.0], [1.0, 0.0]])
        tz = np.array([[1.0, 0.0], [0.0, -1.0]])
        id2 = np.eye(2)

        for n in (2, 3):
            with self.subTest(n=n):
                rng = np.random.default_rng(100 + n)
                g = 1.15
                _, _, gens = _operators(n, g, 0.12)
                n_slices = 6
                layers = np.stack([
                    layer_exponentials(rng.normal(size=(1, len(gens))), gens)
                    for _ in range(n_slices)
                ])
                t1, t2 = 1, 4

                # Build sector-factorized Fock spaces and propagators for delta_n_up in {-2,-1,0,+1,+2}
                sectors = {}
                u21_sec = {}
                for dnu in (-2, -1, 0, +1, +2):
                    info = _spin_sector_space(n, n + dnu)
                    sectors[dnu] = info
                    sts, _, ch_u, ch_d, iu_arr, id_arr, sgn_arr = info
                    dim_s = len(sts)
                    u_tot = np.eye(dim_s, dtype=complex)
                    for t in range(t1, t2):
                        u_tot = _sector_prop(layers[t, 0], ch_u, ch_d, iu_arr, id_arr, sgn_arr) @ u_tot
                    u21_sec[dnu] = u_tot

                states0, st_idx0, ch_u0, ch_d0, iu0, id0, sgn0 = sectors[0]
                dim0 = len(states0)
                u_all0 = [_sector_prop(layers[t, 0], ch_u0, ch_d0, iu0, id0, sgn0) for t in range(n_slices)]
                v_trial = np.zeros(dim0, dtype=complex)
                v_trial[st_idx0[sum(9 << (4 * m) for m in range(n))]] = 1.0

                psi_r1 = u_all0[0] @ v_trial
                psi_l2 = u_all0[4].conj().T @ u_all0[5].conj().T @ v_trial
                denom = np.vdot(psi_l2, u21_sec[0] @ psi_r1)

                def fock_2pt_0(op_a, op_b):
                    return (np.vdot(psi_l2, op_a @ (u21_sec[0] @ (op_b @ psi_r1))) / denom).real

                wl = orbital_weights_lmax(n, lmax=2)
                bands = spherical_harmonic_bands(n, lmax=2)

                # Spin-diagonal 1-body operators in sector 0
                fock_diag = {
                    "phi_para": _fock_one_body_rect(states0, st_idx0, dim0, np.kron(np.diag(wl[0]), np.kron(sz, tz))),
                    "dphi_para": _fock_one_body_rect(states0, st_idx0, dim0, np.kron(np.diag(wl[1]), np.kron(sz, tz))),
                }
                if n >= 3:
                    fock_diag["rho_odd_L2"] = _fock_one_body_rect(
                        states0, st_idx0, dim0, np.kron(np.diag(wl[2]), np.kron(id2, id2))
                    )

                # Pairing operators in sector 0
                v0_modes, v2_modes, _, stress_w = build_pair_wavefunctions(n)
                f_s_ops = [_fock_pair_op(states0, n, v0_modes)]
                if n >= 3:
                    f_s_ops.append(_fock_pair_op(states0, n, v2_modes))
                f_stress = _fock_pair_op(states0, n, v0_modes, mode_weights=stress_w)

                # Prebuild +1/-1 -> +2/-2 raising/lowering 0-th mode for tensor_T, dT
                st_p1, idx_p1 = sectors[+1][0], sectors[+1][1]
                st_m1, idx_m1 = sectors[-1][0], sectors[-1][1]
                st_p2, idx_p2 = sectors[+2][0], sectors[+2][1]
                st_m2, idx_m2 = sectors[-2][0], sectors[-2][1]
                op_p0_12 = _fock_one_body_rect(st_p1, idx_p2, len(st_p2), np.kron(np.eye(n), np.kron(sp, tz)))
                op_m0_12 = _fock_one_body_rect(st_m1, idx_m2, len(st_m2), np.kron(np.eye(n), np.kron(sm, tz)))

                def fock_spin_flip_1b(ell, use_tau_z, avg_spatial):
                    mv = tz if use_tau_z else id2
                    m_list = bands[ell] if avg_spatial else (bands[ell][0],)
                    wt = float(2 * ell + 1) if avg_spatial else 1.0
                    acc = 0.0
                    for offset_m, vec in m_list:
                        for trans in ((False,) if offset_m == 0 else (False, True)):
                            ym = _band_to_dense(n, offset_m, vec, transpose=trans)
                            op_p = _fock_one_body_rect(states0, idx_p1, len(st_p1), np.kron(ym, np.kron(sp, mv)))
                            op_m = _fock_one_body_rect(states0, idx_m1, len(st_m1), np.kron(ym, np.kron(sm, mv)))
                            val = (
                                np.vdot(op_p @ psi_l2, u21_sec[+1] @ (op_p @ psi_r1))
                                + np.vdot(op_m @ psi_l2, u21_sec[-1] @ (op_m @ psi_r1))
                            ) / denom
                            acc += val.real
                    return acc / wt

                def fock_tensor_2b(ell, avg_spatial):
                    m_list = bands[ell] if avg_spatial else (bands[ell][0],)
                    wt = float(2 * ell + 1) if avg_spatial else 1.0
                    acc = 0.0
                    for offset_m, vec in m_list:
                        for trans in ((False,) if offset_m == 0 else (False, True)):
                            ym = _band_to_dense(n, offset_m, vec, transpose=trans)
                            op_p1 = _fock_one_body_rect(states0, idx_p1, len(st_p1), np.kron(ym, np.kron(sp, tz)))
                            op_m1 = _fock_one_body_rect(states0, idx_m1, len(st_m1), np.kron(ym, np.kron(sm, tz)))
                            t_p = op_p0_12 @ op_p1
                            t_m = op_m0_12 @ op_m1
                            val = 0.5 * (
                                np.vdot(t_p @ psi_l2, u21_sec[+2] @ (t_p @ psi_r1))
                                + np.vdot(t_m @ psi_l2, u21_sec[-2] @ (t_m @ psi_r1))
                            ) / denom
                            acc += val.real
                    return acc / wt

                cache = PropagatorCache(layers)
                greens = cache.displaced_pair(t1, t2)

                for avg_spatial in (False, True):
                    est = CorrelatorEstimator(n, g, avg_spatial=avg_spatial)
                    v2, _, _ = est.evaluate_pair(greens)

                    # Spin-diagonal channels
                    for name, mat in fock_diag.items():
                        self.assertAlmostEqual(float(v2[name][0]), float(fock_2pt_0(mat, mat)), places=11)

                    # Spin-flip 1-body channels
                    self.assertAlmostEqual(float(v2["phi_perp"][0]), fock_spin_flip_1b(0, True, avg_spatial), places=11)
                    self.assertAlmostEqual(float(v2["dphi"][0]), fock_spin_flip_1b(1, True, avg_spatial), places=11)
                    self.assertAlmostEqual(float(v2["current_J"][0]), fock_spin_flip_1b(1, False, avg_spatial), places=11)
                    if n >= 3:
                        self.assertAlmostEqual(float(v2["ddphi"][0]), fock_spin_flip_1b(2, True, avg_spatial), places=11)
                        self.assertAlmostEqual(float(v2["dJ"][0]), fock_spin_flip_1b(2, False, avg_spatial), places=11)

                    # Spin-raising C2=5 tensor channels
                    self.assertAlmostEqual(float(v2["tensor_T"][0]), fock_tensor_2b(0, avg_spatial), places=11)
                    self.assertAlmostEqual(float(v2["dT"][0]), fock_tensor_2b(1, avg_spatial), places=11)

                    # Stress tensor & singlet matrix
                    self.assertAlmostEqual(float(v2["stress_Tmn"][0]), float(fock_2pt_0(f_stress, f_stress)), places=11)
                    ns = len(f_s_ops)
                    for a in range(ns):
                        for b in range(ns):
                            expected = fock_2pt_0(f_s_ops[a], f_s_ops[b])
                            self.assertAlmostEqual(float(v2["singlet_S"][0, a, b]), float(expected), places=11)

    def test_n2_qmc_vs_ed_correlators_smoke(self):
        tau_steps = [0, 2, 4]
        res = run(
            n=2, g=1.0, theta=0.8, slices=16, warmup=80, sweeps=350,
            chains=12, seed=4242, step=0.9, method="mala", backend="banded",
            multipoles=True, correlator_tau_steps=tau_steps,
        )
        ed = exact_correlators(2, 1.0, 0.8, [d * 0.05 for d in tau_steps])
        mp_q = res["multipoles"]
        mp_e = ed["multipoles"]
        self.assertLess(abs(mp_q["s0_iso"] - mp_e["s0_iso"]), 4.0 * mp_q["s0_iso_se"] + 0.05)
        for ch in ("phi_perp", "current_J", "tensor_T", "stress_Tmn"):
            q_c = res["correlators"]["channels"][ch]["C"]
            q_se = res["correlators"]["channels"][ch]["C_se"]
            e_c = ed["channels"][ch]
            for val_q, se_q, val_e in zip(q_c, q_se, e_c):
                self.assertLess(abs(val_q - val_e), 4.0 * max(se_q, 1e-6) + 0.08 * max(1.0, abs(val_e)))
        q_s = [m[0][0] for m in res["correlators"]["channels"]["singlet_S"]["C_matrix"]]
        q_s_se = [m[0][0] for m in res["correlators"]["channels"]["singlet_S"]["C_matrix_se"]]
        e_s = [m[0][0] for m in ed["singlet_S_matrix"]]
        for val_q, se_q, val_e in zip(q_s, q_s_se, e_s):
            self.assertLess(abs(val_q - val_e), 4.0 * max(se_q, 1e-6) + 0.12)


if __name__ == "__main__":
    unittest.main()
