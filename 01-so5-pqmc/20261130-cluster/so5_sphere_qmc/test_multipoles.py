"""Regression tests for L=0,1,2 longitudinal, transverse, and SO(5)-isotropic multipoles."""

from itertools import combinations
import unittest

import numpy as np
from numpy.polynomial.legendre import leggauss

from .angular import (
    multipole_ed,
    multipole_qmc,
    multipole_qmc_valley,
    orbital_weights_lmax,
    spherical_harmonic_bands,
    summarize_multipoles,
)
from .ed import hamiltonian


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


def _apply_1body_4n(states, st_idx, mat_4n):
    """Build exact 1-body operator sum_{p,q} mat_4n[p, q] c^dag_p c_q on 4n-mode Fock states."""
    dim = len(states)
    n_modes = mat_4n.shape[0]
    nz = np.argwhere(np.abs(mat_4n) > 1e-15)
    op = np.zeros((dim, dim), dtype=complex)
    for col, bits in enumerate(states):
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
            row = st_idx.get(b2)
            if row is not None:
                op[row, col] += mat_4n[p, q] * (-1.0 if (p1 + p2) % 2 else 1.0)
    return op


class MultipoleTests(unittest.TestCase):
    def test_quadrupole_from_lll_orbital_integral(self):
        y, quad = leggauss(16)
        x = (1.0 + y) / 2.0
        p2 = 0.5 * (3.0 * y ** 2 - 1.0)
        for n in (1, 2, 3, 5, 8):
            expected = []
            for j in range(n):
                measure = quad * (x ** j) * ((1.0 - x) ** (n - 1 - j))
                expected.append(np.sqrt(5.0) * (measure @ p2) / measure.sum())
            np.testing.assert_allclose(orbital_weights_lmax(n, lmax=2)[2], expected, atol=2e-14)

    def test_spherical_harmonic_bands_norms_and_highest_weight(self):
        for n in (1, 2, 3, 5, 12):
            with self.subTest(n=n):
                bands = spherical_harmonic_bands(n, lmax=2)
                lp = np.diag(np.sqrt([(j + 1.0) * (n - 1.0 - j) for j in range(n - 1)]), -1)
                for ell in range(3):
                    y0 = _band_to_dense(n, *bands[ell][0])
                    ref_norm = float(np.sum(y0 ** 2))
                    for offset_m, vec in bands[ell]:
                        self.assertEqual(len(vec), n - offset_m)
                        ym = _band_to_dense(n, offset_m, vec)
                        if ell < n:
                            self.assertAlmostEqual(float(np.sum(ym ** 2)), ref_norm, places=13)
                    # Highest weight Y_{L, L} must commute with L_+
                    if ell < n:
                        y_top = _band_to_dense(n, *bands[ell][-1])
                        np.testing.assert_allclose(lp @ y_top - y_top @ lp, 0.0, atol=1e-13)

    def test_multipole_valley_wick_against_explicit_fock_transition(self):
        n = 3
        rng = np.random.default_rng(7309)

        def unitary():
            return np.linalg.qr(rng.normal(size=(2 * n, 2 * n)) + 1j * rng.normal(size=(2 * n, 2 * n)))[0]

        left, right = unitary(), unitary()
        lu, ru = left[:, :n], right[:, :n]
        valley = np.tile([1, -1], n)
        ld, rd = valley[:, None] * left[:, n:], valley[:, None] * right[:, n:]
        rho_up = ru @ np.linalg.solve(lu.conj().T @ ru, lu.conj().T)

        choices = list(combinations(range(2 * n), n))
        c_idx = {c: i for i, c in enumerate(choices)}
        w_up_l = np.array([np.linalg.det(lu[list(c)]).conj() for c in choices])
        w_up_r = np.array([np.linalg.det(ru[list(c)]) for c in choices])
        w_dn_l = np.array([np.linalg.det(ld[list(c)]).conj() for c in choices])
        w_dn_r = np.array([np.linalg.det(rd[list(c)]) for c in choices])
        bra = np.outer(w_up_l, w_dn_l).ravel()
        ket = np.outer(w_up_r, w_dn_r).ravel()
        norm = np.dot(bra, ket)

        def apply_1body_single_spin(mat):
            dim_s = len(choices)
            op = np.zeros((dim_s, dim_s), dtype=complex)
            for col, ch in enumerate(choices):
                ch_set = set(ch)
                for a in ch:
                    for b in range(2 * n):
                        if abs(mat[b, a]) < 1e-15:
                            continue
                        if b != a and b in ch_set:
                            continue
                        lst = list(ch)
                        pos_a = lst.index(a)
                        lst.pop(pos_a)
                        sgn = -1 if pos_a % 2 else 1
                        pos_b = sum(x < b for x in lst)
                        lst.insert(pos_b, b)
                        if pos_b % 2:
                            sgn = -sgn
                        op[c_idx[tuple(lst)], col] += mat[b, a] * sgn
            return op

        wl = orbital_weights_lmax(n, lmax=2)
        expected = np.zeros(6, dtype=float)
        id_s = np.eye(len(choices))
        for ell in range(3):
            m_z = np.diag(np.repeat(wl[ell], 2) * valley)
            oz = apply_1body_single_spin(m_z)
            op_para = np.kron(oz, id_s) - np.kron(id_s, oz)
            expected[ell] = (np.dot(bra, (op_para @ (op_para @ ket))) / norm).real / (n ** 2)

            tx = np.array([[0.0, 1.0], [1.0, 0.0]])
            m_x = np.kron(np.diag(wl[ell]), tx)
            ox = apply_1body_single_spin(m_x)
            op_perp = np.kron(ox, id_s) + np.kron(id_s, ox)
            expected[3 + ell] = (np.dot(bra, (op_perp @ (op_perp @ ket))) / norm).real / (n ** 2)

        actual = multipole_qmc_valley(rho_up[None])[0]
        np.testing.assert_allclose(actual, expected, atol=3e-12)

    def test_multipole_spin_flip_and_spatial_avg_exact_fock(self):
        """Verify spin-flip Gamma_3 + (2L+1) spatial averaging against full 2n-fermion Fock space."""
        for n in (2, 3):
            with self.subTest(n=n):
                rng = np.random.default_rng(7400 + n)

                def unitary():
                    return np.linalg.qr(
                        rng.normal(size=(2 * n, 2 * n)) + 1j * rng.normal(size=(2 * n, 2 * n))
                    )[0]

                left, right = unitary(), unitary()
                lu, ru = left[:, :n], right[:, :n]
                valley = np.tile([1.0, -1.0], n)
                ld, rd = valley[:, None] * left[:, n:], valley[:, None] * right[:, n:]
                rho_up = ru @ np.linalg.solve(lu.conj().T @ ru, lu.conj().T)

                # Build full 4n-mode Slater determinants (modes ordered 4*m + 2*s + v)
                l_full = np.zeros((4 * n, 2 * n), dtype=complex)
                r_full = np.zeros((4 * n, 2 * n), dtype=complex)
                up_rows = [4 * (i // 2) + (i % 2) for i in range(2 * n)]
                dn_rows = [4 * (i // 2) + 2 + (i % 2) for i in range(2 * n)]
                l_full[up_rows, :n] = lu
                l_full[dn_rows, n:] = ld
                r_full[up_rows, :n] = ru
                r_full[dn_rows, n:] = rd

                # All 2n-particle states with delta_n_up in {-1, 0, +1}
                states = []
                for comb in combinations(range(4 * n), 2 * n):
                    n_up = sum(((mode % 4) < 2) for mode in comb)
                    if abs(n_up - n) <= 1:
                        states.append((sum(1 << m for m in comb), comb))
                states.sort(key=lambda x: x[0])
                bit_list = [b for b, _ in states]
                st_idx = {b: i for i, b in enumerate(bit_list)}
                dim = len(bit_list)

                bra = np.zeros(dim, dtype=complex)
                ket = np.zeros(dim, dtype=complex)
                for idx, (_, comb) in enumerate(states):
                    n_up = sum(((mode % 4) < 2) for mode in comb)
                    if n_up == n:
                        bra[idx] = np.linalg.det(l_full[list(comb)]).conj()
                        ket[idx] = np.linalg.det(r_full[list(comb)])
                norm = np.dot(bra, ket)

                sz = np.array([[1.0, 0.0], [0.0, -1.0]])
                sx = np.array([[0.0, 1.0], [1.0, 0.0]])
                tz = np.array([[1.0, 0.0], [0.0, -1.0]])
                g5_4 = np.kron(sz, tz)
                g3_4 = np.kron(sx, tz)
                bands = spherical_harmonic_bands(n, lmax=2)

                for avg_spatial in (False, True):
                    expected = np.zeros(6, dtype=float)
                    for ell in range(3):
                        m_list = bands[ell] if avg_spatial else (bands[ell][0],)
                        wt = float(2 * ell + 1) if avg_spatial else 1.0
                        acc_para = 0.0
                        acc_perp = 0.0
                        for offset_m, vec in m_list:
                            for trans in ((False,) if offset_m == 0 else (False, True)):
                                y_mat = _band_to_dense(n, offset_m, vec, transpose=trans)
                                op5 = _apply_1body_4n(bit_list, st_idx, np.kron(y_mat, g5_4))
                                op3 = _apply_1body_4n(bit_list, st_idx, np.kron(y_mat, g3_4))
                                acc_para += (np.dot(bra, op5.conj().T @ (op5 @ ket)) / norm).real
                                acc_perp += (np.dot(bra, op3.conj().T @ (op3 @ ket)) / norm).real
                        expected[ell] = (acc_para / wt) / (n ** 2)
                        expected[3 + ell] = (acc_perp / wt) / (n ** 2)
                    actual = multipole_qmc(rho_up[None], avg_spatial=avg_spatial)[0]
                    np.testing.assert_allclose(actual, expected, atol=3e-12)

    def test_multipole_n1_edge_case(self):
        rho_up = np.array([[[1.0, 0.0], [0.0, 0.0]]], dtype=complex)
        out = multipole_qmc(rho_up, avg_spatial=True)
        self.assertEqual(out.shape, (1, 6))
        self.assertTrue(np.isfinite(out).all())

    def test_ground_state_so5_isotropy_in_ed(self):
        for n, g in ((2, 1.0), (3, 1.0), (5, 0.8642902899515241)):
            with self.subTest(n=n):
                states, h = hamiltonian(n, g)
                vals, vecs = np.linalg.eigh(h.toarray())
                mp = multipole_ed(states, vecs[:, 0], n)
                for ell in range(3):
                    self.assertAlmostEqual(mp[f"s{ell}_para"], mp[f"s{ell}_perp"], places=11)
                    self.assertAlmostEqual(mp[f"s{ell}_iso"], mp[f"s{ell}_para"], places=11)
                self.assertAlmostEqual(mp["so5_anisotropy"], 0.0, places=11)

    def test_summarize_multipoles(self):
        rng = np.random.default_rng(42)
        base = np.array([1.4, 0.2, 0.05, 1.2, 0.18, 0.04])
        samples = base[None, None, :] + 0.01 * rng.normal(size=(5, 6, 6))
        summary = summarize_multipoles(samples)
        self.assertEqual(summary["r_iso_status"], "ok")
        self.assertGreater(summary["so5_anisotropy"], 0.0)
        self.assertIsNotNone(summary["r20_iso_se"])


if __name__ == "__main__":
    unittest.main()
