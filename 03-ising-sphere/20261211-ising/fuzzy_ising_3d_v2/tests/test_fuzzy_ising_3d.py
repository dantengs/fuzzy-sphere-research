"""Unit tests for the 4-flavor LLL fuzzy-sphere 3D Ising PQMC and ED package."""

from __future__ import annotations

import unittest
import numpy as np
from scipy.linalg import expm as scipy_expm
from dqcp_v2.stabilization import unequal_time_greens

from fuzzy_ising_3d_v2.analysis import summarize_equal_time_chains
from fuzzy_ising_3d_v2.ed import (
    build_hamiltonian_2layer_fock,
    build_hamiltonian_full_half_filled,
    slater_frame_to_2layer_fock,
    solve_ed_benchmark,
    two_layer_bilinear_fock,
)
from fuzzy_ising_3d_v2.model import (
    FuzzySphereIsingModel,
    hermitian_hs_orbital_matrices,
    multipole_orbital_matrices,
)
from fuzzy_ising_3d_v2.observables import (
    bilinear_moments_2layer,
    equal_time_observables,
    measure_unequal_time_spectrum,
    two_layer_bilinear_two_point,
)
from fuzzy_ising_3d_v2.propagator import FuzzyIsingPropagator, batched_expm
from fuzzy_ising_3d_v2.sampler import FuzzyIsingSliceSampler
from fuzzy_ising_3d_v2.stabilization import midpoint_state, unequal_time_greens_general_many


class TestFuzzyIsing3D(unittest.TestCase):
    def test_multipole_and_hs_operator_identities(self):
        """Verify Eq. (9) and Eq. (13) for both half-integer s (N=2,4,6) and integer s (N=3,5)."""
        for n in (2, 3, 4, 5, 6):
            labels, n_mats = multipole_orbital_matrices(n)
            _, a_mats = hermitian_hs_orbital_matrices(n)
            idx_map = {lab: idx for idx, lab in enumerate(labels)}

            # N_{0,0} = I_N / sqrt(4*pi) [Eq. (A5)]
            np.testing.assert_allclose(
                n_mats[idx_map[(0, 0)]],
                np.eye(n) / np.sqrt(4.0 * np.pi),
                atol=1e-13,
            )

            # (N_{l,m})^T = (-1)^m N_{l,-m} and Hermiticity of A_{l,m}
            for idx, (ell, m) in enumerate(labels):
                sign_m = -1.0 if ((abs(m) % 2) != 0) else 1.0
                np.testing.assert_allclose(
                    n_mats[idx].T, sign_m * n_mats[idx_map[(ell, -m)]], atol=1e-13
                )
                np.testing.assert_allclose(a_mats[idx], a_mats[idx].conj().T, atol=1e-14)

            # Exact non-commuting Fock-space operator identity at N=2, 3:
            # sum_m (n^a_{l,m})^dag n^a_{l,m} == sum_m (A^a_{l,m})^2
            if n in (2, 3):
                model = FuzzySphereIsingModel(n, h=0.212)
                z_n = np.zeros((n, n), dtype=np.complex128)
                for ell in range(n):
                    for kind in ("0", "z"):
                        lhs = 0
                        rhs = 0
                        for m in range(-ell, ell + 1):
                            nlm = model.single_layer_multipole(kind, ell, m)
                            alm_orb = a_mats[idx_map[(ell, m)]]
                            if kind == "0":
                                alm = np.block([[alm_orb, z_n], [z_n, alm_orb]])
                            else:
                                alm = np.block([[alm_orb, z_n], [z_n, -alm_orb]])
                            n_fock = two_layer_bilinear_fock(n, nlm)
                            a_fock = two_layer_bilinear_fock(n, alm)
                            lhs = lhs + (n_fock.conj().T @ n_fock)
                            rhs = rhs + (a_fock @ a_fock)
                        diff = np.max(np.abs((lhs - rhs).toarray()))
                        self.assertLess(diff, 1e-12)

    def test_full_half_filled_ground_state_is_layer_balanced(self):
        """Verify ground state of comb(4N, 2N) lies in (N1=N, N2=N) at N=2 and N=3."""
        for n in (2, 3):
            model = FuzzySphereIsingModel(n, h=0.212)
            h_sec = build_hamiltonian_2layer_fock(model).toarray()
            h_full = build_hamiltonian_full_half_filled(model).toarray()
            e0_sec = float(np.linalg.eigvalsh(h_sec)[0])
            e0_full = float(np.linalg.eigvalsh(h_full)[0])
            self.assertAlmostEqual(e0_sec, e0_full, places=12)

    def test_slater_wick_m4_energy_phase_and_z2_symmetry(self):
        """Compare 8-fermion <M^4>_X, <H>_X, and 2-layer phase against exact 400-dim Fock space."""
        rng = np.random.default_rng(20261209)
        # Include v1=0.8 case so U_2 < 0 is exercised alongside default v1=0.1
        for v1 in (0.1, 0.8):
            model = FuzzySphereIsingModel(3, h=0.212, v0=0.5564, v1=v1)
            prop = FuzzyIsingPropagator(model, dt=0.08)
            slices = 6
            fields = rng.standard_normal((2, slices, prop.n_fields))
            layers = prop.path_layers(fields)
            mid_info = midpoint_state(layers, model.trial)

            # Z_2 flip x^z -> -x^z preserves log_weight and phase_2layer identically
            flipped_layers = prop.path_layers(prop.flip_z_fields(fields))
            flipped_info = midpoint_state(flipped_layers, model.trial)
            np.testing.assert_allclose(mid_info["log_weight"], flipped_info["log_weight"], atol=1e-12)
            np.testing.assert_allclose(mid_info["phase_2layer"], flipped_info["phase_2layer"], atol=1e-12)

            # Check arbitrary general 1-body operator 4th moment as well as M^4 and H
            rand_op = rng.standard_normal((6, 6)) + 1j * rng.standard_normal((6, 6))
            rand_fock = two_layer_bilinear_fock(3, rand_op)
            mag_fock = two_layer_bilinear_fock(3, model.mag_z_layer)
            h_fock = build_hamiltonian_2layer_fock(model)

            obs = equal_time_observables(model, mid_info["density"], include_energy=True)
            rand_mom = bilinear_moments_2layer(rand_op, mid_info["density"])

            mid = slices // 2
            for c in range(2):
                q_r = model.trial.copy()
                for t in range(mid):
                    q_r = layers[t, c] @ q_r
                q_l = model.trial.copy()
                for t in range(slices - 1, mid - 1, -1):
                    q_l = layers[t, c].conj().T @ q_l

                psi_r = slater_frame_to_2layer_fock(3, q_r)
                psi_l = slater_frame_to_2layer_fock(3, q_l)
                ov_exact = complex(np.vdot(psi_l, psi_r))

                self.assertAlmostEqual(
                    float(np.log(abs(ov_exact))), float(mid_info["log_weight"][c]), places=11
                )
                np.testing.assert_allclose(
                    ov_exact / abs(ov_exact), mid_info["phase_2layer"][c], atol=1e-11
                )

                m2_ex = np.vdot(psi_l, mag_fock @ (mag_fock @ psi_r)) / ov_exact
                m4_ex = np.vdot(psi_l, mag_fock @ (mag_fock @ (mag_fock @ (mag_fock @ psi_r)))) / ov_exact
                e_ex = np.vdot(psi_l, h_fock @ psi_r) / ov_exact
                r4_ex = np.vdot(
                    psi_l, rand_fock @ (rand_fock @ (rand_fock @ (rand_fock @ psi_r)))
                ) / ov_exact

                np.testing.assert_allclose(obs["m2"][c], m2_ex, rtol=1e-11, atol=1e-11)
                np.testing.assert_allclose(obs["m4"][c], m4_ex, rtol=1e-11, atol=1e-11)
                np.testing.assert_allclose(obs["energy"][c], e_ex, rtol=1e-11, atol=1e-11)
                np.testing.assert_allclose(rand_mom["m4"][c], r4_ex, rtol=1e-11, atol=1e-11)

    def test_unequal_time_general_qr_vs_dqcp_v2_and_fock(self):
        """Verify inverse-adjoint dual unequal-time QR Greens against dqcp_v2 and exact Fock space."""
        rng = np.random.default_rng(98765)
        model = FuzzySphereIsingModel(3, h=0.212, v0=0.5564, v1=0.8)
        prop = FuzzyIsingPropagator(model, dt=0.07)
        slices = 8
        fields = rng.standard_normal((2, slices, prop.n_fields))
        layers, duals = prop.path_layers(fields, include_dual=True)

        # Verify dual_layer == (layer^{-1})^dagger
        for t in range(slices):
            for c in range(2):
                inv_dag = np.linalg.inv(layers[t, c]).conj().T
                np.testing.assert_allclose(duals[t, c], inv_dag, atol=1e-13)

        pairs = ((1, 1), (1, 5), (2, 7))
        gen = unequal_time_greens_general_many(
            layers, duals, model.trial, model.trial_perp, pairs
        )
        trial_b = np.broadcast_to(model.trial, (2, 6, 3)).copy()
        for p_idx, (t1, t2) in enumerate(pairs):
            ref = unequal_time_greens(layers, trial_b, t1, t2)
            np.testing.assert_allclose(gen["pairs"][p_idx]["G_t2_t1"], ref["G_t2_t1"], atol=1e-12)
            np.testing.assert_allclose(gen["pairs"][p_idx]["H_t1_t2"], ref["H_t1_t2"], atol=1e-12)

        # Verify 2-layer unequal-time correlators against exact Fock matrix elements
        spec_meas = measure_unequal_time_spectrum(model, layers, duals, ((2, 6),))
        t1, t2 = 2, 6
        q_r1 = model.trial.copy()
        for t in range(t1):
            q_r1 = layers[t, 0] @ q_r1
        psi_t1 = slater_frame_to_2layer_fock(3, q_r1)

        # Build 2-layer Fock propagator on interval [t1, t2) via full 1-body transformation
        u_int = np.eye(6, dtype=np.complex128)
        for t in range(t1, t2):
            u_int = layers[t, 0] @ u_int
        q_l2 = model.trial.copy()
        for t in range(slices - 1, t2 - 1, -1):
            q_l2 = layers[t, 0].conj().T @ q_l2
        psi_l2 = slater_frame_to_2layer_fock(3, q_l2)
        psi_r2 = slater_frame_to_2layer_fock(3, u_int @ q_r1)
        ov = np.vdot(psi_l2, psi_r2)

        # Check <O(t2) O(t1)> using Similarity transform: c^dag A c U = U c^dag (U^{-1} A U) c
        u_inv = np.linalg.inv(u_int)
        for o_idx, name in enumerate(spec_meas["channel_names"]):
            is_trip = name.startswith("triplet_")
            kind = "z" if "z_" in name else ("x" if "x_" in name else "0")
            ell = int(name.split("_")[-1][0])
            op_mat = model.single_layer_multipole(kind, ell, 0)
            op_t1 = two_layer_bilinear_fock(3, op_mat, layer_triplet=is_trip)
            op_t2_pulled = two_layer_bilinear_fock(
                3, u_inv @ op_mat.conj().T @ u_int, layer_triplet=is_trip
            )
            # Pull U_int across both operators to act on psi_t1, or pull late op back to t1:
            # <psi_l2| O2 U_int O1 |psi_t1> = <(U_int^dag)_Fock psi_l2 | (U_int^{-1} O2 U_int)_Fock O1 |psi_t1>
            psi_l1 = slater_frame_to_2layer_fock(3, u_int.conj().T @ q_l2)
            exact_val = np.vdot(psi_l1, op_t2_pulled @ (op_t1 @ psi_t1)) / ov
            np.testing.assert_allclose(
                spec_meas["two_point"][0, 0, o_idx], exact_val, rtol=1e-11, atol=1e-11
            )

    def test_batched_expm_and_sign_free_stability(self):
        """Verify batched_expm accuracy and absence of sign problem at N=3 (exact) and N=8."""
        rng = np.random.default_rng(13579)
        mats = rng.standard_normal((5, 8, 8)) + 1j * rng.standard_normal((5, 8, 8))
        got = batched_expm(mats)
        for i in range(5):
            np.testing.assert_allclose(got[i], scipy_expm(mats[i]), rtol=1e-13, atol=1e-13)

        # At N=3, v1=0.1, all U_l > 0 so single-layer det is strictly real (phase_2layer == +1)
        m3 = FuzzySphereIsingModel(3, h=0.212)
        self.assertTrue(np.all(m3.u_ell > 0))
        p3 = FuzzyIsingPropagator(m3, dt=0.1)
        f3 = rng.standard_normal((4, 12, p3.n_fields))
        s3 = midpoint_state(p3.path_layers(f3), m3.trial)
        np.testing.assert_allclose(s3["phase_2layer"], np.ones(4), atol=1e-12)

        # At N=8, h=0.212, check equilibrated sampler maintains Re(phase_2layer) > 0.999
        m8 = FuzzySphereIsingModel(8, h=0.212)
        p8 = FuzzyIsingPropagator(m8, dt=0.1)
        sampler = FuzzyIsingSliceSampler(p8, 20, 42, "test_n8", (0, 1, 2, 3), warmup=5)
        for _ in range(6):
            sampler.sweep()
        self.assertGreater(float(np.min(sampler.phase_2layer.real)), 0.999)

    def test_n2_pqmc_matches_exact_ed(self):
        """Verify N=2 PQMC ensemble reproduces exact 36-dim Fock ED ground-state observables."""
        model = FuzzySphereIsingModel(2, h=0.25)
        ed = solve_ed_benchmark(model)
        prop = FuzzyIsingPropagator(model, dt=0.04)
        slices = 240  # beta = 9.6
        chain_ids = tuple(range(16))
        sampler = FuzzyIsingSliceSampler(prop, slices, 2026, "n2_ed_check", chain_ids, warmup=80)
        for _ in range(80):
            sampler.sweep()

        p_sum = np.zeros(len(chain_ids), dtype=np.complex128)
        cnt = np.zeros(len(chain_ids), dtype=np.float64)
        m2_num = np.zeros(len(chain_ids), dtype=np.complex128)
        m4_num = np.zeros(len(chain_ids), dtype=np.complex128)
        nzl_num = np.zeros((len(chain_ids), model.n), dtype=np.complex128)
        e_num = np.zeros(len(chain_ids), dtype=np.complex128)

        for step in range(160):
            sampler.sweep()
            if (step % 2) == 0:
                mid = midpoint_state(sampler.layers, model.trial)
                obs = equal_time_observables(model, mid["density"], include_energy=True)
                ph = mid["phase_2layer"]
                p_sum += ph
                cnt += 1.0
                m2_num += ph * obs["m2"]
                m4_num += ph * obs["m4"]
                nzl_num += ph[:, None] * obs["nz_l0_sq"]
                e_num += ph * obs["energy"]

        summary = summarize_equal_time_chains(
            2, 0.25, p_sum, cnt, m2_num, m4_num, nzl_num, chain_energy_num=e_num
        )
        self.assertAlmostEqual(summary["energy"], ed["e0"], delta=max(0.02, 3.5 * summary["energy_err"]))
        self.assertAlmostEqual(summary["m2"], ed["m2"], delta=max(0.05, 3.5 * summary["m2_err"]))
        self.assertAlmostEqual(summary["u4"], ed["u4"], delta=max(0.03, 3.5 * summary["u4_err"]))


if __name__ == "__main__":
    unittest.main()
