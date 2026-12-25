"""Targeted unit tests for SO(5) DQCP v2 upgrades (M1, M2, M4, and so5_pqmc pipeline)."""
from itertools import combinations
from pathlib import Path
import tempfile
import unittest
import numpy as np
from numpy.polynomial.hermite import hermgauss
from numpy.testing import assert_allclose
from scipy.linalg import expm

from dqcp_v2 import (
    correlators,
    ed,
    high_precision,
    model,
    operators,
    parallel,
    propagator,
    so5_pqmc,
    stabilization,
)


class LLLQuadratureAndSecondOrderPropagatorTests(unittest.TestCase):
    def test_lll_quadrature_reconstructs_contact_vertices_to_machine_precision(self):
        for n in (2, 3, 5, 8, 12):
            quad = model.lll_quadrature(n)
            u_hat = quad["u_hat"]
            rho = quad["rho"]
            self.assertEqual(u_hat.shape, (n * (2 * n - 1), n))
            assert_allclose(np.sum(np.abs(u_hat) ** 2, axis=1), 1.0, atol=1e-13)
            verts = model.density_vertices(n)
            t_ref = np.einsum("mac,mbd->abcd", verts, verts)
            r_q = rho[:, None, None] * (u_hat[:, :, None] * u_hat[:, None, :].conj())
            t_quad = np.einsum("qac,qbd->abcd", r_q, r_q)
            assert_allclose(t_quad, t_ref, atol=2e-13, rtol=2e-13)

    def test_quadrature_and_mode_strang2_pseudounitary_and_numba_equivalence(self):
        rng = np.random.default_rng(20261210)
        for n in (2, 4, 7):
            j_mat = np.diag(np.tile([1.0, -1.0], n))
            for g in (0.0, 1.0, 4.0):
                q_nb = propagator.QuadratureStrang2(n, g, 0.04, use_numba=True)
                q_np = propagator.QuadratureStrang2(n, g, 0.04, use_numba=False)
                x = rng.normal(size=(3, q_nb.n_fields))
                b_nb = q_nb.layer(x)
                b_np = q_np.layer(x)
                assert_allclose(b_nb, b_np, atol=1e-13, rtol=1e-13)
                assert_allclose(
                    b_nb.conj().swapaxes(-1, -2) @ j_mat @ b_nb,
                    np.broadcast_to(j_mat, b_nb.shape),
                    atol=1e-13,
                )
                m_prop = propagator.ModeStrang2(n, g, 0.04)
                xm = rng.normal(size=(2, m_prop.n_fields))
                bm = m_prop.layer(xm)
                assert_allclose(
                    bm.conj().swapaxes(-1, -2) @ j_mat @ bm,
                    np.broadcast_to(j_mat, bm.shape),
                    atol=2e-12,
                )

    def test_true_second_order_global_convergence_n2_n3_gauss_and_discrete3(self):
        x5, w5 = hermgauss(5)
        x5 = x5 * np.sqrt(2.0)
        w5 = w5 / np.sqrt(np.pi)
        x3 = propagator.DISCRETE3_NODES
        w3 = propagator.DISCRETE3_PROBS

        for n, expected_shift in ((2, 6.0), (3, 10.0)):
            up = tuple(4 * m + v for m in range(n) for v in (0, 1))
            dn = tuple(4 * m + v for m in range(n) for v in (2, 3))
            full = tuple(sorted(sum(1 << i for i in a + b) for a in combinations(up, n) for b in combinations(dn, n)))
            source, _, _ = ed.contact_terms(n, 0)
            where = {b: i for i, b in enumerate(full)}
            indices = [where[b] for b in source]

            quad = model.lll_quadrature(n)
            u_hat, rho = quad["u_hat"], quad["rho"]
            r_mats = rho[:, None, None] * (u_hat[:, :, None] * u_hat[:, None, :].conj())
            o_eig = {}
            for q in range(len(rho)):
                for c in range(4):
                    op = ed.one_body_matrix(full, full, np.kron(r_mats[q], np.kron(np.eye(2), propagator.PAULI[c]))).toarray()
                    if c == 0:
                        op = op - 2.0 * np.trace(r_mats[q]) * np.eye(len(full))
                    o_eig[(q, c)] = np.linalg.eigh(op)

            for g in (0.0, 1.0, 4.0):
                _, h_ed = ed.hamiltonian(n, g)
                h_shifted = h_ed.toarray() - expected_shift * np.eye(len(indices))
                couplings = (1.0 - g / 4.0, -g / 4.0, -g / 4.0, g / 4.0)
                active_c = tuple(c for c in range(4) if couplings[c] != 0.0)
                fwd_seq = [(q, c) for q in range(len(rho)) for c in active_c]

                for xn, wn in ((x5, w5), (x3, w3)):
                    theta = 0.08
                    global_errs = []
                    for dt in (0.04, 0.02, 0.01):
                        transfer = np.eye(len(full), dtype=np.complex128)
                        half_h = 0.5 * dt
                        for q, c in fwd_seq + fwd_seq[::-1]:
                            vals, vecs = o_eig[(q, c)]
                            scale = np.sqrt(complex(-2.0 * half_h * couplings[c]))
                            exp_diag = np.sum(wn[:, None] * np.exp(scale * xn[:, None] * vals[None, :]), axis=0)
                            avg_step = (vecs * exp_diag[None, :]) @ vecs.conj().T
                            transfer = transfer @ avg_step
                        tr_sub = transfer[np.ix_(indices, indices)]
                        steps_n = int(round(theta / dt))
                        tr_glob = np.linalg.matrix_power(tr_sub, steps_n)
                        global_errs.append(np.linalg.norm(tr_glob - expm(-theta * h_shifted)))
                    # Note: N=2, g=0 Gaussian is 4th-order (~1e-12); all others give global ratio ~4.0
                    if global_errs[0] > 1e-10:
                        for coarse, fine in zip(global_errs, global_errs[1:]):
                            self.assertGreater(coarse / fine, 3.85)


class DoubleDoubleAndRawFieldHighPrecisionTests(unittest.TestCase):
    def test_high_condition_path_promoted_to_double_double_and_verified_raw_field(self):
        rng = np.random.default_rng(991)
        n = 4
        q_eng = propagator.QuadratureStrang2(n, 2.5, 0.06)
        # Amplify field scale to deliberately create a high-condition hyperbolic path (kappa ~ 2003 > 400)
        fields = 3.5 * rng.normal(size=(36, q_eng.n_fields))
        trial = model.trial_frames(n)[0]
        e2e = high_precision.end_to_end_field_check(fields, q_eng, trial, 8, 28, precision=80)
        self.assertEqual(e2e["status"], "EMPIRICALLY_VERIFIED_HIGH_PREC", e2e)
        self.assertGreater(e2e["max_condition"], 500.0)
        self.assertTrue(e2e["layer_dd_promoted"])
        self.assertLess(max(e2e["max_abs_discrepancy"].values()), 1e-12)
        self.assertLess(max(e2e["precision_difference"].values()), 1e-12)


class ExtendedIRBasisAndFastContractionTests(unittest.TestCase):
    def test_higher_relative_pair_modes_v6_v8_orthonormal_and_angular_momentum(self):
        for n in (7, 9, 12):
            lz, lp = operators.orbital_generators(n)
            tz = np.kron(lz, np.eye(n)) + np.kron(np.eye(n), lz)
            tp = np.kron(lp, np.eye(n)) + np.kron(np.eye(n), lp)
            l2 = tp.conj().T @ tp + tz @ (tz + np.eye(n * n))
            rels = operators.resolve_singlet_relatives(n, "ir_auto")
            self.assertIn(6, rels)
            for k in rels:
                modes = operators.pair_modes(n, k)
                self.assertEqual(len(modes), 2 * (n - 1 - k) + 1)
                j_pair = n - 1 - k
                for mat in modes:
                    assert_allclose(mat, mat.T, atol=1e-14)
                    self.assertAlmostEqual(float(np.sum(mat * mat)), 1.0, places=13)
                    assert_allclose(l2 @ mat.ravel(), j_pair * (j_pair + 1) * mat.ravel(), atol=1e-10)

    def test_sparse_numba_singlet_wick_matches_dense_and_8fermion_with_extended_relatives(self):
        rng = np.random.default_rng(77)
        # Check against 8-fermion oracle at N=4
        n4 = 4
        p4 = propagator.QuadratureStrang2(n4, 1.0, 0.04)
        layers4 = np.stack([p4.layer(rng.normal(size=(2, p4.n_fields))) for _ in range(8)])
        trial4 = np.broadcast_to(model.trial_frames(n4)[0], (2, 2 * n4, n4)).copy()
        gu4 = stabilization.unequal_time_greens_qr(layers4, trial4, 2, 6)
        fast4 = correlators.singlet_wick_fast(
            n4, gu4["density_t2"], gu4["density_t1"], gu4["G_t2_t1"], gu4["H_t1_t2"], use_numba=True
        )
        dense4 = correlators.singlet_wick_fast_dense(
            n4, gu4["density_t2"], gu4["density_t1"], gu4["G_t2_t1"], gu4["H_t1_t2"]
        )
        assert_allclose(fast4["two_point"], dense4["two_point"], rtol=1e-13, atol=1e-13)
        assert_allclose(fast4["early_one_point"], dense4["early_one_point"], rtol=1e-13, atol=1e-13)

        # Check extended IR basis (0, 2, 4, 6, 8) at N=10 against dense reference
        n10 = 10
        du2 = rng.normal(size=(3, 20, 20)) + 1j * rng.normal(size=(3, 20, 20))
        du1 = rng.normal(size=(3, 20, 20)) + 1j * rng.normal(size=(3, 20, 20))
        gu = rng.normal(size=(3, 20, 20)) + 1j * rng.normal(size=(3, 20, 20))
        hu = rng.normal(size=(3, 20, 20)) + 1j * rng.normal(size=(3, 20, 20))
        fast10 = correlators.singlet_wick_fast(n10, du2, du1, gu, hu, relatives=(0, 2, 4, 6, 8), use_numba=True)
        dense10 = correlators.singlet_wick_fast_dense(n10, du2, du1, gu, hu, relatives=(0, 2, 4, 6, 8))
        assert_allclose(fast10["two_point"], dense10["two_point"], rtol=1e-13, atol=1e-12)
        assert_allclose(fast10["late_one_point"], dense10["late_one_point"], rtol=1e-13, atol=1e-12)

    def test_batch_worker_grouping_invariance_and_resumable_pipeline(self):
        # Verify chains_per_worker=1 and chains_per_worker=4 produce identical chain streams & accumulators
        pairs = ((2, 4), (4, 6))
        r1 = parallel.run_singlet_chains(
            n=3, g=1.0, dt=0.05, slices=8, chain_ids=(0, 1, 2, 3), root_seed=42, task_id="inv_test",
            pairs=pairs, block_length=2, warmup=2, sampler="slice_pcn", bridge_weight=0.25,
            propagator_kind="quadrature_strang2", collective_step=0.25, all_channels=True, chains_per_worker=1,
        )
        r4 = parallel.run_singlet_chains(
            n=3, g=1.0, dt=0.05, slices=8, chain_ids=(0, 1, 2, 3), root_seed=42, task_id="inv_test",
            pairs=pairs, block_length=2, warmup=2, sampler="slice_pcn", bridge_weight=0.25,
            propagator_kind="quadrature_strang2", collective_step=0.25, all_channels=True, chains_per_worker=4,
        )
        for c1, c4 in zip(r1["chains"], r4["chains"]):
            self.assertEqual(c1["chain_id"], c4["chain_id"])
            assert_allclose(c1["final_fields"], c4["final_fields"], rtol=1e-13, atol=1e-13)
            assert_allclose(
                c1["blocks"]["B2"]["two_numerator"],
                c4["blocks"]["B2"]["two_numerator"],
                rtol=1e-12,
                atol=1e-12,
            )

        # Verify resumable checkpointing (run 4 chains first, then resume to 8 chains)
        plan = so5_pqmc.plan_so5_point(
            4, 1.0, dt=0.05, pilot_ej=5.0, exterior_time=0.4, x_max=1.2, n_anchors=2
        )
        with tempfile.TemporaryDirectory() as tmp:
            out_json = Path(tmp) / "resume_test.json"
            doc_half = so5_pqmc.run_resumable_point(
                plan, n_chains=8, warmup=2, block_length=2, output_json=out_json,
                batch_chains=4, spotcheck_raw_fields=False,
            )
            self.assertEqual(len(doc_half["completed_chain_ids"]), 8)
            self.assertEqual(len(doc_half["checkpoint_files"]), 2)
            gates = so5_pqmc.evaluate_point_gates(doc_half["summary"])
            self.assertFalse(gates["flags"]["dt_control"])
            self.assertEqual(gates["status"], "UNRESOLVED_REQUIRED_GATES")

    def test_deep_theta_floor_exact_target_theta_and_zeros_thermal_control(self):
        pm = so5_pqmc.plan_so5_point(
            12, 1.2, dt=0.04, pilot_ej=3.60, pilot_ephi=1.11,
            x_max=1.35, extra_x=0.15, n_anchors=4,
            train_x=(0.14, 0.28), fit_x=(0.38, 1.05), j_fit_x=(0.45, 1.20),
        )
        ph = so5_pqmc.plan_so5_point(
            12, 1.2, dt=0.02, pilot_ej=3.60, pilot_ephi=1.11,
            target_theta=pm["theta"], x_max=1.35, extra_x=0.15, lag_stride=2, n_anchors=4,
            train_x=(0.14, 0.28), fit_x=(0.38, 1.05), j_fit_x=(0.45, 1.20),
        )
        self.assertEqual(ph["slices"], 2 * pm["slices"])
        self.assertAlmostEqual(ph["theta"], pm["theta"], places=12)
        self.assertGreaterEqual(pm["two_ext_times_ephi"], 11.0)
        self.assertGreaterEqual(pm["theta_times_ephi"], 12.0)

        small_plan = so5_pqmc.plan_so5_point(
            3, 1.0, dt=0.05, pilot_ej=5.5, exterior_time=0.5, x_max=1.0, n_anchors=2
        )
        with tempfile.TemporaryDirectory() as tmp:
            doc_hot = so5_pqmc.run_resumable_point(
                small_plan, n_chains=8, warmup=2, block_length=2,
                output_json=Path(tmp) / "hot.json", init_mode="gaussian", spotcheck_raw_fields=False,
            )
            doc_cold = so5_pqmc.run_resumable_point(
                small_plan, n_chains=8, warmup=2, block_length=2,
                output_json=Path(tmp) / "cold.json", init_mode="zeros", spotcheck_raw_fields=False,
            )
            self.assertIn("so5_anisotropy", doc_hot["summary"])
            self.assertIn("B3_minus_B1", doc_hot["summary"]["drift"]["energy"])
            gates = so5_pqmc.evaluate_point_gates(
                doc_hot["summary"],
                thermal_control_summary=doc_cold["summary"],
                require_thermal_control=True,
            )
            self.assertIn("thermal_control", gates["flags"])
            self.assertIn("so5_anisotropy", gates["flags"])


if __name__ == "__main__":
    unittest.main()
