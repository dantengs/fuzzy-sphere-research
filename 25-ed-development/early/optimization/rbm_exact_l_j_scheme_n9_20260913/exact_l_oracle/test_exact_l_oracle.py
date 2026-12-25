#!/usr/bin/env python3

import math
import unittest
from pathlib import Path

import numpy as np

import discrete_exact_l_census as discrete_census
import dqcp_n4_oracle as n4_oracle
import exact_l_oracle as oracle


class FermionConventionTests(unittest.TestCase):
    def test_two_creation_order_has_fermion_minus_sign(self):
        forward_state, forward_sign = oracle.apply_operator_string(
            0, ((True, 0), (True, 1))
        )
        reverse_state, reverse_sign = oracle.apply_operator_string(
            0, ((True, 1), (True, 0))
        )
        self.assertEqual(forward_state, reverse_state)
        self.assertEqual(forward_sign, 1)
        self.assertEqual(reverse_sign, -1)

    def test_canonical_anticommutator(self):
        # {c_2,c_2^dagger}|state> = |state> for both occupation branches.
        for state in (0, 1 << 0, 1 << 2, (1 << 0) | (1 << 2)):
            total = 0
            for operators in (
                ((False, 2), (True, 2)),
                ((True, 2), (False, 2)),
            ):
                output, sign = oracle.apply_operator_string(state, operators)
                if sign:
                    self.assertEqual(output, state)
                    total += sign
            self.assertEqual(total, 1)


class DimensionTests(unittest.TestCase):
    def test_unrestricted_small_n_counts_match_enumeration(self):
        nm, particles = 3, 2
        counted = oracle.unrestricted_weight_dimensions(nm, particles)
        enumerated = {
            two_M: len(oracle.m_scheme_basis(nm, particles, two_M))
            for two_M in range(-4, 5, 2)
        }
        self.assertEqual(counted, {key: value for key, value in enumerated.items() if value})
        multiplicities = oracle.exact_l_multiplicities(counted)
        self.assertEqual(multiplicities, {0: 6, 2: 10, 4: 6})
        self.assertEqual(
            sum(value * (two_L + 1) for two_L, value in multiplicities.items()),
            math.comb(4 * nm, particles),
        )

    def test_q00_small_n_count_matches_brute_force(self):
        nm = 2
        counted = oracle.dqcp_q00_weight_dimensions(nm)
        brute: dict[int, int] = {}
        for state in oracle.m_scheme_basis(nm, 2 * nm):
            n0, n1, n2, n3 = oracle.state_flavour_counts(nm, state)
            if n0 == n2 and n1 == n3:
                magnetic = oracle.state_two_m(nm, state)
                brute[magnetic] = brute.get(magnetic, 0) + 1
        self.assertEqual(counted, brute)

    def test_registered_n6_q00_m0_dimension(self):
        self.assertEqual(oracle.dqcp_q00_weight_dimensions(6)[0], 23_096)

    def test_independent_q00_counters_agree(self):
        self.assertEqual(
            oracle.dqcp_q00_weight_dimensions(4),
            oracle.dqcp_q00_weight_dimensions_mode_dp(4),
        )

    def test_highest_weight_dimension_matches_weight_difference(self):
        nm, particles, two_L = 3, 2, 2
        weights = oracle.unrestricted_weight_dimensions(nm, particles)
        expected = weights[two_L] - weights.get(two_L + 2, 0)
        basis = oracle.highest_weight_basis(nm, particles, two_L)
        self.assertEqual(basis.multiplicity, expected)
        np.testing.assert_allclose(
            basis.coefficients.T @ basis.coefficients,
            np.eye(expected),
            atol=2e-13,
        )
        self.assertLess(basis.raising_residual, 2e-13)


class ScalarInteractionTests(unittest.TestCase):
    def test_normalized_pair_states(self):
        nm = 3  # j=1
        vacuum = (0,)
        # Distinct flavours: every J is Pauli-allowed.
        target_l0 = oracle.m_scheme_basis(nm, 2, 0)
        cross = oracle.operator_matrix(
            vacuum,
            target_l0,
            oracle.pair_creation_terms(nm, (0, 1), 0, 0),
        )
        self.assertAlmostEqual(float(np.vdot(cross[:, 0], cross[:, 0])), 1.0, places=13)
        # Same flavour at j=1: the antisymmetric J=1 channel is normalized.
        target_l1 = oracle.m_scheme_basis(nm, 2, 2)
        identical = oracle.operator_matrix(
            vacuum,
            target_l1,
            oracle.pair_creation_terms(nm, (0, 0), 2, 2),
        )
        self.assertAlmostEqual(
            float(np.vdot(identical[:, 0], identical[:, 0])), 1.0, places=13
        )
        # The symmetric J=0 orbital channel is forbidden for identical flavour.
        forbidden = oracle.operator_matrix(
            vacuum,
            target_l0,
            oracle.pair_creation_terms(nm, (0, 0), 0, 0),
        )
        self.assertLess(float(np.linalg.norm(forbidden)), 2e-14)

    def test_pair_transfer_adjoint_hermiticity_and_particle_number(self):
        nm, particles, two_M, two_J = 3, 2, 0, 2
        basis, transfer = oracle.scalar_pair_transfer_matrix(
            nm, particles, two_M, (0, 1), (2, 3), two_J
        )
        reverse_basis, reverse = oracle.scalar_pair_transfer_matrix(
            nm, particles, two_M, (2, 3), (0, 1), two_J
        )
        self.assertEqual(basis, reverse_basis)
        np.testing.assert_allclose(transfer.T, reverse, atol=2e-13)
        hermitian = transfer + reverse
        np.testing.assert_allclose(hermitian, hermitian.T, atol=2e-13)
        self.assertTrue(all(state.bit_count() == particles for state in basis))

    def test_rotational_scalar_commutes_with_raising(self):
        nm, particles, two_J = 3, 2, 2
        basis0, basis1, raising = oracle.raising_matrix(nm, particles, 0)
        h_basis0, transfer0 = oracle.scalar_pair_transfer_matrix(
            nm, particles, 0, (0, 1), (2, 3), two_J
        )
        h_basis1, transfer1 = oracle.scalar_pair_transfer_matrix(
            nm, particles, 2, (0, 1), (2, 3), two_J
        )
        self.assertEqual(basis0, h_basis0)
        self.assertEqual(basis1, h_basis1)
        self.assertLess(float(np.linalg.norm(transfer1 @ raising - raising @ transfer0)), 3e-13)

    def test_exact_l_spectrum_matches_independent_l2_projection(self):
        nm, particles, two_L = 3, 2, 2
        highest = oracle.highest_weight_basis(nm, particles, two_L)
        states, projector_h = oracle.scalar_pair_projector_matrix(
            nm, particles, two_L, two_L
        )
        self.assertEqual(states, highest.states)
        coupled_h = oracle.project_to_exact_l(projector_h, highest)

        l2_states, l2_vectors = oracle.l2_selected_basis(nm, particles, two_L)
        self.assertEqual(states, l2_states)
        independently_projected = l2_vectors.T @ projector_h @ l2_vectors

        coupled_spectrum = np.linalg.eigvalsh(coupled_h)
        independent_spectrum = np.linalg.eigvalsh(independently_projected)
        np.testing.assert_allclose(coupled_spectrum, independent_spectrum, atol=3e-13)
        np.testing.assert_allclose(coupled_spectrum, np.ones(10), atol=3e-13)
        np.testing.assert_allclose(projector_h, projector_h.T, atol=2e-13)


class PreflightTests(unittest.TestCase):
    def test_preflight_is_explicitly_not_a_backend(self):
        payload = oracle.build_preflight(3)
        self.assertFalse(payload["backend_ready"])
        self.assertTrue(payload["benefit_evidence_ready"])
        self.assertTrue(payload["independent_counter_agreement"])
        self.assertEqual(
            payload["all_M_dimension"], payload["multiplet_reconstruction_dimension"]
        )
        self.assertIn("GetDenIntTerms+GetPairIntTerms", payload["missing_invariant"])

    def test_n9_registered_discrete_sector_is_not_mixed_with_q00_exact_l(self):
        payload = oracle.build_preflight(9)
        self.assertEqual(payload["registered_discrete_sector_1_M0_dimension"], 942_277)
        self.assertFalse(payload["discrete_sector_comparison_valid_in_this_artifact"])
        self.assertEqual(
            payload["discrete_exact_L_companion_artifact"],
            "discrete_exact_l_census_n9.json",
        )
        self.assertIn("companion", payload["discrete_sector_warning"])

    def test_n9_discrete_exact_l_census_and_twenty_sector_reconstruction(self):
        payload = discrete_census.build_discrete_census(9)
        self.assertEqual(payload["target"]["dimension"], 14_238)
        self.assertTrue(payload["target"]["agreement"])
        self.assertTrue(payload["all_group_traces_agree"])
        self.assertTrue(payload["all_registered_m_scheme_sectors_reconstructed"])
        self.assertEqual(payload["q00_M0_dimension"], 29_549_824)
        self.assertEqual(payload["discrete_weighted_M0_reconstruction"], 29_549_824)
        rows = payload["current_m_scheme_sectors"]
        self.assertEqual(len(rows), 20)
        self.assertEqual(
            tuple(row["reconstructed_m_scheme_dimension"] for row in rows),
            discrete_census.KNOWN_N9_SECTOR_DIMENSIONS,
        )
        self.assertTrue(all(row["agreement"] for row in rows))
        self.assertFalse(payload["backend_ready"])


class FullDQCPN4OracleTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result = n4_oracle.build_n4_oracle()

    def test_literal_python_terms_equal_exported_fuzzified_terms(self):
        payload = self.result.payload
        self.assertEqual(payload["fuzzified_version"], "1.3.0")
        for component in ("Hden", "Hpair"):
            gate = payload["termwise_fuzzified_equivalence"][component]
            self.assertTrue(gate["accepted"])
            self.assertTrue(gate["key_sets_equal"])
            self.assertLess(gate["max_coefficient_error"], 2e-14)

    def test_full_model_pair_identity_rotation_and_hermiticity_gates(self):
        payload = self.result.payload
        self.assertEqual(payload["m_scheme_M0_dimension"], 286)
        self.assertEqual(payload["m_scheme_M1_dimension"], 260)
        self.assertEqual(payload["exact_L0_dimension"], 26)
        self.assertEqual(payload["expected_exact_L0_from_weight_difference"], 26)
        for gate_name in (
            "pair_channel_model_identity",
            "hermiticity",
            "rotation",
            "complex_probe_hermiticity",
        ):
            self.assertTrue(
                all(gate["accepted"] for gate in payload[gate_name].values()), gate_name
            )
        self.assertTrue(payload["particle_number_and_cartan_preserved"])
        self.assertEqual(payload["individual_flavour_occupancy_change_edges"]["Hden"], 0)
        self.assertGreater(payload["individual_flavour_occupancy_change_edges"]["Hpair"], 0)
        self.assertFalse(payload["backend_ready"])

    def test_exact_l_spectra_match_independent_l2_nullspace(self):
        states, _, raising = n4_oracle.fe_raising_matrix(4, 8, 0)
        l2 = raising.T @ raising
        values, vectors = np.linalg.eigh(l2)
        selected = vectors[:, np.abs(values) < 2e-10]
        self.assertEqual(selected.shape[1], 26)
        exported, _ = n4_oracle.load_exported_fuzzified_terms(
            Path(n4_oracle.__file__).with_name("fuzzified_n4_terms.tsv")
        )
        matrix_states, matrices = n4_oracle.matrices_from_terms(4, 8, 0, 0, 0, exported)
        self.assertEqual(states, matrix_states)
        for name, projected in (
            ("Hden", self.result.projected_hden),
            ("Hpair", self.result.projected_hpair),
        ):
            independent = selected.T @ matrices[name] @ selected
            np.testing.assert_allclose(
                np.linalg.eigvalsh(projected),
                np.linalg.eigvalsh(independent),
                atol=2e-12,
            )


if __name__ == "__main__":
    unittest.main()
