"""N=4 acceptance tests for the reduced FuzzifiED Sp(2) Casimir."""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import so5_casimir as so5


class SO5CasimirN4Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.result = so5.build_n4_so5()
        cls.target = cls.result.so5_blocks[(1, "W+++")]

    def test_authoritative_mode_order_and_term_count(self) -> None:
        self.assertEqual(so5.fe_mode(4, 0, 0), 0)
        self.assertEqual(so5.fe_mode(4, 3, 0), 3)
        self.assertEqual(so5.fe_mode(4, 0, 1), 4)
        self.assertEqual(len(so5.fuzzified_sp_casimir_terms(4)), 2 * 4 * 4 * 4 * 4)

    def test_theoretical_normalization(self) -> None:
        self.assertEqual(so5.sp4_casimir(0, 0), 0.0)
        self.assertEqual(so5.sp4_casimir(1, 0), 1.25)  # spinor 4
        self.assertEqual(so5.sp4_casimir(0, 1), 2.0)   # vector 5
        self.assertEqual(so5.sp4_casimir(2, 0), 3.0)   # adjoint 10
        self.assertEqual(so5.sp4_casimir(0, 2), 5.0)   # rank-two ST 14

        one_particle = so5.global_fock_casimir(
            1, tuple(1 << flavour for flavour in range(4))
        )
        self.assertTrue(np.allclose(np.linalg.eigvalsh(one_particle), 1.25, atol=1e-12))
        two_particle_states = tuple(
            (1 << first) | (1 << second)
            for first in range(4)
            for second in range(first + 1, 4)
        )
        self.assertTrue(
            np.allclose(
                np.linalg.eigvalsh(so5.global_fock_casimir(1, two_particle_states)),
                (0.0, 2.0, 2.0, 2.0, 2.0, 2.0),
                atol=1e-12,
            )
        )

    def test_exact_l_casimir_is_hermitian_and_theoretical(self) -> None:
        c2 = self.result.exact_l.casimir
        self.assertEqual(c2.shape, (26, 26))
        self.assertLess(np.linalg.norm(c2 - c2.conj().T), 1e-12)
        self.assertEqual(sum(space.multiplicity for space in self.result.exact_l.eigenspaces), 26)
        self.assertEqual(
            [(space.c2, space.multiplicity) for space in self.result.exact_l.eigenspaces],
            [(0.0, 4), (2.0, 3), (3.0, 2), (5.0, 6),
             (6.0, 3), (8.0, 3), (9.0, 2), (14.0, 3)],
        )
        for space in self.result.exact_l.eigenspaces:
            self.assertTrue(space.theory_candidates, f"unmatched C2={space.raw_c2}")
            self.assertLess(abs(space.raw_c2 - space.c2), 2e-10)
            projector = space.projector
            self.assertLess(np.linalg.norm(projector - projector.conj().T), 1e-12)
            self.assertLess(np.linalg.norm(projector @ projector - projector), 2e-12)
        resolution = sum(
            (space.projector for space in self.result.exact_l.eigenspaces),
            np.zeros_like(c2),
        )
        self.assertLess(np.linalg.norm(resolution - np.eye(26)), 3e-12)

    def test_casimir_commutes_with_exact_l_components(self) -> None:
        for name, hamiltonian in self.result.exact_l.components.items():
            absolute, relative = so5.commutator_errors(
                self.result.exact_l.casimir, hamiltonian
            )
            self.assertLess(absolute, 1e-11, name)
            self.assertLess(relative, 1e-12, name)

    def test_every_compact_block_resolves_into_c2_projectors(self) -> None:
        for key, block in self.result.so5_blocks.items():
            compact_rank = self.result.compact_blocks[key].isometry.shape[1]
            self.assertEqual(block.dimension, compact_rank)
            self.assertEqual(sum(space.multiplicity for space in block.eigenspaces), compact_rank)
            for name, hamiltonian in block.components.items():
                absolute, relative = so5.commutator_errors(block.casimir, hamiltonian)
                self.assertLess(absolute, 1e-11, (key, name))
                self.assertLess(relative, 1e-12, (key, name))

    def test_target_true_spectrum_is_partitioned_by_c2(self) -> None:
        self.assertEqual(self.target.dimension, 9)
        self.assertEqual(
            [(space.c2, space.multiplicity) for space in self.target.eigenspaces],
            [(0.0, 3), (5.0, 3), (8.0, 1), (14.0, 2)],
        )
        levels = so5.hamiltonian_levels_by_c2(
            self.target, {"Hden": 1.0, "Hpair": -0.915}
        )
        self.assertEqual(len(levels), 9)
        direct = np.linalg.eigvalsh(
            self.target.components["Hden"] - 0.915 * self.target.components["Hpair"]
        )
        self.assertTrue(
            np.allclose(
                np.array(sorted(level.energy for level in levels)), direct, atol=2e-11
            )
        )
        self.assertTrue(all(level.c2 in {space.c2 for space in self.target.eigenspaces} for level in levels))
        expected_energies = np.array(
            (
                4.480491492452,
                8.065163648897,
                11.712451553489,
                13.616422577151,
                14.0,
                14.0,
                15.280913773953,
                16.2785,
                21.364556954059,
            )
        )
        expected_c2 = (0.0, 5.0, 0.0, 5.0, 14.0, 14.0, 5.0, 8.0, 0.0)
        self.assertTrue(
            np.allclose([level.energy for level in levels], expected_energies, atol=2e-11)
        )
        self.assertEqual(tuple(level.c2 for level in levels), expected_c2)

    def test_adapter_accepts_identity_and_composed_isometries(self) -> None:
        identity = np.eye(self.result.exact_l.dimension)
        copied = so5.reduce_so5(
            self.result.exact_l.casimir, self.result.exact_l.components, identity
        )
        self.assertTrue(np.allclose(copied.casimir, self.result.exact_l.casimir, atol=1e-12))
        q = self.result.compact_blocks[(1, "W+++")].isometry
        adapted = so5.reduce_so5(
            self.result.exact_l.casimir, self.result.exact_l.components, q
        )
        self.assertTrue(np.allclose(adapted.casimir, self.target.casimir, atol=1e-12))


if __name__ == "__main__":
    unittest.main()
