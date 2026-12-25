"""N=4 acceptance tests for the compact C x D8 exact-L bridge."""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import compact_cd8 as compact


class CompactCD8N4Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.representation, cls.components, cls.blocks = compact.build_n4_compact_cd8()

    def test_weighted_rows_reconstruct_exact_l0_dimension(self) -> None:
        self.assertEqual(self.representation.dimension, 26)
        reconstructed = sum(
            compact._row(row).irrep_dimension * block.isometry.shape[1]
            for (_c, row), block in self.blocks.items()
        )
        self.assertEqual(reconstructed, 26)
        self.assertEqual(self.blocks[(1, "W+++")].isometry.shape[1], 9)

    def test_generator_and_projector_gates(self) -> None:
        identity = np.eye(self.representation.dimension)
        generators = (
            self.representation.c,
            self.representation.x1,
            self.representation.x2,
            self.representation.x,
        )
        for matrix in generators:
            self.assertLess(np.linalg.norm(matrix - matrix.T), 1e-12)
            self.assertLess(np.linalg.norm(matrix @ matrix - identity), 1e-12)
        self.assertLess(np.linalg.norm(self.representation.c @ self.representation.x1 - self.representation.x1 @ self.representation.c), 1e-12)
        self.assertLess(np.linalg.norm(self.representation.x1 @ self.representation.x2 - self.representation.x2 @ self.representation.x1), 1e-12)
        self.assertLess(np.linalg.norm(self.representation.x @ self.representation.x1 @ self.representation.x - self.representation.x2), 1e-12)

        for block in self.blocks.values():
            projector = block.projector
            self.assertLess(np.linalg.norm(projector - projector.T), 1e-12)
            self.assertLess(np.linalg.norm(projector @ projector - projector), 1e-12)
            self.assertLess(np.linalg.norm(block.isometry.T @ block.isometry - np.eye(block.isometry.shape[1])), 1e-12)

    def test_projectors_commute_with_exact_l_hamiltonians(self) -> None:
        for name, hamiltonian in self.components.items():
            for block in self.blocks.values():
                self.assertLess(
                    np.linalg.norm(block.projector @ hamiltonian - hamiltonian @ block.projector),
                    1e-12,
                    f"{name} does not commute with {block.c_eigenvalue}, {block.d8_row}",
                )

    def test_target_spectra_are_exact_l_spectra(self) -> None:
        block = self.blocks[(1, "W+++")]
        expected_hden = np.array((14.0, 14.0, 14.0, 14.0, 16.2, 16.2, 18.2, 18.2, 25.2))
        self.assertTrue(np.allclose(np.linalg.eigvalsh(block.hden), expected_hden, atol=1e-11))
        for name, compressed in (("Hden", block.hden), ("Hpair", block.hpair)):
            full_spectrum = np.linalg.eigvalsh(self.components[name])
            for value in np.linalg.eigvalsh(compressed):
                self.assertLess(np.min(np.abs(full_spectrum - value)), 1e-10)
            self.assertTrue(
                np.allclose(
                    compressed,
                    block.isometry.T @ self.components[name] @ block.isometry,
                    atol=1e-12,
                )
            )


if __name__ == "__main__":
    unittest.main()
