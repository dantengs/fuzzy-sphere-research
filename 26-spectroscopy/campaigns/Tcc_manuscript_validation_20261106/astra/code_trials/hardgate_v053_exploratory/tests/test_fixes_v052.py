"""Synthetic failure paths only; no computed or published spectrum is read."""
import itertools
import os
import sys
import unittest
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from blindpd.spectrum import Basis, unique_block_map, checked_phase
from blindpd.tracking import gated_assignment, hungarian, assignment_ambiguous
from blindpd.harden import raw_window_status, mode_window_status, t3_mode_check, worst_window_status


class RepairTests(unittest.TestCase):
    def test_quantum_numbers_resolve_equal_energies(self):
        found = unique_block_map([1., 1.], [2, 2], [-1, 1], [1, -1],
                                 [1., 1.], [2, 2], [1, -1], [-1, 1])
        np.testing.assert_array_equal(found, [1, 0])

    def test_ambiguous_and_duplicate_identity_fail(self):
        with self.assertRaisesRegex(ValueError, "ambiguous"):
            unique_block_map([1., 1.], [2, 2], [1, 1], [1, 1], [1.], [2], [1], [1])
        with self.assertRaisesRegex(ValueError, "one-to-one"):
            unique_block_map([1.], [2], [1], [1], [1., 1.], [2, 2], [1, 1], [1, 1])

    def test_unknown_phase_cannot_enter_coherent_maps(self):
        b = Basis.__new__(Basis)
        b.key = "synthetic"; b.n = 2; b.to_blk = np.array([0, 1]); b.sign = np.array([1., np.nan])
        for method in (b.from_block, lambda x: b.to_block(x, 2)):
            with self.assertRaisesRegex(ValueError, "unresolved eigenvector phase"):
                method(np.array([[0.], [1.]]))
            np.testing.assert_array_equal(method(np.array([[1.], [0.]])), [[1.], [0.]])
        b.sign[:] = [1., -1.]
        v = np.array([0.2, 0.8])
        np.testing.assert_array_equal(b.to_block(b.from_block(v), 2), v)

    def test_failed_variant_is_never_stable(self):
        self.assertEqual(raw_window_status(["same", "variant_failed"]), "window_incomplete")
        self.assertEqual(raw_window_status(["variant_failed", "variant_failed"]), "window_incomplete")
        self.assertEqual(raw_window_status(["changed", "variant_failed"]), "window_unstable")
        self.assertEqual(raw_window_status(["same", "outside_shrunk_domain"]), "window_stable")
        m = dict(vec=np.array([1.]), Delta=1.)
        good = t3_mode_check(m, [m], "guarded_sector_present", 0.9)
        fail = t3_mode_check(m, [], "variant_failed", 0.9)
        self.assertEqual(mode_window_status(pd.DataFrame([good, fail])), "window_incomplete")
        self.assertEqual(mode_window_status(pd.DataFrame([fail, fail])), "window_incomplete")
        self.assertEqual(worst_window_status(["window_stable", "window_incomplete"]), "window_incomplete")

    def test_gate_precedes_assignment(self):
        C = np.array([[0., .29], [.29, .31]])
        old = [(i, j) for i, j in hungarian(C) if C[i, j] <= .3]
        self.assertEqual(len(old), 1)
        self.assertEqual(set(gated_assignment(C, .3)), {(0, 1), (1, 0)})
        self.assertFalse(any(assignment_ambiguous(C, gated_assignment(C, .3), i, j, .3, .05)
                             for i, j in gated_assignment(C, .3)))

    def test_gated_assignment_matches_exhaustive_small_cases(self):
        rng = np.random.default_rng(52)
        for n, m in ((1, 3), (3, 1), (2, 3), (3, 2), (3, 3)):
            for _ in range(20):
                C = rng.uniform(0, .6, (n, m))
                candidates = []
                for choices in itertools.product(range(-1, m), repeat=n):
                    used = [j for j in choices if j >= 0]
                    if len(set(used)) != len(used):
                        continue
                    if any(j >= 0 and C[i, j] > .3 for i, j in enumerate(choices)):
                        continue
                    candidates.append((-len(used), sum(C[i, j] for i, j in enumerate(choices) if j >= 0)))
                optimum = min(candidates)
                found = gated_assignment(C, .3)
                self.assertEqual(-len(found), optimum[0])
                self.assertAlmostEqual(sum(C[i, j] for i, j in found), optimum[1])


if __name__ == "__main__":
    unittest.main()
