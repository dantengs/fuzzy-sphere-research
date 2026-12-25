"""Same-L phase propagation tests; entirely synthetic."""
import os, sys, unittest
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from blindpd.spectrum import same_l_phase_update, checked_phase


class SameLPhaseTests(unittest.TestCase):
    def test_anchored_chain(self):
        symmetric = np.array([[0., 2., 0.], [2., 0., 3.], [0., 3., 0.]])
        truth = np.array([1., -1., 1.]); M = truth[:, None] * symmetric
        signs = np.array([1., np.nan, np.nan])
        r = same_l_phase_update(M, np.arange(3), signs, "chain", np.zeros(3), np.ones(3), np.array([1,-1,1]))
        np.testing.assert_array_equal(signs, truth)
        self.assertEqual(r["resolved"], 2); self.assertEqual(r["worst"], 0.)

    def test_contradictory_anchors_fail(self):
        M = np.array([[0., 0., 1.], [0., 0., -1.], [1., 1., 0.]])
        with self.assertRaisesRegex(ValueError, "inconsistent same-L"):
            same_l_phase_update(M, np.arange(3), np.array([1., 1., np.nan]), "contradiction",
                                np.zeros(3), np.ones(3), np.array([1,1,-1]))

    def test_unanchored_component_cannot_be_used(self):
        signs = np.array([np.nan, np.nan])
        r = same_l_phase_update(np.array([[0., 2.], [2., 0.]]), np.arange(2), signs, "unanchored",
                                np.zeros(2), np.ones(2), np.array([1,-1]))
        self.assertEqual(r["resolved"], 0); self.assertTrue(np.isnan(signs).all())
        with self.assertRaisesRegex(ValueError, "unresolved eigenvector phase"):
            checked_phase(signs, np.ones(2), "unanchored composition")

    def test_amplitude_gate_is_unchanged(self):
        signs = np.array([1., np.nan])
        same_l_phase_update(np.array([[0., 1e-8], [1e-8, 0.]]), np.arange(2), signs, "weak",
                            np.zeros(2), np.ones(2), np.array([1,-1]))

    def test_forbidden_channel_cannot_anchor_even_above_amplitude_gate(self):
        M = np.array([[0., 0., -2.], [0., 0., 1.1e-6], [2., 1.1e-6, 0.]])
        signs = np.array([1., 1., np.nan])
        same_l_phase_update(M, np.arange(3), signs, "forbidden leakage",
                            np.array([0.,5.,0.]), np.ones(3), np.array([1,-1,-1]))
        self.assertEqual(signs[2], -1.)
        # A forbidden link by itself cannot repair the missing phase.
        signs = np.array([1., np.nan])
        same_l_phase_update(np.array([[0.,2.],[2.,0.]]), np.arange(2), signs, "forbidden only",
                            np.array([0.,5.]), np.ones(2), np.array([1,-1]))
        self.assertTrue(np.isnan(signs[1]))
        self.assertTrue(np.isnan(signs[1]))


if __name__ == "__main__": unittest.main()
