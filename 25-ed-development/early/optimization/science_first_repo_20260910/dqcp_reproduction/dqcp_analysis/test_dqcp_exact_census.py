#!/usr/bin/env python3

import importlib.util
import json
import sys
import unittest
from pathlib import Path


HERE = Path(__file__).resolve().parent
MODULE_PATH = HERE / "dqcp_exact_census.py"
REFERENCE_PATH = HERE / "dqcp_exact_census_reference_v1.json"
SPEC = importlib.util.spec_from_file_location("dqcp_exact_census", MODULE_PATH)
assert SPEC and SPEC.loader
census = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = census
SPEC.loader.exec_module(census)


class ExactCensusTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.reference = census.load_reference(REFERENCE_PATH)

    def test_parity(self):
        self.assertEqual([census.parity(value) for value in (0, 1, 3, 7, 0x123456789ABC)], [0, 1, 0, 1, 0])

    def test_transform_composition_matches_sequential_action(self):
        for nm in (4, 5):
            generators = census.dqcp_generators(nm)
            for left in range(len(generators)):
                for right in range(len(generators)):
                    combined = census.compose(generators[left], generators[right])
                    for bits in (0, 1, 3, (1 << (2 * nm)) - 1, (1 << (4 * nm)) - 1):
                        middle, phase_right = census.transform_config_phase(generators[right], bits)
                        final, phase_left = census.transform_config_phase(generators[left], middle)
                        actual, phase_combined = census.transform_config_phase(combined, bits)
                        self.assertEqual(actual, final)
                        self.assertEqual(phase_combined, phase_left * phase_right)

    def test_particle_hole_phase_polynomials_are_independent_and_equal(self):
        nm = 6
        weights = census.mode_weights(nm)
        generators = census.dqcp_generators(nm)
        for mask in range(1, 32, 2):
            transform = census.group_transform(generators, mask)
            patterns = census.particle_hole_patterns(transform, weights)
            if patterns is None:
                continue
            base_bits, _deltas, variables = patterns
            cycles = census.permutation_cycles(transform.perm)
            cycle_masks = tuple(sum(1 << mode for mode in cycle) for cycle in cycles)
            sampled = census.phase_polynomial_sampled(transform, base_bits, cycle_masks)
            analytic = census.phase_polynomial_analytic(transform, base_bits, variables)
            self.assertEqual(sampled, analytic)

    def test_exact_registered_sector_regression_n6_n10(self):
        expected = {
            6: (17_352, 2_922),
            7: (178_500, 29_692),
            8: (1_945_925, 324_756),
            9: (22_163_210, 3_693_307),
            10: (261_354_458, 43_565_189),
        }
        for nm, (pair_sum, largest_pair) in expected.items():
            with self.subTest(nm=nm):
                result = census.compute_census(nm, self.reference)
                self.assertTrue(result["summary"]["all_group_traces_agree"])
                self.assertTrue(result["summary"]["registered_sector_reference_checked"])
                self.assertEqual(result["summary"]["ten_pair_dimension_sum"], pair_sum)
                self.assertEqual(result["summary"]["largest_pair_dimension"], largest_pair)

    def test_publication_payload_is_complete_and_serializable(self):
        result = census.compute_census(6, self.reference)
        self.assertEqual(len(result["group_traces"]), 32)
        self.assertEqual(len(result["sector_dimensions"]), 20)
        self.assertEqual(len(result["pair_dimensions"]), 10)
        self.assertEqual(len(result["vector_bytes"]), 80)
        self.assertEqual(len(result["structural_estimates"]), 10)
        self.assertGreater(len(json.dumps(result, sort_keys=True)), 1000)
        self.assertEqual(len(census.sha256(MODULE_PATH)), 64)


if __name__ == "__main__":
    unittest.main()
