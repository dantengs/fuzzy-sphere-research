#!/usr/bin/env python3

import importlib.util
import sys
import unittest
from pathlib import Path


HERE = Path(__file__).resolve().parent
MODULE_PATH = HERE / "validate_dqcp_exact_census.py"
SPEC = importlib.util.spec_from_file_location("validate_dqcp_exact_census", MODULE_PATH)
assert SPEC and SPEC.loader
validator = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = validator
SPEC.loader.exec_module(validator)


class ValidatorTests(unittest.TestCase):
    def test_sha256_is_stable(self):
        first = validator.sha256(MODULE_PATH)
        second = validator.sha256(MODULE_PATH)
        self.assertEqual(first, second)
        self.assertEqual(len(first), 64)

    def test_missing_result_fails_closed(self):
        with self.assertRaises(ValueError):
            validator.validate(HERE / "definitely_missing_result", 11)


if __name__ == "__main__":
    unittest.main()
