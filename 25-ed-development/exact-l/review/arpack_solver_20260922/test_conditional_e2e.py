"""External gate tests: real fixed evidence plus refusal before numerical payload reads."""
import copy
import importlib.util
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
spec = importlib.util.spec_from_file_location("conditional_e2e", HERE / "conditional_e2e.py")
c = importlib.util.module_from_spec(spec)
spec.loader.exec_module(c)
N4 = ROOT / "beta_v0.3.3/research/N10_arpack_target_20260922/N10_target_2709/small/N4/report.toml"
N6 = HERE / "N6_e2e_validation.toml"
ACCEL = HERE / "n10_complete_measurement.toml"


class CoordinatorGates(unittest.TestCase):
    def test_actual_evidence(self):
        self.assertTrue(c.validate_n4(N4)["passed"])
        self.assertTrue(c.validate_n6(N6)["passed"])
        observed = c.validate_acceleration(ACCEL)
        self.assertTrue(observed["passed"])
        self.assertGreater(min(x["ratio"] for x in observed["trials"]), 5)

    def test_missing_target_refused_without_payload_io(self):
        with tempfile.TemporaryDirectory() as temporary, patch.object(c, "record") as payload:
            with self.assertRaises(FileNotFoundError):
                c.validate_target("stress", temporary, "unused", hash_payloads=False)
            payload.assert_not_called()

    def test_incomplete_target_refused_without_payload_io(self):
        with tempfile.TemporaryDirectory() as temporary, patch.object(c, "record") as payload:
            (Path(temporary) / "report.toml").write_text('N = 10\nstatus = "PASS_COMPLETE_TARGET_BASIS"\ncoupling = -0.9437\n')
            with self.assertRaisesRegex(ValueError, "not complete"):
                c.validate_target("stress", temporary, "unused")
            payload.assert_not_called()

    def test_one_order_without_acceleration_refused(self):
        altered = copy.deepcopy(c.toml(ACCEL))
        altered["trial2_arpack"]["elapsed_seconds"] = altered["trial2_block_ritz"]["elapsed_seconds"] * 2
        with patch.object(c, "toml", return_value=altered):
            with self.assertRaisesRegex(ValueError, "not observed"):
                c.validate_acceleration(ACCEL)

    def test_nonfinite_subspace_refused(self):
        altered = copy.deepcopy(c.toml(N6))
        altered["checks"]["vector"]["minimum_principal_overlap"] = float("nan")
        with patch.object(c, "toml", return_value=altered):
            with self.assertRaisesRegex(ValueError, "subspace failed"):
                c.validate_n6(N6)

    def test_changed_pinned_input_refused(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "evidence.toml"
            path.write_text("status = 'PASS'\n")
            pinned = c.record(path)
            path.write_text("status = 'FAIL'\n")
            with self.assertRaisesRegex(ValueError, "Missing/changed"):
                c.checked(pinned)


if __name__ == "__main__":
    unittest.main(verbosity=2)
