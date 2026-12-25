"""Submission refusal tests; these fixtures are not scientific acceptance evidence."""
import importlib.util
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest

SCRIPT = Path(__file__).resolve().parents[2] / "beta_v0.3.3/research/so5_cft_e2e_20260922/submit.py"
spec = importlib.util.spec_from_file_location("target_submit", SCRIPT)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


class RefusalTests(unittest.TestCase):
    def run_gate(self, gate, root):
        path = root / "gate.json"
        path.write_text(json.dumps(gate), encoding="utf-8")
        args = SimpleNamespace(gate=path, targets=root / "targets", deploy=root / "code", output=root / "new", history=root / "history")
        return module.validate(args)

    def base(self):
        return {"schema": 1, "N": 10, "coupling": -.9437, "status": "APPROVED_FOR_CONDITIONAL_E2E_SUBMISSION"}

    def test_unapproved(self):
        with TemporaryDirectory() as path:
            gate = self.base();gate["status"] = "PENDING"
            with self.assertRaisesRegex(ValueError, "not been approved"):
                self.run_gate(gate, Path(path))

    def test_unmatched_speedup(self):
        with TemporaryDirectory() as path:
            gate = self.base();gate["acceleration"] = {"passed": True, "matched_query": False}
            with self.assertRaisesRegex(ValueError, "Matched N10"):
                self.run_gate(gate, Path(path))

    def test_changed_evidence(self):
        with TemporaryDirectory() as path:
            root = Path(path);evidence = root / "acceleration.json";evidence.write_text("changed")
            gate = self.base();gate["acceleration"] = {"passed": True, "matched_query": True,
                "evidence": {"path": str(evidence), "sha256": "0" * 64}}
            with self.assertRaisesRegex(ValueError, "changed gate artifact"):
                self.run_gate(gate, root)

    def test_missing_full_n6(self):
        with TemporaryDirectory() as path:
            root = Path(path);evidence = root / "acceleration.json";evidence.write_text("fixture only")
            gate = self.base();gate["acceleration"] = {"passed": True, "matched_query": True,
                "evidence": {"path": str(evidence), "sha256": module.digest(evidence)}}
            gate["small_n"] = {}
            with self.assertRaisesRegex(ValueError, "N6 full-four-sector"):
                self.run_gate(gate, root)


if __name__ == "__main__":
    unittest.main()
