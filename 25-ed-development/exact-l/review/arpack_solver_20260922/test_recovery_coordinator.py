"""Reuse gate refusal tests and protect failed-build/repair resource accounting."""
import importlib.util
import json
from pathlib import Path
from types import SimpleNamespace
import tempfile
import unittest
from unittest.mock import patch
import test_conditional_e2e as inherited

here = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("recovery", here / "conditional_e2e_recovery.py")
c = importlib.util.module_from_spec(spec)
spec.loader.exec_module(c)
inherited.c = c

class RecoveryLedger(unittest.TestCase):
    def test_exit_does_not_discard_cumulative_cpu(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            log = root / "monitor.jsonl"
            log.write_text(json.dumps({"state": "running", "cpu_seconds": 123.0}) + "\n" + json.dumps({"state": "exited"}) + "\n")
            measured = root / "resources.json"
            measured.write_text(json.dumps({"status": "complete", "child_cpu_seconds": 17.0}))
            cfg = {"targets": {}, "additional_cold_jobs": [2722], "resource_evidence": [
                {"kind": "failed_build_monitor", "path": str(log), "producer_job": 2722},
                {"kind": "measured_repair", "path": str(measured)}]}
            with patch.object(c.subprocess, "run", return_value=SimpleNamespace(stdout="", stderr="Accounting disabled", returncode=1)):
                receipt = c.resource_ledger(cfg, {}, root / "ledger")
            data = json.loads(Path(receipt["path"]).read_text())
            first, second = data["resource_evidence"]
            self.assertEqual(first["last_valid_sample"]["state"], "exited")
            self.assertEqual(first["last_cpu_sample"]["cpu_seconds"], 123.0)
            self.assertEqual(second["measured_resource"]["child_cpu_seconds"], 17.0)
            self.assertEqual(data["scheduler_accounting"]["returncode"], 1)

suite = unittest.TestSuite([
    unittest.defaultTestLoader.loadTestsFromTestCase(inherited.CoordinatorGates),
    unittest.defaultTestLoader.loadTestsFromTestCase(RecoveryLedger)])
if __name__ == "__main__":
    raise SystemExit(not unittest.TextTestRunner(verbosity=2).run(suite).wasSuccessful())
