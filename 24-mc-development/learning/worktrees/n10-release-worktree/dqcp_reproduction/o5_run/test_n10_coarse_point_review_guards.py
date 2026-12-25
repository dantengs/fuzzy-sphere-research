"""Mock receipts and effective Slurm records for the held N10 point release."""
import json
from pathlib import Path
import tempfile
import unittest

import merge_fitzpatrick_cache_shards as merger
import validate_fitzpatrick_n10_coarse_scontrol as scontrol_gate
import verify_fitzpatrick_n10_merged_cache_receipt as receipt_gate
from test_fitzpatrick_sector_pipeline import SectorPipelineTests


class ReviewGuardTests(SectorPipelineTests):
    def merged_cache(self):
        sources = []
        for tag in receipt_gate.SECTORS:
            root, receipt, log = self.make_shard(tag)
            sources.append((tag, (root, receipt, log)))
        destination = self.root / "merged"
        merger.merge(destination, self.snapshot, sources)
        return destination

    def test_reviewed_receipt_and_data_tamper(self):
        cache = self.merged_cache()
        receipt = receipt_gate.scan(cache, self.snapshot, verify_data=True)
        expected = self.root / "receipt.json"
        expected.write_text(receipt_gate.canonical(receipt), encoding="utf-8")
        self.assertEqual(receipt_gate.scan(cache, self.snapshot, verify_data=True), receipt)
        data = next(cache.glob("*.fitzec"))
        original = data.read_bytes()
        data.write_bytes(original[:-1] + bytes((original[-1] ^ 1,)))
        with self.assertRaisesRegex(ValueError, "SHA256"):
            receipt_gate.scan(cache, self.snapshot, verify_data=True)

    def test_marker_or_manifest_drift_fails(self):
        cache = self.merged_cache()
        marker = next(cache.glob("*.fitzec.complete.sha256"))
        marker.write_text("0" * 64 + " 1 " + "0" * 64 + "\n", encoding="ascii")
        with self.assertRaises(ValueError):
            receipt_gate.scan(cache, self.snapshot, verify_data=False)

    def test_production_reviewed_receipt_pins_exact_cache_bytes(self):
        receipt = json.loads((Path(__file__).with_name(
            "fitzpatrick_n10_mergedcache_reviewed_receipt.json")
            .read_text(encoding="utf-8")))
        self.assertEqual(receipt["merge_manifest_sha256"],
                         "680b666602c3d809edffc953af05c87ca8453da6e8dcd3e95acae96c656b752e")
        self.assertEqual(len(receipt["files"]), 7)
        self.assertEqual(sum(item["bytes"] for item in receipt["files"]), 129771019576)
        self.assertEqual({item["sector"] for item in receipt["files"]}, set(receipt_gate.SECTORS))


class EffectiveScontrolMockTests(unittest.TestCase):
    def held(self, **overrides):
        values = {
            "Partition": "7day", "ReqNodeList": "xeon8488c-1536-0", "NodeList": "(null)", "NumNodes": "1",
            "NumTasks": "1", "CPUs/Task": "48", "ReqB:S:C:T": "0:0:*:1", "Requeue": "0",
            "OverSubscribe": "NO", "MinMemoryNode": "1200G", "TimeLimit": "1-12:00:00",
            "Dependency": "(null)", "JobState": "PENDING", "Reason": "JobHeldUser",
        }
        values.update(overrides)
        return " ".join(f"{key}={value}" for key, value in values.items())

    def test_held_contract(self):
        self.assertTrue(scontrol_gate.check(self.held(), held=True))

    def test_real_pending_scontrol_shape(self):
        sample = ("JobId=901 Partition=7day ReqNodeList=xeon8488c-1536-0 NodeList=(null) "
                  "NumNodes=1 NumTasks=1 CPUs/Task=48 ReqB:S:C:T=0:0:*:1 Requeue=0 "
                  "OverSubscribe=NO MinMemoryNode=1200G TimeLimit=1-12:00:00 "
                  "Dependency=(null) JobState=PENDING Reason=JobHeldUser")
        self.assertTrue(scontrol_gate.check(sample, held=True))

    def test_arrays_dependencies_and_resources_fail(self):
        for key, value in (("ArrayJobId", "123"), ("ArrayTaskId", "0"),
                           ("Dependency", "afterok:7"), ("CPUs/Task", "47"),
                           ("Reason", "None"), ("ReqNodeList", "xeon8474c-512-0")):
            with self.subTest(key=key):
                with self.assertRaises(ValueError):
                    scontrol_gate.check(self.held(**{key: value}), held=True)


class SubmitStateMockTests(unittest.TestCase):
    def test_held_release_and_cancel_contract_is_present(self):
        text = (Path(__file__).with_name("submit_fitzpatrick_n10_coarse_point.sh")
                .read_text(encoding="utf-8"))
        self.assertIn("--hold", text)
        self.assertIn("scancel \"$job_id\"", text)
        self.assertIn("scontrol release \"$job_id\"", text)
        self.assertLess(text.index("validate_fitzpatrick_n10_coarse_scontrol.py"),
                        text.index("scontrol release \"$job_id\""))
        self.assertIn("clean_env=(env)", text)
        self.assertIn('[[ "$variable" == SBATCH_* ]]', text)
        self.assertIn("SBATCH_ARRAY_INX", text)
        self.assertIn("SBATCH_DEPENDENCY", text)
        self.assertIn('--expected "$reviewed_receipt" --verify-data', text)
        self.assertIn('"$receipt_dependency" "$reviewed_receipt"', text)


if __name__ == "__main__":
    unittest.main()
