"""Failure-injection tests for N10 shard validation and hard-link merge."""
import csv
import hashlib
import json
import os
from pathlib import Path
import struct
import tempfile
import unittest

import check_fitzpatrick_sector_shard as shard
import merge_fitzpatrick_cache_shards as merger


class SectorPipelineTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.snapshot = self.root / "snapshot"
        project = self.snapshot / "dqcp_reproduction"
        (project / "o5_run").mkdir(parents=True)
        (project / "Project.toml").write_text("name = \"test\"\n", encoding="utf-8")
        (project / "Manifest.toml").write_text("manifest_format = \"2.0\"\n", encoding="utf-8")
        for name in shard.SOURCE_NAMES:
            (project / "o5_run" / name).write_text(f"# {name}\n", encoding="utf-8")

    def make_shard(self, tag, parent=None, receipt_relative="sector/sector_receipts.csv",
                   log_relative="sector.log"):
        root = (parent or self.root) / f"run_{tag}"
        receipt_path = root / receipt_relative
        receipt_path.parent.mkdir(parents=True)
        sector_identity, states = shard.SECTORS[tag]
        dimension = 10000 + states
        row = {"nm": 10, "sector": tag, "states": states, "dimension": dimension,
               "cache_hit": "false", "max_h_residual": "5e-11",
               "eigensolve_seconds": "10.5"}
        with receipt_path.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, row)
            writer.writeheader()
            writer.writerow(row)
        receipt_path.with_name(receipt_path.name + ".complete.sha256").write_text(
            shard.digest(receipt_path) + "\n", encoding="ascii")
        log_path = root / log_relative
        log_path.parent.mkdir(parents=True, exist_ok=True)
        log_path.write_text("Maximum resident set size (kbytes): 123456\nExit status: 0\n",
                            encoding="utf-8")
        cache = root / "cache"
        cache.mkdir()
        identity_digest = hashlib.sha256(tag.encode()).hexdigest()
        project = self.snapshot / "dqcp_reproduction"
        identity = {
            "schema": 1, "kind": "complete-o5-fitzpatrick-eigensystem",
            "model": "o5-vector-highest-weight-v1", "nm": 10, "nf": 6,
            "no": 60, "ne": 10, "sector_mode": "highest", "lz2": 0,
            "basis_dimension": dimension, "requested_nstates": states,
            "state_count": states, "requested_ncv": 0, "effective_ncv": 2 * states,
            "u1_bits": shard.float_bits(.197), "h1_bits": shard.float_bits(-.0985),
            "eig_tol_bits": shard.float_bits(1e-8), "julia_version": "1.10.12",
            "fuzzified_version": "1.3.0", "kernel": "Linux",
            "project_sha256": shard.digest(project / "Project.toml"),
            "manifest_sha256": shard.digest(project / "Manifest.toml"),
        }
        lines = ["amplitude_type = \"Float64\"", "", "[identity]"]
        for key, value in identity.items():
            lines.append(f"{key} = {json.dumps(value)}")
        lines.extend(("", "[identity.sector]"))
        for key, value in sector_identity.items():
            lines.append(f"{key} = {value}")
        lines.extend(("", "[identity.sources]"))
        for name in shard.SOURCE_NAMES:
            lines.append(f"{json.dumps(name)} = {json.dumps(shard.digest(project / 'o5_run' / name))}")
        header = ("\n".join(lines) + "\n").encode("utf-8")
        data = shard.MAGIC + struct.pack("<Q", len(header)) + header + b"fixture-state-bytes"
        descriptor = shard.cache_sector_tag(sector_identity)
        path = cache / f"nm10_{descriptor}_{identity_digest}.fitzec"
        path.write_bytes(data)
        Path(str(path) + ".complete.sha256").write_text(
            f"{hashlib.sha256(data).hexdigest()} {len(data)} {identity_digest}\n", encoding="ascii")
        return root, receipt_relative, log_relative

    def test_valid_shard(self):
        root, receipt, log = self.make_shard("00m")
        result = shard.check(root, "00m", self.snapshot, receipt, log)
        self.assertEqual(result["states"], 96)
        self.assertFalse(result["physical_accepted"])

    def test_interrupted_or_tampered_shard_fails(self):
        root, receipt, log = self.make_shard("10p")
        data = next((root / "cache").glob("*.fitzec"))
        contents = data.read_bytes()
        data.write_bytes(contents[:-1] + bytes((contents[-1] ^ 1,)))
        with self.assertRaisesRegex(ValueError, "SHA256 mismatch"):
            shard.check(root, "10p", self.snapshot, receipt, log)
        Path(str(data) + ".complete.sha256").unlink()
        with self.assertRaisesRegex(ValueError, "exactly one data/marker"):
            shard.check(root, "10p", self.snapshot, receipt, log)

    def test_identity_and_receipt_mismatch_fail(self):
        root, receipt, log = self.make_shard("11m")
        receipt_path = root / receipt
        text = receipt_path.read_text(encoding="utf-8").replace(",24,", ",23,")
        receipt_path.write_text(text, encoding="utf-8")
        receipt_path.with_name(receipt_path.name + ".complete.sha256").write_text(
            shard.digest(receipt_path) + "\n", encoding="ascii")
        with self.assertRaisesRegex(ValueError, "identity/count"):
            shard.check(root, "11m", self.snapshot, receipt, log)

    def test_merge_exact_expected7_and_hardlinks(self):
        source_items = []
        originals = {}
        for tag in shard.SECTORS:
            root, receipt, log = self.make_shard(tag)
            source_items.append((tag, (root, receipt, log)))
            originals[tag] = next((root / "cache").glob("*.fitzec"))
        destination = self.root / "merged"
        result = merger.merge(destination, self.snapshot, source_items)
        self.assertEqual(set(result["sectors"]), set(shard.SECTORS))
        self.assertEqual(len(list(destination.glob("*.fitzec"))), 7)
        self.assertFalse(result["physical_accepted"])
        for tag, original in originals.items():
            linked = destination / original.name
            self.assertEqual(os.stat(original).st_ino, os.stat(linked).st_ino)

    def test_cache_filename_uses_full_quantum_numbers(self):
        self.assertEqual(
            shard.cache_sector_tag(shard.SECTORS["00p"][0]),
            "q1p0_q2p0_pp0_ryp1_z1p0_z2p0_xp0",
        )
        self.assertEqual(
            shard.cache_sector_tag(shard.SECTORS["11m"][0]),
            "q1p1_q2p1_pp0_rym1_z1p0_z2p0_xp0",
        )

    def test_incomplete_merge_fails_closed(self):
        source_items = []
        for tag in list(shard.SECTORS)[:-1]:
            root, receipt, log = self.make_shard(tag)
            source_items.append((tag, (root, receipt, log)))
        destination = self.root / "merged"
        with self.assertRaisesRegex(ValueError, "exact seven"):
            merger.merge(destination, self.snapshot, source_items)
        self.assertFalse(destination.exists())

    def test_submission_dependency_contract(self):
        text = (Path(__file__).with_name("submit_fitzpatrick_n10_scale.sh")
                .read_text(encoding="utf-8"))
        self.assertNotIn("--dependency=afterany", text)
        self.assertIn('merge_dependency="afterok:$job_00m:$job_10p:$job_10m:$job_20p:$job_20m:$job_11m"', text)
        self.assertIn('"afterok:$job_10p"', text)
        self.assertIn("(NodeList|ReqNodeList)", text)
        self.assertIn('[[ "$allocation_field" != *example-node-384-4* ]]', text)
        self.assertIn('(cd "$snapshot" && sha256sum --strict -c snapshot.sha256)', text)
        self.assertIn("--mem=450G", text)


if __name__ == "__main__":
    unittest.main()
