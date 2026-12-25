"""Tests for the scale launcher's additional local-acceptance gate."""
import csv
from pathlib import Path
import tempfile
import unittest

import check_fitzpatrick_scale_point as gate
from test_audit_fitzpatrick_continuation import fixture


class ScaleGateTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.point = self.root / "point"
        self.point.mkdir()
        self.snapshot = self.root / "snapshot"
        project = self.snapshot / "dqcp_reproduction"
        (project / "o5_run").mkdir(parents=True)
        (project / "Manifest.toml").write_text("test manifest", encoding="utf-8")
        (project / "o5_run/o5_fitzpatrick_generator.jl").write_text("test source", encoding="utf-8")
        self.row = fixture(nm=9, scale="current", scalar_delta_max=4.2,
            generator_source_sha256=gate.digest(project / "o5_run/o5_fitzpatrick_generator.jl"),
            manifest_sha256=gate.digest(project / "Manifest.toml"),
            d3singlet_bracketed="true", window_covered_singlet="true",
            window_covered_vector="true", window_covered_t2="true",
            physical_accepted="false", extrapolation_accepted="false",
            eigencache_hits=7, eigensolve_seconds_total=0)
        for name in ("n9_projected_states.csv", "n9_projection.toml"):
            (self.point / name).write_text("fixture artifact", encoding="utf-8")

    def publish(self):
        path = self.point / "generator_ope_comparison.csv"
        with path.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, list(self.row))
            writer.writeheader()
            writer.writerow(self.row)
        for name in ("generator_ope_comparison.csv", "n9_projected_states.csv", "n9_projection.toml"):
            path = self.point / name
            path.with_name(path.name + ".complete.sha256").write_text(gate.digest(path) + "\n", encoding="ascii")

    def test_valid(self):
        self.publish()
        result = gate.check(self.point, 9, self.snapshot)
        self.assertTrue(result["local_gate_passed"])
        self.assertFalse(result["physical_accepted"])

    def test_flags_cannot_silently_pass(self):
        for key in ("local_validation_accepted", "generator_fit_accepted", "d3singlet_bracketed",
                    "window_covered_singlet", "window_covered_vector", "window_covered_t2",
                    "projection_accepted_singlet", "projection_accepted_vector", "projection_accepted_t2"):
            with self.subTest(key=key):
                self.row[key] = "false"
                self.publish()
                with self.assertRaisesRegex(ValueError, "rejected gate"):
                    gate.check(self.point, 9, self.snapshot)
                self.row[key] = "true"

    def test_identity_and_cache_replay(self):
        for key, value in (("model", "DQCP"), ("u1", ".2"), ("h1", "-.1"),
                           ("eig_tol", "1e-6"), ("scalar_delta_max", "5"),
                           ("generator_source_sha256", "c" * 64), ("manifest_sha256", "c" * 64),
                           ("julia_version", "1.11.0"), ("fuzzified_version", "1.2.0"),
                           ("eigencache_hits", "6"), ("eigensolve_seconds_total", "1"),
                           ("physical_accepted", "true"), ("extrapolation_accepted", "true")):
            with self.subTest(key=key):
                old = self.row[key]
                self.row[key] = value
                self.publish()
                with self.assertRaises(ValueError):
                    gate.check(self.point, 9, self.snapshot)
                self.row[key] = old

    def test_tamper_and_missing_marker(self):
        self.publish()
        path = self.point / "n9_projection.toml"
        path.write_text("tampered", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "hash mismatch"):
            gate.check(self.point, 9, self.snapshot)
        self.publish()
        path.with_name(path.name + ".complete.sha256").unlink()
        with self.assertRaisesRegex(ValueError, "incomplete"):
            gate.check(self.point, 9, self.snapshot)

    def test_wrong_size(self):
        self.row["nm"] = "10"
        self.publish()
        with self.assertRaisesRegex(ValueError, "system sizes"):
            gate.check(self.point, 9, self.snapshot)


if __name__ == "__main__":
    unittest.main()
