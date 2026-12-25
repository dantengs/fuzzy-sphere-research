import csv
import hashlib
import json
import math
import tempfile
import unittest
from pathlib import Path

import preunblind_fuzzy_extrapolation as subject


class PreunblindExtrapolationTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.input_path = self.root / "input_snapshot.csv"
        self.ledger_path = self.root / "ledger.csv"
        self._write_inputs()
        self.manifest_path = self.root / "manifest.json"
        self._write_manifest()

    def tearDown(self):
        self.temp.cleanup()

    def _write_inputs(self, ns=(6, 7, 8, 9, 10)):
        fields = ["nm", "delta_phi", "delta_s", "delta_t", "f_phi_phi_s_projected", "f_phi_phi_t_projected"]
        with self.input_path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields)
            writer.writeheader()
            for n in ns:
                writer.writerow({"nm": n, "delta_phi": 1 + 2 / n, "delta_s": 3 - 4 / n, "delta_t": 5 + 6 / n,
                                 "f_phi_phi_s_projected": 7 - 8 / n, "f_phi_phi_t_projected": 9 + 10 / n})
        with self.ledger_path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=["nm", "headline_ope_eligibility", "headline_spectrum_eligibility", "reason"])
            writer.writeheader()
            for n in range(4, 11):
                eligible = "eligible" if n >= 6 else "exclude"
                writer.writerow({"nm": n, "headline_ope_eligibility": eligible, "headline_spectrum_eligibility": eligible, "reason": "test"})

    def _write_manifest(self):
        payload = {"files": [
            {"role": "projected_OPE_N6_N10", "path": self.input_path.name, "sha256": subject.sha256_file(self.input_path)},
            {"role": "qualification_ledger_csv", "path": self.ledger_path.name, "sha256": subject.sha256_file(self.ledger_path)},
        ]}
        self.manifest_path.write_text(json.dumps(payload), encoding="utf-8")

    def _args(self, output):
        return ["--manifest", str(self.manifest_path), "--project-root", str(self.root), "--input-csv", str(self.input_path),
                "--ledger-csv", str(self.ledger_path), "--output-dir", str(output)]

    def _write_external_ope(self, status="PASS"):
        path = self.root / "external_ope.csv"
        fields = ["nm", "status", "lambda_SSS", "lambda_STT", "lambda_TTT_trace", "lambda_TTT_isometric", "lambda_VVT",
                  "lambda_STT_cross_proxy", "lambda_SSS_density_proxy", "lambda_SSS_pairing_proxy"]
        with path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields)
            writer.writeheader()
            for n in (6, 7, 8, 9, 10):
                vvt = 9 + 10 / n
                writer.writerow({"nm": n, "status": status, "lambda_SSS": 2*vvt, "lambda_STT": 3*vvt,
                                 "lambda_TTT_trace": 4*vvt, "lambda_TTT_isometric": math.sqrt(27/20)*4*vvt, "lambda_VVT": vvt,
                                 "lambda_STT_cross_proxy": 3*vvt, "lambda_SSS_density_proxy": 2*vvt, "lambda_SSS_pairing_proxy": 2*vvt})
        return path

    def _write_addendum(self):
        path=self.root/"addendum.json"
        path.write_text(json.dumps({"addendum_id":"dqcp-vst-external-ope-finite-proxy/v1","parent_protocol_sha256":"820b0c1825aae6b2c7d3a313d5a61bf717ee1c5d6041d9dd97a8a82ec2dcaccf"}),encoding="utf-8")
        return path

    def _external_args(self,path):
        addendum=self._write_addendum()
        return ["--external-ope-csv",str(path),"--external-ope-sha256",subject.sha256_file(path),
                "--external-ope-addendum",str(addendum),"--external-ope-addendum-sha256",subject.sha256_file(addendum)]

    def test_exact_linear_synthetic_data_has_exact_m1_intercept(self):
        output = self.root / "out"
        self.assertEqual(subject.main(self._args(output)), 0)
        with (output / "fit_results.csv").open(encoding="utf-8", newline="") as handle:
            rows = list(csv.DictReader(handle))
        phi = next(row for row in rows if row["observable_id"] == "delta_phi" and row["model_id"] == "M1")
        self.assertAlmostEqual(float(phi["intercept"]), 1.0, places=12)
        self.assertAlmostEqual(float(phi["slope"]), 2.0, places=12)
        self.assertAlmostEqual(float(phi["rss"]), 0.0, places=20)

    def test_outputs_are_ordered_and_required_ope_placeholders_exist(self):
        output = self.root / "out"
        self.assertEqual(subject.main(self._args(output)), 0)
        with (output / "summary.csv").open(encoding="utf-8", newline="") as handle:
            summary = list(csv.DictReader(handle))
        self.assertEqual([row["observable_id"] for row in summary], ["delta_phi", "delta_s", "delta_t", "lambda_VVS", "lambda_VVT", "lambda_VVS_over_VVT", "lambda_SSS", "lambda_STT", "lambda_TTT"])
        self.assertTrue(all(row["availability"] == "MISSING_REQUIRED_OPE" for row in summary[-3:]))

    def test_missing_primary_n_is_rejected_before_output(self):
        self._write_inputs(ns=(6, 7, 8, 9))
        self._write_manifest()
        output = self.root / "out"
        self.assertEqual(subject.main(self._args(output)), 2)
        self.assertFalse(output.exists())

    def test_hash_mismatch_is_rejected_before_output(self):
        data = json.loads(self.manifest_path.read_text(encoding="utf-8"))
        data["files"][0]["sha256"] = "0" * 64
        self.manifest_path.write_text(json.dumps(data), encoding="utf-8")
        output = self.root / "out"
        self.assertEqual(subject.main(self._args(output)), 2)
        self.assertFalse(output.exists())

    def test_output_has_no_bootstrap_fields(self):
        output = self.root / "out"
        self.assertEqual(subject.main(self._args(output)), 0)
        for csv_path in output.glob("*.csv"):
            with csv_path.open(encoding="utf-8", newline="") as handle:
                headers = next(csv.reader(handle))
            self.assertFalse(any("bootstrap" in header.lower() for header in headers))
        for json_path in output.glob("*.json"):
            self.assertNotIn("bootstrap", json_path.read_text(encoding="utf-8").lower())
            manifest = json.loads(json_path.read_text(encoding="utf-8"))
            recorded = manifest.pop("canonical_json_sha256")
            self.assertEqual(recorded, subject.canonical_json_sha256(manifest))

    def test_hash_bound_complete_external_ope_adds_ratios(self):
        path = self._write_external_ope()
        output = self.root / "out"
        args = self._args(output) + self._external_args(path)
        self.assertEqual(subject.main(args), 0)
        with (output / "summary.csv").open(encoding="utf-8", newline="") as handle:
            summary = {row["observable_id"]: row for row in csv.DictReader(handle)}
        self.assertEqual(summary["lambda_SSS_over_VVT"]["availability"], "AVAILABLE_HASH_BOUND_EXTERNAL_OPE")
        self.assertAlmostEqual(float(summary["lambda_SSS_over_VVT"]["headline_intercept"]), 2.0, places=12)
        self.assertIn("lambda_TTT_trace_over_VVT", summary)

    def test_external_ope_requires_all_pass_rows(self):
        path = self._write_external_ope(status="NOT_COMPARABLE")
        output = self.root / "out"
        args = self._args(output) + self._external_args(path)
        self.assertEqual(subject.main(args), 2)
        self.assertFalse(output.exists())


if __name__ == "__main__":
    unittest.main()
