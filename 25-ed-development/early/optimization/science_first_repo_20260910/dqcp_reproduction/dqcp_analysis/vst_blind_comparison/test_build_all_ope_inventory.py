import csv
import json
import math
import tempfile
import unittest
from pathlib import Path

import build_all_ope_inventory as subject


class OpeInventoryTests(unittest.TestCase):
    def setUp(self):
        # The desktop sandbox only grants write access inside the repository.
        self.temp = tempfile.TemporaryDirectory(dir=Path(__file__).resolve().parent)
        self.root = Path(self.temp.name)
        self.fuzzy = self.root / "fuzzy"
        self.fuzzy.mkdir()
        self.map = self.root / "operator_map.json"
        self._write_fuzzy()
        self._write_map()

    def tearDown(self):
        self.temp.cleanup()

    def _write_csv(self, path, fields, rows):
        with path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
            writer.writeheader(); writer.writerows(rows)

    def _write_fuzzy(self):
        summary = []
        fits = []
        for observable, base in (("delta_phi", 1), ("delta_s", 2), ("delta_t", 3), ("lambda_VVS_over_VVT", 4)):
            summary.append({"observable_id": observable, "headline_model": "M1", "headline_intercept": str(base), "availability": "AVAILABLE"})
            for model, value in (("M1", base), ("M2", base + .1), ("M3", base - .1)):
                fits.append({"observable_id": observable, "model_id": model, "intercept": str(value)})
        self._write_csv(self.fuzzy / "summary.csv", ["observable_id", "headline_model", "headline_intercept", "availability"], summary)
        self._write_csv(self.fuzzy / "fit_results.csv", ["observable_id", "model_id", "intercept"], fits)
        manifest = {"schema": "fixture", "files": [{"path": name, "sha256": subject.sha256_file(self.fuzzy / name)} for name in ("summary.csv", "fit_results.csv")]}
        manifest["canonical_json_sha256"] = subject.canonical_hash(manifest)
        (self.fuzzy / "output_manifest.json").write_text(json.dumps(manifest, sort_keys=True, separators=(",", ":")) + "\n", encoding="utf-8")

    def _write_map(self):
        payload = {"observables": [
            {"bootstrap_quantity": "Delta_v", "fuzzy_expression": "delta_phi"},
            {"bootstrap_quantity": "Delta_s", "fuzzy_expression": "delta_s"},
            {"bootstrap_quantity": "Delta_t", "fuzzy_expression": "delta_t"},
            {"bootstrap_quantity": "vvs_over_vvt", "fuzzy_expression": "lambda_VVS/lambda_VVT"},
            {"bootstrap_quantity": "sss_over_vvt", "fuzzy_expression": "lambda_SSS/lambda_VVT"},
            {"bootstrap_quantity": "stt_over_vvt", "fuzzy_expression": "lambda_STT/lambda_VVT"},
            {"bootstrap_quantity": "ttt_over_vvt", "fuzzy_expression": "lambda_TTT/lambda_VVT"},
        ], "forbidden_mappings": [{"bootstrap_field": "lambda_eff", "fuzzy_expression": "any_individual_external_OPE"}]}
        self.map.write_text(json.dumps(payload), encoding="utf-8")

    def _args(self, out):
        return ["--fuzzy-output-dir", str(self.fuzzy), "--operator-map", str(self.map), "--output-dir", str(out)]

    def _exact(self):
        path, receipt = self.root / "exact.csv", self.root / "receipt.json"
        fields = ["nm", "status", "lambda_VVT", "lambda_SSS", "lambda_STT", "lambda_TTT_trace", "lambda_TTT_isometric", "lambda_STT_cross_proxy", "lambda_SSS_density_proxy", "lambda_SSS_pairing_proxy"]
        rows = []
        for n in range(6, 11):
            vvt = 2 + 1 / n
            rows.append({"nm": n, "status": "PASS", "lambda_VVT": vvt, "lambda_SSS": 3 * vvt, "lambda_STT": 4 * vvt, "lambda_TTT_trace": 5 * vvt, "lambda_TTT_isometric": math.sqrt(27 / 20) * 5 * vvt, "lambda_STT_cross_proxy": 4 * vvt, "lambda_SSS_density_proxy": 3 * vvt, "lambda_SSS_pairing_proxy": 3 * vvt})
        self._write_csv(path, fields, rows)
        receipt.write_text(json.dumps({"schema": "dqcp-external-ope-exact-set/v1", "N_values": [6, 7, 8, 9, 10], "output_sha256": subject.sha256_file(path)}), encoding="utf-8")
        return path, receipt

    def _exact_args(self):
        path, receipt = self._exact()
        return ["--exact-ope-csv", str(path), "--exact-ope-csv-sha256", subject.sha256_file(path), "--exact-ope-receipt", str(receipt), "--exact-ope-receipt-sha256", subject.sha256_file(receipt)]

    def test_inventory_preserves_legacy_magnitude_and_unresolved_ttt(self):
        out = self.root / "out"
        self.assertEqual(subject.main(self._args(out) + self._exact_args()), 0)
        with (out / "all_ope_inventory.csv").open(encoding="utf-8", newline="") as handle:
            rows = {row["bootstrap_quantity"]: row for row in csv.DictReader(handle)}
        self.assertEqual(rows["vvs_over_vvt"]["value_semantics"], "MAGNITUDE_ONLY_LEGACY")
        self.assertEqual(rows["sss_over_vvt"]["value_semantics"], "SIGNED_COMPLEX_EXTERNAL")
        self.assertEqual(rows["ttt_over_vvt"]["inventory_status"], "NOT_COMPARABLE_CONVENTION_UNAUDITED")
        self.assertEqual(rows["sss_over_vvt"]["band_semantics"], "NON_STATISTICAL_M1_M2_M3_SENSITIVITY_BAND")
        with (out / "all_ope_inventory.csv").open(encoding="utf-8", newline="") as handle:
            raw = [row for row in csv.DictReader(handle) if not row["bootstrap_quantity"]]
        self.assertIn("lambda_TTT_trace", {row["observable_id"] for row in raw})
        self.assertTrue(all(row["bootstrap_quantity"] == "" for row in raw))

    def test_comparisons_are_point_only_and_never_use_lambda_eff(self):
        exact_args = self._exact_args()
        target = self.root / "targets.csv"
        self._write_csv(target, ["bootstrap_quantity", "center", "interval_semantics", "interval_low", "interval_high"], [
            {"bootstrap_quantity": "Delta_v", "center": 1.2, "interval_semantics": "ABSENT", "interval_low": "", "interval_high": ""},
            {"bootstrap_quantity": "vvs_over_vvt", "center": 4.0, "interval_semantics": "INTERVAL", "interval_low": 3.9, "interval_high": 4.1},
            {"bootstrap_quantity": "sss_over_vvt", "center": 3.0, "interval_semantics": "INTERVAL", "interval_low": 2.9, "interval_high": 3.1},
        ])
        args = self._args(self.root / "out") + exact_args + ["--bootstrap-comparison-csv", str(target), "--bootstrap-comparison-sha256", subject.sha256_file(target)]
        self.assertEqual(subject.main(args), 0)
        with (self.root / "out" / "comparison.csv").open(encoding="utf-8", newline="") as handle:
            rows = {row["bootstrap_quantity"]: row for row in csv.DictReader(handle)}
        self.assertEqual(rows["Delta_v"]["comparison_status"], "POINT_ONLY_DIAGNOSTIC")
        self.assertEqual(rows["Delta_v"]["interval_overlap"], "")
        self.assertEqual(rows["Delta_v"]["interval_gap"], "")
        self.assertEqual(rows["vvs_over_vvt"]["comparison_status"], "NOT_COMPARABLE_MAGNITUDE_ONLY_LEGACY")
        self.assertEqual(rows["sss_over_vvt"]["comparison_status"], "POINT_ONLY_DIAGNOSTIC")

    def test_ttt_requires_a_hash_bound_producer_audit(self):
        audit = self.root / "audit.json"
        audit.write_text(json.dumps({"schema": "dqcp-vst-ttt-bootstrap-convention-audit/v1", "bootstrap_quantity": "ttt_over_vvt", "producer_attested": True, "convention": "trace_tensor"}), encoding="utf-8")
        out = self.root / "out"
        self.assertEqual(subject.main(self._args(out) + self._exact_args() + ["--ttt-convention-audit", str(audit), "--ttt-convention-audit-sha256", subject.sha256_file(audit)]), 0)
        with (out / "all_ope_inventory.csv").open(encoding="utf-8", newline="") as handle:
            rows = {row["bootstrap_quantity"]: row for row in csv.DictReader(handle)}
        self.assertEqual(rows["ttt_over_vvt"]["inventory_status"], "AVAILABLE")
        self.assertAlmostEqual(float(rows["ttt_over_vvt"]["headline_value"]), 5.0, places=11)

    def test_rejects_lambda_eff_and_existing_output(self):
        target = self.root / "targets.csv"
        self._write_csv(target, ["bootstrap_quantity", "center", "interval_semantics", "interval_low", "interval_high", "lambda_eff"], [{"bootstrap_quantity": "Delta_v", "center": 1, "interval_semantics": "ABSENT", "interval_low": "", "interval_high": "", "lambda_eff": 99}])
        out = self.root / "out"
        self.assertEqual(subject.main(self._args(out) + ["--bootstrap-comparison-csv", str(target), "--bootstrap-comparison-sha256", subject.sha256_file(target)]), 2)
        self.assertFalse(out.exists())
        out.mkdir()
        self.assertEqual(subject.main(self._args(out)), 2)


if __name__ == "__main__":
    unittest.main()
