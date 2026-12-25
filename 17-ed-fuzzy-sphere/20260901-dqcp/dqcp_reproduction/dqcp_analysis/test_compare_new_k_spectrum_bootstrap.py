from __future__ import annotations

import csv
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import compare_new_k_spectrum_bootstrap as compare


class NewKSpectrumBootstrapTests(unittest.TestCase):
    def test_residual_convention(self) -> None:
        self.assertAlmostEqual(100.0 * (4.481034379230 / 4.53892732490511 - 1.0), -1.275476, places=5)

    def test_clean_build_preserves_scope_and_edges(self) -> None:
        # The deterministic canonical output directory is intentionally rebuilt.
        report = compare.run(make_plot=False)
        output = Path(compare.HERE) / "results" / "bootstrap_new_spectrum_compare"
        self.assertEqual(report["metrics"]["fuzzy_rows"], 49)
        self.assertEqual(report["metrics"]["in_scope_rows"], 24)
        self.assertEqual(report["metrics"]["out_of_scope_rows"], 25)
        self.assertEqual(report["metrics"]["unavailable_in_scope"], 5)
        self.assertTrue(all(report["validation"].values()))
        with (output / "candidate_edges_full.csv").open(newline="", encoding="utf-8") as handle:
            edges = list(csv.DictReader(handle))
        with (output / "fuzzy_level_49.csv").open(newline="", encoding="utf-8") as handle:
            fuzzy = list(csv.DictReader(handle))
        with (output / "bootstrap_root_raw_57.csv").open(newline="", encoding="utf-8") as handle:
            roots = list(csv.DictReader(handle))
        self.assertTrue(all(row["fuzzy_parity"] == "+" for row in edges))
        self.assertTrue(all(row["rank_one_status"] == "diagnostic_unavailable" for row in roots))
        allowed_evolution = {"paired", "lambda19_only", "protected", "external", "unavailable"}
        self.assertTrue(all(row["lambda_evolution_status"] in allowed_evolution for row in roots))
        # Each in-scope available finite-N row retains every eligible root
        # in exactly its (SO(5) rep, spin) sector.
        for row in fuzzy:
            if row["fuzzy_parity"] != "+" or row["sector_availability"] == "no_lambda19_root":
                continue
            actual = [edge for edge in edges if edge["fuzzy_level_id"] == row["fuzzy_level_id"]]
            expected = [root for root in roots if root["comparison_eligible"] == "True" and root["canonical_representation"] == row["so5_rep_canonical"] and root["spin"] == row["spin"]]
            self.assertEqual(len(actual), len(expected))
            self.assertEqual(sum(edge["diagnostic_nearest"] == "True" for edge in actual), 1)
        with (output / "n8_compact_comparison.csv").open(newline="", encoding="utf-8") as handle:
            n8 = {(row["representation"], row["spin"]): row for row in csv.DictReader(handle)}
        self.assertAlmostEqual(float(n8[("10", "1")]["r_delta_pct"]), -1.275476, places=5)
        self.assertAlmostEqual(float(n8[("35", "1")]["r_delta_pct"]), -0.465969, places=5)
        self.assertEqual(n8[("81", "2")]["sector_availability"], "no_lambda19_root")
        with (output / "tprime_supplemental_comparison.csv").open(newline="", encoding="utf-8") as handle:
            tprime = list(csv.DictReader(handle))
        self.assertEqual(len(tprime), 4)
        self.assertAlmostEqual(float(tprime[-1]["residual_pct"]), 13.609127, places=5)
        self.assertTrue(all(row["ope_comparison_status"].startswith("not_comparable") for row in tprime))
        with (output / "bootstrap_root_dispositions.csv").open(newline="", encoding="utf-8") as handle:
            root_dispositions = list(csv.DictReader(handle))
        self.assertEqual(len(root_dispositions), 14)
        self.assertTrue(all(row["bootstrap_root_id"] for row in root_dispositions))


if __name__ == "__main__":
    unittest.main()
