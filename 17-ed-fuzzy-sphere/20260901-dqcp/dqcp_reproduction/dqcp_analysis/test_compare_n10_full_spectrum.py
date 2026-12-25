from __future__ import annotations

import csv
import unittest
from pathlib import Path

import compare_n10_full_spectrum as compare


def write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, object]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


class N10FullSpectrumComparisonTests(unittest.TestCase):
    def test_high_representation_c2_aliases(self) -> None:
        self.assertEqual(compare.normalize_representation("81(C2=10)"), "81")
        self.assertEqual(compare.normalize_representation("C2=10.0"), "81")
        self.assertEqual(compare.normalize_representation("", "20"), "91")
        self.assertEqual(compare.normalize_representation("91", "20.0"), "91")
        self.assertEqual(compare.normalize_representation("35'"), "35prime")
        with self.assertRaises(ValueError):
            compare.normalize_representation("81", "20")

    def test_matching_is_energy_ordinal_not_nearest_neighbour(self) -> None:
        reference = [
            {
                "source_index": 1,
                "row_index": "1",
                "representation": "5",
                "spin": "0",
                "parity": "+",
                "delta": 1.0,
                "classification": "P",
                "classification_label": "first primary",
            },
            {
                "source_index": 2,
                "row_index": "2",
                "representation": "5",
                "spin": "0",
                "parity": "+",
                "delta": 3.0,
                "classification": "D",
                "classification_label": "descendant",
            },
        ]
        computed = [
            {
                "source_index": 1,
                "row_index": "c1",
                "representation": "5",
                "spin": "0",
                "parity": "+",
                "delta": 2.9,
                "classification": "",
                "classification_label": "",
            }
        ]

        rows = compare.compare_spectra(reference, computed)
        self.assertEqual([row["match_status"] for row in rows], ["matched", "missing"])
        self.assertEqual(rows[0]["reference_row_index"], "1")
        self.assertEqual(rows[0]["computed_row_index"], "c1")
        self.assertAlmostEqual(float(rows[0]["delta_residual"]), 1.9)
        self.assertEqual(rows[0]["match_rule"], "group_energy_ordinal")
        self.assertEqual(rows[1]["reference_row_index"], "2")

    def test_synthetic_csv_preserves_labels_and_reports_all_statuses(self) -> None:
        root = Path(__file__).resolve().parent / "results"
        reference_path = root / "_test_n10_reference.csv"
        computed_path = root / "_test_n10_computed.csv"
        output_path = root / "_test_n10_comparison.csv"
        summary_path = root / "_test_n10_summary.csv"
        temporary_paths = (reference_path, computed_path, output_path, summary_path)
        for path in temporary_paths:
            self.addCleanup(path.unlink, missing_ok=True)

        write_csv(
            reference_path,
            [
                "row_index",
                "spin",
                "parity",
                "representation",
                "delta",
                "classification",
                "classification_label",
            ],
            [
                {
                    "row_index": 1,
                    "spin": 0,
                    "parity": "+",
                    "representation": 81,
                    "delta": 4.0,
                    "classification": "P",
                    "classification_label": "primary",
                },
                {
                    "row_index": 2,
                    "spin": 0,
                    "parity": "+",
                    "representation": 81,
                    "delta": 5.0,
                    "classification": "U",
                    "classification_label": "unclassified",
                },
                {
                    "row_index": 3,
                    "spin": 0,
                    "parity": "-",
                    "representation": "91(C2=20)",
                    "delta": 6.0,
                    "classification": "D",
                    "classification_label": "descendant",
                },
            ],
        )
        write_csv(
            computed_path,
            ["level_index", "ell", "particle_hole", "so5_rep", "delta"],
            [
                {
                    "level_index": "a",
                    "ell": 0,
                    "particle_hole": 1,
                    "so5_rep": "C2=10",
                    "delta": 4.1,
                },
                {
                    "level_index": "b",
                    "ell": 0,
                    "particle_hole": 1,
                    "so5_rep": "C2=10",
                    "delta": 5.2,
                },
                {
                    "level_index": "c",
                    "ell": 0,
                    "particle_hole": 1,
                    "so5_rep": "C2=10",
                    "delta": 7.0,
                },
            ],
        )

        rows, summaries = compare.run_comparison(
            reference_path, computed_path, output_path, summary_path
        )

        self.assertTrue(output_path.is_file())
        self.assertTrue(summary_path.is_file())
        self.assertEqual(
            [row["match_status"] for row in rows],
            ["matched", "matched", "extra", "missing"],
        )
        self.assertEqual(
            [row["reference_classification"] for row in rows[:2]], ["P", "U"]
        )
        self.assertEqual(rows[3]["reference_classification"], "D")
        self.assertEqual(rows[0]["representation"], "81")
        self.assertEqual(rows[3]["representation"], "91")

        total = summaries[-1]
        self.assertEqual(total["representation"], "ALL")
        self.assertEqual(total["reference_count"], "3")
        self.assertEqual(total["computed_count"], "3")
        self.assertEqual(total["matched_count"], "2")
        self.assertEqual(total["missing_count"], "1")
        self.assertEqual(total["extra_count"], "1")
        self.assertAlmostEqual(float(total["mean_abs_delta_residual"]), 0.15)

    def test_published_reference_is_accepted_without_computed_result(self) -> None:
        rows = compare.read_spectrum(compare.DEFAULT_REFERENCE, reference=True)
        self.assertEqual(len(rows), 129)
        self.assertEqual(sum(row["representation"] == "81" for row in rows), 6)
        self.assertEqual(sum(row["representation"] == "91" for row in rows), 1)
        self.assertEqual(sum(row["classification"] == "P" for row in rows), 23)


if __name__ == "__main__":
    unittest.main()
