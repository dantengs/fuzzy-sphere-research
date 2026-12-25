from __future__ import annotations

import csv
import unittest
from pathlib import Path

import benchmark_block_ope as benchmark


RESULT_FIELDS = [
    "nm",
    *benchmark.BASIS_FIELDS,
    *benchmark.DIMENSIONS,
    *benchmark.OPE_COEFFICIENTS,
    *benchmark.BACKWARD_FIELDS.values(),
]


def write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, object]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def result_row(nm: int, shift: float = 0.0, backward_shift: float = 0.0) -> dict[str, object]:
    row: dict[str, object] = {
        "nm": nm,
        "basis_even_dim": 1000,
        "basis_phi00_dim": 2000,
        "basis_weight11_dim": 10000,
        "delta_phi": 0.58 + shift,
        "delta_s": 2.8 + shift,
        "delta_t": 1.45 + shift,
        "delta_j": 2.0 + shift,
        "delta_stress": 3.0 + shift,
        "f_phi_phi_s": 0.18 + shift,
        "f_phi_phi_j": 0.75 + shift,
        "f_phi_phi_t": 1.18 + shift,
        "f_phi_phi_stress": 0.12 + shift,
    }
    for name, back_name in benchmark.BACKWARD_FIELDS.items():
        row[back_name] = float(row[name]) + backward_shift
    return row


class BlockOpeBenchmarkTests(unittest.TestCase):
    def setUp(self) -> None:
        # Relative paths avoid a Windows/Python locale issue that can corrupt
        # non-ASCII absolute workspace paths in a sandboxed subprocess.
        self.root = Path(".")
        self.monolithic = self.root / "_test_block_ope_monolithic.csv"
        self.blocked = self.root / "_test_block_ope_blocked.csv"
        self.resources = self.root / "_test_block_ope_resources.csv"
        for path in (self.monolithic, self.blocked, self.resources):
            self.addCleanup(path.unlink, missing_ok=True)

    def write_results(
        self,
        monolithic_rows: list[dict[str, object]],
        blocked_rows: list[dict[str, object]],
    ) -> None:
        write_csv(self.monolithic, RESULT_FIELDS, monolithic_rows)
        write_csv(self.blocked, RESULT_FIELDS, blocked_rows)

    def test_passes_and_summarizes_resource_reductions(self) -> None:
        mono = result_row(6)
        blocked = result_row(6, shift=2e-10, backward_shift=1e-10)
        blocked["basis_even_dim"] = 250
        blocked["basis_phi00_dim"] = 500
        blocked["basis_weight11_dim"] = 2000
        self.write_results([mono], [blocked])

        resource_fields = [
            "nm",
            "variant",
            "stage",
            "wall_time_s",
            "peak_rss_gib",
            "basis_dimension",
            "nnz",
        ]
        write_csv(
            self.resources,
            resource_fields,
            [
                {
                    "nm": 6,
                    "variant": "monolithic",
                    "stage": "build",
                    "wall_time_s": 80,
                    "peak_rss_gib": 20,
                    "basis_dimension": 10000,
                    "nnz": 60000,
                },
                {
                    "nm": 6,
                    "variant": "monolithic",
                    "stage": "solve",
                    "wall_time_s": 20,
                    "peak_rss_gib": 16,
                    "basis_dimension": 10000,
                    "nnz": 60000,
                },
                {
                    "nm": 6,
                    "variant": "blocked",
                    "stage": "sector-1",
                    "wall_time_s": 90,
                    "peak_rss_gib": 4,
                    "basis_dimension": 2000,
                    "nnz": 10000,
                },
                {
                    "nm": 6,
                    "variant": "blocked",
                    "stage": "merge",
                    "wall_time_s": 60,
                    "peak_rss_gib": 1,
                    "basis_dimension": 100,
                    "nnz": 100,
                },
            ],
        )

        result = benchmark.run_benchmark(
            self.monolithic, self.blocked, resource_path=self.resources
        )
        self.assertTrue(result.passed)
        checks = [row for row in result.rows if row["status"] in {"pass", "fail"}]
        self.assertEqual(len(checks), 13)
        self.assertTrue(all(row["status"] == "pass" for row in checks))

        resources = {
            row["quantity"]: row
            for row in result.rows
            if row["category"] == "resource"
        }
        self.assertEqual(float(resources["wall_time_s"]["monolithic_value"]), 100)
        self.assertEqual(float(resources["wall_time_s"]["blocked_value"]), 150)
        self.assertAlmostEqual(
            float(resources["wall_time_s"]["blocked_over_monolithic"]), 1.5
        )
        self.assertAlmostEqual(
            float(resources["peak_rss_bytes"]["monolithic_over_blocked"]), 5.0
        )
        self.assertAlmostEqual(
            float(resources["basis_dimension"]["monolithic_over_blocked"]), 5.0
        )
        self.assertAlmostEqual(
            float(resources["nnz"]["monolithic_over_blocked"]), 6.0
        )
        self.assertIn("blocked/mono=1.5x", result.text)
        self.assertIn("reduction=5x", result.text)

    def test_threshold_failure_and_cli_exit_code(self) -> None:
        self.write_results([result_row(5)], [result_row(5, shift=1e-3)])
        output = self.root / "comparison.csv"
        text_output = self.root / "comparison.txt"
        self.addCleanup(output.unlink, missing_ok=True)
        self.addCleanup(text_output.unlink, missing_ok=True)

        exit_code = benchmark.main(
            [
                "--monolithic",
                str(self.monolithic),
                "--blocked",
                str(self.blocked),
                "--output-csv",
                str(output),
                "--output-text",
                str(text_output),
            ]
        )
        self.assertEqual(exit_code, 1)
        self.assertTrue(output.is_file())
        self.assertTrue(text_output.is_file())
        with output.open(newline="", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle))
        failed = [row for row in rows if row["status"] == "fail"]
        self.assertEqual(len(failed), 9)
        self.assertIn("overall=FAIL", text_output.read_text(encoding="utf-8"))

    def test_forward_backward_closure_is_checked_independently(self) -> None:
        mono = result_row(7)
        blocked = result_row(7)
        blocked["f_phi_phi_j_back"] = float(blocked["f_phi_phi_j"]) + 2e-6
        self.write_results([mono], [blocked])

        result = benchmark.run_benchmark(self.monolithic, self.blocked)
        self.assertFalse(result.passed)
        failed = [row for row in result.rows if row["status"] == "fail"]
        self.assertEqual(len(failed), 1)
        self.assertEqual(failed[0]["quantity"], "f_phi_phi_j_forward_back")
        self.assertAlmostEqual(
            float(failed[0]["blocked_forward_back_error"]), 2e-6
        )

    def test_fail_closed_for_missing_metric_and_mismatched_n(self) -> None:
        mono = result_row(4)
        blocked = result_row(4)
        self.write_results([mono], [blocked])

        with self.blocked.open(newline="", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle))
        rows[0]["delta_t"] = ""
        write_csv(self.blocked, RESULT_FIELDS, rows)
        with self.assertRaisesRegex(benchmark.BenchmarkInputError, "Missing delta_t"):
            benchmark.run_benchmark(self.monolithic, self.blocked)

        self.write_results([result_row(4)], [result_row(5)])
        with self.assertRaisesRegex(benchmark.BenchmarkInputError, "N sets differ"):
            benchmark.run_benchmark(self.monolithic, self.blocked)

    def test_resource_csv_requires_both_variants_and_all_metrics(self) -> None:
        self.write_results([result_row(6)], [result_row(6)])
        fields = [
            "variant",
            "stage",
            "wall_time_s",
            "peak_rss",
            "basis_dimension",
            "nnz",
        ]
        write_csv(
            self.resources,
            fields,
            [
                {
                    "variant": "monolithic",
                    "stage": "solve",
                    "wall_time_s": "00:01:30",
                    "peak_rss": "2GiB",
                    "basis_dimension": 100,
                    "nnz": 1000,
                }
            ],
        )
        with self.assertRaisesRegex(benchmark.BenchmarkInputError, "lacks blocked"):
            benchmark.run_benchmark(
                self.monolithic, self.blocked, resource_path=self.resources
            )


if __name__ == "__main__":
    unittest.main()
