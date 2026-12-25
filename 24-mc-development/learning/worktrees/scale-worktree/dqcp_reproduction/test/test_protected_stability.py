from __future__ import annotations

import csv
import importlib.util
import math
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).resolve().parents[1] / "o5_run" / "score_protected_stability.py"
SPEC = importlib.util.spec_from_file_location("score_protected_stability", SCRIPT)
assert SPEC is not None and SPEC.loader is not None
MODULE = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = MODULE
SPEC.loader.exec_module(MODULE)


class ProtectedStabilityTest(unittest.TestCase):
    def write_scan(self, directory: Path, nm: int, rows: list[dict[str, object]]) -> Path:
        path = directory / f"scan_nm{nm}.csv"
        columns = ["nm", "u1", "h1", "protected_valid", *MODULE.OBSERVABLES]
        with path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=columns)
            writer.writeheader()
            for row in rows:
                writer.writerow({"nm": nm, **row})
        return path

    @staticmethod
    def row(u1: str, h1: str, scale: float, valid: bool = True) -> dict[str, object]:
        return {
            "u1": u1,
            "h1": h1,
            "protected_valid": str(valid).lower(),
            "delta_phi_protected": 0.5 * scale,
            "delta_s_protected": 1.5 * scale,
            "delta_t2_protected": 1.2 * scale,
            "delta_t4_protected": 2.8 * scale,
        }

    def test_equal_weight_rms_and_sorted_csv(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            scan4 = self.write_scan(
                directory,
                4,
                [self.row("0.20", "-0.10", 1.0), self.row("0.19", "-0.10", 1.0)],
            )
            scan5 = self.write_scan(
                directory,
                5,
                [self.row("0.2", "-0.1", 1.1), self.row("0.19", "-0.10", 1.2)],
            )

            scans = MODULE.load_scans([scan5, scan4])
            results = MODULE.score_scans(scans)
            self.assertEqual([scan.nm for scan in scans], [4, 5])
            self.assertEqual(len(results), 2)
            self.assertEqual(str(results[0].u1), "0.2")
            self.assertTrue(
                math.isclose(results[0].score, 2.0 * 0.1 / 2.1, abs_tol=1e-14)
            )
            self.assertTrue(
                math.isclose(results[1].score, 2.0 * 0.2 / 2.2, abs_tol=1e-14)
            )

            output = directory / "ranked.csv"
            MODULE.write_results(output, scans, results)
            with output.open(newline="", encoding="utf-8") as handle:
                ranked = list(csv.DictReader(handle))
            self.assertEqual([row["rank"] for row in ranked], ["1", "2"])
            self.assertEqual(ranked[0]["u1"], "0.2")
            self.assertIn(
                "pair_nm4_nm5_symmetric_relative_rms", ranked[0]
            )
            self.assertIn(
                "symmetric_relative_nm4_nm5_delta_t4_protected", ranked[0]
            )

    def test_only_common_protected_valid_points_are_scored(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp)
            common = self.row("0.197", "-0.0985", 1.0)
            scan4 = self.write_scan(
                directory,
                4,
                [common, self.row("0.2", "-0.1", 1.0)],
            )
            scan5 = self.write_scan(
                directory,
                5,
                [self.row("0.1970", "-0.09850", 1.05), self.row("0.2", "-0.1", 1.0, False)],
            )
            scan6 = self.write_scan(
                directory,
                6,
                [self.row("0.197", "-0.0985", 1.1025)],
            )

            scans = MODULE.load_scans([scan4, scan5, scan6])
            results = MODULE.score_scans(scans)
            self.assertEqual(len(results), 1)
            self.assertEqual(len(results[0].pair_scores), 2)
            expected = 2.0 * 0.05 / 2.05
            self.assertTrue(math.isclose(results[0].score, expected, abs_tol=1e-14))


if __name__ == "__main__":
    unittest.main()
