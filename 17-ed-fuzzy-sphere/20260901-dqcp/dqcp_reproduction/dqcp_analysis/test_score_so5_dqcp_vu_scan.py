from __future__ import annotations

import csv
import unittest
from pathlib import Path

import score_so5_dqcp_vu_scan as score


def perfect_rows() -> list[dict[str, object]]:
    return [
        {"so5_rep": "1", "ell": 0, "particle_hole": 1, "delta": 0.0},
        {"so5_rep": "1", "ell": 0, "particle_hole": 1, "delta": 2.0},
        {"so5_rep": "1", "ell": 0, "particle_hole": 1, "delta": 4.0},
        {"so5_rep": "1", "ell": 1, "particle_hole": 1, "delta": 3.0},
        {"so5_rep": "1", "ell": 2, "particle_hole": 1, "delta": 3.0},
        {"so5_rep": "1", "ell": 2, "particle_hole": 1, "delta": 4.0},
        {"so5_rep": "1", "ell": 3, "particle_hole": 1, "delta": 4.0},
        {"so5_rep": "1", "ell": 2, "particle_hole": -1, "delta": 4.0},
        {"so5_rep": "5", "ell": 0, "particle_hole": -1, "delta": 0.6},
        {"so5_rep": "5", "ell": 0, "particle_hole": -1, "delta": 2.6},
        {"so5_rep": "5", "ell": 1, "particle_hole": -1, "delta": 1.6},
        {"so5_rep": "5", "ell": 2, "particle_hole": -1, "delta": 2.6},
        {"so5_rep": "10", "ell": 1, "particle_hole": 1, "delta": 2.0},
        {"so5_rep": "10", "ell": 2, "particle_hole": 1, "delta": 3.0},
        {"so5_rep": "10", "ell": 1, "particle_hole": -1, "delta": 3.0},
        {"so5_rep": "14", "ell": 0, "particle_hole": 1, "delta": 1.4},
        {"so5_rep": "14", "ell": 1, "particle_hole": 1, "delta": 2.4},
        {"so5_rep": "14", "ell": 2, "particle_hole": 1, "delta": 3.2},
        {"so5_rep": "14", "ell": 2, "particle_hole": 1, "delta": 3.4},
    ]


def write_spectrum(path: Path, rows: list[dict[str, object]], *, nm: int = 8, v0: float = -0.8904) -> None:
    fieldnames = ["nm", "v0", "so5_rep", "ell", "particle_hole", "delta"]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({"nm": nm, "v0": v0, **row})


class VUScanScoreTests(unittest.TestCase):
    def spectrum_path(self, name: str) -> Path:
        root = Path(__file__).resolve().parent / "results" / "_test_vu_scan_score"
        root.mkdir(parents=True, exist_ok=True)
        path = root / name
        self.addCleanup(path.unlink, missing_ok=True)
        return path

    def test_perfect_fixed_assignment_scores_zero(self) -> None:
        path = self.spectrum_path("perfect.csv")
        write_spectrum(path, perfect_rows())
        point, observables = score.score_spectrum(path)
        self.assertEqual(point["complete"], "true")
        self.assertEqual(point["is_paper_point"], "true")
        self.assertAlmostEqual(float(point["training_rms"]), 0.0)
        self.assertAlmostEqual(float(point["holdout_rms"]), 0.0)
        self.assertTrue(all(row["status"] == "computed" for row in observables))

    def test_tensor_descendant_uses_fixed_second_ordinal(self) -> None:
        grouped = score.group_levels([
            {"representation": "14", "spin": 2, "parity": 1, "delta": 3.2, "source_index": 1},
            {"representation": "14", "spin": 2, "parity": 1, "delta": 3.4, "source_index": 2},
        ])
        self.assertEqual(score.select_level(grouped, score.LevelKey("14", 2, 1, 2)), 3.4)

    def test_unregistered_high_casimir_is_retained(self) -> None:
        self.assertEqual(score._canonical_representation("C2=15.0"), "C2=15")

    def test_missing_level_is_fail_closed(self) -> None:
        rows = perfect_rows()
        rows = [row for row in rows if not (row["so5_rep"] == "5" and row["ell"] == 2)]
        path = self.spectrum_path("missing.csv")
        write_spectrum(path, rows)
        point, _ = score.score_spectrum(path)
        self.assertEqual(point["complete"], "false")
        self.assertEqual(point["holdout_rms"], "")
        self.assertEqual(point["missing_count"], "1")


if __name__ == "__main__":
    unittest.main()
