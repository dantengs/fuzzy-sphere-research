"""Regression tests for the N=9 spectrum integrity/normalization gate."""

from __future__ import annotations

import csv
import json
import tempfile
import unittest
from pathlib import Path

import validate_normalize_n9_spectrum as validator


TEST_TMP = Path(__file__).resolve().parent / "results"


def make_row(sector: int, state: int) -> dict[str, object]:
    labels = validator.expected_sector_labels(sector)
    energy = 100.0 * sector + state + 10.0
    ell = 0
    l2 = 0.0
    c2 = 0.0
    rep = "1"
    if sector == 1 and state == 1:
        energy = 0.0
    elif sector == 1 and state == 2:
        energy, ell, l2 = 3.0, 2, 6.0
    elif sector == 2 and state == 1:
        energy, ell, l2, c2, rep = 2.0, 1, 2.0, 3.0, "10"
    return {
        "nm": 9,
        "sector_index": sector,
        "state_index": state,
        "energy": energy,
        "l2": l2,
        "ell": ell,
        "c2": c2,
        "so5_rep": rep,
        "particle_hole": labels[0],
        "cartan_x1": labels[1],
        "cartan_x2": labels[2],
        "exchange_x": labels[3],
        "rotation_y": labels[4],
        "basis_dimension": 1000 + sector,
        "h_residual": 1e-10,
    }


def write_sector(root: Path, sector: int, mutate=None) -> None:
    rows = [make_row(sector, state) for state in range(1, 51)]
    if mutate is not None:
        mutate(rows)
    sector_dir = root / "sectors"
    sector_dir.mkdir(parents=True, exist_ok=True)
    with (sector_dir / f"sector_{sector:02d}.csv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.DictWriter(handle, fieldnames=validator.SECTOR_COLUMNS)
        writer.writeheader()
        writer.writerows(rows)
    (root / f"sector_{sector:02d}.json").write_text(
        json.dumps(
            {
                "sector": sector,
                "exit_code": 0,
                "termination": "completed",
                "states": 50,
                "v0": -0.915,
                "wall_seconds": 1.0,
                "peak_working_set_gib": 1.0,
            }
        ),
        encoding="utf-8",
    )


def write_metadata(root: Path) -> None:
    (root / "run_metadata.json").write_text(
        json.dumps(
            {
                "model_id": "so5_dqcp_sp4_half_filled",
                "nm": 9,
                "v0": -0.915,
                "states_per_sector": 50,
                "sectors_requested": list(range(1, 21)),
                "run_root": str(root.resolve()),
            }
        ),
        encoding="utf-8",
    )


class N9SpectrumValidatorTests(unittest.TestCase):
    def test_partial_reports_completed_and_withholds_normalized_csv(self) -> None:
        with tempfile.TemporaryDirectory(dir=TEST_TMP) as directory:
            root = Path(directory)
            write_metadata(root)
            for sector in range(1, 4):
                write_sector(root, sector)
            report = validator.validate_run(root)
            self.assertEqual(report["status"], "partial")
            self.assertEqual(report["inventory"]["completed_sectors"], [1, 2, 3])
            self.assertEqual(report["inventory"]["missing_csv_sectors"], list(range(4, 21)))
            self.assertIsNone(report["outputs"]["normalized_spectrum"])
            self.assertTrue((root / "n9_spectrum_manifest.json").is_file())
            self.assertTrue((root / "n9_spectrum_validation.json").is_file())
            self.assertFalse((root / "so5_nm9_spectrum_normalized.csv").exists())

    def test_full_20x50_passes_calibration_and_writes_standard_schema(self) -> None:
        with tempfile.TemporaryDirectory(dir=TEST_TMP) as directory:
            root = Path(directory)
            write_metadata(root)
            for sector in range(1, 21):
                write_sector(root, sector)
            report = validator.validate_run(root)
            self.assertEqual(report["status"], "passed", report["errors"])
            self.assertEqual(report["inventory"]["raw_rows_read"], 1000)
            self.assertAlmostEqual(report["calibration"]["current_delta"], 2.0)
            self.assertAlmostEqual(report["calibration"]["stress_delta"], 3.0)
            output = Path(report["outputs"]["normalized_spectrum"])
            with output.open(encoding="utf-8", newline="") as handle:
                reader = csv.DictReader(handle)
                rows = list(reader)
                self.assertEqual(tuple(reader.fieldnames or []), validator.NORMALIZED_COLUMNS)
            self.assertEqual(len(rows), 1000)
            self.assertEqual(rows[0]["delta"], "0")
            self.assertEqual(rows[1]["delta"], "2")
            self.assertEqual(rows[2]["delta"], "3")

    def test_duplicate_raw_key_fails_closed(self) -> None:
        with tempfile.TemporaryDirectory(dir=TEST_TMP) as directory:
            root = Path(directory)
            write_metadata(root)
            for sector in range(1, 21):
                if sector == 4:
                    write_sector(
                        root,
                        sector,
                        lambda rows: rows[-1].update(state_index=49),
                    )
                else:
                    write_sector(root, sector)
            report = validator.validate_run(root)
            self.assertEqual(report["status"], "failed")
            self.assertTrue(any("duplicate raw key" in error for error in report["errors"]))
            self.assertFalse((root / "so5_nm9_spectrum_normalized.csv").exists())

    def test_low_energy_unresolved_rep_fails_closed(self) -> None:
        with tempfile.TemporaryDirectory(dir=TEST_TMP) as directory:
            root = Path(directory)
            write_metadata(root)
            for sector in range(1, 21):
                if sector == 3:
                    def mutate(rows):
                        rows[0].update(energy=4.0, c2=123.0, so5_rep="C2=123.0")
                    write_sector(root, sector, mutate)
                else:
                    write_sector(root, sector)
            report = validator.validate_run(root)
            self.assertEqual(report["status"], "failed")
            self.assertTrue(any("unresolved rep" in error for error in report["errors"]))
            self.assertFalse((root / "so5_nm9_spectrum_normalized.csv").exists())

    def test_residual_and_sector_label_violations_fail_closed(self) -> None:
        with tempfile.TemporaryDirectory(dir=TEST_TMP) as directory:
            root = Path(directory)
            write_metadata(root)
            for sector in range(1, 21):
                if sector == 6:
                    def mutate(rows):
                        rows[0].update(h_residual=5e-7, rotation_y=1)
                    write_sector(root, sector, mutate)
                else:
                    write_sector(root, sector)
            report = validator.validate_run(root)
            self.assertEqual(report["status"], "failed")
            self.assertTrue(any("is not below" in error for error in report["errors"]))
            self.assertTrue(any("labels=" in error for error in report["errors"]))
            self.assertFalse((root / "so5_nm9_spectrum_normalized.csv").exists())


if __name__ == "__main__":
    unittest.main()
