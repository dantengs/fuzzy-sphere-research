from __future__ import annotations

import csv
import importlib.util
import os
import shutil
import sys
import unittest
import uuid
from pathlib import Path
from unittest import mock


HERE = Path(__file__).resolve().parent
SCRIPT = HERE / "extrapolate_dqcp_full_spectrum_n6_n10_20260905_v1.py"
SPEC = importlib.util.spec_from_file_location("full_extrap", SCRIPT)
assert SPEC and SPEC.loader
MODULE = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = MODULE
SPEC.loader.exec_module(MODULE)


def write(path: Path, rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


class FullSpectrumExtrapolationTest(unittest.TestCase):
    def setUp(self) -> None:
        temporary_parent = Path(os.environ.get("DQCP_TEST_TMPDIR", HERE / "_test_full_extrapolation"))
        self.root = temporary_parent / f"dqcp_full_extrapolation_test_{uuid.uuid4().hex}"
        self.root.mkdir(parents=True)

    def tearDown(self) -> None:
        shutil.rmtree(self.root)

    def make_inputs(self, root: Path) -> tuple[Path, Path]:
        atlas = root / "atlas"
        for nm in MODULE.N_VALUES:
            rows = []
            for rank, (rep, spin, parity, delta) in enumerate((("1", 0, "+", 1 + 1 / nm), ("5", 0, "-", 2 + 1 / nm)), 1):
                rows.append({
                    "nm": nm,
                    "model_id": MODULE.MODEL_ID,
                    "rank": rank,
                    "raw_key": f"nm{nm}_physical_{rank:04d}",
                    "delta": delta,
                    "energy": 10 + delta,
                    "energy_gap": delta,
                    "l2": spin * (spin + 1),
                    "ell": spin,
                    "c2": 0 if rep == "1" else 2,
                    "so5_rep": rep,
                    "parity": parity,
                    "particle_hole": 1 if parity == "+" else -1,
                    "cartan_x1": 1,
                    "cartan_x2": 1,
                    "exchange_x": 1,
                    "rotation_y": 1,
                    "basis_dimension": 10,
                    "zero_weight_multiplicity": 1,
                    "max_h_residual": 1e-12,
                })
            write(atlas / f"nm{nm}" / "spectrum_normalized.csv", rows)
        roots = root / "roots.csv"
        write(roots, [{
            "bootstrap_root_id": "root1",
            "canonical_representation": "1",
            "spin": 0,
            "delta": 1.01,
            "comparison_eligible": "True",
        }])
        return atlas, roots

    def test_nonlossy_partition_and_exact_bootstrap_join(self) -> None:
        atlas, roots = self.make_inputs(self.root)
        expected = {nm: (2, 2) for nm in MODULE.N_VALUES}
        with mock.patch.object(MODULE, "EXPECTED_COUNTS", expected):
            validation = MODULE.run(atlas, roots, self.root / "out")
        self.assertEqual(validation["status"], "PASS")
        self.assertEqual(validation["counts"]["inventory"], 10)
        self.assertEqual(validation["counts"]["inside_window"], 10)
        self.assertEqual(validation["counts"]["fitted_tracks"], 2)
        edges = MODULE.read_csv(self.root / "out" / "bootstrap_comparison_edges.csv")
        self.assertEqual(len(edges), 1)
        self.assertEqual(edges[0]["fuzzy_parity"], "+")
        self.assertEqual(edges[0]["assignment_status"], "candidate_edge_not_operator_identification")

    def test_census_fails_closed(self) -> None:
        atlas, roots = self.make_inputs(self.root)
        with self.assertRaisesRegex(ValueError, "census mismatch"):
            MODULE.run(atlas, roots, self.root / "out")

    def test_full_coverage_maps_saved_and_outside_windows_exactly(self) -> None:
        atlas, roots = self.make_inputs(self.root)
        coverage_rows = []
        for nm in MODULE.N_VALUES:
            spectrum_path = atlas / f"nm{nm}" / "spectrum_normalized.csv"
            spectrum_rows = MODULE.read_csv(spectrum_path)
            spectrum_rows[1]["delta"] = str(6 + 1 / nm)
            spectrum_rows[1]["energy"] = str(16 + 1 / nm)
            write(spectrum_path, spectrum_rows)
            coverage_rows.extend((
                {
                    "model_id": MODULE.MODEL_ID,
                    "nm": nm,
                    "target_id": f"n{nm}_saved_0001",
                    "delta": spectrum_rows[0]["delta"],
                    "so5_rep": spectrum_rows[0]["so5_rep"],
                    "spin": spectrum_rows[0]["ell"],
                    "parity": spectrum_rows[0]["parity"],
                    "production_disposition": "scheduled_comparable_spin0_4",
                    "bootstrap_comparable": "true",
                    "channel_id": f"n{nm}_ch_0001",
                    "evidence_channel_id": f"n{nm}_ch_0001",
                    "evidence_source": "new_full_spectrum_KK",
                    "classification": "K_primary_subspace_supported",
                    "confidence": "high",
                    "cutoff_sensitive": "false",
                    "primary_weight_t0p25": "1",
                },
                {
                    "model_id": MODULE.MODEL_ID,
                    "nm": nm,
                    "target_id": f"n{nm}_outside_0001",
                    "delta": spectrum_rows[1]["delta"],
                    "so5_rep": spectrum_rows[1]["so5_rep"],
                    "spin": spectrum_rows[1]["ell"],
                    "parity": spectrum_rows[1]["parity"],
                    "production_disposition": MODULE.OUTSIDE_STATUS,
                    "bootstrap_comparable": "false",
                    "channel_id": "",
                    "evidence_channel_id": "",
                    "evidence_source": "none",
                    "classification": MODULE.OUTSIDE_STATUS,
                    "confidence": "none",
                    "cutoff_sensitive": "",
                    "primary_weight_t0p25": "",
                },
            ))
        coverage = self.root / "coverage.csv"
        write(coverage, coverage_rows)
        expected = {nm: (2, 1) for nm in MODULE.N_VALUES}
        with mock.patch.object(MODULE, "EXPECTED_COUNTS", expected):
            validation = MODULE.run(atlas, roots, self.root / "out", coverage)
        self.assertEqual(validation["counts"]["inventory"], 10)
        self.assertEqual(validation["counts"]["inside_window"], 5)
        inventory = MODULE.read_csv(self.root / "out" / "level_inventory.csv")
        outside = [row for row in inventory if row["analysis_window"] == "retained_outside_fit_window"]
        self.assertEqual(len(outside), 5)
        self.assertTrue(all(row["kk_classification"] == MODULE.OUTSIDE_STATUS for row in outside))

        coverage_rows[1]["production_disposition"] = "unexpected"
        write(self.root / "bad_coverage.csv", coverage_rows)
        with mock.patch.object(MODULE, "EXPECTED_COUNTS", expected):
            with self.assertRaisesRegex(ValueError, "outside-window coverage disposition"):
                MODULE.run(atlas, roots, self.root / "bad_out", self.root / "bad_coverage.csv")

        coverage_rows[1]["production_disposition"] = MODULE.OUTSIDE_STATUS
        write(self.root / "missing_coverage.csv", coverage_rows[:-1])
        with mock.patch.object(MODULE, "EXPECTED_COUNTS", expected):
            with self.assertRaisesRegex(ValueError, "coverage is missing atlas targets"):
                MODULE.run(atlas, roots, self.root / "missing_out", self.root / "missing_coverage.csv")


if __name__ == "__main__":
    unittest.main()
