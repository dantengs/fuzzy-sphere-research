#!/usr/bin/env python3

from __future__ import annotations

import csv
import hashlib
import json
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (BASELINE_THRESHOLD, CHANNELS, CHANNEL_IDS, MODEL_ID, NM,
                    count_at, load_validated_inputs)
from merge_validate import merge
from run_channel import run


VALUES = {
    "n10_ch_0012": [0.231, 12.17],
    "n10_ch_0017": [0.0, 0.00003, 0.175, 3.11],
    "n10_ch_0022": [0.003, 0.262, 11.0, 14.0, 18.0],
    "n10_ch_0024": [0.00008, 0.0052, 0.127, 6.8, 10.2, 14.5],
    "n10_ch_0025": [0.138, 13.0, 17.8, 20.0],
    "n10_ch_0030": [0.0, 0.153, 0.201],
    "n10_ch_0039": [0.315],
    "n10_ch_0041": [0.0, 0.0013, 0.172, 0.829, 9.5, 16.2],
    "n10_ch_0061": [0.118, 17.9, 20.5],
}


def file_hash(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def make_baseline(root: Path) -> dict[str, str]:
    merged = root / "merged"
    merged.mkdir(parents=True)
    diag_fields = [
        "model_id", "nm", "shard_id", "channel_id", "so5_rep", "spin", "parity",
        "source_state_count", "target_state_count", "threshold_count_t0p10",
        "threshold_count_t0p25", "threshold_count_t0p50", "threshold_gap_t0p25",
        "nested50_missing_source_count", "nested50_max_projector_weight_difference",
        "threshold_sensitive", "eigensolver_cutoff_sensitive", "cutoff_closed", "status",
    ]
    diag_rows = []
    for channel_id, shard_id in CHANNELS:
        values = VALUES[channel_id]
        below = [value for value in values if value <= BASELINE_THRESHOLD + 1e-12]
        above = [value for value in values if value > BASELINE_THRESHOLD + 1e-12]
        gap = "Inf" if not above else str(min(above) - (max(below) if below else 0.0))
        diag_rows.append({
            "model_id": MODEL_ID, "nm": NM, "shard_id": shard_id,
            "channel_id": channel_id, "so5_rep": 1, "spin": 0, "parity": "+",
            "source_state_count": len(values), "target_state_count": len(values) + 1,
            "threshold_count_t0p10": count_at(values, 0.1),
            "threshold_count_t0p25": count_at(values, 0.25),
            "threshold_count_t0p50": count_at(values, 0.5),
            "threshold_gap_t0p25": gap, "nested50_missing_source_count": 0,
            "nested50_max_projector_weight_difference": 0.0,
            "threshold_sensitive": "true", "eigensolver_cutoff_sensitive": "false",
            "cutoff_closed": "true", "status": "PASS",
        })
    for index in range(52):
        diag_rows.append({
            "model_id": MODEL_ID, "nm": NM, "shard_id": f"dummy_{index:02d}",
            "channel_id": f"n10_dummy_{index:04d}", "so5_rep": 1, "spin": 0,
            "parity": "+", "source_state_count": 1, "target_state_count": 1,
            "threshold_count_t0p10": 1, "threshold_count_t0p25": 1,
            "threshold_count_t0p50": 1, "threshold_gap_t0p25": "Inf",
            "nested50_missing_source_count": 0,
            "nested50_max_projector_weight_difference": 0.0,
            "threshold_sensitive": "false", "eigensolver_cutoff_sensitive": "false",
            "cutoff_closed": "true", "status": "PASS",
        })
    diag_path = merged / "channel_diagnostics.csv"
    with diag_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=diag_fields, lineterminator="\n")
        writer.writeheader(); writer.writerows(diag_rows)

    mode_fields = ["model_id", "nm", "channel_id", "mode_index", "k2", "shard_id"]
    mode_path = merged / "k2_modes.csv"
    with mode_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=mode_fields, lineterminator="\n")
        writer.writeheader()
        for channel_id, shard_id in CHANNELS:
            for index, value in enumerate(VALUES[channel_id], 1):
                writer.writerow({"model_id": MODEL_ID, "nm": NM, "channel_id": channel_id,
                                 "mode_index": index, "k2": value, "shard_id": shard_id})
    return {"channel_diagnostics.csv": file_hash(diag_path), "k2_modes.csv": file_hash(mode_path)}


class ThresholdScanTests(unittest.TestCase):
    def temporary_directory(self):
        return tempfile.TemporaryDirectory(dir=Path(__file__).resolve().parent)

    def test_happy_path_and_merge(self) -> None:
        with self.temporary_directory() as raw:
            root = Path(raw); baseline = root / "baseline"; output = root / "output"
            hashes = make_baseline(baseline)
            for index in range(9):
                run(index, baseline, output, "test-revision", hashes)
            merged = merge(baseline, output, hashes)
            payload = json.loads((merged / "merge_summary.json").read_text(encoding="utf-8"))
            self.assertEqual(payload["channel_count"], 9)
            self.assertEqual(payload["pass_count"], 6)
            self.assertEqual(payload["warn_count"], 3)
            self.assertFalse(payload["heavy_ed_required"])

    def test_input_hash_mismatch_is_rejected(self) -> None:
        with self.temporary_directory() as raw:
            baseline = Path(raw) / "baseline"; hashes = make_baseline(baseline)
            hashes["k2_modes.csv"] = "0" * 64
            with self.assertRaisesRegex(ValueError, "input hash mismatch"):
                load_validated_inputs(baseline, hashes)

    def test_whitelist_pollution_is_rejected(self) -> None:
        with self.temporary_directory() as raw:
            baseline = Path(raw) / "baseline"; hashes = make_baseline(baseline)
            path = baseline / "merged" / "channel_diagnostics.csv"
            with path.open(encoding="utf-8", newline="") as handle:
                rows = list(csv.DictReader(handle))
            rows[-1]["threshold_sensitive"] = "true"
            with path.open("w", encoding="utf-8", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
                writer.writeheader(); writer.writerows(rows)
            hashes["channel_diagnostics.csv"] = file_hash(path)
            with self.assertRaisesRegex(ValueError, "whitelist mismatch"):
                load_validated_inputs(baseline, hashes)

    def test_missing_channel_is_rejected(self) -> None:
        with self.temporary_directory() as raw:
            root = Path(raw); baseline = root / "baseline"; output = root / "output"
            hashes = make_baseline(baseline)
            for index in range(8):
                run(index, baseline, output, "test-revision", hashes)
            with self.assertRaisesRegex(ValueError, "nine-item whitelist"):
                merge(baseline, output, hashes)

    def test_corrupt_receipt_is_rejected(self) -> None:
        with self.temporary_directory() as raw:
            root = Path(raw); baseline = root / "baseline"; output = root / "output"
            hashes = make_baseline(baseline)
            for index in range(9):
                run(index, baseline, output, "test-revision", hashes)
            receipt = output / "channels" / CHANNEL_IDS[0] / "receipt.json"
            receipt.write_text("{}\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "artifact hash mismatch"):
                merge(baseline, output, hashes)


if __name__ == "__main__":
    unittest.main()
