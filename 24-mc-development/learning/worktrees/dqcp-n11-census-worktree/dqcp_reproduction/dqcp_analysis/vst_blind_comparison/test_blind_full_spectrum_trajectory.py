#!/usr/bin/env python3
"""Regression tests for the bootstrap-free blind full-spectrum runner."""

from __future__ import annotations

import csv
import hashlib
import json
import os
import shutil
import sys
import unittest
import uuid
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import blind_full_spectrum_trajectory as subject


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_csv(path: Path, fields: list[str], rows: list[dict[str, object]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader(); writer.writerows(rows)


def read_rows(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


class BlindFullSpectrumTrajectoryTest(unittest.TestCase):
    def make_fixture(self) -> tuple[Path, dict[str, Path]]:
        # The caller may point this at a sandbox-writable test root.  Falling
        # back to the working directory is convenient for ordinary checkout CI.
        scratch = Path(os.environ.get("FUZZY_BLIND_TEST_TMP", str(Path.cwd() / "test_tmp")))
        scratch.mkdir(parents=True, exist_ok=True)
        # Do not use tempfile.mkdtemp here: on some Windows managed profiles it
        # creates an ACL that prevents the same sandboxed interpreter creating
        # fixture descendants.
        root = scratch / ("blind_full_" + uuid.uuid4().hex)
        root.mkdir()
        self.addCleanup(shutil.rmtree, root, ignore_errors=True)
        data = root / "optimization" / "inputs"; data.mkdir(parents=True)
        fields = list(subject.REQUIRED_LEVEL_FIELDS)
        levels: list[dict[str, object]] = []
        for n in subject.PRIMARY_NS:
            # The first ordinal is KK-primary at all N; the second is a
            # cardinality-changing/mixed diagnostic branch.
            for rank, delta, classification in ((1, 1.0 + 1/n, subject.KK_HEADLINE), (2, 3.0 + 1/n, "K_mixed")):
                levels.append({"level_id": f"N{n}::L{rank}", "model_id": subject.MODEL_ID, "nm": n, "rank": rank,
                    "raw_key": f"L{rank}", "delta": delta, "energy": 10+delta, "spin": 0, "so5_rep": "1", "parity": "+",
                    "exact_sector": "SO5[1]|l=0|P=+", "analysis_window": "inside_Delta_le_5p5", "zero_weight_multiplicity": 1,
                    "max_h_residual": 1e-12, "kk_classification": classification, "kk_confidence": "high", "kk_cutoff_sensitive": "false",
                    "kk_channel_id": f"n{n}_ch", "kk_primary_weight_t0p25": 1.0})
        # A birth at N9 creates a second exact sector ordinal and an outside
        # level verifies lossless retention without fitting.
        for n in (7, 8, 9, 10):
            levels.append({"level_id": f"N{n}::T1", "model_id": subject.MODEL_ID, "nm": n, "rank": 3,
                "raw_key": "T1", "delta": 2.0 + 1/n, "energy": 12.0, "spin": 0, "so5_rep": "14", "parity": "+",
                "exact_sector": "SO5[14]|l=0|P=+", "analysis_window": "inside_Delta_le_5p5", "zero_weight_multiplicity": 1,
                "max_h_residual": 1e-12, "kk_classification": subject.KK_HEADLINE, "kk_confidence": "high", "kk_cutoff_sensitive": "false",
                "kk_channel_id": f"n{n}_t", "kk_primary_weight_t0p25": 1.0})
        levels.append({"level_id":"N10::OUT", "model_id":subject.MODEL_ID, "nm":10, "rank":4, "raw_key":"OUT", "delta":6.0,
            "energy":16.0, "spin":0, "so5_rep":"1", "parity":"+", "exact_sector":"SO5[1]|l=0|P=+",
            "analysis_window":"retained_outside_fit_window", "zero_weight_multiplicity":1, "max_h_residual":1e-12,
            "kk_classification":"out_of_saved_window_Delta_gt_5p5", "kk_confidence":"none", "kk_cutoff_sensitive":"false", "kk_channel_id":"", "kk_primary_weight_t0p25":""})
        inventory = data / "level_inventory.csv"; write_csv(inventory, fields, levels)
        source = data / "source_manifest.csv"
        write_csv(source, ["role","path","sha256","rows"], [{"role":"derived_output","path":"/immutable/level_inventory.csv","sha256":digest(inventory),"rows":len(levels)}])
        validation = data / "validation.json"; validation.write_text('{"status":"PASS"}\n', encoding="utf-8")
        ledger = data / "ledger.csv"
        ledger_rows = []
        for n in range(4, 11):
            ledger_rows.append({"nm":n,"model_id":subject.MODEL_ID,"headline_spectrum_eligibility":"eligible" if n >= 6 else "exclude"})
        write_csv(ledger, ["nm","model_id","headline_spectrum_eligibility"], ledger_rows)
        protocol = data / "protocol.json"; protocol.write_text(json.dumps({"status":"LOCKED_BEFORE_BOOTSTRAP_NUMERIC_ACCESS", "scope":{"primary_sequence":{"N":[6,7,8,9,10]}}, "finite_size_fits":{"primary":{"N":[6,7,8,9,10]}}}), encoding="utf-8")
        fuzzy = data / "fuzzy.json"; fuzzy.write_text(json.dumps({"primary_N":[6,7,8,9,10], "files":[
            {"role":"full_spectrum_source_manifest","path":str(source.relative_to(root)),"sha256":digest(source)},
            {"role":"full_spectrum_validation","path":str(validation.relative_to(root)),"sha256":digest(validation)},
            {"role":"qualification_ledger_csv","path":str(ledger.relative_to(root)),"sha256":digest(ledger)}]}), encoding="utf-8")
        return root, {"protocol":protocol,"fuzzy":fuzzy,"inventory":inventory,"source":source,"validation":validation,"ledger":ledger}

    def argv(self, root: Path, files: dict[str, Path], output: Path) -> list[str]:
        return ["--project-root",str(root),"--protocol",str(files["protocol"]),"--fuzzy-manifest",str(files["fuzzy"]),
            "--level-inventory",str(files["inventory"]),"--derived-source-manifest",str(files["source"]),
            "--full-spectrum-validation",str(files["validation"]),"--ledger",str(files["ledger"]),"--output-dir",str(output)]

    def test_preserves_levels_tracks_and_registered_models(self) -> None:
        root, files = self.make_fixture(); out = root / "out"
        result = subject.run(subject.parser().parse_args(self.argv(root, files, out)))
        self.assertEqual(result["status"], "PASS")
        inventory = read_rows(out / "level_inventory.csv")
        self.assertEqual(len(inventory), 15)
        tracks = read_rows(out / "trajectories.csv")
        self.assertTrue(any(row["trajectory_status"] == "KK_PRIMARY_HEADLINE_ELIGIBLE" for row in tracks))
        self.assertTrue(any(row["branch_disposition"] == "split_merge_ambiguity_preserved" for row in tracks))
        fits = read_rows(out / "finite_size_fits.csv")
        models = {row["model"] for row in fits if row["fit_status"] == "OK"}
        self.assertEqual(models, {"M1", "M2", "M3", "Q1"})
        self.assertTrue(any(row["fit_status"] == "LOO_DIAGNOSTIC" for row in fits))
        self.assertTrue(any(row["fit_status"] == "SECONDARY_DIAGNOSTIC_ONLY" and row["model"] == "M2" for row in fits))
        dispositions = read_rows(out / "dispositions.csv")
        self.assertTrue(any(row["record_id"] == "N5" for row in dispositions))

    def test_hash_tamper_fails_before_output(self) -> None:
        root, files = self.make_fixture(); files["inventory"].write_text("tampered\n", encoding="utf-8")
        with self.assertRaises(subject.ValidationError):
            subject.run(subject.parser().parse_args(self.argv(root, files, root / "out")))
        self.assertFalse((root / "out").exists())

    def test_output_directory_is_create_only(self) -> None:
        root, files = self.make_fixture(); out = root / "out"
        subject.run(subject.parser().parse_args(self.argv(root, files, out)))
        with self.assertRaises(subject.ValidationError):
            subject.run(subject.parser().parse_args(self.argv(root, files, out)))

    def test_no_bootstrap_columns(self) -> None:
        root, files = self.make_fixture(); out = root / "out"
        subject.run(subject.parser().parse_args(self.argv(root, files, out)))
        for path in out.glob("*.csv"):
            self.assertNotIn("bootstrap", path.read_text(encoding="utf-8").lower())


if __name__ == "__main__": unittest.main()
