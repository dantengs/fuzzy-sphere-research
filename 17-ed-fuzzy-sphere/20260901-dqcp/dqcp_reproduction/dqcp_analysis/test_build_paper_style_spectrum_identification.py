"""Regression tests for the N=8 Appendix-style identification builder."""
from __future__ import annotations

import csv
import json
import unittest
from pathlib import Path

import build_paper_style_spectrum_identification as builder


OUT = Path(__file__).resolve().parent / "results" / "paper_style_spectrum_identification"


class PaperStyleIdentificationTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        builder.build()

    def test_contract_censuses_and_exact_inventory(self) -> None:
        with (OUT / "paper_style_spectrum_levels_n8.csv").open(encoding="utf-8", newline="") as handle:
            rows = list(csv.DictReader(handle))
        with (OUT / "paper_style_spectrum_paper_view_n8.csv").open(encoding="utf-8", newline="") as handle:
            paper = list(csv.DictReader(handle))
        self.assertEqual(len(rows), 180)
        self.assertEqual(len(paper), 97)
        self.assertEqual(sum(r["identification_code"] == "P_K" for r in rows), 15)
        self.assertFalse(any(r["identification_code"] == "!" for r in paper))
        self.assertFalse(any(r["render_label"] == "U" for r in paper))
        self.assertEqual({r["record_id"] for r in paper if r["identification_code"] == "I"}, {"n8_level_0001"})
        self.assertTrue(all("atlas_note" in r for r in rows))
        # Filtering the 180-row inventory must not erase representation rules
        # at the endpoints of the 97-row publication view.
        for index, row in enumerate(paper):
            next_rep = paper[index + 1]["so5_rep_canonical"] if index + 1 < len(paper) else None
            if next_rep != row["so5_rep_canonical"]:
                self.assertEqual(row["separator_after"], "representation_rule", row["record_id"])

    def test_edges_and_publication_exports(self) -> None:
        with (OUT / "paper_style_spectrum_bootstrap_edges_n8.csv").open(encoding="utf-8", newline="") as handle:
            edges = list(csv.DictReader(handle))
        self.assertEqual(len(edges), 12)
        for suffix in (".svg", ".pdf", ".png", ".tiff"):
            self.assertTrue((OUT / f"paper_style_spectrum_identification_n8{suffix}").is_file())
        report = json.loads((OUT / "validation_report.json").read_text(encoding="utf-8"))
        self.assertEqual(report["status"], "passed")
        manifest = json.loads((OUT / "source_manifest.json").read_text(encoding="utf-8"))
        self.assertEqual(len(manifest["outputs"]), len(set(manifest["outputs"])))


if __name__ == "__main__":
    unittest.main()
