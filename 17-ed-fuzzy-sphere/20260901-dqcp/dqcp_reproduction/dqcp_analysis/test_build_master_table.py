from __future__ import annotations

import csv
import unittest

import build_master_table as master


class MasterTableTests(unittest.TestCase):
    def test_casimir_placeholders_are_canonicalized(self) -> None:
        self.assertEqual(master.normalize_rep("C2=10.0"), "81")
        records = master.build_records([
            master.HERE.parent / "results" / "so5_nm7_spectrum.csv",
        ])
        n7_rep81 = [
            row for row in records
            if row["source"] == "fuzzy_computed_spectrum"
            and row["norb"] == "7"
            and row["representation"] == "81"
        ]
        self.assertEqual(len(n7_rep81), 6)
        self.assertFalse(any(row["representation"].startswith("C2=") for row in records))

    def test_reference_counts_and_provenance(self) -> None:
        records = master.build_records()
        fuzzy = [r for r in records if r["source"] == "fuzzy_published_table_vi"]
        roots = [r for r in records if r["source"] == "bootstrap_lambda19_efm"]
        hypotheses = [
            r for r in records if r["source"] == "bootstrap_fuzzy_match_hypothesis"
        ]
        self.assertEqual(len(fuzzy), 129)
        self.assertEqual(len(roots), 43)
        self.assertEqual(len(hypotheses), 10)
        self.assertEqual(sum(r["classification"] == "P" for r in fuzzy), 23)
        self.assertTrue(all(r["status"] == "unclassified_nearest_hypothesis" for r in hypotheses))
        self.assertTrue(all(r["model"] in {"so5_dqcp", "ising_3d"} for r in records))

    def test_ising_reference_counts(self) -> None:
        records = master.build_records()
        spectrum = [r for r in records if r["source"] == "ising_published_n4_table_xi"]
        opes = [r for r in records if r["source"] == "ising_published_ope"]
        self.assertEqual(len(spectrum), 17)
        self.assertEqual(sum(r["classification"] == "P" for r in spectrum), 6)
        self.assertEqual(len(opes), 13)

    def test_declared_matches_do_not_relabel_unclassified_levels(self) -> None:
        records = master.published_fuzzy_records()
        row_105 = next(r for r in records if r["fuzzy_row_index"] == "105")
        self.assertEqual(row_105["classification"], "U")
        self.assertEqual(row_105["status"], "unclassified")
        self.assertEqual(row_105["match_group"], "")

    def test_ope_normalization_is_explicit(self) -> None:
        records = master.published_ope_records()
        stress = next(r for r in records if r["ope_name"] == "f_phi_phi_stress")
        ratio = next(
            r for r in records if r["ope_name"] == "lambda_vvs_over_lambda_vvt"
        )
        self.assertEqual(stress["normalization"], "paper_unit_2pt")
        self.assertEqual(ratio["normalization"], "bootstrap_ratio")

    def test_write_round_trip(self) -> None:
        records = master.build_records()
        path = master.HERE / "results" / "test_roundtrip.csv"
        master.write_records(path, records)
        with path.open(newline="", encoding="utf-8") as handle:
            loaded = list(csv.DictReader(handle))
        self.assertEqual(len(loaded), len(records))
        self.assertEqual(list(loaded[0]), master.COLUMNS)


if __name__ == "__main__":
    unittest.main()
