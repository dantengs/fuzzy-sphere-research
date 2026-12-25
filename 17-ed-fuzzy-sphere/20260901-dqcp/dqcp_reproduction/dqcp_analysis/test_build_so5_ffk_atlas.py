from __future__ import annotations

import tempfile
import unittest
from collections import Counter
from pathlib import Path

import build_so5_ffk_atlas as atlas


class FFKAtlasTest(unittest.TestCase):
    def test_casimir_placeholder_is_canonicalized(self) -> None:
        self.assertEqual(atlas.canonical_rep("C2=10.0"), "81")
        self.assertEqual(atlas.canonical_rep("", 10.0), "81")
        self.assertEqual(atlas.canonical_rep("35'"), "35prime")

    def test_descendant_kinematics(self) -> None:
        self.assertIn(1, atlas.descendant_candidates(0, "-", 1, "-", conserved=False))
        self.assertIn(2, atlas.descendant_candidates(0, "-", 2, "-", conserved=False))
        self.assertIn(1, atlas.descendant_candidates(1, "+", 2, "+", conserved=True))
        self.assertIn(1, atlas.descendant_candidates(1, "+", 1, "-", conserved=True))
        self.assertNotIn(1, atlas.descendant_candidates(1, "+", 0, "+", conserved=True))

    def test_reference_families_are_complete(self) -> None:
        rows, _ = atlas.load_table_vi(atlas.REFERENCE / "fuzzy_norb10_full_spectrum.csv")
        counts = Counter(str(row["paper_classification"]) for row in rows)
        self.assertEqual(counts, {"I": 1, "P": 23, "D": 76, "U": 29})
        descendants = [row for row in rows if row["paper_classification"] == "D"]
        self.assertTrue(all(row.get("parent_track_id") for row in descendants))
        self.assertTrue(all(row.get("descendant_level") != "" for row in descendants))
        lookup = {
            (row.get("family_id"), int(row["spin"]), str(row["parity"]), row.get("descendant_level")): row
            for row in descendants
        }
        self.assertAlmostEqual(float(lookup[("family:phi", 1, "-", 1)]["conformal_residual"]), 0.096)
        self.assertAlmostEqual(float(lookup[("family:phi", 0, "-", 2)]["conformal_residual"]), 0.371)
        self.assertAlmostEqual(float(lookup[("family:J", 2, "+", 1)]["conformal_residual"]), -0.069)
        self.assertAlmostEqual(float(lookup[("family:J", 1, "-", 1)]["conformal_residual"]), 0.059)
        self.assertAlmostEqual(float(lookup[("family:stress", 2, "-", 1)]["conformal_residual"]), 0.014)

    def test_build_outputs_preserve_boundaries(self) -> None:
        computed = {
            6: atlas.RESULTS / "so5_nm6_spectrum_local.csv",
            7: atlas.ROOT / "results" / "so5_nm7_spectrum.csv",
            8: atlas.RESULTS / "so5_nm8_spectrum_local.csv",
        }
        spectrum, _ = atlas.build_spectrum_atlas(
            atlas.REFERENCE / "fuzzy_norb10_full_spectrum.csv", computed,
        )
        computed_rows = [row for row in spectrum if row["dataset_scope"] == "computed_nle8"]
        self.assertEqual({int(row["norb"]) for row in computed_rows}, {6, 7, 8})
        self.assertFalse(any(str(row["so5_rep"]).startswith("C2=") for row in spectrum))
        n7 = [row for row in computed_rows if int(row["norb"]) == 7]
        self.assertEqual(Counter(str(row["paper_classification"]) for row in n7), {
            "I": 1, "P": 22, "D": 51, "U": 79,
        })
        self.assertTrue(all(row["dqcp_k_status"] for row in spectrum))
        self.assertTrue(all(row["classification_layer"] for row in spectrum))
        protected = [row for row in spectrum if row.get("operator_name") in atlas.PROTECTED_NAMES]
        self.assertTrue(protected)
        self.assertTrue(all(row["k_retest_priority"] == "anchor" for row in protected))
        queue = atlas.build_queue(spectrum)
        self.assertTrue(queue)
        self.assertEqual(len(queue), 171)
        self.assertTrue(all(int(row["spin"]) <= 3 for row in queue))
        self.assertTrue(all(float(row["delta"]) < 5.5 for row in queue))
        for norb in (6, 7, 8):
            named = {
                str(row["operator_name"])
                for row in computed_rows
                if int(row["norb"]) == norb and row.get("operator_name")
            }
            self.assertEqual(named, set(atlas.NAMED_TRACKS.values()))

    def test_raw_matrix_elements_are_not_promoted_to_ope(self) -> None:
        rows = atlas.build_matrix_element_table(
            atlas.RESULTS / "atlas_smoke_final" / "operators.csv",
            atlas.RESULTS / "atlas_smoke_final" / "ope_edges.csv",
        )
        self.assertEqual(len(rows), 64)
        self.assertTrue(all("not_bootstrap_OPE" in row["value_status"] for row in rows))
        self.assertTrue(all(row["primary_inference"] == "none" for row in rows))

    def test_ope_scope_and_fit_conventions(self) -> None:
        rows = atlas.build_ope_table(
            [atlas.RESULTS / f"so5_dqcp_ope_nm{n}.csv" for n in range(4, 10)],
            atlas.RESULTS / "dqcp_ope_finite_size_fits.csv",
        )
        finite = [row for row in rows if row["record_type"] == "finite_size_ope"]
        self.assertEqual(len(finite), 24)
        n4 = [row for row in finite if int(row["norb"]) == 4]
        self.assertTrue(all("exploratory_smoke" in row["dataset_scope"] for row in n4))
        n9 = [row for row in finite if int(row["norb"]) == 9]
        self.assertTrue(all(row["dataset_scope"] == "existing_remote_n9_reference" for row in n9))
        stress_fit = next(row for row in rows if row["record_type"] != "finite_size_ope" and row["quantity"] == "f_phi_phi_stress")
        self.assertAlmostEqual(float(stress_fit["convention_matched_paper_value"]), 0.171119841047)


if __name__ == "__main__":
    unittest.main()
