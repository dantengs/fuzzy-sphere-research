from __future__ import annotations

import csv
import unittest
from pathlib import Path

import build_ope_atlas as atlas


def write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, object]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


SPECTRUM_FIELDS = [
    "nm",
    "state_id",
    "delta",
    "energy",
    "ell",
    "c2",
    "so5_rep",
    "particle_hole",
    "exchange_x",
    "classification",
    "classification_label",
    "bootstrap_label",
    "bootstrap_reference_id",
    "bootstrap_match_status",
]

MATRIX_FIELDS = [
    "nm",
    "source_id",
    "target_id",
    "microscopic_operator",
    "L",
    "M",
    "direction",
    "matrix_element",
    "abs_value",
    "normalization",
    "computed",
    "uncomputed_reason",
    "bootstrap_label",
    "bootstrap_channel",
]


def state(
    nm: int,
    state_id: str,
    delta: object,
    classification: str = "U",
    **updates: object,
) -> dict[str, object]:
    row: dict[str, object] = {
        "nm": nm,
        "state_id": state_id,
        "delta": delta,
        "energy": "",
        "ell": 0,
        "c2": 0,
        "so5_rep": "1",
        "particle_hole": "+",
        "exchange_x": 1,
        "classification": classification,
        "classification_label": "input label",
        "bootstrap_label": "",
        "bootstrap_reference_id": "",
        "bootstrap_match_status": "",
    }
    row.update(updates)
    return row


def matrix(
    nm: int,
    source_id: str,
    target_id: str,
    direction: str,
    matrix_element: object = "",
    abs_value: object = "",
    **updates: object,
) -> dict[str, object]:
    row: dict[str, object] = {
        "nm": nm,
        "source_id": source_id,
        "target_id": target_id,
        "microscopic_operator": "density_LM",
        "L": 2,
        "M": 0,
        "direction": direction,
        "matrix_element": matrix_element,
        "abs_value": abs_value,
        "normalization": "unit_two_point",
        "computed": "",
        "uncomputed_reason": "",
        "bootstrap_label": "lambda_phi_phi_T",
        "bootstrap_channel": "14-even",
    }
    row.update(updates)
    return row


class BuildOpeAtlasTests(unittest.TestCase):
    def setUp(self) -> None:
        # Keep all test paths relative: Python 3.14 on this Windows host can
        # corrupt the non-ASCII workspace name when resolving temp paths.
        self.root = Path(".")
        self.spectrum_a = self.root / "_test_ope_atlas_spectrum_a.csv"
        self.spectrum_b = self.root / "_test_ope_atlas_spectrum_b.csv"
        self.matrix_a = self.root / "_test_ope_atlas_matrix.csv"
        for path in (self.spectrum_a, self.spectrum_b, self.matrix_a):
            self.addCleanup(path.unlink, missing_ok=True)

    def write_spectra(
        self,
        first: list[dict[str, object]],
        second: list[dict[str, object]] | None = None,
    ) -> list[Path]:
        write_csv(self.spectrum_a, SPECTRUM_FIELDS, first)
        paths = [self.spectrum_a]
        if second is not None:
            write_csv(self.spectrum_b, SPECTRUM_FIELDS, second)
            paths.append(self.spectrum_b)
        return paths

    def write_matrix(self, rows: list[dict[str, object]]) -> None:
        write_csv(self.matrix_a, MATRIX_FIELDS, rows)

    def test_builds_normalized_tables_and_hermitian_errors(self) -> None:
        spectra = self.write_spectra(
            [
                state(6, "vac", 0, "I"),
                state(
                    6,
                    "tensor",
                    1.45,
                    "U",
                    c2=5,
                    so5_rep="14",
                    bootstrap_label="T_candidate",
                    bootstrap_reference_id="lambda19_14_l0_1",
                    bootstrap_match_status="declared_candidate",
                ),
            ],
            [state(7, "vac", 0, "I"), state(7, "tensor", 1.44, "P", c2=5, so5_rep="14")],
        )
        self.write_matrix(
            [
                matrix(6, "vac", "tensor", "forward", "1+2j"),
                matrix(6, "tensor", "vac", "backward", "1-2j"),
                matrix(7, "vac", "tensor", "forward", abs_value="0.5"),
                matrix(7, "tensor", "vac", "backward", abs_value="0.45"),
            ]
        )

        tables = atlas.build_atlas(spectra, [self.matrix_a])
        self.assertEqual(len(tables.operators), 4)
        self.assertEqual(len(tables.ope_edges), 2)
        self.assertEqual(len(tables.coverage), 6)  # four directions + two summaries

        n6_edge = next(row for row in tables.ope_edges if row["nm"] == "6")
        self.assertEqual(n6_edge["hermitian_error_kind"], "complex_conjugacy")
        self.assertEqual(float(n6_edge["hermitian_error_abs"]), 0.0)
        self.assertEqual(n6_edge["bootstrap_label"], "lambda_phi_phi_T")
        self.assertEqual(n6_edge["source_atlas_operator_id"], "N6::vac")
        self.assertEqual(n6_edge["target_atlas_operator_id"], "N6::tensor")

        n7_edge = next(row for row in tables.ope_edges if row["nm"] == "7")
        self.assertEqual(n7_edge["hermitian_error_kind"], "magnitude_only")
        self.assertAlmostEqual(float(n7_edge["hermitian_error_abs"]), 0.05)
        self.assertAlmostEqual(float(n7_edge["hermitian_error_relative"]), 0.1)

        tensor = next(
            row for row in tables.operators if row["atlas_operator_id"] == "N6::tensor"
        )
        self.assertEqual(tensor["classification"], "U")
        self.assertEqual(tensor["bootstrap_label"], "T_candidate")
        self.assertNotIn("primary", tensor)
        labels = __import__("json").loads(tensor["discrete_labels_json"])
        self.assertEqual(labels["particle_hole"], "+")
        self.assertEqual(labels["exchange_x"], "1")

    def test_preserves_uncomputed_reason_and_never_writes_zero(self) -> None:
        spectra = self.write_spectra([state(6, "a", 0), state(6, "b", 2.0)])
        self.write_matrix(
            [
                matrix(
                    6,
                    "a",
                    "b",
                    "forward",
                    computed="false",
                    uncomputed_reason="sector vector was not retained",
                )
            ]
        )
        tables = atlas.build_atlas(spectra, [self.matrix_a])
        edge = tables.ope_edges[0]
        self.assertEqual(edge["forward_status"], "not_computed")
        self.assertEqual(edge["forward_uncomputed_reason"], "sector vector was not retained")
        self.assertEqual(edge["forward_abs_value"], "")
        self.assertEqual(edge["backward_status"], "direction_not_provided")
        self.assertEqual(
            edge["backward_uncomputed_reason"],
            "direction_not_provided_in_matrix_element_inputs",
        )
        self.assertEqual(edge["hermitian_error_abs"], "")

        details = [row for row in tables.coverage if row["record_type"] == "edge_direction"]
        self.assertEqual({row["status"] for row in details}, {"not_computed", "direction_not_provided"})
        summary = next(row for row in tables.coverage if row["record_type"] == "channel_summary")
        self.assertEqual(summary["coverage_fraction"], "0")
        self.assertIn("sector vector was not retained", summary["uncomputed_reasons_json"])

    def test_duplicate_operator_and_duplicate_direction_fail_closed(self) -> None:
        spectra = self.write_spectra([state(6, "same", 0)], [state(6, "same", 1)])
        self.write_matrix([matrix(6, "same", "same", "forward", "1")])
        with self.assertRaisesRegex(atlas.AtlasInputError, "Duplicate operator ID"):
            atlas.build_atlas(spectra, [self.matrix_a])

        spectra = self.write_spectra([state(6, "a", 0), state(6, "b", 1)])
        duplicate = matrix(6, "a", "b", "forward", "1")
        self.write_matrix([duplicate, dict(duplicate)])
        with self.assertRaisesRegex(atlas.AtlasInputError, "Duplicate forward"):
            atlas.build_atlas(spectra, [self.matrix_a])

    def test_dangling_edge_and_nonfinite_values_fail_closed(self) -> None:
        spectra = self.write_spectra([state(6, "a", 0)])
        self.write_matrix([matrix(6, "a", "missing", "forward", "1")])
        with self.assertRaisesRegex(atlas.AtlasInputError, "Dangling target_id"):
            atlas.build_atlas(spectra, [self.matrix_a])

        spectra = self.write_spectra([state(6, "a", "nan")])
        self.write_matrix([matrix(6, "a", "a", "forward", "1")])
        with self.assertRaisesRegex(atlas.AtlasInputError, "Non-finite delta"):
            atlas.build_atlas(spectra, [self.matrix_a])

        spectra = self.write_spectra([state(6, "a", 0)])
        self.write_matrix([matrix(6, "a", "a", "forward", abs_value="inf")])
        with self.assertRaisesRegex(atlas.AtlasInputError, "Non-finite abs_value"):
            atlas.build_atlas(spectra, [self.matrix_a])

    def test_missing_value_requires_reason_and_metadata_conflicts_fail(self) -> None:
        spectra = self.write_spectra([state(6, "a", 0), state(6, "b", 1)])
        self.write_matrix([matrix(6, "a", "b", "forward")])
        with self.assertRaisesRegex(atlas.AtlasInputError, "requires uncomputed_reason"):
            atlas.build_atlas(spectra, [self.matrix_a])

        backward = matrix(6, "b", "a", "backward", "1")
        backward["bootstrap_label"] = "conflicting_label"
        self.write_matrix([matrix(6, "a", "b", "forward", "1"), backward])
        with self.assertRaisesRegex(atlas.AtlasInputError, "Conflicting bootstrap_label"):
            atlas.build_atlas(spectra, [self.matrix_a])

    def test_cli_writes_exactly_three_tables(self) -> None:
        spectra = self.write_spectra([state(6, "a", 0), state(6, "b", 1)])
        self.write_matrix(
            [
                matrix(6, "a", "b", "forward", "0"),
                matrix(6, "b", "a", "backward", "0"),
            ]
        )
        output = self.root / "_test_ope_atlas_output"
        # Cleanups run LIFO, so register the directory before its files.
        self.addCleanup(lambda: output.rmdir() if output.is_dir() else None)
        for name in ("operators.csv", "ope_edges.csv", "coverage.csv"):
            self.addCleanup((output / name).unlink, missing_ok=True)
        code = atlas.main(
            [
                "--spectra",
                *(str(path) for path in spectra),
                "--matrix-elements",
                str(self.matrix_a),
                "--output-dir",
                str(output),
            ]
        )
        self.assertEqual(code, 0)
        self.assertEqual(
            {path.name for path in output.iterdir()},
            {"operators.csv", "ope_edges.csv", "coverage.csv"},
        )
        with (output / "ope_edges.csv").open(newline="", encoding="utf-8") as handle:
            edge = next(csv.DictReader(handle))
        self.assertEqual(edge["forward_abs_value"], "0")
        self.assertEqual(edge["backward_abs_value"], "0")
        self.assertEqual(edge["hermitian_error_abs"], "0")


if __name__ == "__main__":
    unittest.main()
