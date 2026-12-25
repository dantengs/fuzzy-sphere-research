from __future__ import annotations

import csv
import json
import sys
import unittest
from collections import Counter
from pathlib import Path

from matplotlib.collections import LineCollection, PathCollection
from matplotlib.lines import Line2D
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parent))
import plot_zhu_style_new_spectrum_atlas as atlas


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


class ZhuStyleNewSpectrumAtlasTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.output = atlas.OUTPUT_DIR
        cls.manifest = atlas.run(output_dir=cls.output, render=True)
        cls.fuzzy = read_csv(cls.output / atlas.OUTPUT_FILENAMES["fuzzy_points"])
        cls.tprime = read_csv(cls.output / atlas.OUTPUT_FILENAMES["tprime_points"])
        cls.root_bars = read_csv(cls.output / atlas.OUTPUT_FILENAMES["root_bars"])

    def test_clean_build_has_49_plus_4_markers_and_exact_parity(self) -> None:
        self.assertEqual(len(self.fuzzy), 49)
        self.assertEqual(len(self.tprime), 4)
        self.assertEqual(self.manifest["counts"]["total_data_markers"], 53)
        self.assertEqual(Counter(row["marker_fill_status"] for row in self.fuzzy), Counter({"filled": 24, "open": 25}))
        self.assertTrue(all((row["fuzzy_parity"] == "+") == (row["marker_fill_status"] == "filled") for row in self.fuzzy))
        self.assertTrue(all((row["fuzzy_parity"] == "-") == (row["marker_fill_status"] == "open") for row in self.fuzzy))
        self.assertTrue(all(row["marker_fill_status"] == "filled" for row in self.tprime))
        self.assertEqual({row["paper_classification"] for row in self.fuzzy}, {"D", "U"})

    def test_n_color_shape_grammar_and_no_n9_n10(self) -> None:
        expected = {
            5: ("#3F5D99", "o", "circle"),
            6: ("#3F756D", "^", "up_triangle"),
            7: ("#679442", "s", "square"),
            8: ("#C8B72C", "v", "down_triangle"),
        }
        self.assertEqual(set(atlas.N_GRAMMAR), set(expected))
        for norb, (color, marker, shape) in expected.items():
            grammar = atlas.N_GRAMMAR[norb]
            self.assertEqual((grammar["color"], grammar["marker"], grammar["shape"]), (color, marker, shape))
        all_rows = self.fuzzy + self.tprime
        self.assertEqual({int(row["norb"]) for row in all_rows}, {5, 6, 7, 8})
        self.assertEqual(Counter(int(row["norb"]) for row in self.fuzzy), Counter({6: 19, 7: 15, 8: 15}))
        self.assertEqual(Counter(int(row["norb"]) for row in self.tprime), Counter({5: 1, 6: 1, 7: 1, 8: 1}))
        self.assertFalse({9, 10} & {int(row["norb"]) for row in all_rows})
        for row in all_rows:
            grammar = expected[int(row["norb"])]
            self.assertEqual((row["marker_color"], row["marker_code"], row["marker_shape"]), grammar)

    def test_all_eligible_exact_sector_roots_are_bars_without_deduplication(self) -> None:
        raw_roots = read_csv(atlas.INPUT_FILES["bootstrap_root_raw_57"])
        sector_universe = {(row["so5_rep_canonical"], row["spin"]) for row in self.fuzzy + self.tprime}
        expected_ids = {
            row["bootstrap_root_id"]
            for row in raw_roots
            if row["comparison_eligible"] == "True"
            and (row["canonical_representation"], row["spin"]) in sector_universe
        }
        plotted_ids = [row["bootstrap_root_id"] for row in self.root_bars]
        self.assertEqual(set(plotted_ids), expected_ids)
        self.assertEqual(len(plotted_ids), len(expected_ids))
        self.assertEqual(len(plotted_ids), 27)
        self.assertEqual(len(plotted_ids), len(set(plotted_ids)))
        self.assertTrue(all(row["bootstrap_parity_status"] == "unavailable" for row in self.root_bars))
        self.assertTrue(all(row["comparison_eligible"] == "True" for row in self.root_bars))
        self.assertEqual(Counter((row["so5_rep_canonical"], row["spin"]) for row in self.root_bars)[("10", "1")], 5)
        self.assertFalse(any(row["so5_rep_canonical"] == "81" for row in self.root_bars))

    def test_conditional_review_collision_fixtures(self) -> None:
        fuzzy_by_id = {row["record_id"]: row for row in self.fuzzy}
        raw_fuzzy = {row["record_id"]: row for row in read_csv(atlas.INPUT_FILES["fuzzy_level_49"])}
        kept = fuzzy_by_id["n6_level_0089"]
        dodged = fuzzy_by_id["n6_level_0095"]
        self.assertEqual(kept["x_plot"], "2.120")
        self.assertEqual(kept["within_n_dodge"], "0.000")
        self.assertEqual(dodged["x_plot"], "2.230")
        self.assertEqual(dodged["within_n_dodge"], "0.110")
        self.assertEqual(kept["collision_group"], dodged["collision_group"])
        for record_id in ("n6_level_0089", "n6_level_0095"):
            self.assertEqual(fuzzy_by_id[record_id]["spin"], raw_fuzzy[record_id]["spin"])
            self.assertAlmostEqual(float(fuzzy_by_id[record_id]["delta"]), float(raw_fuzzy[record_id]["delta"]), places=13)

        roots_by_id = {row["bootstrap_root_id"]: row for row in self.root_bars}
        raw_roots = {row["bootstrap_root_id"]: row for row in read_csv(atlas.INPUT_FILES["bootstrap_root_raw_57"])}
        i1_id = "bootstrap_l19_raw_20260827|r32|T|l2|i1"
        i2_id = "bootstrap_l19_raw_20260827|r32|T|l2|i2"
        i1 = roots_by_id[i1_id]
        i2 = roots_by_id[i2_id]
        self.assertEqual((i1["bar_center_offset"], i1["bar_halfwidth"]), ("-0.180000", "0.150000"))
        self.assertEqual((i2["bar_center_offset"], i2["bar_halfwidth"]), ("0.180000", "0.150000"))
        self.assertEqual((i1["bar_xmin"], i1["bar_xmax"]), ("1.670000", "1.970000"))
        self.assertEqual((i2["bar_xmin"], i2["bar_xmax"]), ("2.030000", "2.330000"))
        self.assertLess(float(i1["bar_xmax"]), float(i2["bar_xmin"]))
        for root_id in (i1_id, i2_id):
            self.assertAlmostEqual(float(roots_by_id[root_id]["delta"]), float(raw_roots[root_id]["delta"]), places=13)
            self.assertEqual(roots_by_id[root_id]["spin"], raw_roots[root_id]["spin"])

    def test_no_fuzzy_point_path_connections(self) -> None:
        data = atlas.prepare_data()
        fig, audit = atlas.build_figure(data)
        try:
            spectrum_axes = fig.axes[:7]
            fuzzy_collections = [
                child
                for ax in spectrum_axes
                for child in ax.get_children()
                if isinstance(child, PathCollection) and str(child.get_gid()).startswith("fuzzy_point_")
            ]
            tprime_collections = [
                child
                for ax in spectrum_axes
                for child in ax.get_children()
                if isinstance(child, PathCollection) and str(child.get_gid()).startswith("tprime_point_")
            ]
            root_collections = [
                child
                for ax in spectrum_axes
                for child in ax.get_children()
                if isinstance(child, LineCollection) and str(child.get_gid()).startswith("bootstrap_root_bar_")
            ]
            forbidden_lines = [
                child
                for ax in spectrum_axes
                for child in ax.get_children()
                if isinstance(child, Line2D) and str(child.get_gid()).startswith(("fuzzy_point_", "tprime_point_"))
            ]
            self.assertEqual(len(fuzzy_collections), 49)
            self.assertEqual(len(tprime_collections), 4)
            self.assertEqual(len(root_collections), 27)
            self.assertEqual(forbidden_lines, [])
            self.assertEqual(audit["fuzzy_or_tprime_line2d_connections"], 0)
            self.assertGreaterEqual(audit["minimum_main_marker_center_distance_pt"], 6.0)
            self.assertEqual(audit["main_marker_pairs_below_6pt"], 0)
            self.assertEqual(audit["main_markers_within_n_dodged"], 1)
            self.assertEqual(self.manifest["semantics"]["cross_n_connecting_lines"], 0)
            self.assertEqual(self.manifest["semantics"]["point_to_root_connectors"], 0)
            self.assertEqual(self.manifest["semantics"]["descendant_integer_spacing_bars"], 0)
        finally:
            atlas.plt.close(fig)

    def test_editable_svg_settings_and_export_bundle(self) -> None:
        expected = ["svg", "pdf", "png", "tiff", "print_preview"]
        for key in expected:
            path = self.output / atlas.OUTPUT_FILENAMES[key]
            self.assertTrue(path.is_file(), path)
            self.assertGreater(path.stat().st_size, 1000, path)
        svg_path = self.output / atlas.OUTPUT_FILENAMES["svg"]
        svg_text = svg_path.read_text(encoding="utf-8")
        self.assertIn("<text", svg_text)
        self.assertIn('id="fuzzy_point_001"', svg_text)
        self.assertNotIn("N=9", svg_text)
        self.assertNotIn("N=10", svg_text)
        self.assertEqual(self.manifest["figure"]["svg_fonttype"], "none")
        self.assertEqual(self.manifest["figure"]["pdf_fonttype"], 42)
        expected_pixels = (
            int(atlas.WIDTH_MM / atlas.MM_PER_INCH * atlas.EXPORT_DPI),
            int(atlas.HEIGHT_MM / atlas.MM_PER_INCH * atlas.EXPORT_DPI),
        )
        with Image.open(self.output / atlas.OUTPUT_FILENAMES["png"]) as png:
            self.assertEqual(png.size, expected_pixels)
            self.assertAlmostEqual(png.info.get("dpi")[0], atlas.EXPORT_DPI, delta=0.1)
        with Image.open(self.output / atlas.OUTPUT_FILENAMES["tiff"]) as tiff:
            self.assertEqual(tiff.size, expected_pixels)
        qa_path = self.output / atlas.OUTPUT_FILENAMES["qa_manifest"]
        with qa_path.open(encoding="utf-8") as handle:
            disk_manifest = json.load(handle)
        self.assertEqual(disk_manifest["counts"]["fuzzy_markers"], 49)
        self.assertEqual(disk_manifest["counts"]["tprime_supplement_markers"], 4)


if __name__ == "__main__":
    unittest.main()
