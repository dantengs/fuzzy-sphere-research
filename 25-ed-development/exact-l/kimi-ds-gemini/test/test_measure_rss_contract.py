"""Fake-child contract tests for structured RSS telemetry and summary semantics."""
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest
from unittest import mock


ROOT = Path(__file__).resolve().parents[1]


def load_cluster_module(name, filename):
    spec = importlib.util.spec_from_file_location(name, ROOT / "cluster" / filename)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


measure = load_cluster_module("measure_rss_contract_measure", "measure.py")
summarize = load_cluster_module("measure_rss_contract_summarize", "summarize.py")


class FakeChild:
    pid = 4242

    def wait(self, timeout=None):
        return 0


class MeasureRssContractTests(unittest.TestCase):
    def sample(self):
        return dict(process_count=2, aggregate_rss_bytes=4096,
            live_own_cpu_seconds=0.5, root_processor=3, root_affinity="3;4")

    def usage(self, kind):
        if kind == measure.resource.RUSAGE_CHILDREN:
            return dict(user_seconds=0.25, system_seconds=0.125, maxrss_raw=321)
        return dict(user_seconds=0.0, system_seconds=0.0, maxrss_raw=0)

    def run_fake_measurement(self, output, sample_result, usage_result):
        with mock.patch.object(measure.subprocess, "Popen", return_value=FakeChild()), \
                mock.patch.object(measure, "proc_sample", return_value=sample_result), \
                mock.patch.object(measure, "usage", side_effect=usage_result):
            return measure.measure(["fake-command"], output, cpus=1)

    def test_structured_sources_and_summary_distinguish_rss_kinds(self):
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "inner_c1"
            self.assertEqual(self.run_fake_measurement(output, self.sample(), self.usage), 0)
            report = json.loads((output / "resources.json").read_text(encoding="utf-8"))
            metrics = report["metrics"]
            sampled = metrics["rss_sampled_tree_peak"]
            high_water = metrics["rss_getrusage_children_high_water"]

            self.assertEqual(set(sampled), {"value", "unit", "source", "kind", "available"})
            self.assertEqual(set(high_water), {"value", "unit", "source", "kind", "available"})
            self.assertTrue(sampled["available"])
            self.assertEqual(sampled["value"], 4096)
            self.assertEqual(sampled["unit"], "bytes")
            self.assertIn("/proc/<pid>/stat", sampled["source"])
            self.assertIn("sampled_peak", sampled["kind"])
            self.assertTrue(high_water["available"])
            self.assertEqual(high_water["value"], 321)
            self.assertEqual(high_water["unit"], report["ru_maxrss_units"])
            self.assertIn("RUSAGE_CHILDREN", high_water["source"])
            self.assertIn("high_water_mark", high_water["kind"])
            # Existing top-level fields stay compatible with earlier consumers.
            self.assertEqual(report["peak_sampled_aggregate_rss_bytes"], 4096)
            self.assertEqual(report["children_rusage_after"]["maxrss_raw"], 321)

            row = summarize.result_row(output)
            self.assertEqual(row["sampled_tree_rss_peak_gib"], 4096 / 2**30)
            self.assertEqual(row["peak_rss_gib"], row["sampled_tree_rss_peak_gib"])
            self.assertTrue(row["sampled_tree_rss_available"])
            self.assertEqual(row["getrusage_children_maxrss_raw"], 321)
            self.assertEqual(row["getrusage_children_maxrss_unit"], high_water["unit"])
            self.assertTrue(row["getrusage_children_maxrss_available"])

            destination = output.parent / "summary"
            summarize.summarize(output.parent, destination)
            csv_text = (destination / "summary.csv").read_text(encoding="utf-8")
            markdown_text = (destination / "summary.md").read_text(encoding="utf-8")
            self.assertIn("sampled_tree_rss_peak_gib", csv_text)
            self.assertIn("getrusage_children_maxrss_raw", csv_text)
            self.assertIn("/proc tree RSS GiB", markdown_text)
            self.assertIn("RUSAGE_CHILDREN maxrss", markdown_text)

    def test_missing_rss_sources_are_explicitly_unavailable(self):
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "inner_c1"
            self.assertEqual(self.run_fake_measurement(output, None, lambda _kind: None), 0)
            report = json.loads((output / "resources.json").read_text(encoding="utf-8"))
            sampled = report["metrics"]["rss_sampled_tree_peak"]
            high_water = report["metrics"]["rss_getrusage_children_high_water"]
            self.assertEqual(sampled["value"], None)
            self.assertFalse(sampled["available"])
            self.assertEqual(high_water["value"], None)
            self.assertFalse(high_water["available"])

            row = summarize.result_row(output)
            self.assertFalse(row["sampled_tree_rss_available"])
            self.assertEqual(row["sampled_tree_rss_peak_gib"], "")
            self.assertFalse(row["getrusage_children_maxrss_available"])
            self.assertEqual(row["getrusage_children_maxrss_raw"], "")

    def test_summary_accepts_legacy_rss_fields_without_structured_metrics(self):
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "inner_c1"
            output.mkdir()
            (output / "resources.json").write_text(json.dumps(dict(
                status="complete", allocated_cores=1, wall_seconds=2.0,
                core_seconds=2.0, child_cpu_seconds=1.0, cpu_efficiency=0.5,
                peak_sampled_aggregate_rss_bytes=2**30,
                children_rusage_after=dict(maxrss_raw=128), ru_maxrss_units="KiB")),
                encoding="utf-8")
            row = summarize.result_row(output)
            self.assertEqual(row["peak_rss_gib"], 1.0)
            self.assertEqual(row["sampled_tree_rss_peak_gib"], 1.0)
            self.assertTrue(row["sampled_tree_rss_available"])
            self.assertEqual(row["getrusage_children_maxrss_raw"], 128)
            self.assertEqual(row["getrusage_children_maxrss_unit"], "KiB")
            self.assertTrue(row["getrusage_children_maxrss_available"])


if __name__ == "__main__":
    unittest.main()
