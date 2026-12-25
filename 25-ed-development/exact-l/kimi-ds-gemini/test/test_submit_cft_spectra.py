import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

CLUSTER = Path(__file__).resolve().parents[1] / "cluster"
sys.path.insert(0, str(CLUSTER))
import submit_cft_spectra as dispatch


def sample_config():
    return {
        "N": 8,
        "theta": 0.125,
        "solver": {"backend": "block_ritz"},
        "spectra": [
            {"L": 2, "q1": 0, "q2": 0, "states": 8},
            {"L": 0, "q1": 0, "q2": 0, "states": 10, "characters": {"C": 1, "X": -1}},
            {"L": 2, "q1": 0, "q2": 0, "states": 12},
            {"L": 2, "q1": 1, "q2": 0, "states": 4, "characters": {"X2": -1}},
        ],
        "slurm": {
            "nodes": ["cn-a", "cn-b"],
            "julia": "/opt/Julia path/bin/julia",
            "depot": "/data/depot path",
        },
    }


class SubmitCftSpectraTests(unittest.TestCase):
    def make_campaign(self, root, config=None, project=None):
        root = Path(root)
        root.mkdir(parents=True, exist_ok=True)
        config_path = root / "config.json"
        config_path.write_text(json.dumps(config or sample_config()), encoding="utf-8")
        output = root / "campaign output 'quoted'"
        manifest = dispatch.plan_campaign(config_path, output, project or root)
        return output, manifest

    def test_grouping_deduplication_node_rotation_and_task_toml(self):
        config = dispatch.normalize_config(sample_config())
        self.assertEqual([task["L"] for task in config["tasks"]], [0, 2])
        self.assertEqual(config["tasks"][0]["node"], "cn-a")
        self.assertEqual(config["tasks"][1]["node"], "cn-b")
        l2 = config["tasks"][1]["branches"]
        unfiltered = [branch for branch in l2 if branch["characters"] is None][0]
        self.assertEqual(unfiltered["states"], 12)
        self.assertEqual(config["solver"]["max_states"], 160)
        with tempfile.TemporaryDirectory(prefix="cft path ") as tmp:
            output, manifest = self.make_campaign(tmp)
            task_path = output / manifest["tasks"][0]["task_toml"]
            text = task_path.read_text(encoding="utf-8")
            self.assertIn("N = 8", text)
            self.assertIn('id = "b000"', text)
            self.assertIn("[branches.characters]", text)
            self.assertEqual(manifest["project"], str(Path(tmp).resolve()))
            self.assertTrue((output / "jobs.json").is_file())

    def test_nodes_and_exclude_overlap_is_rejected(self):
        config = sample_config()
        config["slurm"]["nodes"] = ["example-node-384-0"]
        with self.assertRaisesRegex(ValueError, "must not overlap"):
            dispatch.normalize_config(config)

    def test_exclusive_and_solver_space_controls_are_serialized(self):
        config = sample_config()
        config["solver"].update({"blocksize": 16, "maxspace": 256})
        config["slurm"]["exclusive"] = True
        with tempfile.TemporaryDirectory(prefix="exclusive plan ") as tmp:
            output, manifest = self.make_campaign(tmp, config)
            task_path = output / manifest["tasks"][0]["task_toml"]
            task_text = task_path.read_text(encoding="utf-8")
            self.assertIn("blocksize = 16", task_text)
            self.assertIn("maxspace = 256", task_text)
            argv = dispatch._sbatch_argv(manifest, output, manifest["tasks"][0])
            self.assertIn("--exclusive", argv)
            self.assertIn("--mem=64G", argv)

        config["slurm"]["exclusive"] = "yes"
        with self.assertRaisesRegex(ValueError, "slurm.exclusive must be boolean"):
            dispatch.normalize_config(config)

    def test_character_sector_constraints(self):
        config = sample_config()
        config["spectra"] = [{"L": 0, "q1": 1, "q2": 1, "states": 2, "characters": {"X": 1}}]
        self.assertEqual(dispatch.normalize_config(config)["tasks"][0]["branches"][0]["characters"], {"X": 1})
        config["spectra"] = [{"L": 0, "q1": 1, "q2": 0, "states": 2, "characters": {"X": 1}}]
        with self.assertRaisesRegex(ValueError, "X requires q1 = q2"):
            dispatch.normalize_config(config)
        config["spectra"] = [{"L": 0, "q1": 1, "q2": 0, "states": 2, "characters": {"X1": -1}}]
        with self.assertRaisesRegex(ValueError, "X1 requires q1 = 0"):
            dispatch.normalize_config(config)

    def test_unsupported_spectrum_filter_is_rejected(self):
        config = sample_config()
        config["spectra"] = [{"L": 0, "states": 2, "irrep": "scalar"}]
        with self.assertRaisesRegex(ValueError, "irrep.*not currently supported"):
            dispatch.normalize_config(config)

    def test_submit_uses_argv_and_partial_failure_does_not_duplicate_success(self):
        with tempfile.TemporaryDirectory(prefix="CFT output ") as tmp:
            output, manifest = self.make_campaign(tmp)
            calls = []

            def first_runner(argv, **kwargs):
                calls.append(argv)
                if len(calls) == 1:
                    return subprocess.CompletedProcess(argv, 0, stdout="7001;cluster\n", stderr="")
                return subprocess.CompletedProcess(argv, 1, stdout="", stderr="partition unavailable")

            with self.assertRaisesRegex(RuntimeError, "sbatch failed"):
                dispatch.submit_campaign(output, first_runner)
            jobs = json.loads((output / "jobs.json").read_text(encoding="utf-8"))
            self.assertEqual(jobs["tasks"]["L00"]["job_id"], "7001")
            self.assertEqual(jobs["tasks"]["L00"]["state"], "submitted")
            self.assertEqual(jobs["tasks"]["L02"]["state"], "failed")
            argv = calls[0]
            self.assertIn("--nodelist=cn-a", argv)
            self.assertIn("--threads-per-core=1", argv)
            self.assertNotIn("--exclusive", argv)
            self.assertIn("/opt/Julia path/bin/julia", argv)
            self.assertIn(str(output / manifest["tasks"][0]["results_dir"]), argv)
            self.assertTrue(all(isinstance(arg, str) for arg in argv))

            def retry_runner(argv, **kwargs):
                calls.append(argv)
                return subprocess.CompletedProcess(argv, 0, stdout="7002\n", stderr="")

            dispatch.submit_campaign(output, retry_runner)
            self.assertEqual(len(calls), 3)
            jobs = json.loads((output / "jobs.json").read_text(encoding="utf-8"))
            self.assertEqual(jobs["tasks"]["L00"]["job_id"], "7001")
            self.assertEqual(jobs["tasks"]["L02"]["job_id"], "7002")

    def test_unknown_submit_result_is_not_retried(self):
        with tempfile.TemporaryDirectory() as tmp:
            output, _ = self.make_campaign(tmp)
            calls = []

            def unknown_runner(argv, **kwargs):
                calls.append(argv)
                return subprocess.CompletedProcess(argv, 0, stdout="accepted?", stderr="")

            with self.assertRaisesRegex(RuntimeError, "unknown"):
                dispatch.submit_campaign(output, unknown_runner)
            with self.assertRaisesRegex(RuntimeError, "unknown"):
                dispatch.submit_campaign(output, unknown_runner)
            self.assertEqual(len(calls), 1)

    def test_collect_keeps_partial_and_missing_status(self):
        with tempfile.TemporaryDirectory() as tmp:
            output, manifest = self.make_campaign(tmp)
            first = output / manifest["tasks"][0]["results_dir"]
            first.mkdir(parents=True, exist_ok=True)
            (first / "spectrum.csv").write_text("branch_id,E\nb000,-1.25\n", encoding="utf-8")
            (first / "branch_status.csv").write_text("branch_id,status\nb000,failed\n", encoding="utf-8")
            second = output / manifest["tasks"][1]["results_dir"]
            second.mkdir(parents=True, exist_ok=True)
            present_id = manifest["tasks"][1]["branches"][0]["id"]
            (second / "branch_status.csv").write_text(
                "branch_id,status,requested,published,reason\n" + present_id + ",running,4,0,\n",
                encoding="utf-8",
            )
            result = dispatch.collect_campaign(output)
            self.assertEqual(result, {"spectra_rows": 1, "status_rows": 3})
            with (output / "branch_status.csv").open(encoding="utf-8", newline="") as stream:
                rows = list(csv.DictReader(stream))
            by_id = {(row["task_id"], row["branch_id"]): row for row in rows}
            l0_branch = manifest["tasks"][0]["branches"][0]["id"]
            l2_ids = {branch["id"] for branch in manifest["tasks"][1]["branches"]}
            self.assertEqual(by_id[(manifest["tasks"][0]["id"], l0_branch)]["status"], "failed")
            self.assertEqual(by_id[(manifest["tasks"][0]["id"], l0_branch)]["spectrum_csv_present"], "true")
            l2_rows = [by_id[(manifest["tasks"][1]["id"], key)] for key in l2_ids]
            self.assertIn("running", {row["status"] for row in l2_rows})
            self.assertIn("missing_branch_status_row", {row["status"] for row in l2_rows})
            self.assertEqual({row["spectrum_csv_present"] for row in l2_rows}, {"false"})

    def test_collect_all_missing_preserves_status_columns(self):
        with tempfile.TemporaryDirectory() as tmp:
            output, manifest = self.make_campaign(tmp)
            dispatch.collect_campaign(output)
            with (output / "branch_status.csv").open(encoding="utf-8", newline="") as stream:
                reader = csv.DictReader(stream)
                rows = list(reader)
                self.assertTrue({"branch_id", "status", "requested", "published", "reason"}.issubset(reader.fieldnames))
            self.assertEqual(len(rows), sum(len(task["branches"]) for task in manifest["tasks"]))
            self.assertEqual({row["status"] for row in rows}, {"missing_branch_status_csv"})

    def test_wrapper_is_lf_without_bom(self):
        payload = (CLUSTER / "dqcp_spectrum.sbatch").read_bytes()
        self.assertFalse(payload.startswith(b"\xef\xbb\xbf"))
        self.assertNotIn(b"\r\n", payload)
        self.assertIn(b"--startup-file=no", payload)


if __name__ == "__main__":
    unittest.main()
