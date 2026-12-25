#!/usr/bin/env python3
"""Run `python3 monitor_tests.py -v`; Linux adds real process-tree integration tests."""
import importlib.util
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
import time
import unittest
import uuid
import shutil
from unittest.mock import patch

SOURCE = Path(__file__).with_name("resource_monitor.py")
spec = importlib.util.spec_from_file_location("job_resource_monitor", SOURCE)
monitor = importlib.util.module_from_spec(spec)
spec.loader.exec_module(monitor)

# Python3.14's private Windows tempfile ACL is not accessible to this workspace's
# sandbox identity. Use an inherited-ACL directory in the test-owned workspace.
if sys.platform == "win32":
    class WorkspaceTemporaryDirectory:
        def __enter__(self):
            self.path = SOURCE.parent / ("monitor_tests_tmp_" + uuid.uuid4().hex)
            self.path.mkdir(mode=0o777)
            return str(self.path)

        def __exit__(self, *_):
            if self.path.resolve().parent != SOURCE.parent.resolve():
                raise RuntimeError("Refusing cleanup outside monitor test workspace")
            shutil.rmtree(self.path)
    tempfile.TemporaryDirectory = WorkspaceTemporaryDirectory


def fake_stat(pid, parent, group, start, user, system=0, child_user=0, rss=10):
    fields = ["0"] * 24
    fields[0:3] = ["S", str(parent), str(group)]
    fields[11:14] = [str(user), str(system), str(child_user)]
    fields[19], fields[21] = str(start), str(rss)
    return f"{pid} (name with ) parenthesis) " + " ".join(fields)


class ParserTests(unittest.TestCase):
    def test_cpu_formats(self):
        for value, expected in (("1-02:03:04", 93784), ("02:03:04.5", 7384.5),
                                ("03:04", 184), ("4.25", 4.25), ("00:00:00", 0)):
            with self.subTest(value=value):
                self.assertEqual(monitor.cpu_seconds(value), expected)
        for value in ("N/A", "Unknown", "", "bad", "--", "-2", "NaN"):
            self.assertIsNone(monitor.cpu_seconds(value))

    def test_memory_formats_and_missing(self):
        for value, expected in (("1024", 1024**2), ("1.5G", int(1.5*1024**3)),
                                ("512M", 512*1024**2), ("2KiB", 2048), ("7B", 7), ("0", 0)):
            with self.subTest(value=value):
                self.assertEqual(monitor.memory_bytes(value), expected)
        for value in ("N/A", "", "Unknown", "bad", "--"):
            self.assertIsNone(monitor.memory_bytes(value))

    def test_slurm_exact_step_and_cpu_task_product(self):
        text = "3100.batch|1-02:03:04|1.5G|512M|2|\n3100.extern|99:00:00|9G|9G|99|\n"
        rows = monitor.parse_sstat(text, "3100.batch")
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["cumulative_task_cpu_seconds"], 187568)
        self.assertEqual(rows[0]["maximum_task_rss_bytes"], int(1.5*1024**3))
        missing = monitor.parse_sstat("3100.batch|N/A|||N/A|", "3100.batch")[0]
        self.assertIsNone(missing["cumulative_task_cpu_seconds"])
        self.assertIsNone(missing["maximum_task_rss_bytes"])

    def test_slurm_unavailable_is_not_zero(self):
        with patch.object(monitor.subprocess, "run", side_effect=FileNotFoundError("sstat absent")):
            result = monitor.query_sstat("3100", 1)
        self.assertFalse(result["available"])
        self.assertIsNone(result["returncode"])
        self.assertEqual(result["rows"], [])
        with patch.object(monitor.subprocess, "run", return_value=subprocess.CompletedProcess([], 0, "3100.batch|N/A|||N/A|", "accounting missing")):
            result = monitor.query_sstat("3100", 1)
        self.assertFalse(result["available"])
        self.assertEqual(result["stderr"], "accounting missing")

    def test_slurm_timeout_preserves_partial_raw_output(self):
        error = subprocess.TimeoutExpired("sstat", 1, output=b"partial", stderr=b"timeout detail")
        with patch.object(monitor.subprocess, "run", side_effect=error):
            result = monitor.query_sstat("3100", 1)
        self.assertEqual(result["stdout"], "partial")
        self.assertEqual(result["stderr"], "timeout detail")
        self.assertFalse(result["available"])

    def test_supported_flags_and_default_slurm_units(self):
        # Actual Clusterseu26.05.3 response shape; no forced-unit flag is supported.
        completed = subprocess.CompletedProcess([], 0, "3238.batch|00:25:52|338896K|321724K|1\n", "")
        with patch.object(monitor.subprocess, "run", return_value=completed) as call:
            result = monitor.query_sstat("3238", 1)
        self.assertNotIn("--units=K", call.call_args.args[0])
        self.assertFalse(any(x.startswith("--units") for x in call.call_args.args[0]))
        self.assertEqual(call.call_args.args[0], ["sstat", "--jobs", "3238.batch", "--noheader", "--parsable2",
            "--format=JobID,AveCPU,MaxRSS,AveRSS,NTasks"])
        self.assertTrue(result["available"])
        self.assertEqual(result["rows"][0]["maximum_task_rss_bytes"], 338896*1024)
        self.assertEqual(result["rows"][0]["cumulative_task_cpu_seconds"], 1552)

    def test_proc_tree_self_cpu_and_pid_reuse(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            def write(pid, **kwargs):
                (root / str(pid)).mkdir(exist_ok=True)
                (root / str(pid) / "stat").write_text(fake_stat(pid, **kwargs))
            write(100, parent=1, group=100, start=1, user=100, child_user=99999, rss=2)
            write(101, parent=100, group=100, start=2, user=200, rss=3)
            tree = monitor.ProcTree(100, root, page_size=4096, ticks=100)
            sample = tree.sample()
            self.assertEqual(sample["sampled_cumulative_cpu_seconds_lower_bound"], 3)
            self.assertEqual(sample["rss_bytes"], 5*4096)
            (root / "101" / "stat").unlink()
            write(100, parent=1, group=100, start=1, user=150, child_user=200, rss=2)
            self.assertEqual(tree.sample()["sampled_cumulative_cpu_seconds_lower_bound"], 3.5)
            # The recycled PID belongs to an unrelated process; old identity remains counted once.
            write(101, parent=999, group=999, start=900, user=50000, rss=100)
            self.assertEqual(tree.sample()["sampled_cumulative_cpu_seconds_lower_bound"], 3.5)
            write(101, parent=100, group=100, start=901, user=70, rss=1)
            self.assertEqual(tree.sample()["sampled_cumulative_cpu_seconds_lower_bound"], 4.2)
            write(100, parent=999, group=100, start=902, user=70000, rss=100)
            write(101, parent=999, group=999, start=903, user=70000, rss=100)
            self.assertEqual(tree.sample(root_exited=True)["sampled_cumulative_cpu_seconds_lower_bound"], 4.2)

    def test_missing_live_proc_is_unavailable(self):
        with tempfile.TemporaryDirectory() as directory:
            tree = monitor.ProcTree(100, directory, page_size=4096, ticks=100)
            self.assertIsNone(tree.sample()["rss_bytes"])
            self.assertEqual(tree.sample(root_exited=True)["rss_bytes"], 0)

    def test_atomic_heartbeat_json(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/"latest.json"
            monitor.atomic_json(path, dict(cpu=None, available=False))
            monitor.atomic_json(path, dict(cpu=2.5, available=True))
            self.assertEqual(json.loads(path.read_text())["cpu"], 2.5)
            self.assertEqual(list(Path(directory).glob("*.tmp.*")), [])


@unittest.skipUnless(sys.platform.startswith("linux") and hasattr(os, "wait4"), "Linux integration tests")
class LinuxIntegrationTests(unittest.TestCase):
    def run_monitor(self, directory, code, *, cap=1, interval=.03, extra=(), timeout=20):
        command = [sys.executable, str(SOURCE), "--physical-cores", "2", "--rss-cap-gib", str(cap),
                   "--output", directory, "--interval", str(interval), "--slurm-interval", ".1",
                   "--sstat-timeout", ".2", "--term-grace", ".2", *extra, "--", sys.executable, "-c", code]
        env = os.environ.copy()
        env.pop("SLURM_JOB_ID", None)
        result = subprocess.run(command, capture_output=True, text=True, timeout=timeout, env=env)
        summary = json.loads((Path(directory)/"finalsummary.json").read_text())
        return result, summary

    def test_wait4_captures_unsampled_short_lived_children(self):
        worker = "import time; end=time.process_time()+.18\nwhile time.process_time()<end: pass"
        code = f"import subprocess,sys; ps=[subprocess.Popen([sys.executable,'-c',{worker!r}]) for _ in range(2)]; [p.wait() for p in ps]"
        with tempfile.TemporaryDirectory() as directory:
            result, summary = self.run_monitor(directory, code, interval=5)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertGreater(summary["final_cpu_seconds"], .30)
            self.assertGreater(summary["final_cpu_seconds"], summary["proc_last_sample"]["sampled_cumulative_cpu_seconds_lower_bound"])
            self.assertAlmostEqual(summary["average_percent_of_allocated_physical_cores"], 50*summary["average_busy_cores"])
            self.assertGreater(summary["wait4_maxrss_kib"], 0)

    def test_multichild_aggregate_rss_and_waited_cpu(self):
        worker = "import time; a=bytearray(24*1024*1024); end=time.monotonic()+.5\nwhile time.monotonic()<end: pass"
        code = f"import subprocess,sys; ps=[subprocess.Popen([sys.executable,'-c',{worker!r}]) for _ in range(2)]; [p.wait() for p in ps]"
        with tempfile.TemporaryDirectory() as directory:
            result, summary = self.run_monitor(directory, code)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertGreater(summary["peak_sampled_aggregate_rss_bytes"], 48*1024**2)
            self.assertGreaterEqual(summary["final_cpu_seconds"]+.05, summary["proc_last_sample"]["sampled_cumulative_cpu_seconds_lower_bound"])

    def test_rss_guard_preserves_summary(self):
        with tempfile.TemporaryDirectory() as directory:
            result, summary = self.run_monitor(directory, "import time; a=bytearray(64*1024*1024); time.sleep(10)", cap=.025)
            self.assertEqual(result.returncode, 75, result.stderr)
            self.assertTrue(summary["rss_guard_triggered"])
            self.assertIsNotNone(summary["final_cpu_seconds"])
            self.assertEqual(json.loads((Path(directory)/"latest.json").read_text())["status"], "finished")

    def test_term_forward_and_group_cleanup(self):
        with tempfile.TemporaryDirectory() as directory:
            child_pid_file = str(Path(directory)/"descendant.pid")
            code = f"import subprocess,sys,time; p=subprocess.Popen([sys.executable,'-c','import time; time.sleep(20)']); open({child_pid_file!r},'w').write(str(p.pid)); p.wait()"
            args = [sys.executable, str(SOURCE), "--physical-cores", "2", "--rss-cap-gib", "1",
                    "--output", directory, "--interval", ".03", "--term-grace", ".2", "--", sys.executable, "-c", code]
            env = os.environ.copy(); env.pop("SLURM_JOB_ID", None)
            process = subprocess.Popen(args, env=env)
            deadline = time.monotonic()+5
            while not Path(child_pid_file).exists() and time.monotonic()<deadline:
                time.sleep(.02)
            self.assertTrue(Path(child_pid_file).exists())
            process.send_signal(signal.SIGTERM)
            self.assertEqual(process.wait(timeout=5), 143)
            summary = json.loads((Path(directory)/"finalsummary.json").read_text())
            self.assertEqual(summary["requested_signal"], signal.SIGTERM)
            pid = int(Path(child_pid_file).read_text())
            stat = Path(f"/proc/{pid}/stat")
            self.assertTrue(not stat.exists() or stat.read_text().split(")")[-1].split()[0] == "Z")

    def test_failure_and_missing_slurm_are_not_zero_metrics(self):
        with tempfile.TemporaryDirectory() as directory:
            result, summary = self.run_monitor(directory, "raise SystemExit(7)", extra=("--job-id", "999999999"))
            self.assertEqual(result.returncode, 7)
            self.assertIsNone(summary["slurm_maximum_task_rss_bytes"])
            self.assertFalse(summary["slurm_available"])
            self.assertGreaterEqual(summary["slurm_attempts"], 1)

    def test_failed_top_child_cleans_unwaited_worker(self):
        with tempfile.TemporaryDirectory() as directory:
            pidfile = str(Path(directory)/"background.pid")
            # Background child ignores TERM so the bounded KILL path is exercised.
            worker = "import signal,time; signal.signal(signal.SIGTERM,signal.SIG_IGN); time.sleep(20)"
            code = f"import subprocess,sys,time; p=subprocess.Popen([sys.executable,'-c',{worker!r}]); open({pidfile!r},'w').write(str(p.pid)); time.sleep(.1); raise SystemExit(9)"
            result, summary = self.run_monitor(directory, code)
            self.assertEqual(result.returncode, 9, result.stderr)
            self.assertTrue(summary["unwaited_descendants_detected"])
            self.assertTrue(summary["full_tree_cpu_may_be_incomplete"])
            pid = int(Path(pidfile).read_text())
            deadline = time.monotonic()+2
            while time.monotonic()<deadline:
                stat = Path(f"/proc/{pid}/stat")
                if not stat.exists() or stat.read_text().split(")")[-1].split()[0] == "Z":
                    break
                time.sleep(.02)
            else:
                self.fail("Unwaited background worker survived monitor cleanup")


if __name__ == "__main__":
    unittest.main()
