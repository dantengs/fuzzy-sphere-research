"""Small controller tests. Linux-only subprocess cases are skipped elsewhere.

No Julia, ED, SSH, or scheduler is invoked. Run this on the allocated compute
node as well as locally; Windows results do not certify wait4 or /proc behavior.
"""
import copy
import importlib.util
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import shutil
import uuid
from contextlib import contextmanager
import types
import unittest
from unittest import mock

SOURCE = Path(__file__).resolve().parent / "serial_controller.py"
spec = importlib.util.spec_from_file_location("o5_serial_controller_tested", SOURCE)
ctrl = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ctrl)


@contextmanager
def test_directory():
    # Python3.14's private Windows TemporaryDirectory ACL excludes the sandbox
    # principal on this host. Inherited workspace ACLs avoid that host issue.
    parent = SOURCE.parent / "_controller_test_data"
    parent.mkdir(exist_ok=True)
    path = parent / uuid.uuid4().hex
    path.mkdir()
    try:
        yield str(path)
    finally:
        resolved = path.resolve()
        if resolved.parent != parent.resolve():
            raise RuntimeError("test cleanup target escaped its explicit directory")
        shutil.rmtree(resolved)


def ope_pair():
    point = {"U1": .197, "h1": -.0985}
    neutral = {"status": "complete", "coupling": point, "target_frame_sha256": "phi-frame",
               "target_index": 1, "amplitudes_real": [2., .6, .02, .03],
               "amplitudes_imag": [0.] * 4, "source_energies": [0., .1, .2, .3],
               "source_C2": [0.] * 4, "lambda_phi_phi_S_raw": .3}
    tensor = {"status": "complete", "coupling": point, "source_frame_sha256": "phi-frame",
              "source_indices": [1], "amplitudes_real": [2 * math.sqrt(2) * .8],
              "amplitudes_imag": [0.]}
    return neutral, tensor


def receipt_fixture(root, phase="label"):
    code = root / "code"; code.mkdir(exist_ok=True)
    source = code / "common.jl"; source.write_text("# source identity\n")
    output = root / "block"; output.mkdir(exist_ok=True)
    artifact = output / "state.jls"; artifact.write_bytes(b"small identity fixture, not Julia data")
    cfg = {"requested_states": 2, "expected_dimension": 2}
    point = {"U1": .197, "h1": -.0985}
    hp = "H_residuals" if phase == "solve" else "H_residuals_after_rotation"
    text = f'''status = "complete"
phase = "{phase}"
version = "o5_v0.0.6"
julia_version = "1.11.7"
fuzzified_version = "2.0.1"
julia_threads = 1
blas_threads = 1
artifact = {json.dumps(str(artifact))}
artifact_sha256 = "{ctrl.sha_file(artifact)}"
energies = [0.1, 0.2]
orthogonality_error = 1e-14
dimension = 2
closed_window_states = 2
{hp} = [1e-13, 1e-13]
C2 = [0.0, 5.0]
C2_residuals = [1e-12, 1e-12]
[config]
requested_states = 2
expected_dimension = 2
[coupling]
U1 = 0.197
h1 = -0.0985
[source_sha256]
"common.jl" = "{ctrl.sha_file(source)}"
'''
    path = output / (phase + ".toml")
    path.write_text(text, encoding="utf-8")
    Path(str(path) + ".sha256").write_text(ctrl.sha_file(path))
    return code, output, path, artifact, cfg, point


class PureTests(unittest.TestCase):
    def test_input_failure_cannot_leave_stale_complete_status(self):
        with test_directory() as td:
            root = Path(td)
            ctrl.atomic_json(root / "controller.json", {"status": "complete", "run_id": "old"})
            with mock.patch.object(ctrl.signal, "signal"), mock.patch.object(ctrl.sys, "stderr"):
                code = ctrl.main(["--julia", "unused", "--project", str(root),
                    "--code-root", str(root), "--output", str(root), "--plan", str(root / "missing.json"),
                    "--threads", "1", "--memory-gib", "1"])
            current = json.loads((root / "controller.json").read_text())
            self.assertEqual(code, 2)
            self.assertEqual(current["status"], "failed")
            self.assertNotEqual(current["run_id"], "old")

    def test_cpu_selection_never_leaves_allowed_and_deduplicates_smt(self):
        with test_directory() as td:
            root = Path(td)
            for cpu in (1, 2, 5, 6):
                d = root / f"cpu{cpu}" / "topology"; d.mkdir(parents=True)
                (d / "physical_package_id").write_text("0")
                (d / "core_id").write_text(str(cpu % 4))
                (d / "thread_siblings_list").write_text("1,5" if cpu in (1, 5) else "2,6")
            selected, receipt = ctrl.choose_physical_cpus({1, 2, 5, 6}, 2, root)
            self.assertEqual(selected, [1, 2])
            self.assertEqual(receipt["available_physical_cores"], 2)
            with self.assertRaises(ctrl.AcceptanceError):
                ctrl.choose_physical_cpus({1, 2, 5, 6}, 3, root)

    def test_proc_parser_handles_parentheses_and_cpu_units(self):
        with test_directory() as td:
            root = Path(td); d = root / "123"; d.mkdir()
            fields = ["0"] * 23; fields[0] = "S"
            fields[11] = "125"; fields[12] = "75"; fields[19] = "9012"; fields[21] = "2"
            (d / "stat").write_text("123 (Julia (worker)) " + " ".join(fields))
            (d / "status").write_text("VmRSS:\t64 kB\nVmHWM:\t128 kB\nVmSwap:\t4 kB\nCpus_allowed_list:\t1-2\n")
            x = ctrl.proc_snapshot(123, root, ticks=100, page_size=4096)
            self.assertEqual(x["cpu_seconds"], 2.)
            self.assertEqual(x["hwm_bytes"], 128 * 1024)
            self.assertEqual(x["starttime_ticks"], 9012)

    def test_raw_tensor_factor_and_shared_phi_frame(self):
        a, b = ope_pair(); result = ctrl.combine_raw_ope(a, b)
        self.assertAlmostEqual(result["lambda_phi_phi_T2_bootstrap_raw"], .8)
        self.assertFalse(result["KK_performed"])
        self.assertFalse(result["Sprime_raw_candidate"]["primary_certified"])
        b["source_frame_sha256"] = "other"
        with self.assertRaises(ctrl.AcceptanceError): ctrl.combine_raw_ope(a, b)

    def test_ope_nonfinite_or_zero_denominator_rejected(self):
        for value in (float("nan"), float("inf"), 0.):
            a, b = ope_pair(); a["amplitudes_real"][0] = value
            with self.assertRaises(ctrl.AcceptanceError): ctrl.combine_raw_ope(a, b)

    def test_receipt_and_artifact_content_verified(self):
        with test_directory() as td:
            code, out, path, artifact, cfg, point = receipt_fixture(Path(td))
            _, proof = ctrl.validate_receipt(path, phase="label", cfg=cfg, point=point,
                                             code_root=code, threads=1, artifact_root=out)
            self.assertEqual(proof["states"], 2)
            artifact.write_bytes(b"tampered")
            with self.assertRaises(ctrl.AcceptanceError):
                ctrl.validate_receipt(path, phase="label", cfg=cfg, point=point,
                                       code_root=code, threads=1, artifact_root=out)

    def test_needs_more_states_cannot_be_accepted_even_with_exit_zero(self):
        with test_directory() as td:
            code, out, path, _, cfg, point = receipt_fixture(Path(td))
            path.write_text(path.read_text().replace('status = "complete"', 'status = "needs_more_states"'))
            Path(str(path) + ".sha256").write_text(ctrl.sha_file(path))
            with self.assertRaisesRegex(ctrl.AcceptanceError, "needs_more_states"):
                ctrl.validate_receipt(path, phase="label", cfg=cfg, point=point,
                                       code_root=code, threads=1, artifact_root=out)

    def test_verified_resume_does_not_spawn_or_recompute(self):
        with test_directory() as td:
            code, out, path, _, cfg, point = receipt_fixture(Path(td))
            _, proof = ctrl.validate_receipt(path, phase="label", cfg=cfg, point=point,
                                             code_root=code, threads=1, artifact_root=out)
            record = {"status": "complete", "accepted": True, "fingerprint": "same",
                      "dependencies": {"solve": "abc"}, "validation": proof}
            ctrl.atomic_json(out / "label.controller.json", record)
            obj = ctrl.Controller.__new__(ctrl.Controller)
            obj.args = types.SimpleNamespace(resume=True, threads=1)
            obj.code = code; obj.point = point; obj.fingerprint = "same"
            obj.state = {"phases": []}; obj.check_sources = lambda: None; obj.checkpoint = lambda: None
            with mock.patch.object(ctrl, "run_child", side_effect=AssertionError("must not spawn")):
                _, reused = obj.phase(name="label", directory=out, command=["unused"], report_name="label.toml",
                                      phase="label", cfg=cfg, dependencies={"solve": "abc"})
            self.assertEqual(reused, proof)
            self.assertEqual(obj.state["phases"][0]["status"], "reused")
            with self.assertRaisesRegex(ctrl.AcceptanceError, "dependency"):
                obj.phase(name="label", directory=out, command=["unused"], report_name="label.toml",
                          phase="label", cfg=cfg, dependencies={"solve": "changed"})

    def test_full_serial_phase_order_and_final_acceptance(self):
        with test_directory() as td:
            obj = ctrl.Controller.__new__(ctrl.Controller)
            obj.args = types.SimpleNamespace(threads=4, require_epyc9755=False, julia="fake")
            obj.code = Path(td); obj.project = Path(td); obj.output = Path(td)
            obj.run_id = "test"; obj.fingerprint = "test"; obj.point = {"U1": .197, "h1": -.0985}
            obj.state = {}; obj.checkpoint = lambda: None; obj.check_sources = lambda: None
            jobs = [{"id": f"n4_L{L}_{f}", "L": L, "family": f, "config_path": "unused",
                     "config_sha256": "config", "config_data": {}}
                    for L in range(4) for f in ("neutral", "vector", "tensor")]
            obj.plan = {"n": 4, "jobs": jobs}; sequence = []
            def phase(**kw):
                sequence.append(kw["name"])
                if kw["phase"].startswith("ope_"):
                    a, b = ope_pair(); result = a if kw["phase"] == "ope_neutral_phi" else b
                    result["source_frame_sha256"] = kw["dependencies"]["source"]["artifact_sha256"]
                    result["target_frame_sha256"] = kw["dependencies"]["target"]["artifact_sha256"]
                    return result, {}
                return {}, {"artifact_sha256": str(kw["directory"])}
            obj.phase = phase
            with mock.patch.object(ctrl, "establish_affinity", return_value={"selected_logical_cpus": [0, 1, 2, 3]}):
                result = obj.run()
            self.assertEqual(sequence[6:8], ["ope:neutral_phi", "ope:phi_tensor"])
            self.assertEqual(sequence[8], "n4_L1_neutral:solve")
            self.assertEqual(len(sequence), 26)
            self.assertEqual(result["accepted_blocks"], 12)
            self.assertAlmostEqual(result["raw_ope"]["lambda_phi_phi_T2_bootstrap_raw"], .8)


@unittest.skipUnless(sys.platform == "linux" and hasattr(os, "wait4"),
                     "requires actual Linux wait4/proc; not certified by Windows unit tests")
class LinuxChildTests(unittest.TestCase):
    def run_small(self, root, code, tag, seconds=3, memory=128 * 1024**2, interval=.03):
        return ctrl.run_child([sys.executable, "-c", code], log_path=root / (tag + ".log"),
            telemetry_path=root / (tag + ".json"), seconds_limit=seconds,
            memory_bytes=memory, physical_cores=1, interval=interval)

    def test_wait4_cpu_peak_and_strict_serial_reaping(self):
        with test_directory() as td:
            root = Path(td)
            code = "import time; a=bytearray(8*1024**2); end=time.monotonic()+.35\nwhile time.monotonic()<end: sum(i*i for i in range(500))"
            a = self.run_small(root, code, "one")
            b = self.run_small(root, "print('second')", "two")
            self.assertEqual(a["status"], "complete")
            self.assertGreater(a["cpu_seconds"], .15)
            self.assertGreater(a["wait4_peak_rss_bytes"], 8 * 1024**2)
            self.assertGreater(len(a["samples"]), 2)
            self.assertGreaterEqual(b["started_unix"], a["finished_unix"])
            for result in (a, b):
                with self.assertRaises(ChildProcessError): os.waitpid(result["pid"], os.WNOHANG)

    def test_wall_limit_kills_only_owned_child_and_preserves_receipt(self):
        guardian = subprocess.Popen([sys.executable, "-c", "import time;time.sleep(8)"])
        try:
            with test_directory() as td:
                root = Path(td)
                result = self.run_small(root, "import time;time.sleep(8)", "limited", seconds=.12)
                self.assertEqual(result["status"], "wall_limit")
                self.assertLess(result["exit_code"], 0)
                self.assertIsNone(guardian.poll())
                self.assertEqual(json.loads((root / "limited.json").read_text())["status"], "wall_limit")
                with self.assertRaises(ChildProcessError): os.waitpid(result["pid"], os.WNOHANG)
        finally:
            guardian.terminate(); guardian.wait()

    def test_wait4_peak_detects_overshoot_missed_by_sampling(self):
        fake = {"rss_bytes": 1, "hwm_bytes": 1, "swap_bytes": 0, "cpu_seconds": 0.,
                "user_cpu_seconds": 0., "system_cpu_seconds": 0., "starttime_ticks": 1, "allowed_cpus": ""}
        with test_directory() as td, mock.patch.object(ctrl, "proc_snapshot", return_value=fake):
            result = self.run_small(Path(td), "a=bytearray(60*1024**2)", "peak", memory=40 * 1024**2)
            self.assertEqual(result["exit_code"], 0)
            self.assertEqual(result["status"], "memory_limit")
            self.assertGreater(result["wait4_peak_rss_bytes"], 40 * 1024**2)


if __name__ == "__main__":
    unittest.main(verbosity=2)
