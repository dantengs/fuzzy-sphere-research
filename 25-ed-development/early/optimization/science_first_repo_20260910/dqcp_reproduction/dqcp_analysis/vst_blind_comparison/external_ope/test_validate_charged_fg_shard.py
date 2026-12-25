import csv
import hashlib
import importlib.util
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
SPEC = importlib.util.spec_from_file_location("charged_validator", HERE / "validate_charged_fg_shard.py")
MOD = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MOD)


class ChargedShardValidatorTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.output = self.root / "n6_f"
        self.output.mkdir()
        self.manifest = self.root / "task.toml"
        commit = "a" * 40
        self.manifest.write_text(
            f'protocol_id="dqcp-vst-blind-comparison/v1"\nnm=6\nendpoint_pair="F_01_02"\n'
            f'source_commit="{commit}"\nsource_tree_sha256="{"b"*64}"\noperator_contract_sha256="{"c"*64}"\n'
            f'generator_contract_sha256="{"d"*64}"\nresult_root="{self.output.as_posix()}"\n'
            f'[solver]\nthreads=4\n[deployment]\nruntime_project_root="/runtime"\nsource_root="/source"\n'
            f'project_toml_sha256="{"e"*64}"\nproject_manifest_sha256="{"f"*64}"\nkproj_source_sha256="{"0"*64}"\n',
            encoding="utf-8",
        )
        for name in ("F_source_states.jls", "F_target_states.jls", "resource_telemetry.jls", "provenance.jls"):
            (self.output / name).write_bytes(name.encode())
        provenance = {
            "protocol_id": "dqcp-vst-blind-comparison/v1", "nm": "6", "endpoint_pair": "F_01_02",
            "source_commit": commit, "source_tree_sha256": "b"*64, "operator_contract_sha256": "c"*64,
            "generator_contract_sha256": "d"*64, "manifest_sha256": hashlib.sha256(self.manifest.read_bytes()).hexdigest(),
            "result_root": self.output.as_posix(), "runtime_project_root": "/runtime", "source_root": "/source",
            "project_toml_sha256": "e"*64, "project_manifest_sha256": "f"*64, "kproj_source_sha256": "0"*64,
            "worker_sha256": "c"*64, "solver_threads": "4", "julia_threads": "4", "julia_version": "1.11.7",
            "fuzzified_version": "1.3.0", "hostname": "node-test", "slurm_job_id": "123", "producer_pid": "456",
        }
        with (self.output / "provenance.csv").open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=provenance, lineterminator="\n")
            writer.writeheader(); writer.writerow(provenance)
        with (self.output / "signed_k2_modes.csv").open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(("nm", "channel_id", "mode_index", "k2", "energy", "energy_variance", "raw_state_indices", "coefficient_real", "coefficient_imag"))
            writer.writerow((6, "F_C2_5.0", 1, 0.2, 1.1, 1e-12, "1;2", "1.0;0.0", "0.0;0.2"))
        scientific = sorted({p.name for p in self.output.iterdir()})
        with (self.output / "SHA256SUMS").open("w", encoding="utf-8") as stream:
            for name in scientific:
                stream.write(f"{name},{hashlib.sha256((self.output / name).read_bytes()).hexdigest()}\n")
        (self.output / "SHARD_READY").write_text("PASS\n", encoding="utf-8")
        self.time_v = self.root / "time-v"
        self.time_v.write_text(
            "User time (seconds): 2.0\nSystem time (seconds): 0.5\nPercent of CPU this job got: 250%\n"
            "Elapsed (wall clock) time (h:mm:ss or m:ss): 0:01.00\nMaximum resident set size (kbytes): 1000\nExit status: 0\n",
            encoding="utf-8",
        )
        self.start = self.root / "start"
        self.start.write_text("started=2026-09-10T00:00:00+08:00\njob_id=123\nnode=node-test\ncpus=4\nthreads=4\n"
                              "cpu_affinity=pid 1's current affinity list: 0-3\ncgroup_root=/sys/fs/cgroup/job\n", encoding="utf-8")
        self.end = self.root / "end"
        self.end.write_text("ended=2026-09-10T00:00:01+08:00\nmemory_current=500\nmemory_peak=1000\n"
                            "memory_swap=0\nmemory_swap_peak=0\nmemory_events=oom 0;oom_kill 0;oom_group_kill 0;\n", encoding="utf-8")

    def tearDown(self):
        self.temp.cleanup()

    def args(self):
        return type("Args", (), {"output": self.output, "manifest": self.manifest, "time_v": self.time_v,
                                  "pilot_start": self.start, "pilot_end": self.end,
                                  "allocated_mem_bytes": 1 << 30, "allocated_time_seconds": 7200})()

    def test_passes_complete_immutable_shard(self):
        payload = MOD.validate(self.args())
        self.assertEqual(payload["status"], "PASS")
        self.assertEqual(payload["signed_k2_mode_count"], 1)
        self.assertEqual(payload["time_v"]["cpu_percent"], 250.0)

    def test_rejects_corrupted_scientific_file(self):
        (self.output / "provenance.jls").write_bytes(b"changed")
        with self.assertRaisesRegex(ValueError, "checksum"):
            MOD.validate(self.args())

    def test_rejects_empty_cgroup_events(self):
        self.end.write_text("ended=x\nmemory_current=500\nmemory_peak=1000\nmemory_swap=0\nmemory_swap_peak=0\nmemory_events=\n")
        with self.assertRaisesRegex(ValueError, "memory events incomplete"):
            MOD.validate(self.args())

    def test_rejects_swap_use(self):
        text = self.end.read_text().replace("memory_swap_peak=0", "memory_swap_peak=1")
        self.end.write_text(text)
        with self.assertRaisesRegex(ValueError, "swap use"):
            MOD.validate(self.args())

    def test_rejects_provenance_mismatch(self):
        path = self.output / "provenance.csv"
        path.write_text(path.read_text().replace("node-test", "wrong-node"))
        scientific = sorted({p.name for p in self.output.iterdir() if p.name not in {"SHA256SUMS", "SHARD_READY"}})
        (self.output / "SHA256SUMS").write_text("".join(
            f"{name},{hashlib.sha256((self.output / name).read_bytes()).hexdigest()}\n" for name in scientific))
        with self.assertRaisesRegex(ValueError, "CPU/node provenance mismatch"):
            MOD.validate(self.args())

    def test_rejects_affinity_cardinality_mismatch(self):
        self.start.write_text(self.start.read_text().replace("0-3", "0-2"))
        with self.assertRaisesRegex(ValueError, "affinity cardinality"):
            MOD.validate(self.args())

    def test_rejects_insufficient_wall_time_headroom(self):
        args = self.args()
        args.allocated_time_seconds = 1
        with self.assertRaisesRegex(ValueError, "wall-time headroom"):
            MOD.validate(args)


if __name__ == "__main__":
    unittest.main()
