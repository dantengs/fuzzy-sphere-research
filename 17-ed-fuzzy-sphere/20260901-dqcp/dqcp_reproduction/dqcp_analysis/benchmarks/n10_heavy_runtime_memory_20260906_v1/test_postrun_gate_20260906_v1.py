import pathlib
import subprocess
import sys
import unittest


ROOT = pathlib.Path(__file__).resolve().parent
GATE = ROOT / "postrun_gate_20260906_v1.py"
SCHEMA = "dqcp-n10-heavy-runtime-memory-benchmark/20260906-v1"
FIXTURES = ROOT / "test_fixtures"


def write_worker(run_root: pathlib.Path, rank: int, profile: str, processes: int,
                 threads: int, sector: str, cpus: str, membind: str) -> None:
    directory = run_root / "workers" / f"rank{rank}"
    directory.mkdir(parents=True, exist_ok=True)
    rows = {
        "schema": SCHEMA,
        "profile": profile,
        "process_count": str(processes),
        "omp_threads_per_process": str(threads),
        "rank": str(rank),
        "sector": sector,
        "julia_threads": "1",
        "blas_threads_runtime": "1",
        "fuzzified_threads_runtime": str(threads),
        "OMP_NUM_THREADS": str(threads),
        "OPENBLAS_NUM_THREADS": "1",
        "MKL_NUM_THREADS": "1",
        "OMP_PROC_BIND": "spread",
        "OMP_PLACES": "cores",
        "OMP_MAX_ACTIVE_LEVELS": "1",
        "Cpus_allowed_list": cpus,
        "Mems_allowed_list": membind,
        "numactl_membind": membind,
    }
    with (directory / "runtime_metadata.tsv").open("w", encoding="utf-8", newline="\n") as handle:
        handle.write("key\tvalue\n")
        for key, value in rows.items():
            handle.write(f"{key}\t{value}\n")
    (directory / "WORKER_COMPLETE").write_text(SCHEMA + "\n", encoding="utf-8")


def run_gate(run_root: pathlib.Path, profile: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, str(GATE), "--run-root", str(run_root), "--profile", profile,
         "--out", str(run_root / "postrun.tsv")],
        text=True, capture_output=True, check=False,
    )


def write_topology(run_root: pathlib.Path, sockets: int = 2, cores_per_socket: int = 128) -> None:
    with (run_root / "lscpu_topology.txt").open("w", encoding="utf-8", newline="\n") as handle:
        handle.write("CPU CORE SOCKET NODE ONLINE\n")
        cpu = 0
        for thread in range(2):
            for socket in range(sockets):
                for core in range(cores_per_socket):
                    handle.write(f"{cpu} {core} {socket} {socket} yes\n")
                    cpu += 1


def clear_fixture(run_root: pathlib.Path) -> None:
    for path in run_root.rglob("*"):
        if path.is_file() and path.name != ".gitkeep":
            path.unlink()


class PostrunGateTests(unittest.TestCase):
    def test_single48_passes(self):
        run_root = FIXTURES / "postrun_single"
        clear_fixture(run_root)
        try:
            write_topology(run_root)
            write_worker(run_root, 0, "single48", 1, 48, "pair", "0-47,256-303", "0")
            result = run_gate(run_root, "single48")
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertTrue((run_root / "POSTRUN_GATE_PASS").is_file())
            self.assertIn("\t48\t", (run_root / "postrun.tsv").read_text(encoding="utf-8"))
        finally:
            clear_fixture(run_root)

    def test_dual128_requires_disjoint_cpu_and_memory_bindings(self):
        run_root = FIXTURES / "postrun_dual"
        clear_fixture(run_root)
        try:
            write_topology(run_root)
            write_worker(run_root, 0, "dual128", 2, 128, "-1", "0-127", "0")
            write_worker(run_root, 1, "dual128", 2, 128, "+1", "128-255", "1")
            result = run_gate(run_root, "dual128")
            self.assertEqual(result.returncode, 0, result.stderr)
            clear_fixture(run_root)
            write_topology(run_root)
            write_worker(run_root, 0, "dual128", 2, 128, "-1", "0-127", "0")
            write_worker(run_root, 1, "dual128", 2, 128, "+1", "64-191", "0")
            result = run_gate(run_root, "dual128")
            self.assertEqual(result.returncode, 2)
            self.assertIn("overlap", result.stderr)
        finally:
            clear_fixture(run_root)


if __name__ == "__main__":
    unittest.main()
