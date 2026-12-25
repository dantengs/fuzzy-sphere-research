import pathlib
import re
import unittest


ROOT = pathlib.Path(__file__).resolve().parent


class ShellContractTests(unittest.TestCase):
    def test_runner_has_all_isolated_profiles(self):
        text = (ROOT / "run_benchmark_20260906_v1.sh").read_text(encoding="utf-8")
        for name, tasks, threads in (
            ("single48", "1", "48"),
            ("single128", "1", "128"),
            ("single256", "1", "256"),
            ("dual128", "2", "128"),
        ):
            self.assertRegex(text, rf"{name}\).*process_count={tasks}; omp_threads={threads}")
        self.assertIn("--dry-run", text)
        self.assertIn("DQCP_BENCH_WORKERS_ROOT", text)
        self.assertIn("cgroup_guard.ready", text)
        self.assertIn("process_group_identity.tsv", text)
        self.assertIn('observed_pid" != "$step_pid', text)
        self.assertIn('step_pgid" != "$step_pid', text)
        self.assertIn('step_sid" != "$step_pid', text)
        self.assertIn("postrun_gate_20260906_v1.py", text)
        self.assertIn("compare_benchmark_outputs_20260906_v1.jl", text)
        self.assertIn("CACHE_USABLE", text)
        self.assertIn('host_short=$(hostname -s)', text)
        self.assertIn('host_short" != "example-node-384-4', text)
        self.assertIn('if [[ "$memory_verdict" != PASS ]]', text)
        self.assertIn("MEMORY_AMBER_HOLD", text)
        self.assertIn("BENCHMARK_DIAGNOSTIC_COMPLETE", text)
        self.assertLess(text.index('if [[ "$memory_verdict" != PASS ]]'),
                        text.index("compare_benchmark_outputs_20260906_v1.jl"))
        self.assertNotIn("sbatch ", text)
        self.assertNotIn("clusterseu_prod_20260905_dqcp_full_spectrum_kk_v8", text)

    def test_memory_guard_is_process_group_scoped(self):
        text = (ROOT / "cgroup_guard_20260906_v1.sh").read_text(encoding="utf-8")
        self.assertIn("330 * 1024 * 1024 * 1024", text)
        self.assertIn("340 * 1024 * 1024 * 1024", text)
        self.assertIn('kill -TERM -- "-$target_pgid"', text)
        self.assertIn('kill -KILL -- "-$target_pgid"', text)
        self.assertNotIn("scancel", text)
        self.assertIn("memory.current", text)
        self.assertIn("memory.peak", text)
        self.assertIn("memory.events", text)
        self.assertIn("memory.swap.current", text)
        self.assertIn("oom_kill", text)
        self.assertIn("oom_group_kill", text)
        self.assertIn("band=HOLD", text)
        self.assertIn("--ready=", text)
        self.assertIn("slurmstepd.scope", text)

    def test_slurm_profiles_are_distinct_and_benchmark_only(self):
        expected = {
            "slurm_single48_20260906_v1.sh": ("1", "48"),
            "slurm_single128_20260906_v1.sh": ("1", "128"),
            "slurm_single256_20260906_v1.sh": ("1", "256"),
            "slurm_dual128_20260906_v1.sh": ("2", "128"),
        }
        for filename, (tasks, threads) in expected.items():
            text = (ROOT / filename).read_text(encoding="utf-8")
            self.assertIn(f"#SBATCH --ntasks={tasks}", text)
            self.assertIn(f"#SBATCH --cpus-per-task={threads}", text)
            self.assertIn("#SBATCH --mem=360G", text)
            self.assertIn("#SBATCH --exclusive", text)
            self.assertIn("#SBATCH --exclude=example-node-384-4", text)
            self.assertIn("DQCP_BENCH_SCRIPT_DIR", text)
            self.assertNotIn("BASH_SOURCE", text)
            self.assertNotIn("sbatch ", text)
            self.assertRegex(text, r"run_benchmark_20260906_v1\.sh.*--profile=", re.S)
        dual = (ROOT / "slurm_dual128_20260906_v1.sh").read_text(encoding="utf-8")
        self.assertIn("#SBATCH --ntasks-per-socket=1", dual)
        runner = (ROOT / "run_benchmark_20260906_v1.sh").read_text(encoding="utf-8")
        self.assertIn("--distribution=block:block", runner)
        self.assertIn("--mem-bind=local", runner)
        probe = (ROOT / "slurm_cgroup_probe_20260906_v1.sh").read_text(encoding="utf-8")
        self.assertIn("DQCP_BENCH_SCRIPT_DIR", probe)
        self.assertNotIn("BASH_SOURCE", probe)

    def test_worker_runtime_and_fingerprint_contracts(self):
        worker = (ROOT / "benchmark_worker_20260906_v1.jl").read_text(encoding="utf-8")
        for token in (
            "Threads.nthreads() == 1",
            'get(ENV, "OMP_NUM_THREADS", "") == string(expected)',
            'get(ENV, "OPENBLAS_NUM_THREADS", "") == "1"',
            'get(ENV, "MKL_NUM_THREADS", "") == "1"',
            'get(ENV, "OMP_PROC_BIND", "") == "spread"',
            'get(ENV, "OMP_PLACES", "") == "cores"',
            'get(ENV, "OMP_MAX_ACTIVE_LEVELS", "") == "1"',
            "FuzzifiED.NumThreads == expected",
            '"physical_multiplet_membership"',
            "required_ceiling=required_ceiling",
        ):
            self.assertIn(token, worker)
        contract = (ROOT / "benchmark_contract_20260906_v1.jl").read_text(encoding="utf-8")
        self.assertIn('println(io, join(("solver"', contract)
        self.assertIn('"numactl_membind"', contract)


if __name__ == "__main__":
    unittest.main()
