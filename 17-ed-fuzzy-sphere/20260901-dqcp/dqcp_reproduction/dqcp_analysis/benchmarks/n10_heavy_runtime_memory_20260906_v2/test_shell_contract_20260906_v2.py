import hashlib
import pathlib
import unittest


ROOT = pathlib.Path(__file__).resolve().parent
SCHEMA = "dqcp-n10-heavy-runtime-memory-benchmark/20260906-v2"
DEPOT = "/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/depot"


class V2ShellContractTests(unittest.TestCase):
    def test_runner_is_v2_isolated_and_runtime_pinned(self):
        text = (ROOT / "run_benchmark_20260906_v2.sh").read_text(encoding="utf-8")
        self.assertIn(f"schema={SCHEMA}", text)
        self.assertIn("root_basename=dqcp_n10_heavy_runtime_memory_20260906_v2", text)
        self.assertIn(f"export JULIA_DEPOT_PATH={DEPOT}", text)
        self.assertIn("export JULIA_PKG_PRECOMPILE_AUTO=0", text)
        self.assertIn("using FuzzifiED;", text)
        self.assertIn('VERSION == v"1.10.12"', text)
        self.assertIn('Base.pkgversion(FuzzifiED) == v"1.3.0"', text)
        self.assertIn("runtime_preflight > \"$run_root/runtime_preflight.txt\"", text)
        self.assertIn('"JULIA_DEPOT_PATH=$JULIA_DEPOT_PATH"', text)
        self.assertIn('"JULIA_PKG_PRECOMPILE_AUTO=$JULIA_PKG_PRECOMPILE_AUTO"', text)
        self.assertIn("production/result paths are forbidden", text)
        self.assertIn('host_short" != "example-node-384-4', text)
        self.assertNotIn("sbatch ", text)
        self.assertNotIn("20260906-v1", text)

    def test_all_slurm_wrappers_are_inert_and_avoid_reserved_node(self):
        wrappers = sorted(ROOT.glob("slurm_*_20260906_v2.sh"))
        self.assertEqual(len(wrappers), 5)
        for wrapper in wrappers:
            text = wrapper.read_text(encoding="utf-8")
            self.assertIn("#SBATCH --exclude=example-node-384-4", text)
            self.assertNotIn("sbatch ", text)
            self.assertNotIn("BASH_SOURCE", text)

    def test_probe_is_the_mandatory_one_cpu_one_gib_runtime_evidence_job(self):
        text = (ROOT / "slurm_cgroup_probe_20260906_v2.sh").read_text(encoding="utf-8")
        for token in (
            "#SBATCH --constraint=amd",
            "#SBATCH --cpus-per-task=1",
            "#SBATCH --mem=1G",
            "^example-node-384-[0-3]$",
            "host.txt",
            "environment.txt",
            "runtime_preflight.txt",
            "exit_status.txt",
            "elapsed_seconds.txt",
            "peak_bytes.txt",
            "cgroup_memory.tsv",
            "runtime=PASS",
            "PROBE_PASS",
            f"export JULIA_DEPOT_PATH={DEPOT}",
            "export JULIA_PKG_PRECOMPILE_AUTO=0",
            'VERSION == v"1.10.12"',
            'Base.pkgversion(FuzzifiED) == v"1.3.0"',
        ):
            self.assertIn(token, text)

    def test_contract_and_verifier_are_v2_and_path_independent(self):
        contract = (ROOT / "benchmark_contract_20260906_v2.jl").read_text(encoding="utf-8")
        verifier = (ROOT / "verify_package_20260906_v2.sh").read_text(encoding="utf-8")
        self.assertIn(SCHEMA, contract)
        self.assertIn("dqcp_n10_heavy_runtime_memory_20260906_v2", contract)
        self.assertIn("PACKAGE_MANIFEST.sha256", verifier)
        self.assertNotIn("C:\\", verifier)
        self.assertNotIn("/Users/", verifier)

    def test_manifest_covers_every_package_file_except_itself(self):
        manifest = ROOT / "PACKAGE_MANIFEST.sha256"
        signed = {}
        for line in manifest.read_text(encoding="utf-8").splitlines():
            digest, relative = line.split("  ", maxsplit=1)
            signed[relative] = digest
        actual = {
            path.relative_to(ROOT).as_posix(): path
            for path in ROOT.rglob("*")
            if path.is_file() and path.name != "PACKAGE_MANIFEST.sha256"
            and "__pycache__" not in path.parts
        }
        self.assertEqual(set(signed), set(actual))
        for relative, path in actual.items():
            self.assertEqual(signed[relative], hashlib.sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    unittest.main()
