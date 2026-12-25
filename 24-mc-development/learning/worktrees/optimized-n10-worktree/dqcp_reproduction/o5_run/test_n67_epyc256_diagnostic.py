"""Targeted local contracts for the isolated EPYC9755 c128/c256 harness."""
from pathlib import Path
import json
import re
import subprocess
import sys
import unittest

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
import check_fitzpatrick_n67_epyc256_hardware as hardware


class Epyc256DiagnosticContracts(unittest.TestCase):
    def test_hardware_gate_accepts_one_thread_per_physical_core(self):
        summary = "Model name: AMD EPYC 9755 128-Core Processor\nSocket(s): 2\nCore(s) per socket: 128\nThread(s) per core: 2\n"
        rows = []
        for socket in range(2):
            for core in range(128):
                rows.extend((f"{len(rows)} {core} {socket} yes", f"{len(rows)+1} {core} {socket} yes"))
        one_per_core = ",".join(str(2 * index) for index in range(256))
        receipt = hardware.validate(summary, "\n".join(rows), ",".join(str(2 * index) for index in range(128)), 128)
        self.assertTrue(receipt["hardware_gate_passed"])
        self.assertEqual(receipt["task_affinity_physical_cores"], 128)
        full = hardware.validate(summary, "\n".join(rows), one_per_core, 256)
        self.assertEqual(full["task_affinity_physical_cores"], 256)
        with self.assertRaisesRegex(ValueError, "one logical thread"):
            hardware.validate(summary, "\n".join(rows), "0-255", 256)

    def test_submit_plan_is_bounded_and_held(self):
        text = (HERE / "submit_fitzpatrick_n67_epyc256_diagnostic.sh").read_text(encoding="utf-8")
        self.assertIn("sbatch --test-only", text)
        self.assertIn("--hold --no-requeue", text)
        self.assertIn("scancel", text)
        self.assertIn("--threads-per-core=1", text)
        self.assertIn("['example-node-384-1','example-node-384-2','example-node-384-3']", text)
        self.assertIn("'jobs':17", text)
        self.assertIn("'solves':8", text)
        self.assertIn("'comparisons':8", text)
        self.assertIn("max_concurrency':3", text)
        self.assertIn("all 17 allocations", text)
        self.assertIn("cancel-pending-name-and-new-held-ids", text)
        self.assertIn("held_transaction_verified", text)
        self.assertIn("field(line,'Requeue')=='0'", text)
        for required in ("submission.tsv", "CPUs/Task", "ReqTRES", "NumTasks",
                         "NumNodes", "MinMemoryNode", "TimeLimit", "ReqNodeList",
                         "ReqB:S:C:T", "ArrayJobId=", "afterok:",
                         "len(actual_list)==len(set(actual_list))",
                         "lane_max_concurrency", "max_concurrent_solve_memory_mib"):
            self.assertIn(required, text)

    def test_plan_code_executes_without_starred_subscripts(self):
        text = (HERE / "submit_fitzpatrick_n67_epyc256_diagnostic.sh").read_text(encoding="utf-8")
        self.assertNotIn("by[n,*", text)
        line = next(line for line in text.splitlines() if line.startswith("plan() { python3 -c "))
        code = line.split('python3 -c "', 1)[1].rsplit('"; }', 1)[0]
        substitutions = {"$parent": "/p", "$label": "label123", "$snapshot": "/s",
                         "$operations": "/o", "$control": "/c"}
        for old, new in substitutions.items():
            code = code.replace(old, new)
        result = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        plan = json.loads(result.stdout)
        self.assertEqual(plan["counts"], {"jobs": 17, "solves": 8, "comparisons": 8, "n6": 4, "n7": 4})
        self.assertEqual(len(plan["jobs"]), 17)
        self.assertEqual(len([x for x in plan["jobs"] if x["role"] == "subspace-compare"]), 8)

    def test_worker_uses_py39_safe_receipt_and_exact_edges(self):
        text = (HERE / "fitzpatrick_n67_epyc256_diagnostic.slurm.sh").read_text(encoding="utf-8")
        self.assertIn("candidate_states=${10}", text)
        self.assertNotIn("tomllib", text)
        self.assertIn('from parse_n67_toml import top_level', text)
        self.assertIn('comparator="$operations/compare_fitzpatrick_n67_cache_subspaces.jl"', text)
        self.assertIn('"epyc256_${run_label}_n${nm}_cmp_${edge}"', text)
        self.assertIn('"epyc256_${run_label}_index"', text)
        self.assertIn('"$(dirname -- "$reference_root")" == "$run_parent"', text)
        self.assertIn('"$(dirname -- "$candidate_root")" == "$run_parent"', text)
        self.assertIn("plan.get('snapshot')==snapshot", text)
        for edge in ("c128s112-c256s112", "c128s128-c256s128",
                     "c128s112-c128s128", "c256s112-c256s128"):
            self.assertIn(edge, text)
        self.assertIn("comparison_count':8", text)

    def test_worker_is_00m_only_and_runtime_pinned(self):
        text = (HERE / "fitzpatrick_n67_epyc256_diagnostic.slurm.sh").read_text(encoding="utf-8")
        for required in ("module load julia/1.11.7", "FuzzifiED)==v\"1.3.0\"", "fitz_f7e1013",
                         "--stage=sectors --sector-select=00m", "check_fitzpatrick_n67_epyc256_hardware.py",
                         "diagnostic_only=true", "physical_accepted=false"):
            self.assertIn(required, text)
        self.assertNotIn("sbatch ", text)

    def test_manifest_pins_base_checker_and_runtime_dependencies(self):
        text = (HERE / "epyc256_diagnostic_operations.sha256").read_text(encoding="utf-8")
        for required in ("check_fitzpatrick_sector_shard.py", "measure_n67_process.py",
                         "check_fitzpatrick_n67_resources.py",
                         "compare_fitzpatrick_n67_cache_subspaces.jl", "parse_n67_toml.py"):
            self.assertIn(f"  {required}\n", text)
