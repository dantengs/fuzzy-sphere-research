"""Static contract tests for the isolated N=6/N=7 oversolve diagnostic harness."""

from pathlib import Path
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).parent))
import check_fitzpatrick_n67_oversolve_shard as gate


class OversolveDiagnosticContracts(unittest.TestCase):
    def test_bounded_contract(self):
        self.assertEqual(gate.ALLOWED_N, (6, 7))
        self.assertEqual(gate.ALLOWED_CORES, (24, 48))
        self.assertEqual(gate.ALLOWED_STATES, (112, 128))
        self.assertEqual(gate.SECTOR, "00m")

    def test_worker_is_diagnostic_only_and_never_submits(self):
        text = Path(__file__).with_name("fitzpatrick_n67_oversolve_diagnostic.slurm.sh").read_text(encoding="utf-8")
        self.assertNotIn("sbatch ", text)
        self.assertIn("--stage=sectors --sector-select=00m", text)
        self.assertIn("--anchor-nstates=\"$nstates\"", text)
        self.assertIn("resolve_job_cgroup()", text)
        self.assertIn("capture_cgroup \"$run_root/cgroup_before.meta\"", text)
        self.assertIn("capture_cgroup \"$run_root/cgroup_after.meta\"", text)
        self.assertIn("check_fitzpatrick_n67_resources.py", text)
        self.assertIn("--expected-cores \"$cores\"", text)
        self.assertIn("source /etc/profile.d/modules.sh", text)
        self.assertIn("module purge", text)
        self.assertIn("module load julia/1.11.7", text)
        self.assertIn("/opt/hpc/software/julia/1.11.7/bin/julia", text)
        self.assertIn('VERSION==v"1.11.7"', text)
        self.assertNotIn("$shared/runtime/julia-1.10.12", text)
        self.assertNotIn('julia_version": "1.10.12"', Path(__file__).with_name("check_fitzpatrick_n67_oversolve_shard.py").read_text(encoding="utf-8"))
        self.assertIn('julia_version": "1.11.7"', Path(__file__).with_name("check_fitzpatrick_n67_oversolve_shard.py").read_text(encoding="utf-8"))
        self.assertIn("estimated_average_busy_cores", Path(__file__).with_name("check_fitzpatrick_n67_oversolve_shard.py").read_text(encoding="utf-8"))
        self.assertNotIn("--stage=point", text)
        self.assertNotIn("--cache-only=true", text)
        self.assertIn("diagnostic_only=true", text)
        self.assertIn("physical_accepted=false", text)
        self.assertIn("optimization_approved=false", text)

    def test_resource_receipt_requires_valid_marker_and_rejects_tamper(self):
        if os.name == "nt":
            self.skipTest("Windows sandbox does not permit temporary-file round trips")
        with tempfile.TemporaryDirectory() as temporary:
            receipt = Path(temporary) / "resource_gate.json"
            marker = Path(str(receipt) + ".complete.sha256")
            receipt.write_text('{"resource_gate_passed":true}\n', encoding="utf-8")
            marker.write_text(hashlib.sha256(receipt.read_bytes()).hexdigest() + "\n", encoding="ascii")
            self.assertTrue(gate._verified_json(receipt, "test resource")["resource_gate_passed"])
            receipt.write_text('{"resource_gate_passed":false}\n', encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "SHA256 mismatch"):
                gate._verified_json(receipt, "test resource")

    def test_submitter_is_held_parallel_and_fail_closed(self):
        text = Path(__file__).with_name("submit_fitzpatrick_n67_oversolve_diagnostic.sh").read_text(encoding="utf-8")
        self.assertIn("--hold --no-requeue", text)
        self.assertIn("put() {", text)
        self.assertIn('pending_job_name="o5n67over-${label}-${plan_id}"', text)
        self.assertIn('scancel --user="$USER" --name="$pending_job_name"', text)
        self.assertIn('[[ "$id" =~ ^[0-9]+$ ]] || failure 65', text)
        self.assertNotIn("--dependency=afterok:$previous", text)
        self.assertIn("scancel \"${ids[@]}\"", text)
        self.assertIn("held_transaction_verified", text)
        self.assertIn("nfs_writer_lane\":\"three-exclusive-node-lanes", text)
        self.assertIn("max_concurrency\":3", text)
        self.assertIn("max_concurrent_solve_memory_mib\":98304", text)
        self.assertIn("example-node-384-2", text)
        self.assertIn("example-node-384-3", text)
        self.assertIn("solve_specs=(\"6 24 112\" \"7 24 112\"", text)
        self.assertIn("--format=json", text)
        self.assertIn("for nm in 6 7; do", text)
        self.assertIn("sbatch --test-only", text)
        self.assertIn("subspace-compare", text)
        self.assertIn('"comparison_count":8', text)
        self.assertIn("diagnostic-index", text)
        self.assertIn('len(jobs)==len(rows)==17', text)
        self.assertIn('"job_count":17', text)
        self.assertIn('memory_mib(field(line,"MinMemoryNode"))==job["memory_mib"]', text)
        self.assertIn('duration_seconds(field(line,"TimeLimit"))==job["time_limit_seconds"]', text)
        self.assertIn('field(line,"Exclusive")=="NODE"', text)
        self.assertIn('field(line,"ReqB:S:C:T")=="0:0:*:1"', text)
        self.assertIn('int(field(line,"NumTasks"))==job["num_tasks"]', text)
        self.assertIn('set(actual_dependencies)==set(expected_dependencies)', text)
        self.assertIn('assert len(solves)==8 and all(not x["depends_on"] for x in solves)', text)
        self.assertIn('assert len(comparisons)==8 and all(len(x["depends_on"])==2', text)
        self.assertNotIn("afterany", text)
        self.assertNotIn("merge", text.lower())
        self.assertNotIn("point-cache-only", text)

    def test_operations_manifest_matches_deployed_artifacts(self):
        directory = Path(__file__).parent
        manifest = directory / "n67_oversolve_diagnostic_operations.sha256"
        names = set()
        for line in manifest.read_text(encoding="ascii").splitlines():
            expected, name = line.split(maxsplit=1)
            names.add(name)
            self.assertEqual(
                hashlib.sha256((directory / name).read_bytes()).hexdigest(), expected,
                name,
            )
        self.assertIn("compare_fitzpatrick_n67_cache_subspaces.jl", names)
        self.assertIn("parse_n67_toml.py", names)
        self.assertIn("test_n67_oversolve_diagnostic.py", names)

    def test_local_plan_has_three_exclusive_parallel_lanes(self):
        text = Path(__file__).with_name("submit_fitzpatrick_n67_oversolve_diagnostic.sh").read_text(encoding="utf-8")
        match = re.search(r"plan\(\) \{ python3 - .*? <<'PY'\n(.*?)\nPY\n\}", text, re.DOTALL)
        self.assertIsNotNone(match)
        result = subprocess.run(
            [sys.executable, "-c", match.group(1), "/snapshot", "/operations", "/parent", "/control", "parallelcheck"],
            check=False, capture_output=True, text=True,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        plan = json.loads(result.stdout)
        self.assertEqual(plan["allowed_nodes"], ["example-node-384-1", "example-node-384-2", "example-node-384-3"])
        self.assertEqual((plan["max_concurrency"], plan["lane_max_concurrency"],
                          plan["max_concurrent_solve_memory_mib"]), (3, 1, 98304))
        solves = [job for job in plan["jobs"] if job["role"] == "00m-oversolve-diagnostic"]
        self.assertEqual(len(solves), 8)
        shell_specs = re.search(r'^solve_specs=\((.*?)\)$', text, re.MULTILINE)
        self.assertIsNotNone(shell_specs)
        submitted_specs = [tuple(map(int, values.split()))
                           for values in re.findall(r'"([67] (?:24|48) (?:112|128))"',
                                                    shell_specs.group(1))]
        planned_specs = [(job["nm"], job["cores"], job["anchor_nstates"])
                         for job in solves]
        self.assertEqual(submitted_specs, planned_specs)
        self.assertTrue(all(not job["depends_on"] for job in solves))
        self.assertEqual({job["nm"] for job in solves[:3]}, {6, 7})
        self.assertEqual([job["node"] for job in solves[:3]], plan["allowed_nodes"])
        comparisons = [job for job in plan["jobs"] if job["role"] == "subspace-compare"]
        self.assertEqual(len(comparisons), 8)
        self.assertTrue(all(job["depends_on"] == [job["reference_id"], job["candidate_id"]]
                            for job in comparisons))
        self.assertEqual(plan["jobs"][-1]["depends_on"], [job["id"] for job in comparisons])
        self.assertTrue(all(job["exclusive"] and job["node"] in plan["allowed_nodes"]
                            for job in plan["jobs"]))

    def test_cluster_dry_run_has_exact_machine_readable_dag(self):
        snapshot = os.environ.get("N67_OVER_CONTRACT_SNAPSHOT")
        operations = os.environ.get("N67_OVER_CONTRACT_OPERATIONS")
        label = os.environ.get("N67_OVER_CONTRACT_LABEL")
        if os.name == "nt" or not snapshot or not operations or not label or not shutil.which("bash"):
            self.skipTest("set fresh N67_OVER_CONTRACT_* values on the cluster")
        wrapper = Path(__file__).with_name("submit_fitzpatrick_n67_oversolve_diagnostic.sh")
        result = subprocess.run(
            ["bash", str(wrapper), "dry-run", snapshot, operations, label, "--format=json"],
            check=False, capture_output=True, text=True,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        plan = json.loads(result.stdout)
        self.assertEqual(plan["counts"],
                         {"jobs": 17, "solves": 8, "comparisons": 8,
                          "n6": 4, "n7": 4})
        self.assertEqual(len(plan["jobs"]), 17)
        self.assertEqual(len(plan["preflight_roots"]), 18)
        self.assertEqual(len(set(plan["preflight_roots"])), 18)
        roles = [job["role"] for job in plan["jobs"]]
        self.assertEqual(roles.count("00m-oversolve-diagnostic"), 8)
        self.assertEqual(roles.count("subspace-compare"), 8)
        self.assertEqual(roles[-1], "diagnostic-index")
        encoded = json.dumps(plan, sort_keys=True).lower()
        self.assertNotIn("merge", encoded)
        self.assertNotIn("point-cache-only", encoded)
        self.assertNotIn("afterany", encoded)
        for job in plan["jobs"]:
            self.assertTrue(job["diagnostic_only"])
            self.assertFalse(job["physical_accepted"])
            self.assertFalse(job["optimization_approved"])
            self.assertTrue(job["exclusive"])
            self.assertEqual(job["threads_per_core"], 1)
            self.assertEqual(job["num_nodes"], 1)
            self.assertEqual(job["num_tasks"], 1)
            self.assertEqual(job["partition"], "short")
            self.assertIn(job["node"], plan["allowed_nodes"])
            self.assertEqual(job["writer_lane"],
                             f"lane-{plan['allowed_nodes'].index(job['node']) + 1}")
            self.assertIn(job["memory_mib"], (4096, 32768))
            self.assertIn(job["time_limit_seconds"], (1200, 3600))
        self.assertEqual(plan["allowed_nodes"],
                         ["example-node-384-1", "example-node-384-2", "example-node-384-3"])
        self.assertEqual(plan["max_concurrency"], 3)
        self.assertEqual(plan["lane_max_concurrency"], 1)
        self.assertEqual(plan["max_concurrent_solve_memory_mib"], 98304)
        self.assertEqual(plan["nfs_writer_lane"], "three-exclusive-node-lanes")
        solves = [job for job in plan["jobs"] if job["role"] == "00m-oversolve-diagnostic"]
        self.assertEqual(len(solves), 8)
        self.assertTrue(all(not job["depends_on"] for job in solves))
        self.assertEqual({job["nm"] for job in solves[:3]}, {6, 7})
        comparisons = [job for job in plan["jobs"] if job["role"] == "subspace-compare"]
        self.assertEqual(len(comparisons), 8)
        for job in comparisons:
            self.assertEqual(job["depends_on"], [job["reference_id"], job["candidate_id"]])
        self.assertEqual(plan["jobs"][-1]["depends_on"], [job["id"] for job in comparisons])

    def test_cluster_malformed_success_rolls_back_by_id_and_name(self):
        snapshot = os.environ.get("N67_OVER_CONTRACT_SNAPSHOT")
        operations = os.environ.get("N67_OVER_CONTRACT_OPERATIONS")
        label = os.environ.get("N67_OVER_FAILURE_LABEL")
        if os.name == "nt" or not snapshot or not operations or not label or not shutil.which("bash"):
            self.skipTest("set a fresh N67_OVER_FAILURE_LABEL and cluster paths")
        wrapper = Path(__file__).with_name("submit_fitzpatrick_n67_oversolve_diagnostic.sh")
        with tempfile.TemporaryDirectory() as temporary:
            fake = Path(temporary)
            state, cancel_log = fake / "sbatch.count", fake / "scancel.log"
            (fake / "sbatch").write_text(
                """#!/usr/bin/env bash
set -euo pipefail
for value in "$@"; do [[ "$value" == --test-only ]] && exit 0; done
count=0; [[ ! -f "$N67_OVER_FAKE_STATE" ]] || read -r count < "$N67_OVER_FAKE_STATE"
count=$((count+1)); printf '%s\n' "$count" > "$N67_OVER_FAKE_STATE"
[[ "$count" -eq 1 ]] && { printf '900001\n'; exit 0; }
printf 'malformed-success-output\n'
""", encoding="utf-8")
            (fake / "squeue").write_text("#!/usr/bin/env bash\nexit 0\n", encoding="utf-8")
            (fake / "scancel").write_text(
                "#!/usr/bin/env bash\nprintf '%s\\n' \"$*\" >> \"$N67_OVER_FAKE_CANCEL_LOG\"\n",
                encoding="utf-8")
            for name in ("sbatch", "squeue", "scancel"):
                (fake / name).chmod(0o755)
            environment = os.environ.copy()
            environment.update({
                "PATH": str(fake) + os.pathsep + environment["PATH"],
                "N67_OVER_FAKE_STATE": str(state),
                "N67_OVER_FAKE_CANCEL_LOG": str(cancel_log),
            })
            result = subprocess.run(
                ["bash", str(wrapper), "submit", snapshot, operations, label],
                check=False, capture_output=True, text=True, env=environment,
            )
            cancelled = cancel_log.read_text(encoding="utf-8")
        self.assertEqual(result.returncode, 65, result.stderr)
        control = (Path("/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829/results/") /
                   "fitzpatrick_continuation_20260904" / f"n67over_{label}_control")
        receipt = (control / "submission_failure.receipt").read_text(encoding="utf-8")
        self.assertIn("state=submission_incomplete", receipt)
        self.assertIn("submitted_job_ids=900001", receipt)
        self.assertIn(f"pending_job_name=o5n67over-{label}-n7-00m-c24-s112", receipt)
        self.assertIn("900001", cancelled)
        self.assertIn(f"--name=o5n67over-{label}-n7-00m-c24-s112", cancelled)


if __name__ == "__main__":
    unittest.main()
