"""Contract and failure-injection tests for the bounded N=6,7 benchmark wave."""

import csv
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import struct
import subprocess
import tempfile
import unittest

import check_fitzpatrick_sector_shard as base
import check_fitzpatrick_n67_point as point_gate
import check_fitzpatrick_n67_sector_shard as n67
import check_fitzpatrick_n67_resources as resources
import merge_fitzpatrick_n67_benchmark_cache as merger
import parse_n67_toml


FULL_MATRIX_PLAN_SCHEMA = "o5-n67-full-matrix-plan/v2"
FULL_MATRIX_SECTORS = ("00p", "00m", "10p", "10m", "20p", "20m", "11m")
OPERATIONS_NAME = re.compile(r"^fitz_f7e1013_n67opt_[0-9a-f]{16}$")


class FullMatrixPlanContract:
    """Fail-closed validator for the submit-wrapper's JSON dry-run plan.

    The wrapper is the authority that expands the job DAG.  Keeping its dry-run
    output machine readable lets this test check the DAG itself rather than
    guessing its meaning from shell snippets.  This is deliberately a static
    contract: it makes no Slurm calls and does not create result roots.
    """

    def __init__(self, testcase, plan):
        self.t = testcase
        self.plan = plan
        self.jobs = plan["jobs"]
        self.by_id = {job["id"]: job for job in self.jobs}

    def ancestors(self, job_id):
        seen = set()
        pending = list(self.by_id[job_id].get("depends_on", ()))
        while pending:
            parent = pending.pop()
            self.t.assertIn(parent, self.by_id, f"unknown dependency {parent}")
            if parent not in seen:
                seen.add(parent)
                pending.extend(self.by_id[parent].get("depends_on", ()))
        return seen

    def jobs_for(self, nm, role):
        return [job for job in self.jobs if job.get("nm") == nm and job.get("role") == role]

    def validate(self):
        t = self.t
        plan = self.plan
        t.assertEqual(plan["schema"], FULL_MATRIX_PLAN_SCHEMA)
        t.assertFalse(plan["physical_accepted"])
        t.assertEqual(len(self.by_id), len(self.jobs), "every scheduler job id is unique")
        t.assertEqual(len(self.jobs), 57, "the approved full matrix has exactly 57 scheduler jobs")
        t.assertEqual(len(plan["cases"]), 50, "the approved full matrix has exactly 50 case roots")
        t.assertEqual(plan.get("counts", {}).get("jobs", len(self.jobs)), 57)
        t.assertEqual(plan.get("counts", {}).get("cases", len(plan["cases"])), 50)

        # Never make physical claims from a resource/numerical benchmark.
        for item in [*plan["cases"], *self.jobs]:
            t.assertIn("physical_accepted", item)
            t.assertFalse(item["physical_accepted"])

        case_ids = [case["id"] for case in plan["cases"]]
        roots = [case["root"] for case in plan["cases"]]
        t.assertEqual(len(case_ids), len(set(case_ids)), "case ids must be unique")
        t.assertEqual(len(roots), len(set(roots)), "each numerical case needs a private root")
        for root in roots:
            t.assertNotIn("n10", root.lower())
            t.assertNotIn("example-node-384-4", root.lower())

        # The declared count is not merely a summary: it fixes the complete
        # N=6/N=7 matrix plus exactly one final cross-N gate.
        for nm in (6, 7):
            t.assertEqual(sum(job.get("nm") == nm for job in self.jobs), 28)
            t.assertEqual(len(self.jobs_for(nm, "pilot")), 1)
            t.assertEqual(len(self.jobs_for(nm, "resource-gate")), 1)
            t.assertEqual(len(self.jobs_for(nm, "cold-sector")), 9)
            t.assertEqual(len(self.jobs_for(nm, "production-sector")), 6)
            t.assertEqual(len(self.jobs_for(nm, "merge")), 1)
            t.assertEqual(len(self.jobs_for(nm, "point")), 9)
            t.assertEqual(len(self.jobs_for(nm, "matrix-gate")), 1)
        t.assertEqual(len([job for job in self.jobs if job.get("role") == "final-gate"]), 1)

        self._validate_repeats()
        self._validate_n6_precedes_n7()
        self._validate_merges_and_points()
        self._validate_writer_isolation()
        self._validate_transaction_and_manifest()
        self._reject_unsafe_targets()

    def _validate_repeats(self):
        t = self.t
        for nm in (6, 7):
            cold = self.jobs_for(nm, "cold-sector")
            cold_groups = {}
            for job in cold:
                key = (job["sector"], job["cores"])
                cold_groups.setdefault(key, []).append(job)
            t.assertEqual(set(cold_groups), {("00m", 24), ("00m", 48), ("00m", 96)})
            for key, members in cold_groups.items():
                t.assertGreaterEqual(len(members), 3, f"cold configuration {nm}/{key} needs >=3 repeats")
                t.assertEqual({member["repeat"] for member in members}, {1, 2, 3})

            point = self.jobs_for(nm, "point")
            point_groups = {}
            for job in point:
                point_groups.setdefault(job["cores"], []).append(job)
            t.assertEqual(set(point_groups), {24, 48, 96})
            for cores, members in point_groups.items():
                t.assertGreaterEqual(len(members), 3, f"point configuration {nm}/{cores} needs >=3 repeats")
                t.assertEqual({member["repeat"] for member in members}, {1, 2, 3})

    def _validate_n6_precedes_n7(self):
        t = self.t
        n6_gate = self.jobs_for(6, "matrix-gate")[0]["id"]
        for job in self.jobs:
            if job.get("nm") == 7:
                t.assertIn(
                    n6_gate,
                    self.ancestors(job["id"]),
                    f"{job['id']} is an N=7 job but is not gated by the completed N=6 matrix",
                )

    def _validate_merges_and_points(self):
        t = self.t
        for nm in (6, 7):
            merge = self.jobs_for(nm, "merge")[0]
            inputs = merge["inputs"]
            t.assertEqual(len(inputs), 7, "merge must consume exactly seven shards")
            t.assertEqual({item["sector"] for item in inputs}, set(FULL_MATRIX_SECTORS))
            input_ids = [item["job_id"] for item in inputs]
            t.assertEqual(len(input_ids), len(set(input_ids)), "one selected shard per sector")
            t.assertEqual(set(merge["depends_on"]), set(input_ids))
            for item in inputs:
                source = self.by_id[item["job_id"]]
                t.assertEqual(source.get("nm"), nm)
                t.assertEqual(source.get("sector"), item["sector"])
                if item["sector"] == "00m":
                    t.assertEqual(source.get("role"), "cold-sector")
                    t.assertEqual(source.get("cores"), 48)
                    t.assertEqual(source.get("repeat"), 1)
                else:
                    t.assertEqual(source.get("role"), "production-sector")

            for point in self.jobs_for(nm, "point"):
                t.assertEqual(
                    point.get("depends_on"), [merge["id"]],
                    "a point reader must depend only on its own completed merge",
                )
                t.assertEqual(point.get("writer_lane"), "read-only-point")
                t.assertEqual(point.get("cache"), merge.get("cache"))

    def _validate_writer_isolation(self):
        t = self.t
        transaction = self.plan["transactions"]
        sequence = transaction["writer_sequence"]
        t.assertEqual(len(sequence), len(set(sequence)), "the NFS writer lane cannot fork")
        writers = [
            job for job in self.jobs
            if job.get("role") in {"pilot", "cold-sector", "production-sector", "merge"}
        ]
        t.assertEqual(set(sequence), {job["id"] for job in writers})
        t.assertEqual(transaction.get("nfs_writer_lane"), "single-serial")
        for index, job_id in enumerate(sequence):
            job = self.by_id[job_id]
            t.assertNotEqual(job.get("writer_lane"), "read-only-point")
            if index:
                previous = sequence[index - 1]
                t.assertIn(previous, job.get("depends_on", ()), "each NFS writer must wait for its predecessor")

        writer_roots = [job["root"] for job in writers]
        writer_caches = [job["cache"] for job in writers if job.get("cache") not in (None, "-")]
        t.assertEqual(len(writer_roots), len(set(writer_roots)), "writers may not share an output root")
        t.assertEqual(len(writer_caches), len(set(writer_caches)), "writers may not share a writable cache root")

    def _validate_transaction_and_manifest(self):
        t = self.t
        transaction = self.plan["transactions"]
        t.assertEqual(transaction["mode"], "held")
        t.assertTrue(transaction["partial_submission_receipt"].endswith("/submission_failure.receipt"))
        partial = transaction["partial_submission"]
        t.assertEqual(partial["action"], "cancel-held-new-jobs")
        t.assertTrue({"submitted_job_ids", "failed_role", "state"}.issubset(partial["required_receipt_fields"]))

        manifests = self.plan["manifests"]
        t.assertRegex(manifests["operations_name"], OPERATIONS_NAME)
        t.assertEqual(manifests["operations_manifest"], "operations.sha256")
        preflight = manifests["preflight_roots"]
        t.assertEqual(len(preflight), 60)
        t.assertEqual(len(preflight), len(set(preflight)), "all preflighted output/control roots must be distinct")

    def _reject_unsafe_targets(self):
        encoded = json.dumps(self.plan, sort_keys=True).lower()
        self.t.assertNotIn("afterany", encoded)
        self.t.assertNotIn("n10", encoded)
        self.t.assertNotIn("example-node-384-4", encoded)


class N67BenchmarkTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(dir=Path(__file__).parent)
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.snapshot = self.root / "snapshot"
        project = self.snapshot / "dqcp_reproduction"
        (project / "o5_run").mkdir(parents=True)
        (project / "Project.toml").write_text("name = \"test\"\n", encoding="utf-8")
        (project / "Manifest.toml").write_text("manifest_format = \"2.0\"\n", encoding="utf-8")
        for name in base.SOURCE_NAMES:
            (project / "o5_run" / name).write_text(f"# {name}\n", encoding="utf-8")

    def make_shard(self, nm, tag):
        root = self.root / f"n{nm}_{tag}"
        receipt_path = root / "sector/sector_receipts.csv"
        receipt_path.parent.mkdir(parents=True)
        sector_identity, states = base.SECTORS[tag]
        dimension = 10000 + states
        row = {
            "nm": nm, "sector": tag, "states": states, "dimension": dimension,
            "cache_hit": "false", "max_h_residual": "5e-11",
            "eigensolve_seconds": "10.5",
        }
        with receipt_path.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, row)
            writer.writeheader()
            writer.writerow(row)
        receipt_path.with_name(receipt_path.name + ".complete.sha256").write_text(
            base.digest(receipt_path) + "\n", encoding="ascii")
        (root / "sector.log").write_text(
            "Maximum resident set size (kbytes): 123456\nExit status: 0\n",
            encoding="utf-8")

        cache = root / "cache"
        cache.mkdir()
        identity_digest = hashlib.sha256(f"{nm}:{tag}".encode()).hexdigest()
        project = self.snapshot / "dqcp_reproduction"
        identity = {
            "schema": 1,
            "kind": "complete-o5-fitzpatrick-eigensystem",
            "model": "o5-vector-highest-weight-v1",
            "nm": nm, "nf": 6, "no": 6 * nm, "ne": nm,
            "sector_mode": "highest", "lz2": 0,
            "basis_dimension": dimension,
            "requested_nstates": states, "state_count": states,
            "requested_ncv": 0, "effective_ncv": 2 * states,
            "u1_bits": base.float_bits(.197), "h1_bits": base.float_bits(-.0985),
            "eig_tol_bits": base.float_bits(1e-8),
            "julia_version": "1.10.12", "fuzzified_version": "1.3.0",
            "kernel": "Linux",
            "project_sha256": base.digest(project / "Project.toml"),
            "manifest_sha256": base.digest(project / "Manifest.toml"),
        }
        lines = ["amplitude_type = \"Float64\"", "", "[identity]"]
        for key, value in identity.items():
            lines.append(f"{key} = {json.dumps(value)}")
        lines.extend(("", "[identity.sector]"))
        for key, value in sector_identity.items():
            lines.append(f"{key} = {value}")
        lines.extend(("", "[identity.sources]"))
        for name in base.SOURCE_NAMES:
            lines.append(
                f"{json.dumps(name)} = "
                f"{json.dumps(base.digest(project / 'o5_run' / name))}")
        header = ("\n".join(lines) + "\n").encode("utf-8")
        payload = base.MAGIC + struct.pack("<Q", len(header)) + header + b"fixture"
        descriptor = base.cache_sector_tag(sector_identity)
        data = cache / f"nm{nm}_{descriptor}_{identity_digest}.fitzec"
        data.write_bytes(payload)
        Path(str(data) + ".complete.sha256").write_text(
            f"{hashlib.sha256(payload).hexdigest()} {len(payload)} {identity_digest}\n",
            encoding="ascii")
        return root

    def test_valid_n6_and_n7(self):
        for nm in (6, 7):
            result = n67.check(self.make_shard(nm, "00m"), nm, "00m", self.snapshot)
            self.assertEqual(result["nm"], nm)
            self.assertEqual(result["states"], 96)
            self.assertFalse(result["physical_accepted"])

    def test_wrong_n_and_tamper_fail(self):
        with self.assertRaisesRegex(ValueError, "only N=6 or N=7"):
            n67.check(self.root, 8, "00m", self.snapshot)
        root = self.make_shard(6, "10p")
        data = next((root / "cache").glob("*.fitzec"))
        payload = data.read_bytes()
        data.write_bytes(payload[:-1] + bytes((payload[-1] ^ 1,)))
        with self.assertRaisesRegex(ValueError, "SHA256 mismatch"):
            n67.check(root, 6, "10p", self.snapshot)

    def test_exact_seven_merge_uses_hardlinks(self):
        items = []
        originals = {}
        for tag in base.SECTORS:
            root = self.make_shard(7, tag)
            items.append((tag, root))
            originals[tag] = next((root / "cache").glob("*.fitzec"))
        destination = self.root / "merged"
        result = merger.merge(destination, self.snapshot, 7, items)
        self.assertEqual(set(result["sectors"]), set(base.SECTORS))
        self.assertEqual(len(list(destination.glob("*.fitzec"))), 7)
        self.assertFalse(result["physical_accepted"])
        for original in originals.values():
            self.assertEqual(
                original.stat().st_ino,
                (destination / original.name).stat().st_ino,
            )

    def test_incomplete_merge_fails_closed(self):
        items = [(tag, self.make_shard(6, tag)) for tag in list(base.SECTORS)[:-1]]
        destination = self.root / "merged"
        with self.assertRaisesRegex(ValueError, "exact seven"):
            merger.merge(destination, self.snapshot, 6, items)
        self.assertFalse(destination.exists())

    def test_shell_contracts_are_bounded(self):
        directory = Path(__file__).parent
        case_text = (directory / "fitzpatrick_n67_benchmark.slurm.sh").read_text(
            encoding="utf-8")
        submit_text = (directory / "submit_fitzpatrick_n67_benchmark.sh").read_text(
            encoding="utf-8")
        gate_text = (directory / "fitzpatrick_n67_gate.slurm.sh").read_text(
            encoding="utf-8")
        subspace_text = (directory / "compare_fitzpatrick_n67_cache_subspaces.jl").read_text(
            encoding="utf-8")
        self.assertNotIn("sbatch ", case_text)
        self.assertIn('[[ "$nm" == 6 || "$nm" == 7 ]]', case_text)
        self.assertIn("physical_accepted=false", case_text)
        self.assertIn("--cache-only=true", case_text)
        self.assertIn("sha256sum -- exit.meta | awk", case_text)
        self.assertIn("sha256sum -- exit.meta | awk", gate_text)
        self.assertIn('export JULIA_DEPOT_PATH="$shared/depot"', gate_text)
        self.assertIn("JULIA_PKG_PRECOMPILE_AUTO=0", gate_text)
        self.assertIn("ALLOWED_SUBSPACE_NSTATES = (96, 112, 128)", subspace_text)
        self.assertIn("REFERENCE_NSTATES [CANDIDATE_NSTATES]", subspace_text)
        self.assertIn('"reference_state_count_expected"', subspace_text)
        self.assertIn('"candidate_state_count_expected"', subspace_text)
        self.assertIn('"excluded_oversolve_tail"', subspace_text)
        self.assertIn('"cutoff-straddling-energy-cluster"', subspace_text)
        self.assertIn('"terminal-cluster-completeness-unproven"', subspace_text)
        self.assertIn(
            '"cutoff_rule" => "exclude-straddling-or-unproven-terminal-cluster"',
            subspace_text,
        )
        self.assertIn("joint_energy_clusters(reference, candidate)", subspace_text)
        self.assertIn(
            "row.energy - first(last(clusters)).energy > ENERGY_CLUSTER_TOL",
            subspace_text,
        )
        self.assertIn("SPECTRUM_TOL = ENERGY_CLUSTER_TOL", subspace_text)
        self.assertIn('"energy_cluster_rule" => "joint-full-diameter-from-cluster-minimum"',
                      subspace_text)
        self.assertIn('"principal_singular_values"', subspace_text)
        self.assertIn('"projector_operator_norm"', subspace_text)
        self.assertIn('"projector_frobenius_norm"', subspace_text)
        self.assertIn('"union_rank"', subspace_text)
        self.assertIn('"union_adjacent_energy_gaps"', subspace_text)
        self.assertIn('"canonical_num_th" => 1', subspace_text)
        self.assertIn("canonicalize_h(reference, hmat)", subspace_text)
        self.assertIn("canonicalize_l2(reference, l2mat)", subspace_text)
        self.assertIn("canonicalize_c2(reference, c2mat)", subspace_text)
        self.assertIn('report["passed"] = report["subspace_passed"]', subspace_text)
        self.assertNotIn("value >= 1 - 1e-10", subspace_text)
        self.assertNotIn(
            "sha256sum -- exit.meta > exit.meta.complete.sha256.tmp", case_text)
        self.assertNotIn(
            "sha256sum -- exit.meta > exit.meta.complete.sha256.tmp", gate_text)
        self.assertIn("--threads-per-core=1", submit_text)
        self.assertIn('"$action" == preflight', submit_text)
        self.assertIn("jobs_submitted=0", submit_text)
        self.assertIn("CPUs/Task", submit_text)
        self.assertIn("ReqTRES", submit_text)
        self.assertIn("example-node-384-4", submit_text)
        self.assertNotIn("afterany", submit_text)
        self.assertNotIn("n10", submit_text.lower())


class FullMatrixOrchestrationTests(unittest.TestCase):
    """Tests for the v2 full-matrix orchestration JSON contract."""

    def _fixture_plan(self):
        """A complete valid plan fixture; the real wrapper is exercised below."""
        jobs = []
        cases = []
        writer_sequence = []

        def add(job, is_case=False):
            job["physical_accepted"] = False
            jobs.append(job)
            if is_case:
                cases.append({
                    "id": job["id"], "root": job["root"],
                    "physical_accepted": False,
                })
            if job["role"] in {"pilot", "cold-sector", "production-sector", "merge"}:
                writer_sequence.append(job["id"])
            return job

        matrix_gate = {}
        for nm in (6, 7):
            prefix = f"n{nm}"
            prior_n6_gate = [matrix_gate[6]] if nm == 7 else []
            prior_writer = [writer_sequence[-1]] if writer_sequence else []
            pilot = add({
                "id": f"{prefix}-pilot", "role": "pilot", "nm": nm, "sector": "00m",
                "cores": 48, "repeat": 0, "root": f"/results/{prefix}/pilot",
                "cache": f"/results/{prefix}/cache-pilot",
                "depends_on": [*prior_writer, *prior_n6_gate],
                "writer_lane": "cold-writer-serial",
            }, is_case=True)
            resource = add({
                "id": f"{prefix}-resource", "role": "resource-gate", "nm": nm,
                "sector": "-", "cores": 2, "repeat": 0, "root": f"/results/{prefix}/resource",
                "cache": "-", "depends_on": [pilot["id"]], "writer_lane": "control",
            })

            cold = {}
            previous_writer = pilot["id"]
            for cores in (24, 48, 96):
                for repeat in (1, 2, 3):
                    job = add({
                        "id": f"{prefix}-cold-00m-c{cores}-r{repeat}",
                        "role": "cold-sector", "nm": nm, "sector": "00m", "cores": cores,
                        "repeat": repeat, "root": f"/results/{prefix}/cold-c{cores}-r{repeat}",
                        "cache": f"/results/{prefix}/cache-c{cores}-r{repeat}",
                        "depends_on": [previous_writer, resource["id"]],
                        "writer_lane": "cold-writer-serial",
                    }, is_case=True)
                    cold[(cores, repeat)] = job
                    previous_writer = job["id"]

            production = {}
            for sector in ("00p", "10p", "10m", "20p", "20m", "11m"):
                job = add({
                    "id": f"{prefix}-production-{sector}", "role": "production-sector",
                    "nm": nm, "sector": sector, "cores": 48, "repeat": 1,
                    "root": f"/results/{prefix}/production-{sector}", "cache": "-",
                    "depends_on": [previous_writer], "writer_lane": "cold-writer-serial",
                }, is_case=True)
                production[sector] = job
                previous_writer = job["id"]

            inputs = [{"sector": "00m", "job_id": cold[(48, 1)]["id"]}]
            inputs.extend({"sector": tag, "job_id": production[tag]["id"]} for tag in production)
            merge = add({
                "id": f"{prefix}-merge", "role": "merge", "nm": nm, "sector": "-",
                "cores": 2, "repeat": 0, "root": f"/results/{prefix}/merge",
                "cache": f"/results/{prefix}/mergedcache",
                "depends_on": [item["job_id"] for item in inputs], "inputs": inputs,
                "writer_lane": "merge-serial",
            })

            points = []
            for cores in (24, 48, 96):
                for repeat in (1, 2, 3):
                    points.append(add({
                        "id": f"{prefix}-point-c{cores}-r{repeat}", "role": "point", "nm": nm,
                        "sector": "point", "cores": cores, "repeat": repeat,
                        "root": f"/results/{prefix}/point-c{cores}-r{repeat}",
                        "cache": merge["cache"], "depends_on": [merge["id"]],
                        "writer_lane": "read-only-point",
                    }, is_case=True))
            gate = add({
                "id": f"{prefix}-matrix-gate", "role": "matrix-gate", "nm": nm,
                "sector": "-", "cores": 2, "repeat": 0, "root": f"/results/{prefix}/matrix-gate",
                "cache": "-", "depends_on": [item["id"] for item in points], "writer_lane": "control",
            })
            matrix_gate[nm] = gate["id"]

        add({
            "id": "n67-final-gate", "role": "final-gate", "nm": None, "sector": "-",
            "cores": 2, "repeat": 0, "root": "/results/n67/final-gate", "cache": "-",
            "depends_on": [matrix_gate[6], matrix_gate[7]], "writer_lane": "control",
        })
        roots = [job["root"] for job in jobs]
        roots.extend(["/results/n67/control", "/results/n6/merge-control", "/results/n7/merge-control"])
        self.assertEqual(len(cases), 50)
        self.assertEqual(len(jobs), 57)
        self.assertEqual(len(roots), 60)
        return {
            "schema": FULL_MATRIX_PLAN_SCHEMA,
            "snapshot": "/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829/versions/fitz_f7e1013",
            "operations": "/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829/versions/fitz_f7e1013_n67opt_0123456789abcdef",
            "label": "contract-fixture", "physical_accepted": False,
            "counts": {"jobs": 57, "cases": 50}, "cases": cases, "jobs": jobs,
            "transactions": {
                "mode": "held", "nfs_writer_lane": "single-serial",
                "writer_sequence": writer_sequence,
                "partial_submission_receipt": "/results/n67/control/submission_failure.receipt",
                "partial_submission": {
                    "action": "cancel-held-new-jobs",
                    "required_receipt_fields": ["submitted_job_ids", "failed_role", "state"],
                },
            },
            "manifests": {
                "operations_name": "fitz_f7e1013_n67opt_0123456789abcdef",
                "operations_manifest": "operations.sha256", "preflight_roots": roots,
            },
        }

    def test_full_matrix_schema_fixture_passes(self):
        FullMatrixPlanContract(self, self._fixture_plan()).validate()

    def test_resource_gate_accepts_smt_cpuset_and_rejects_oom(self):
        launch = "cores=2\nnative_threads=2\njulia_threads=1\nmode=sector:00m\n"
        topology = """CPU CORE SOCKET NODE ONLINE
0 0 0 0 yes
1 1 0 0 yes
2 0 0 0 yes
3 1 0 0 yes
"""
        common = """cgroup_path=/sys/fs/cgroup/slurm/test
memory.current=1048576
memory.peak=2097152
memory.max=8388608
memory.swap.current=0
memory.swap.peak=0
memory.events.max=0
memory.events.oom=0
memory.events.oom_kill=0
memory.pressure.available=true
memory.pressure.some_total=0
memory.pressure.full_total=0
cpuset.cpus.effective=0-3
task.cpus_allowed_list=0-3
"""
        process = """Elapsed wall time (seconds): 2.0
User time (seconds): 1.0
System time (seconds): 0.1
CPU hours: 0.000305556
Maximum resident set size (kbytes): 1024
Major page faults: 0
Minor page faults: 10
Process read bytes: 0
Process write bytes: 4096
Exit status: 0
"""
        receipt = resources.validate_resources(
            launch, topology, common, common, process, 8 * 1024 * 1024, 2)
        self.assertTrue(receipt["resource_gate_passed"])
        self.assertEqual(receipt["physical_core_count"], 2)
        self.assertEqual(receipt["task_affinity_logical_cpus"], 4)
        self.assertEqual(receipt["placement"], "single-socket")
        self.assertTrue(receipt["cgroup_memory_pressure_available"])
        unsupported = common.replace(
            "memory.pressure.available=true\nmemory.pressure.some_total=0\n"
            "memory.pressure.full_total=0",
            "memory.pressure.available=false\nmemory.pressure.some_total=unavailable\n"
            "memory.pressure.full_total=unavailable",
        )
        unsupported_receipt = resources.validate_resources(
            launch, topology, unsupported, unsupported, process,
            8 * 1024 * 1024, 2)
        self.assertFalse(unsupported_receipt["cgroup_memory_pressure_available"])
        self.assertEqual(
            unsupported_receipt["memory_pressure_gate"],
            "unavailable-kernel-interface",
        )
        one_thread_per_core = common.replace(
            "task.cpus_allowed_list=0-3", "task.cpus_allowed_list=0-1")
        sibling_receipt = resources.validate_resources(
            launch, topology, common, one_thread_per_core, process,
            8 * 1024 * 1024, 2)
        self.assertEqual(sibling_receipt["physical_core_count"], 2)
        self.assertEqual(sibling_receipt["task_affinity_logical_cpus"], 2)
        bad = common.replace("memory.events.oom=0", "memory.events.oom=1")
        with self.assertRaisesRegex(ValueError, "memory.events oom changed"):
            resources.validate_resources(
                launch, topology, common, bad, process, 8 * 1024 * 1024, 2)

    def test_monitor_parses_slurm_smt_cpu_ranges(self):
        if os.name == "nt":
            self.skipTest("Linux resource module is unavailable on Windows")
        import measure_n67_process as monitor
        cpus = monitor._parse_cpu_list("0-47,256-303")
        self.assertEqual(len(cpus), 96)
        self.assertEqual(min(cpus), 0)
        self.assertEqual(max(cpus), 303)

    def test_python39_toml_subset_parser(self):
        projection = '''schema = 1
passed = true
coefficients = [-1.0, 2.5e-3, 0]
scope = "fixed-generator"

[singlet]
window_covered = false
energies = [0.1, 0.2]

    [singlet.matrix]
    rows = 2
    cols = 1
'''
        parsed = parse_n67_toml.loads(projection)
        self.assertEqual(parsed["schema"], 1)
        self.assertTrue(parsed["passed"])
        self.assertEqual(parsed["coefficients"], [-1.0, 0.0025, 0])
        self.assertFalse(parsed["singlet"]["window_covered"])
        self.assertEqual(parsed["singlet"]["matrix"], {"rows": 2, "cols": 1})
        self.assertEqual(parse_n67_toml.top_level(projection)["scope"], "fixed-generator")
        with self.assertRaisesRegex(ValueError, "array-of-tables"):
            parse_n67_toml.loads("[[clusters]]\nindex = 1\n")
        self.assertIsNone(
            point_gate.compare_cell("scope", "fixed-generator; not a refit",
                                    "fixed-generator; not a refit"))
        self.assertRegex(
            point_gate.compare_cell("values", "1.0;2.0", "1.0;not-a-number") or "",
            "vector shape mismatch")
        errors = []
        point_gate.compare_nested(
            "projection",
            {"summary": {"compute_seconds": 1.0, "num_th": 48, "value": 2.0},
             "singlet": {"projected_coefficients": {
                 "rows": 2, "cols": 1, "real_column_major": [1.0, -2.0],
                 "imag_column_major": [0.0, 0.0]}}},
            {"summary": {"compute_seconds": 9.0, "num_th": 96, "value": 2.0},
             "singlet": {"projected_coefficients": {
                 "rows": 2, "cols": 1, "real_column_major": [-1.0, 2.0],
                 "imag_column_major": [-0.0, -0.0]}}},
            errors)
        self.assertEqual(errors, [])
        self.assertEqual(
            list(point_gate.REPRESENTATION_ONLY_FIELDS),
            ["*.projected_coefficients.real_column_major",
             "*.projected_coefficients.imag_column_major"])

    def test_machine_readable_dry_run_matches_full_matrix_contract(self):
        """Integration test for the real v2 wrapper, enabled on its Linux deployment.

        Supplying the two paths through the environment avoids inventing a local
        NFS snapshot and ensures a dry-run never submits or creates a root.
        """
        snapshot = os.environ.get("N67_CONTRACT_SNAPSHOT")
        operations = os.environ.get("N67_CONTRACT_OPERATIONS")
        if not snapshot or not operations or not shutil.which("bash"):
            self.skipTest("set N67_CONTRACT_SNAPSHOT and N67_CONTRACT_OPERATIONS on the cluster")
        wrapper = Path(__file__).with_name("submit_fitzpatrick_n67_benchmark.sh")
        result = subprocess.run(
            ["bash", str(wrapper), "dry-run", snapshot, operations, "contract-n67", "--format=json"],
            check=False, capture_output=True, text=True,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        try:
            plan = json.loads(result.stdout)
        except json.JSONDecodeError as error:
            self.fail(f"dry-run --format=json did not emit one JSON document: {error}: {result.stdout!r}")
        FullMatrixPlanContract(self, plan).validate()

    def test_partial_submission_writes_receipt_and_cancels_held_jobs(self):
        """Cluster opt-in: inject a held-submit failure through PATH fakes."""
        snapshot = os.environ.get("N67_CONTRACT_SNAPSHOT")
        operations = os.environ.get("N67_CONTRACT_OPERATIONS")
        label = os.environ.get("N67_FAILURE_INJECTION_LABEL")
        if not snapshot or not operations or not label or os.name == "nt":
            self.skipTest("set the cluster contract paths and a fresh failure-injection label")
        self.assertRegex(label, r"^[a-z0-9][a-z0-9._-]{5,48}$")
        parent = Path(
            "/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829/results/"
            "fitzpatrick_continuation_20260904"
        )
        control = parent / f"n67opt_{label}_control"
        self.assertFalse(control.exists(), f"failure-injection control root already exists: {control}")
        wrapper = Path(__file__).with_name("submit_fitzpatrick_n67_benchmark.sh")
        with tempfile.TemporaryDirectory() as temp_name:
            temp = Path(temp_name)
            state = temp / "sbatch.count"
            cancel_log = temp / "scancel.log"
            fake_sbatch = temp / "sbatch"
            fake_sbatch.write_text(
                """#!/usr/bin/env bash
set -euo pipefail
for argument in "$@"; do
  if [[ "$argument" == --test-only ]]; then exit 0; fi
done
count=0
if [[ -f "$N67_FAKE_SBATCH_STATE" ]]; then read -r count < "$N67_FAKE_SBATCH_STATE"; fi
count=$((count + 1))
printf '%s\n' "$count" > "$N67_FAKE_SBATCH_STATE"
if [[ "$count" -eq 3 ]]; then echo 'injected sbatch failure' >&2; exit 42; fi
printf '%s\n' "$((900000 + count))"
""",
                encoding="utf-8",
            )
            fake_scancel = temp / "scancel"
            fake_scancel.write_text(
                """#!/usr/bin/env bash
set -euo pipefail
printf '%s\n' "$*" >> "$N67_FAKE_SCANCEL_LOG"
""",
                encoding="utf-8",
            )
            fake_sbatch.chmod(0o755)
            fake_scancel.chmod(0o755)
            environment = os.environ.copy()
            environment.update({
                "PATH": f"{temp}{os.pathsep}{environment['PATH']}",
                "N67_FAKE_SBATCH_STATE": str(state),
                "N67_FAKE_SCANCEL_LOG": str(cancel_log),
            })
            result = subprocess.run(
                ["bash", str(wrapper), "submit", snapshot, operations, label],
                check=False, capture_output=True, text=True, env=environment,
            )
            self.assertEqual(result.returncode, 42, result.stderr)
            receipt_path = control / "submission_failure.receipt"
            self.assertTrue(receipt_path.is_file())
            receipt = dict(
                line.split("=", 1)
                for line in receipt_path.read_text(encoding="utf-8").splitlines()
            )
            self.assertEqual(receipt["state"], "submission_incomplete")
            self.assertEqual(receipt["exit_code"], "42")
            self.assertEqual(receipt["failed_role"], "cold-sector")
            self.assertEqual(receipt["failed_plan_id"], "n6-cold-00m-c24-r1")
            self.assertEqual(receipt["submitted_job_ids"], "900001 900002")
            self.assertEqual(cancel_log.read_text(encoding="utf-8").strip(), "900001 900002")


if __name__ == "__main__":
    unittest.main()
