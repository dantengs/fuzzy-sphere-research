"""Focused contracts for the live Julia-1.11.7 N10 merge continuation."""
from pathlib import Path
import hashlib
import json
import struct
import tempfile
import unittest

import fitzpatrick_n10_cohort_contract as contract
import fitzpatrick_n10_retry_contract as retry_contract
import check_fitzpatrick_n10_fine00p_retry_resources as retry_resources
import check_fitzpatrick_sector_shard as shard
import merge_fitzpatrick_n10_cohort_cache as cohort_merger
import verify_fitzpatrick_n10_cohort_receipt as cohort_receipt
import validate_fitzpatrick_n10_cohort_merge_scontrol as merge_scontrol
import validate_fitzpatrick_n10_current_wave as current_wave
from test_fitzpatrick_sector_pipeline import SectorPipelineTests


ROOT = Path(__file__).parent


class CohortContinuationTests(unittest.TestCase):
    def test_exact_state_maps_and_cutoffs(self):
        self.assertEqual(contract.COHORT_STATES["coarse"], {
            "00p": 48, "00m": 96, "10p": 48, "10m": 48,
            "20p": 48, "20m": 48, "11m": 24})
        self.assertEqual(contract.COHORT_STATES["fine"], {
            "00p": 64, "00m": 128, "10p": 64, "10m": 64,
            "20p": 64, "20m": 64, "11m": 24})
        self.assertEqual(contract.COHORT_CUTOFFS["coarse"],
                         {"source": 48, "target": 48, "anchor": 96})
        self.assertEqual(contract.COHORT_CUTOFFS["fine"],
                         {"source": 64, "target": 64, "anchor": 128})
        self.assertEqual(contract.JULIA_VERSION, "1.11.7")

    def test_live_job_map_is_exact_and_complete(self):
        self.assertEqual(current_wave.JOB_IDS["coarse"], {
            "00p": "995", "00m": "996", "10p": "997", "10m": "998",
            "20p": "999", "20m": "1000", "11m": "1001"})
        self.assertEqual(current_wave.JOB_IDS["fine"], {
            "00p": "1002", "00m": "1003", "10p": "1004", "10m": "1005",
            "20p": "1006", "20m": "1007", "11m": "1008"})
        self.assertEqual(set(current_wave.JOB_IDS), {"coarse", "fine"})
        for cohort in current_wave.JOB_IDS:
            self.assertEqual(set(current_wave.JOB_IDS[cohort]), set(contract.SECTOR_TAGS))

    def test_merge_effective_scontrol_is_held_then_released_with_exact_dependency(self):
        dependency = "afterok:1002:1003:1004:1005:1006:1007:1008"
        content_tag = "0123456789abcdef"
        shared = "/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829"
        control = (f"{shared}/results/fitzpatrick_continuation_20260904/"
                   f"n10continuation_fine_f7e1013_b5d7c7f49b076610_{content_tag}_control")
        base = ("Partition=7day ReqNodeList=xeon8474c-512-0 NodeList=(null) NumNodes=1 "
                "NumTasks=1 CPUs/Task=2 Requeue=0 MinMemoryNode=8G TimeLimit=12:00:00 "
                f"Dependency={dependency} JobId=1234 JobName=o5_n10_fine_merge_{content_tag} "
                f"WorkDir={shared}/versions/fitz_f7e1013 "
                f"Command={shared}/versions/fitz_f7e1013_n10continuation_{content_tag}/fitzpatrick_n10_cohort_merge.slurm.sh "
                f"StdOut={control}/slurm_fine_1234.out StdErr={control}/slurm_fine_1234.err Exclusive=0")
        self.assertTrue(merge_scontrol.check(base + " JobState=PENDING Reason=JobHeldUser",
                                              dependency, "fine", content_tag, held=True))
        self.assertTrue(merge_scontrol.check(base + " JobState=PENDING Reason=Resources",
                                              dependency, "fine", content_tag, released=True))
        with self.assertRaises(ValueError):
            merge_scontrol.check(base.replace("1008", "9999") +
                                " JobState=PENDING Reason=JobHeldUser", dependency,
                                "fine", content_tag, held=True)

    def test_submitter_only_targets_current_merge_jobs(self):
        text = (ROOT / "submit_fitzpatrick_n10_cohort_merges.sh").read_text(encoding="utf-8")
        self.assertIn('case "$cohort" in coarse|fine)', text)
        self.assertIn("dependency_for", text)
        self.assertIn("validate_fitzpatrick_n10_cohort_sources.py", text)
        self.assertIn('"$wave_control/jobs.tsv" "$wave_control/start_authorized.tsv"', text)
        self.assertIn('"$wave_control/pre_release.sha256"', text)
        self.assertIn('"$wave_operations/operations.sha256"', text)
        self.assertIn("sha256sum --strict -c operations.sha256", text)
        self.assertIn("--hold", text)
        self.assertIn('scontrol release "$job_id"', text)
        self.assertIn("transaction_committed=true", text)
        self.assertIn('scancel "$job_id"', text)
        self.assertIn('"$cohort_contract" "$sector_gate" "$shard_gate"', text)
        self.assertNotIn("--exclusive", text)
        self.assertNotIn("scancel 995", text)
        self.assertNotIn('sbatch_clean "$cohort" "$sector"', text)
        self.assertIn('elif [[ "$replacement_authority" != - ]]', text)
        self.assertIn("printf '%s\\n' 1003 1004 1005 1006 1007 1008", text)
        self.assertIn("failed superseded controller record 1002", text)

    def test_current_wave_gate_rechecks_the_authorized_pre_release_manifest(self):
        text = (ROOT / "validate_fitzpatrick_n10_current_wave.py").read_text(
            encoding="utf-8")
        self.assertIn("source-wave pre-release digest mismatch", text)
        self.assertIn("source-wave pre-release artifact drift", text)
        self.assertIn("exact authorized evidence set", text)

    def test_current_wave_gate_rehashes_every_authorized_artifact(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            jobs = root / "jobs.tsv"
            rows = []
            for cohort in ("coarse", "fine"):
                for tag in contract.SECTOR_TAGS:
                    rows.append("\t".join((cohort, tag,
                                            current_wave.JOB_IDS[cohort][tag],
                                            "test-node", "8G")))
            jobs.write_text("\n".join(rows) + "\n", encoding="utf-8")
            operations = root / "operations.sha256"
            operations.write_text("operations\n", encoding="utf-8")
            evidence = [jobs, operations]
            for cohort in ("coarse", "fine"):
                for tag in contract.SECTOR_TAGS:
                    for suffix in ("scontrol", "gate"):
                        path = root / f"effective_{cohort}_{tag}.{suffix}"
                        path.write_text(f"{cohort}-{tag}-{suffix}\n", encoding="utf-8")
                        evidence.append(path)
            pre_release = root / "pre_release.sha256"
            pre_release.write_text("".join(
                f"{hashlib.sha256(path.read_bytes()).hexdigest()}  {path}\n"
                for path in evidence), encoding="utf-8")
            authorization = root / "start_authorized.tsv"
            authorization.write_text(
                "pre_release_sha256\t"
                f"{hashlib.sha256(pre_release.read_bytes()).hexdigest()}\n" +
                "".join(
                    f"{cohort}\t{tag}\t{current_wave.JOB_IDS[cohort][tag]}\n"
                    for cohort in ("coarse", "fine")
                    for tag in contract.SECTOR_TAGS), encoding="utf-8")
            Path(str(authorization) + ".complete.sha256").write_text(
                hashlib.sha256(authorization.read_bytes()).hexdigest() + "\n",
                encoding="ascii")
            self.assertEqual(current_wave.check(
                jobs, authorization, pre_release, operations)["job_count"], 14)
            evidence[-1].write_text("tampered\n", encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "pre-release artifact drift"):
                current_wave.check(jobs, authorization, pre_release, operations)

    def test_merge_rehashes_gates_identity_and_every_cache(self):
        merge = (ROOT / "merge_fitzpatrick_n10_cohort_cache.py").read_text(encoding="utf-8")
        receipt = (ROOT / "verify_fitzpatrick_n10_cohort_receipt.py").read_text(encoding="utf-8")
        job = (ROOT / "fitzpatrick_n10_cohort_merge.slurm.sh").read_text(encoding="utf-8")
        for needle in ("exact-seven", "require_small_complete", "julia version 1.11.7",
                       "os.link", "hard-link inode invariant", "physical_accepted\": False"):
            self.assertIn(needle, merge)
        for needle in ("--verify-data", "merged cache full data SHA256 mismatch",
                       "state_map", "julia_version", "create_complete_json"):
            self.assertIn(needle, receipt)
        self.assertIn("--verify-data", job)
        self.assertIn("xeon8474c-512-0", job)
        self.assertNotIn("--exclusive", job)


class CohortMergeExecutionTests(SectorPipelineTests):
    """Exercise the new validator with seven Julia-1.11.7 fixture shards."""
    def make_cohort_shard(self, tag, cohort="coarse"):
        root, receipt, log = self.make_shard(tag)
        data = next((root / "cache").glob("*.fitzec"))
        raw = data.read_bytes()
        header_size = struct.unpack("<Q", raw[len(shard.MAGIC):len(shard.MAGIC) + 8])[0]
        offset = len(shard.MAGIC) + 8
        header = raw[offset:offset + header_size].decode("utf-8")
        header = header.replace('julia_version = "1.10.12"',
                                'julia_version = "1.11.7"')
        old_states = shard.SECTORS[tag][1]
        states = contract.COHORT_STATES[cohort][tag]
        for key, old, new in (
                ("requested_nstates", old_states, states),
                ("state_count", old_states, states),
                ("effective_ncv", 2 * old_states, 2 * states)):
            header = header.replace(f"{key} = {old}", f"{key} = {new}")
        rebuilt = shard.MAGIC + struct.pack("<Q", len(header.encode("utf-8"))) + header.encode("utf-8") + raw[offset + header_size:]
        data.write_bytes(rebuilt)
        identity_digest = data.stem.rsplit("_", 1)[1]
        Path(str(data) + ".complete.sha256").write_text(
            f"{hashlib.sha256(rebuilt).hexdigest()} {len(rebuilt)} {identity_digest}\n", encoding="ascii")
        receipt_path = root / receipt
        receipt_path.write_text(
            receipt_path.read_text(encoding="utf-8").replace(
                f",{old_states},", f",{states},", 1), encoding="utf-8")
        receipt_path.with_name(receipt_path.name + ".complete.sha256").write_text(
            shard.digest(receipt_path) + "\n", encoding="ascii")
        source = contract.COHORT_CUTOFFS[cohort]
        (root / "launch.meta").write_text(
            "\n".join((f"cohort={cohort}", f"sector={tag}",
                       f"job_id={contract.JOB_IDS[cohort][tag]}",
                       f"snapshot={self.snapshot.resolve()}",
                       "julia_version=julia version 1.11.7",
                       f"source_nstates={source['source']}",
                       f"target_nstates={source['target']}",
                       f"anchor_nstates={source['anchor']}",
                       f"sector_nstates={states}")) + "\n", encoding="utf-8")
        result = shard.check(root, tag, self.snapshot, receipt, log, states=states,
                             julia_version=contract.JULIA_VERSION)
        result["cohort"] = cohort
        result["scope"] = f"fixed-coupling N10 {cohort}-sector integrity gate only"
        shard.publish_json(root / f"{cohort}_sector_gate.json", result)
        (root / "exit.meta").write_text(
            f"exit_code=0\nlast_phase=n10-{cohort}-sector-{tag}-completed\n"
            "physical_accepted=false\nfinished_utc=2026-09-07T00:00:00Z\n",
            encoding="utf-8")
        return root

    def test_cohort_merge_and_full_receipt_restream(self):
        sources = [(tag, self.make_cohort_shard(tag)) for tag in contract.SECTOR_TAGS]
        destination = self.root / "coarse-merged"
        result = cohort_merger.merge(destination, self.snapshot, "coarse", sources)
        self.assertTrue(result["merge_passed"])
        self.assertFalse(result["physical_accepted"])
        self.assertTrue((destination / "merge_manifest.json.complete.sha256").is_file())
        receipt = cohort_receipt.scan(destination, self.snapshot, "coarse", verify_data=True)
        self.assertTrue(receipt["receipt_passed"])
        self.assertTrue(receipt["verify_data"])
        self.assertEqual(len(receipt["files"]), 7)

    def test_fine_cohort_merge_and_full_receipt_restream(self):
        sources = [(tag, self.make_cohort_shard(tag, "fine"))
                   for tag in contract.SECTOR_TAGS]
        destination = self.root / "fine-merged"
        result = cohort_merger.merge(destination, self.snapshot, "fine", sources)
        self.assertTrue(result["merge_passed"])
        self.assertEqual(result["state_map"], contract.COHORT_STATES["fine"])
        receipt = cohort_receipt.scan(destination, self.snapshot, "fine", verify_data=True)
        self.assertTrue(receipt["receipt_passed"])
        self.assertEqual(receipt["state_map"], contract.COHORT_STATES["fine"])

    def test_fine_merge_accepts_only_authorized_green_retry_replacement(self):
        replacement = self.make_cohort_shard("00p", "fine")
        retry_root = self.root / "n10fine_f7e1013_retry_0123456789abcdef_00p"
        replacement.rename(retry_root)
        launch = retry_root / "launch.meta"
        launch.write_text(launch.read_text(encoding="utf-8").replace(
            "job_id=1002", "job_id=2000"), encoding="utf-8")
        stored_gate = retry_root / "fine_sector_gate.json"
        stored_marker = Path(str(stored_gate) + ".complete.sha256")
        stored_gate.chmod(0o600); stored_marker.chmod(0o600)
        stored_gate.unlink(); stored_marker.unlink()
        refreshed = shard.check(
            retry_root, "00p", self.snapshot, "sector/sector_receipts.csv",
            "sector.log", require_cold=True, states=64,
            julia_version=contract.JULIA_VERSION)
        refreshed.update(cohort="fine",
                         scope="fixed-coupling N10 fine-sector integrity gate only")
        shard.publish_json(stored_gate, refreshed)

        old = self.root / retry_contract.FAILED_ROOT_NAME
        old.mkdir()
        expected = {}
        for name in retry_contract.FORENSIC_FILES:
            (old / name).write_text(name, encoding="utf-8")
            expected[name] = hashlib.sha256(name.encode()).hexdigest()
        deployment, control = self.root / "retry-deployment", self.root / "retry-control"
        deployment.mkdir(); control.mkdir()
        (self.snapshot / "COMMIT").write_text("fixture\n", encoding="utf-8")
        (self.snapshot / "snapshot.sha256").write_text("fixture\n", encoding="utf-8")
        (deployment / "operations.sha256").write_text("operations\n", encoding="utf-8")
        (control / "effective_held.scontrol").write_text("held\n", encoding="utf-8")
        runtime_scontrol = retry_root / "effective_job.scontrol"
        runtime_scontrol.write_text(
            " ".join(("Partition=7day", "ReqNodeList=xeon8488c-1536-0",
                "NodeList=xeon8488c-1536-0", "NumNodes=1", "NumTasks=1",
                "CPUs/Task=48", "Requeue=0", "OverSubscribe=NO",
                "Exclusive=NODE", "Nice=1000", "ReqB:S:C:T=0:0:*:1",
                "MinMemoryNode=768G", "TimeLimit=7-00:00:00",
                "Dependency=(null)", "JobId=2000",
                "JobName=o5_n10fine_00p_retry_retry-deployment",
                f"WorkDir={self.snapshot.resolve()}",
                f"Command={(deployment / 'fitzpatrick_n10_fine00p_retry.slurm.sh').resolve()}",
                f"StdOut={(control / 'slurm_2000.out').resolve()}",
                f"StdErr={(control / 'slurm_2000.err').resolve()}",
                "JobState=RUNNING", "Reason=None")) + "\n", encoding="utf-8")
        runtime_gate = retry_root / "runtime_scontrol_gate.log"
        runtime_gate.write_text("effective_scontrol_passed=true\n", encoding="utf-8")
        receipt_path = control / "old_forensic_inventory.json"
        previous = retry_contract.FORENSIC_SHA256
        retry_contract.FORENSIC_SHA256 = expected
        prior_values = retry_contract.PRIOR_FAILED_ATTEMPTS
        prior_fixtures = {}
        for job_id in retry_contract.PRIOR_FAILED_JOB_IDS:
            original = prior_values[job_id]
            prior_root = self.root / f"prior-root-{job_id}"
            prior_control = self.root / f"prior-control-{job_id}"
            prior_root.mkdir(); prior_control.mkdir()
            prior_root_map = {
                name: hashlib.sha256((f"r-{job_id}-" + name).encode()).hexdigest()
                for name in original["root_files"]}
            prior_control_map = {
                name: hashlib.sha256((f"c-{job_id}-" + name).encode()).hexdigest()
                for name in original["control_files"]}
            for name in prior_root_map:
                (prior_root / name).write_text(f"r-{job_id}-" + name, encoding="utf-8")
            for name in prior_control_map:
                (prior_control / name).write_text(f"c-{job_id}-" + name, encoding="utf-8")
            prior_fixtures[job_id] = dict(
                original, root=str(prior_root), control=str(prior_control),
                root_files=prior_root_map, control_files=prior_control_map)
        retry_contract.PRIOR_FAILED_ATTEMPTS = prior_fixtures
        try:
            contract.create_complete_json(receipt_path, {
                "schema": 1, "kind": "n10-fine00p-old-root-forensic",
                "old_root": str(old), "files": expected})
            for job_id in retry_contract.PRIOR_FAILED_JOB_IDS:
                contract.create_complete_json(
                    control / f"prior_failed_attempt_{job_id}.json",
                    retry_contract.prior_failed_attempt_inventory(job_id))
            payload = retry_contract.authority_payload(
                failed_root=old, replacement_root=retry_root,
                replacement_job="2000", snapshot=self.snapshot,
                deployment=deployment, control=control,
                params_sha256=retry_contract.PARAMS_SHA256,
                operations_sha256=contract.digest(deployment / "operations.sha256"),
                effective_scontrol_sha256=contract.digest(
                    control / "effective_held.scontrol"),
                forensic_sha256=contract.digest(receipt_path))
            authority = control / "replacement_authority.json"
            authority_sha = retry_contract.create_authority(authority, payload)
            launch.write_text(launch.read_text(encoding="utf-8") + "\n".join((
                f"deployment={deployment.resolve()}", f"control={control.resolve()}",
                f"authority_sha256={authority_sha}",
                f"deployment_operations_sha256={contract.digest(deployment / 'operations.sha256')}",
                f"effective_scontrol_sha256={contract.digest(control / 'effective_held.scontrol')}",
                f"runtime_scontrol_sha256={contract.digest(runtime_scontrol)}",
                f"runtime_scontrol_gate_sha256={contract.digest(runtime_gate)}",
                f"numerical_params_sha256={retry_contract.PARAMS_SHA256}",
                "optimization_shim=forbidden", "allocated_memory_bytes=824633720832",
                "cores=48", "native_threads=48")) + "\n", encoding="utf-8")
            cgroup = "\n".join((
                "cgroup_path=/sys/fs/cgroup/slurm/job2000", "memory.current=1",
                "memory.peak=1073741824", "memory.max=824633720832",
                "memory.swap.current=0", "memory.swap.peak=0",
                "memory.events.max=0", "memory.events.oom=0",
                "memory.events.oom_kill=0", "memory.events.oom_group_kill=0",
                "cpuset.cpus.effective=0-47", "cpuset.mems.effective=0",
                "task.cpus_allowed_list=0-47", "memory.pressure.available=true",
                "memory.pressure.some_total=0", "memory.pressure.full_total=0", ""))
            (retry_root / "cgroup_before.meta").write_text(cgroup, encoding="utf-8")
            (retry_root / "cgroup_after.meta").write_text(cgroup, encoding="utf-8")
            (retry_root / "cgroup_sample.meta").write_text(
                "cgroup_path=/sys/fs/cgroup/slurm/job2000\n"
                "memory.current.sample_peak=1\nmemory.swap.current.sample_peak=0\n"
                "sample_count=2\nsample_period_seconds=0.200\n"
                "task.cpus_allowed_list=0-47\n", encoding="utf-8")
            (retry_root / "topology_before.log").write_text(
                "\n".join(f"{i} {i} 0 0 yes" for i in range(48)) + "\n",
                encoding="utf-8")
            resource_payload = retry_resources.check(retry_root)
            contract.create_complete_json(retry_root / "retry_resource_gate.json",
                                          resource_payload)
            sources = [("00p", retry_root)] + [
                (tag, self.make_cohort_shard(tag, "fine"))
                for tag in contract.SECTOR_TAGS if tag != "00p"]
            with self.assertRaises(ValueError):
                cohort_merger.merge(self.root / "fine-unapproved", self.snapshot,
                                    "fine", sources)
            result = cohort_merger.merge(self.root / "fine-authorized", self.snapshot,
                                         "fine", sources, authority)
            self.assertEqual(
                result["sectors"]["00p"]["replacement_authority_sha256"],
                authority_sha)
            runtime_gate.write_text("effective_scontrol_passed=false\n",
                                    encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "runtime Slurm gate"):
                cohort_merger.validate_source(
                    retry_root, "fine", "00p", self.snapshot, authority)
        finally:
            retry_contract.FORENSIC_SHA256 = previous
            retry_contract.PRIOR_FAILED_ATTEMPTS = prior_values

    def test_source_rejects_nonterminal_or_failed_exit_metadata(self):
        root = self.make_cohort_shard("00p")
        (root / "exit.meta").write_text(
            "exit_code=1\nlast_phase=n10-coarse-sector-00p-canonical-identity\n"
            "physical_accepted=false\nfinished_utc=2026-09-07T00:00:00Z\n",
            encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "terminal exit metadata mismatch"):
            cohort_merger.validate_source(root, "coarse", "00p", self.snapshot)

    def test_source_rejects_self_consistent_but_drifted_stored_gate(self):
        root = self.make_cohort_shard("00p")
        gate = root / "coarse_sector_gate.json"
        payload = json.loads(gate.read_text(encoding="utf-8"))
        payload["cache_sha256"] = "0" * 64
        rendered = (json.dumps(payload, sort_keys=True, indent=2) + "\n").encode("utf-8")
        gate.write_bytes(rendered)
        Path(str(gate) + ".complete.sha256").write_text(
            hashlib.sha256(rendered).hexdigest() + "\n", encoding="ascii")
        with self.assertRaisesRegex(ValueError, "full recomputed payload"):
            cohort_merger.validate_source(root, "coarse", "00p", self.snapshot)


if __name__ == "__main__":
    unittest.main()
