"""Offline contracts for the single failed fine:00p cold retry."""
import hashlib
import json
from pathlib import Path
import tempfile
import unittest

import fitzpatrick_n10_retry_contract as contract
import validate_fitzpatrick_n10_fine00p_retry_scontrol as scontrol
import check_fitzpatrick_n10_fine00p_retry_resources as resources


def snap(peak, event_max=0, swap=0):
    return "\n".join(("cgroup_path=/sys/fs/cgroup/slurm/job1", "memory.current=1",
        f"memory.peak={peak}", f"memory.max={resources.ALLOCATED}",
        f"memory.swap.current={swap}", f"memory.swap.peak={swap}",
        f"memory.events.max={event_max}", "memory.events.oom=0", "memory.events.oom_kill=0",
        "memory.events.oom_group_kill=0",
        "cpuset.cpus.effective=0-47", "cpuset.mems.effective=0",
        "task.cpus_allowed_list=0-47",
        "memory.pressure.available=true", "memory.pressure.some_total=0", "memory.pressure.full_total=0", ""))


def install_prior_attempt_fixtures(base):
    """Replace production paths/digests with complete two-attempt fixtures."""
    previous = contract.PRIOR_FAILED_ATTEMPTS
    fixtures = {}
    for job_id in contract.PRIOR_FAILED_JOB_IDS:
        original = previous[job_id]
        root = base / f"prior-root-{job_id}"
        control = base / f"prior-control-{job_id}"
        root.mkdir(); control.mkdir()
        root_files = {
            name: hashlib.sha256(f"r-{job_id}-{name}".encode()).hexdigest()
            for name in original["root_files"]
        }
        control_files = {
            name: hashlib.sha256(f"c-{job_id}-{name}".encode()).hexdigest()
            for name in original["control_files"]
        }
        for name in root_files:
            (root / name).write_text(f"r-{job_id}-{name}", encoding="utf-8")
        for name in control_files:
            (control / name).write_text(f"c-{job_id}-{name}", encoding="utf-8")
        fixtures[job_id] = dict(
            original, root=str(root), control=str(control),
            root_files=root_files, control_files=control_files)
    contract.PRIOR_FAILED_ATTEMPTS = fixtures
    return previous


class RetryContracts(unittest.TestCase):
    def test_prior_failure_lineage_constants_are_exact_and_ordered(self):
        self.assertEqual(contract.PRIOR_FAILED_JOB_IDS, ("1095", "1166"))
        expected = {
            "1095": (5, 18, "source-verification",
                     "srun-command-environment", 2),
            "1166": (11, 21, "runtime-preflight",
                     "srun-export-environment", 1),
        }
        for job_id, (root_count, control_count, phase,
                     classification, exit_code) in expected.items():
            attempt = contract.PRIOR_FAILED_ATTEMPTS[job_id]
            self.assertEqual(len(attempt["root_files"]), root_count)
            self.assertEqual(len(attempt["control_files"]), control_count)
            self.assertEqual(attempt["failure_phase"], phase)
            self.assertEqual(attempt["failure_classification"], classification)
            self.assertEqual(attempt["exit_code"], exit_code)
            self.assertFalse(attempt["numerical_stage_started"])

    def test_cli_receipt_modes_are_mutually_exclusive(self):
        self.assertEqual(contract.main(["--node-preflight", "--prior-failed-attempt-output", "x"]), 1)
        self.assertEqual(contract.main(["--forensic", "x", "--prior-failed-attempt-output", "y"]), 1)
        self.assertEqual(contract.main(["--create", "--forensic-output", "x"]), 1)
        self.assertEqual(contract.main(["--prior-failed-attempt", "1095"]), 1)

    def test_both_prior_failed_attempts_reject_tamper_missing_and_extra(self):
        for job_id in contract.PRIOR_FAILED_JOB_IDS:
            for location in ("root", "control"):
                for mutation in ("tamper", "missing", "extra"):
                    with self.subTest(job_id=job_id, location=location,
                                      mutation=mutation):
                        with tempfile.TemporaryDirectory(
                                dir=Path(__file__).parent) as temporary:
                            previous = install_prior_attempt_fixtures(Path(temporary))
                            try:
                                payload = contract.prior_failed_attempt_inventory(job_id)
                                self.assertEqual(payload["job_id"], job_id)
                                self.assertEqual(payload["numerical_cache_reuse"], "forbidden")
                                self.assertFalse(payload["numerical_stage_started"])
                                spec = contract.PRIOR_FAILED_ATTEMPTS[job_id]
                                target = Path(spec[location])
                                files = spec[f"{location}_files"]
                                if mutation == "tamper":
                                    (target / next(iter(files))).write_text(
                                        "tampered", encoding="utf-8")
                                elif mutation == "missing":
                                    (target / next(iter(files))).unlink()
                                else:
                                    (target / "extra").write_text("x", encoding="utf-8")
                                with self.assertRaisesRegex(
                                        ValueError, "exact reviewed|SHA256 drift"):
                                    contract.prior_failed_attempt_inventory(job_id)
                            finally:
                                contract.PRIOR_FAILED_ATTEMPTS = previous

    def test_both_prior_receipts_are_create_only_and_revalidated(self):
        for job_id in contract.PRIOR_FAILED_JOB_IDS:
            with self.subTest(job_id=job_id):
                with tempfile.TemporaryDirectory(
                        dir=Path(__file__).parent) as temporary:
                    base = Path(temporary)
                    previous = install_prior_attempt_fixtures(base)
                    try:
                        receipt = base / f"prior_failed_attempt_{job_id}.json"
                        payload = contract.prior_failed_attempt_inventory(job_id)
                        contract.create_complete_json(receipt, payload)
                        self.assertEqual(
                            contract.validate_prior_failed_attempt_receipt(
                                receipt, job_id),
                            hashlib.sha256(receipt.read_bytes()).hexdigest())
                        with self.assertRaisesRegex(ValueError, "overwrite"):
                            contract.create_complete_json(receipt, payload)
                        receipt.chmod(0o600)
                        receipt.write_text("{}\n", encoding="utf-8")
                        with self.assertRaisesRegex(ValueError, "marker mismatch"):
                            contract.validate_prior_failed_attempt_receipt(
                                receipt, job_id)
                    finally:
                        contract.PRIOR_FAILED_ATTEMPTS = previous
    def test_node_preflight_accepts_real_multi_partition_record_exactly(self):
        record=("NodeName=xeon8488c-1536-0 Arch=x86_64 CoresPerSocket=48 "
                "RealMemory=1547300 State=ALLOCATED ThreadsPerCore=2 "
                "Partitions=short,normal,7day,long")
        got=contract.validate_node_preflight(record)
        self.assertEqual(got["partitions"], ["short", "normal", "7day", "long"])
        with self.assertRaisesRegex(ValueError, "partition"):
            contract.validate_node_preflight(record.replace("7day", "x7day"))
        with self.assertRaisesRegex(ValueError, "unavailable"):
            contract.validate_node_preflight(record.replace("ALLOCATED", "DRAIN"))

    def test_old_root_is_exact_forensics_and_never_cache(self):
        with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as d:
            root=Path(d)/contract.FAILED_ROOT_NAME; root.mkdir()
            for name in contract.FORENSIC_FILES: (root/name).write_text(name)
            expected={name:hashlib.sha256(name.encode()).hexdigest() for name in contract.FORENSIC_FILES}
            got=contract.forensic_inventory(root, expected=expected); self.assertEqual(set(got),set(contract.FORENSIC_FILES))
            (root/"cache").mkdir()
            with self.assertRaisesRegex(ValueError,"exact six-file|resumable"): contract.forensic_inventory(root)

    def test_authority_is_create_only_and_tamper_fails(self):
        with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as d:
            d = Path(d); old = d / contract.FAILED_ROOT_NAME; old.mkdir()
            for name in contract.FORENSIC_FILES:
                (old / name).write_text(name, encoding="utf-8")
            root = d / "n10fine_f7e1013_retry_0123456789abcdef_00p"
            snapshot, deploy, control = d / "snapshot", d / "deploy", d / "control"
            snapshot.mkdir(); deploy.mkdir(); control.mkdir()
            auth = control / "replacement_authority.json"
            (snapshot / "COMMIT").write_text("x\n", encoding="utf-8")
            (snapshot / "snapshot.sha256").write_text("x\n", encoding="utf-8")
            (deploy / "operations.sha256").write_text("x\n", encoding="utf-8")
            (control / "effective_held.scontrol").write_text("held\n", encoding="utf-8")
            expected = {name: hashlib.sha256(name.encode()).hexdigest()
                        for name in contract.FORENSIC_FILES}
            previous_forensic = contract.FORENSIC_SHA256
            previous_attempts = install_prior_attempt_fixtures(d)
            contract.FORENSIC_SHA256 = expected
            try:
                receipt = control / "old_forensic_inventory.json"
                contract.create_complete_json(receipt, {
                    "schema": 1, "kind": "n10-fine00p-old-root-forensic",
                    "old_root": str(old), "files": expected})
                forensic = hashlib.sha256(receipt.read_bytes()).hexdigest()
                for job_id in contract.PRIOR_FAILED_JOB_IDS:
                    contract.create_complete_json(
                        control / f"prior_failed_attempt_{job_id}.json",
                        contract.prior_failed_attempt_inventory(job_id))
                payload = contract.authority_payload(
                    failed_root=old, replacement_root=root,
                    replacement_job="2000", snapshot=snapshot,
                    deployment=deploy, control=control,
                    params_sha256=contract.PARAMS_SHA256,
                    operations_sha256=hashlib.sha256(
                        (deploy / "operations.sha256").read_bytes()).hexdigest(),
                    effective_scontrol_sha256=hashlib.sha256(
                        (control / "effective_held.scontrol").read_bytes()).hexdigest(),
                    forensic_sha256=forensic)
                self.assertEqual(payload["schema"], 3)
                self.assertEqual(
                    [attempt["job_id"] for attempt in payload["prior_failed_attempts"]],
                    ["1095", "1166"])
                contract.create_authority(auth, payload)
                checked = contract.validate_authority(
                    auth, root=root, job_id="2000", snapshot=snapshot,
                    deployment=deploy, control=control)[0]
                self.assertEqual(checked["logical"]["sector"], "00p")
                with self.assertRaises(ValueError):
                    contract.create_authority(auth, payload)
                reversed_payload = dict(payload)
                reversed_payload["prior_failed_attempts"] = list(
                    reversed(payload["prior_failed_attempts"]))
                with self.assertRaisesRegex(ValueError, "supersede"):
                    contract.create_authority(control / "wrong.json", reversed_payload)
                # Relax the fixture permission only to simulate hostile
                # post-publication tampering, then require marker rejection.
                auth.chmod(0o600)
                auth.write_text("{}", encoding="utf-8")
                with self.assertRaises(ValueError):
                    contract.validate_authority(
                        auth, root=root, job_id="2000", snapshot=snapshot)
            finally:
                contract.FORENSIC_SHA256 = previous_forensic
                contract.PRIOR_FAILED_ATTEMPTS = previous_attempts

    def test_scontrol_requires_held_then_released_exactly(self):
        base="Partition=7day ReqNodeList=xeon8488c-1536-0 NodeList=(null) NumNodes=1 NumTasks=1 CPUs/Task=48 Requeue=0 OverSubscribe=NO Exclusive=NODE Nice=1000 ReqB:S:C:T=0:0:0:1 MinMemoryNode=768G TimeLimit=7-00:00:00 Dependency=(null)"
        self.assertTrue(scontrol.check(base+" JobState=PENDING Reason=JobHeldUser",held=True))
        self.assertTrue(scontrol.check(base+" JobState=PENDING Reason=Resources",released=True))
        with self.assertRaises(ValueError): scontrol.check(base.replace("768G","420G")+" JobState=PENDING Reason=JobHeldUser",held=True)
        with self.assertRaisesRegex(ValueError, "Exclusive"):
            scontrol.check(base.replace(" Exclusive=NODE", "")+
                           " JobState=PENDING Reason=JobHeldUser", held=True)

    def test_scontrol_binds_deployment_workdir_and_logs(self):
        snapshot=Path("C:/retry-fixture/snapshot"); deployment=Path(
            "C:/retry-fixture/fitz_f7e1013_n10retry_0123456789abcdef")
        control=Path("C:/retry-fixture/control"); root=Path(
            "C:/retry-fixture/n10fine_f7e1013_retry_0123456789abcdef_00p")
        job="2000"
        base=("Partition=7day ReqNodeList=xeon8488c-1536-0 NodeList=(null) "
              "NumNodes=1 NumTasks=1 CPUs/Task=48 Requeue=0 OverSubscribe=NO Exclusive=NODE "
              "Nice=1000 ReqB:S:C:T=0:0:0:1 MinMemoryNode=768G "
              "TimeLimit=7-00:00:00 Dependency=(null) "
              f"JobId={job} JobName=o5_n10fine_00p_retry_0123456789abcdef "
              f"WorkDir={snapshot.resolve()} "
              f"Command={(deployment/'fitzpatrick_n10_fine00p_retry.slurm.sh').resolve()} "
              f"StdOut={(control/f'slurm_{job}.out').resolve()} "
              f"StdErr={(control/f'slurm_{job}.err').resolve()}")
        self.assertTrue(scontrol.check(
            base+" JobState=PENDING Reason=JobHeldUser", held=True,
            snapshot=snapshot, deployment=deployment, control=control, root=root))
        with self.assertRaisesRegex(ValueError, "Command"):
            scontrol.check(
                base.replace("fine00p_retry.slurm.sh", "wrong.sh")+
                " JobState=PENDING Reason=JobHeldUser", held=True,
                snapshot=snapshot, deployment=deployment, control=control, root=root)

    def test_resource_gate_rejects_review_band_oom_and_swap(self):
        with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as d:
            r=Path(d); (r/"launch.meta").write_text("cohort=fine\nsector=00p\njulia_version=julia version 1.11.7\noptimization_shim=forbidden\nallocated_memory_bytes=%s\ncores=48\nnative_threads=48\n"%resources.ALLOCATED); (r/"sector.log").write_text("Maximum resident set size (kbytes): 1\nExit status: 0\n")
            (r/"cgroup_sample.meta").write_text("cgroup_path=/sys/fs/cgroup/slurm/job1\nmemory.current.sample_peak=1\nmemory.swap.current.sample_peak=0\nsample_count=1\nsample_period_seconds=0.200\ntask.cpus_allowed_list=0-47\n")
            (r/"topology_before.log").write_text("\n".join(f"{i} {i} 0 0 yes" for i in range(48)))
            (r/"cgroup_before.meta").write_text(snap(1)); (r/"cgroup_after.meta").write_text(snap(resources.GREEN_PEAK)); self.assertTrue(resources.check(r)["resource_gate_passed"])
            (r/"cgroup_after.meta").write_text(snap(resources.GREEN_PEAK+1)); self.assertTrue(resources.check(r)["capacity_review_required"])
            (r/"cgroup_after.meta").write_text(snap(resources.GREEN_PEAK,event_max=1));
            with self.assertRaisesRegex(ValueError,"event"): resources.check(r)
            (r/"cgroup_after.meta").write_text(snap(resources.GREEN_PEAK,swap=1));
            with self.assertRaisesRegex(ValueError,"swap"): resources.check(r)

    def test_scripts_preserve_unshimmed_cold_single_sector_policy(self):
        text=(Path(__file__).parent/"fitzpatrick_n10_fine00p_retry.slurm.sh").read_text()
        submit=(Path(__file__).parent/"submit_fitzpatrick_n10_fine00p_retry.sh").read_text()
        monitor=(Path(__file__).parent/"measure_n67_process.py").read_text()
        for item in ("--nstates=64", "--sector-select=00p", "optimization_shim=forbidden", "--cpu-bind=verbose,threads", "oom_group_kill", "--cache-dir=\"$run_root/cache\""):
            self.assertIn(item,text)
        self.assertIn('"$run_root/effective_job.scontrol"', text)
        self.assertIn('runtime_scontrol_gate.log', text)
        self.assertIn('realpath -e -- /usr/bin/bash', text)
        self.assertIn('"$task_shell" == /usr/bin/bash', text)
        self.assertIn('"$task_shell" -c', text)
        self.assertIn('while IFS=: read -r key value', text)
        self.assertIn('"$python_executable" -B "$monitor" "$julia_executable"', text)
        self.assertIn('"$julia_executable" --compiled-modules=no', text)
        srun_lines = [line for line in text.splitlines() if "srun " in line]
        self.assertEqual(len(srun_lines), 3)
        for line in srun_lines:
            self.assertIn("srun --export=ALL ", line)
        self.assertNotIn('mem-bind=verbose,local bash -c', text)
        self.assertNotIn('mem-bind=verbose,local awk ', text)
        self.assertNotIn('mem-bind=verbose,local python3 ', text)
        self.assertNotIn('mem-bind=verbose,local julia ', text)
        for item in ("--hold", "scontrol release", "--nice=1000", "--mem=768G", "--test-only", "replacement_authority.json", "scancel"):
            self.assertIn(item,submit)
        for item in ("fitzpatrick_n10_cohort_contract.py", "check_fitzpatrick_n67_resources.py",
                     "measure_n67_process.py", "--export=NONE", "transaction_committed"):
            self.assertIn(item, submit)
        sbatch_lines = [line for line in submit.splitlines()
                        if "sbatch_clean --" in line]
        self.assertEqual(len(sbatch_lines), 3)
        for line in sbatch_lines:
            self.assertIn("--export=NONE", line)
        self.assertNotIn("--export=ALL", submit)
        for job_id in contract.PRIOR_FAILED_JOB_IDS:
            self.assertIn(f"prior_failed_attempt_{job_id}.json", submit)
            self.assertIn(f"--prior-failed-attempt {job_id}", submit)
        self.assertIn("PUBLISH_SECONDS = 30.0", monitor)
        self.assertIn("publish_sample()", monitor)
        self.assertNotIn("O5_OPTIMIZATION_SHIM=1",text)


if __name__ == "__main__": unittest.main()
