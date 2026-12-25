import hashlib
import importlib.util
import json
import tempfile
import unittest
from pathlib import Path

HERE=Path(__file__).resolve().parent
SPEC=importlib.util.spec_from_file_location("campaign",HERE/"admit_charged_fg_campaign.py")
MOD=importlib.util.module_from_spec(SPEC);SPEC.loader.exec_module(MOD)
TASK_SPEC=importlib.util.spec_from_file_location("campaign_task",HERE/"validate_charged_campaign_task.py")
TASK=importlib.util.module_from_spec(TASK_SPEC);TASK_SPEC.loader.exec_module(TASK)


class CampaignAdmissionTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.root=Path(self.temp.name)
        self.bundle=self.root/"bundle";(self.bundle/"manifests").mkdir(parents=True)
        self.result=self.root/"results"
        self.common={"source_commit":"a"*40,"source_tree_sha256":"b"*64,"operator_contract_sha256":"c"*64,
                     "deployment":{"runtime_project_root":"/runtime","source_root":"/source","project_toml_sha256":"d"*64,
                                   "project_manifest_sha256":"e"*64,"kproj_source_sha256":"f"*64}}
        for nm,pair in MOD.PILOTS+MOD.REMAINING:
            output=self.result/"charged"/f"n{nm}_{pair.lower()}"
            manifest=self.bundle/"manifests"/MOD.MANIFEST_NAMES[(nm,pair)]
            deployment=self.common["deployment"]
            manifest.write_text(
                f'nm={nm}\nendpoint_pair="{pair}"\nresult_root="{output.as_posix()}"\n'
                f'source_commit="{self.common["source_commit"]}"\nsource_tree_sha256="{self.common["source_tree_sha256"]}"\n'
                f'operator_contract_sha256="{self.common["operator_contract_sha256"]}"\n[solver]\nthreads={8 if nm==9 else 4}\n'
                f'[deployment]\nruntime_project_root="{deployment["runtime_project_root"]}"\nsource_root="{deployment["source_root"]}"\n'
                f'project_toml_sha256="{deployment["project_toml_sha256"]}"\nproject_manifest_sha256="{deployment["project_manifest_sha256"]}"\n'
                f'kproj_source_sha256="{deployment["kproj_source_sha256"]}"\n',encoding="utf-8")
            if (nm,pair) in MOD.PILOTS:
                report=Path(str(output)+".validation.json");report.parent.mkdir(parents=True,exist_ok=True)
                payload={"status":"PASS","nm":nm,"endpoint_pair":pair,"manifest_sha256":hashlib.sha256(manifest.read_bytes()).hexdigest(),
                         **self.common,"time_v":{"elapsed_seconds":10.0,"cpu_efficiency":0.75,"max_rss_kb":1000},
                         "cgroup_peak_bytes":2000000,"allocated_mem_bytes":1<<30,"allocated_time_seconds":7200,
                         "runtime_provenance":{"slurm_job_id":"100" if nm==6 else "101","hostname":f"node-{nm}"}}
                report.write_text(json.dumps(payload));Path(str(output)+".SUCCESS").write_text("PASS\n")
        self.scheduler=self.root/"scheduler.json"
        collector=HERE/"collect_charged_pilot_scheduler_receipt.py"
        self.scheduler.write_text(json.dumps({"schema_version":1,"collector":"scontrol-show-job-v1",
            "collector_sha256":hashlib.sha256(collector.read_bytes()).hexdigest(),
            "collected_at_utc":"2026-09-10T00:00:00Z","collector_host":"login-test","pilots":[
            {"nm":6,"endpoint_pair":"F_01_02","job_id":"100","state":"COMPLETED","exit_code":"0:0","alloc_cpus":4,
             "node_list":"node-6","time_limit":"02:00:00","raw_record_sha256":"1"*64},
            {"nm":9,"endpoint_pair":"F_01_02","job_id":"101","state":"COMPLETED","exit_code":"0:0","alloc_cpus":8,
             "node_list":"node-9","time_limit":"02:00:00","raw_record_sha256":"2"*64}]}))
        self.output=self.root/"admission"

    def tearDown(self):self.temp.cleanup()

    def args(self):return ["--bundle-root",str(self.bundle),"--campaign-result-root",str(self.result),
                           "--scheduler-receipt",str(self.scheduler),"--output-dir",str(self.output)]

    def test_exact_campaign_is_admitted(self):
        self.assertEqual(MOD.main(self.args()),0)
        self.assertEqual((self.output/"CAMPAIGN_ADMISSION.SUCCESS").read_text(),"PASS\n")
        rows=(self.output/"remaining_exact6.tsv").read_text().splitlines()
        self.assertEqual(len(rows),7)
        payload=json.loads((self.output/"CAMPAIGN_ADMISSION.json").read_text())
        self.assertEqual(payload["pilot_exact_set"],[[6,"F_01_02"],[9,"F_01_02"]])
        self.assertEqual(len(payload["remaining_tasks"]),6)
        manifest=self.bundle/"manifests"/"n6_v_07_08.toml";result=self.result/"charged"/"n6_v_07_08"
        self.assertEqual(TASK.main(["--admission-root",str(self.output),"--manifest",str(manifest),
                                   "--result-root",str(result),"--threads","4",
                                   "--allocated-mem-bytes",str(4<<30),"--allocated-time-seconds","1800"]),0)

    def test_single_pilot_receipt_is_rejected(self):
        payload=json.loads(self.scheduler.read_text());payload["pilots"].pop();self.scheduler.write_text(json.dumps(payload))
        self.assertEqual(MOD.main(self.args()),2)
        self.assertFalse(self.output.exists())

    def test_mixed_provenance_is_rejected(self):
        report=Path(str(self.result/"charged"/"n9_f_01_02")+".validation.json")
        payload=json.loads(report.read_text());payload["source_tree_sha256"]="9"*64;report.write_text(json.dumps(payload))
        self.assertEqual(MOD.main(self.args()),2)

    def test_extra_manifest_is_rejected(self):
        (self.bundle/"manifests"/"n10_f_01_02.toml").write_text("nm=10\n")
        self.assertEqual(MOD.main(self.args()),2)

    def test_scheduler_job_mismatch_is_rejected(self):
        report=Path(str(self.result/"charged"/"n9_f_01_02")+".validation.json")
        payload=json.loads(report.read_text());payload["runtime_provenance"]["slurm_job_id"]="999";report.write_text(json.dumps(payload))
        self.assertEqual(MOD.main(self.args()),2)

    def test_production_rejects_wasteful_allocation(self):
        self.assertEqual(MOD.main(self.args()),0)
        manifest=self.bundle/"manifests"/"n6_v_07_08.toml";result=self.result/"charged"/"n6_v_07_08"
        self.assertEqual(TASK.main(["--admission-root",str(self.output),"--manifest",str(manifest),
                                   "--result-root",str(result),"--threads","4",
                                   "--allocated-mem-bytes",str(64<<30),"--allocated-time-seconds","7200"]),2)

    def test_production_rejects_table_payload_divergence(self):
        self.assertEqual(MOD.main(self.args()),0)
        table=self.output/"remaining_exact6.tsv"
        table.write_text(table.read_text().replace("n6_v_07_08","altered",1))
        payload=json.loads((self.output/"CAMPAIGN_ADMISSION.json").read_text())
        payload["remaining_table_sha256"]=hashlib.sha256(table.read_bytes()).hexdigest()
        admission=self.output/"CAMPAIGN_ADMISSION.json";admission.write_text(json.dumps(payload))
        receipt=self.output/"SHA256SUMS"
        receipt.write_text(f"CAMPAIGN_ADMISSION.json,{hashlib.sha256(admission.read_bytes()).hexdigest()}\nremaining_exact6.tsv,{hashlib.sha256(table.read_bytes()).hexdigest()}\n")
        manifest=self.bundle/"manifests"/"n6_v_07_08.toml";result=self.result/"charged"/"n6_v_07_08"
        self.assertEqual(TASK.main(["--admission-root",str(self.output),"--manifest",str(manifest),
                                   "--result-root",str(result),"--threads","4",
                                   "--allocated-mem-bytes",str(4<<30),"--allocated-time-seconds","1800"]),2)


if __name__=="__main__":unittest.main()
