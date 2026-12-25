import hashlib
import importlib.util
import unittest
from pathlib import Path


HERE=Path(__file__).resolve().parent
SPEC=importlib.util.spec_from_file_location("scheduler_receipt",HERE/"collect_charged_pilot_scheduler_receipt.py")
MOD=importlib.util.module_from_spec(SPEC);SPEC.loader.exec_module(MOD)


class SchedulerReceiptTests(unittest.TestCase):
    def test_duration_formats(self):
        self.assertEqual(MOD.duration_seconds("30"),1800)
        self.assertEqual(MOD.duration_seconds("02:30"),150)
        self.assertEqual(MOD.duration_seconds("02:00:00"),7200)
        self.assertEqual(MOD.duration_seconds("1-02:03:04"),93784)

    def test_checked_completed_pilot(self):
        raw="JobId=123 JobState=COMPLETED ExitCode=0:0 NodeList=node01 AllocCPUS=4 TimeLimit=02:00:00"
        row=MOD.checked_row(6,"F_01_02","123",raw)
        self.assertEqual(row["alloc_cpus"],4)
        self.assertEqual(row["raw_record_sha256"],hashlib.sha256((raw+"\n").encode()).hexdigest())

    def test_rejects_wrong_cpu_class(self):
        raw="JobId=123 JobState=COMPLETED ExitCode=0:0 NodeList=node01 AllocCPUS=8 TimeLimit=02:00:00"
        with self.assertRaisesRegex(ValueError,"CPU allocation"):
            MOD.checked_row(6,"F_01_02","123",raw)

    def test_rejects_failed_job(self):
        raw="JobId=123 JobState=FAILED ExitCode=1:0 NodeList=node01 AllocCPUS=4 TimeLimit=02:00:00"
        with self.assertRaisesRegex(ValueError,"terminal state"):
            MOD.checked_row(6,"F_01_02","123",raw)


if __name__=="__main__":unittest.main()
