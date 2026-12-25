"""Negative tests for Slurm task, array and submitted plan identity binding."""
import unittest
import importlib.util
import os
from pathlib import Path

script = Path(os.environ.get('DQCP_ARCHIVE_VERIFIER',
                             str(Path(__file__).with_name('prepare_verified_archive.py'))))
spec = importlib.util.spec_from_file_location('checked_archive_verifier', script)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)
verify_submission_identity = module.verify_submission_identity


class SlurmBinding(unittest.TestCase):
    def setUp(self):
        self.audit = 'JobId=24039 ArrayJobId=24035 ArrayTaskId=0 JobName=dq_run\nexit=0 utc=now\n'
        self.candidate = dict(job='24035', exit_code=0, release_sha256='release',
                              config_sha256='config', chain_ids=[0, 1, 2])

    def verify(self, audit=None, job='24039', cid=0, candidate=None):
        return verify_submission_identity(audit or self.audit, job, cid,
                   [(Path('receipt.json'), candidate or self.candidate)], 'release', 'config')

    def test_valid(self):
        path, ids = self.verify()
        self.assertEqual(path, Path('receipt.json'))
        self.assertEqual(ids, dict(job_id='24039', array_job_id='24035', array_task_id=0))

    def test_wrong_submission_array_rejected(self):
        with self.assertRaises(ValueError): self.verify(candidate=dict(self.candidate, job='24036'))

    def test_wrong_task_or_job_rejected(self):
        with self.assertRaises(ValueError): self.verify(job='24038')
        with self.assertRaises(ValueError): self.verify(cid=1)

    def test_missing_duplicate_or_forged_fields_rejected(self):
        with self.assertRaises(ValueError): self.verify(audit='exit=0 utc=now\n')
        with self.assertRaises(ValueError): self.verify(audit=self.audit+self.audit)
        with self.assertRaises(ValueError): self.verify(candidate=dict(self.candidate, chain_ids=[1, 2]))
        with self.assertRaises(ValueError): self.verify(candidate=dict(self.candidate, config_sha256='other'))

    def test_duplicate_submission_rejected(self):
        with self.assertRaises(ValueError):
            verify_submission_identity(self.audit, '24039', 0,
                [(Path('a'),self.candidate),(Path('b'),self.candidate)],'release','config')


if __name__ == '__main__': unittest.main()
