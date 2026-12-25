"""Fake Slurm command runner + real temporary receipts; never contacts a scheduler."""
import contextlib
import importlib.util
import io
import json
from pathlib import Path
import subprocess
import tempfile
import shutil
import uuid
import unittest

SCRIPT = Path(__file__).resolve().parents[1] / 'cluster' / 'submit_raw.py'
spec = importlib.util.spec_from_file_location('submit_raw', SCRIPT)
scheduler = importlib.util.module_from_spec(spec)
spec.loader.exec_module(scheduler)

class FakeSlurm:
    def __init__(self, fail_at=None):
        self.calls = []
        self.submissions = []
        self.jobs = {}
        self.fail_at = fail_at
        self.attempts = 0
    def run(self, argv):
        self.calls.append(argv)
        if argv[0] == 'sinfo':
            return 'normal*|up|7-00:00:00\nlong|up|30-00:00:00\nclosed|down|UNLIMITED\n'
        if argv[0] == 'squeue':
            return ''.join(jid + '|PENDING|' + name + '\n' for name, jid in self.jobs.items())
        if argv[0] != 'sbatch':
            raise AssertionError(argv)
        self.attempts += 1
        if self.attempts == self.fail_at:
            raise subprocess.CalledProcessError(1, argv, stderr='temporary submission failure')
        jid = str(1000 + len(self.submissions) + 1)
        name = next(v.split('=', 1)[1] for v in argv if v.startswith('--job-name='))
        self.jobs[name] = jid
        self.submissions.append(argv)
        return jid + ';fakecluster\n'

class SubmitRawTests(unittest.TestCase):
    def setUp(self):
        fixture = Path(tempfile.gettempdir()).resolve() / ('raw-submit-test-' + uuid.uuid4().hex)
        fixture.mkdir()
        def cleanup():
            assert fixture.parent == Path(tempfile.gettempdir()).resolve()
            assert fixture.name.startswith('raw-submit-test-')
            shutil.rmtree(fixture)
        self.addCleanup(cleanup)
        self.output = fixture / 'raw output $ literal'

        self.base = ['--model', 'dqcp', '--N', '4', '--V0', '-0.915',
                     '--output', str(self.output), '--deploy', str(SCRIPT.parents[1])]
    def invoke(self, fake, extra=()):
        with contextlib.redirect_stdout(io.StringIO()):
            return scheduler.main(self.base + list(extra), run=fake.run)
    def manifest(self, key, receipt):
        path = self.output / 'manifests' / (key + '.toml')
        path.parent.mkdir(exist_ok=True)
        path.write_text('complete = true\nscientific_config_sha256 = "' +
                        receipt['scientific_config_sha256'] + '"\n', encoding='utf-8')
    def test_plan_renders_all_up_partitions_and_no_writes_or_submission(self):
        fake = FakeSlurm()
        plan = self.invoke(fake, ['--plan'])
        self.assertFalse(self.output.exists())
        self.assertEqual(len(plan['dag']), 8)
        self.assertEqual(fake.submissions, [])
        self.assertEqual(plan['config']['min_states'], 24)
        for n in plan['dag']:
            self.assertIn('--partition=long,normal', n['command'])
            self.assertIn('--kill-on-invalid-dep=yes', n['command'])
        self.assertIn('--dependency=afterok:<sector_scalar>:<sector_descendant>', plan['dag'][5]['command'])
    def test_submitted_dag_and_incremental_receipt(self):
        fake = FakeSlurm()
        receipt = self.invoke(fake)
        self.assertEqual(len(fake.submissions), 8)
        dep = lambda i: [a for a in fake.submissions[i] if a.startswith('--dependency=')]
        self.assertEqual(dep(0), [])
        for i in range(1, 5):
            self.assertEqual(dep(i), ['--dependency=afterok:1001'])
        self.assertEqual(dep(5), ['--dependency=afterok:1002:1003'])
        self.assertEqual(dep(6), ['--dependency=afterok:1002:1005'])
        self.assertEqual(dep(7), ['--dependency=afterok:1002:1003:1004:1005:1006:1007'])
        saved = json.loads((self.output / 'scheduler_jobs.json').read_text())
        self.assertEqual(saved['jobs'], receipt['jobs'])
        self.assertIn('V0 = -0.915', (self.output / 'raw_config.toml').read_text())
        self.assertEqual(fake.submissions[0][-9], str(self.output / 'raw_config.toml'))
    def test_time_filter_and_explicit_partition_node_and_stage_resources(self):
        fake = FakeSlurm()
        plan = self.invoke(fake, ['--plan', '--basis-time', '8-00:00:00'])
        self.assertIn('--partition=long', plan['dag'][0]['command'])
        self.assertIn('--partition=long,normal', plan['dag'][1]['command'])
        plan = self.invoke(fake, ['--plan', '--partition', 'long', '--nodelist', 'node-safe',
                                 '--cpus', '16', '--sector-cpus', '4', '--sector-mem', '3G',
                                 '--julia-threads', '2', '--depot', '/tmp/depot with spaces'])
        for n in plan['dag']:
            self.assertIn('--partition=long', n['command'])
            self.assertIn('--nodelist=node-safe', n['command'])
            self.assertEqual(n['command'][-1], '/tmp/depot with spaces')
        self.assertIn('--cpus-per-task=4', plan['dag'][1]['command'])
        self.assertIn('--mem=3G', plan['dag'][1]['command'])
        with self.assertRaises(ValueError):
            self.invoke(fake, ['--plan', '--partition', 'normal,long', '--time', '8-00:00:00'])
    def test_zero_memory_requests_all_node_memory(self):
        fake = FakeSlurm()
        plan = self.invoke(fake, ['--plan', '--mem', '0'])
        self.assertTrue(all('--mem=0' in n['command'] for n in plan['dag']))
        plan = self.invoke(fake, ['--plan', '--sector-mem', '0'])
        self.assertIn('--mem=0', plan['dag'][1]['command'])
        self.assertIn('--mem=16G', plan['dag'][0]['command'])
        for invalid in ('0G', '-1', '00'):
            with self.subTest(memory=invalid), self.assertRaises(ValueError):
                self.invoke(fake, ['--plan', '--mem', invalid])

    def test_partial_submission_resume_keeps_active_jobs(self):
        fake = FakeSlurm(fail_at=3)
        with self.assertRaises(subprocess.CalledProcessError):
            self.invoke(fake)
        partial = json.loads((self.output / 'scheduler_jobs.json').read_text())
        self.assertEqual(partial['jobs']['basis']['job_id'], '1001')
        self.assertEqual(partial['jobs']['sector_scalar']['job_id'], '1002')
        self.assertEqual(partial['jobs']['sector_descendant']['state'], 'submission_failed')
        receipt = self.invoke(fake, ['--resume'])
        self.assertEqual(len(fake.submissions), 8)
        self.assertEqual(receipt['jobs']['basis']['job_id'], '1001')
        self.assertEqual(receipt['jobs']['sector_scalar']['job_id'], '1002')
        self.invoke(fake, ['--resume'])
        self.assertEqual(len(fake.submissions), 8)
    def test_completed_manifests_and_larger_budget_reuse(self):
        fake = FakeSlurm(fail_at=3)
        with self.assertRaises(subprocess.CalledProcessError):
            self.invoke(fake, ['--max-states', '32'])
        receipt = json.loads((self.output / 'scheduler_jobs.json').read_text())
        self.manifest('basis', receipt)
        self.manifest('sector_scalar', receipt)
        fake.jobs.clear()  # These two jobs finished and supplied their manifests.
        new = self.invoke(fake, ['--resume', '--initial-nev', '32', '--max-states', '128'])
        self.assertEqual(new['scientific_config_sha256'], receipt['scientific_config_sha256'])
        self.assertEqual(len(fake.submissions), 8)
        # Resubmitted descendant needs no afterok for already-complete basis.
        self.assertFalse(any(x.startswith('--dependency=') for x in fake.submissions[2]))
        with self.assertRaises(ValueError):
            self.invoke(fake, ['--resume', '--min-states', '25'])
        with self.assertRaises(ValueError):
            self.invoke(fake, ['--resume', '--V0', '-0.9'])
    def test_lost_submission_response_recovers_by_exact_job_name(self):
        fake = FakeSlurm(fail_at=2)
        with self.assertRaises(subprocess.CalledProcessError):
            self.invoke(fake)
        path = self.output / 'scheduler_jobs.json'
        receipt = json.loads(path.read_text())
        scalar = receipt['jobs']['sector_scalar']
        fake.jobs[scalar['job_name']] = '1999'  # Accepted by Slurm, client lost reply.
        self.invoke(fake, ['--resume'])
        recovered = json.loads(path.read_text())
        self.assertEqual(recovered['jobs']['sector_scalar']['job_id'], '1999')
        self.assertEqual(len(fake.submissions), 7)
    def test_resume_ignores_unrelated_duplicate_names_but_rejects_tracked_duplicates(self):
        fake = FakeSlurm()
        receipt = self.invoke(fake)
        original_run = fake.run
        extra_rows = '9001|RUNNING|SimBootJob\n9002|PENDING|SimBootJob\n'
        def queue_with_extra_rows(argv):
            answer = original_run(argv)
            return answer + extra_rows if argv[0] == 'squeue' else answer
        fake.run = queue_with_extra_rows
        self.invoke(fake, ['--resume'])
        self.assertEqual(len(fake.submissions), 8)
        tracked_name = receipt['jobs']['basis']['job_name']
        extra_rows += '9003|RUNNING|' + tracked_name + '\n'
        with self.assertRaisesRegex(ValueError, 'multiple active jobs share tracked name'):
            self.invoke(fake, ['--resume'])
        self.assertEqual(len(fake.submissions), 8)

    def test_bad_resources_couplings_and_manifest_are_rejected(self):
        fake = FakeSlurm()
        for flags in (['--guard', '0'], ['--sector-cpus', '0'], ['--julia-threads', '0'],
                      ['--tol', 'nan'], ['--max-states', '25'], ['--partition', 'closed']):
            with self.subTest(flags=flags), self.assertRaises(ValueError):
                self.invoke(fake, ['--plan'] + flags)
        with self.assertRaises(ValueError):
            scheduler.main(['--model', 'o5', '--N', '4', '--output', str(self.output), '--plan'], run=fake.run)
        receipt = self.invoke(fake)
        self.manifest('basis', receipt)
        path = self.output / 'manifests' / 'basis.toml'
        path.write_text('complete=true\nscientific_config_sha256="' + '0'*64 + '"\n')
        with self.assertRaises(ValueError):
            self.invoke(fake, ['--resume'])

if __name__ == '__main__':
    unittest.main()
