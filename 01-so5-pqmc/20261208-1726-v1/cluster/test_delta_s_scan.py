"""Runner/submission integration. Native tests run only on a native Linux host."""
from __future__ import annotations

import copy
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from cluster import run_cpp_delta_s_scan as run
from cluster import delta_s_design as design
from cluster import delta_s_chain_data as raw
from cluster import analyze_delta_s_scan as analysis

ROOT = Path(__file__).resolve().parents[1]


def python_smoke(spec):
    spec = copy.deepcopy(spec)
    spec['cfg']['engine'] = 'python'
    spec['cfg']['anchor_grid_step'] = None
    spec['task_id'] += '_python'
    spec['cfg']['task_id'] = spec['task_id']
    return spec


class ScanContractTests(unittest.TestCase):
    def test_seventy_unique_fingerprints_and_target_resume(self):
        tasks = design.build_tasks()
        ids = [run.task_fingerprint(t) for t in tasks]
        self.assertEqual(len(set(ids)), 70)
        self.assertEqual(ids, [run.task_fingerprint(t) for t in design.build_tasks()])
        self.assertEqual(run.stages_for(tasks[0], 4800), [800,1600,2400,3200,4000,4800])
        with self.assertRaises(ValueError):
            run.stages_for(tasks[0], 2500)
        self.assertNotEqual(run.stage_fingerprint(tasks[0], 800), run.stage_fingerprint(tasks[0], 2400))
        self.assertEqual(run.make_plan(tasks[:1])['resource_plan']['allocations'][0], tasks[0]['resource'])

    def test_output_guards_and_cli_no_implicit_run(self):
        for path in ('results/tcc_reference/new', 'campaigns/fss_step2_controls_new',
                     'results/fss_campaign_20261205/new', 'cpp_cpu/new'):
            with self.assertRaises(ValueError):
                run.guard_output(path)
        with tempfile.TemporaryDirectory(prefix='delta_s_plan_') as directory:
            path = Path(directory)/'delta_s_plan.json'
            self.assertEqual(run.main(['--write-plan', str(path)]), 0)
            self.assertEqual(json.loads(path.read_text())['task_count'], 70)
            before = path.read_bytes()
            self.assertEqual(run.main(['--write-plan', str(path)]), 0)
            self.assertEqual(before, path.read_bytes())


class PythonEndToEndTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp = tempfile.TemporaryDirectory(prefix='delta_s_e2e_')
        cls.out = Path(cls.temp.name)
        cls.specs = [python_smoke(s) for s in design.build_tasks(smoke=True)]
        run.hr.atomic_json(cls.out/'delta_s_plan.json', run.make_plan(cls.specs))
        cls.manifests = [run.run_task(s, cls.out) for s in cls.specs]
        cls.report = analysis.analyze_campaign(cls.out)

    @classmethod
    def tearDownClass(cls):
        cls.temp.cleanup()

    def test_g1_and_g4_real_staged_sampling_all_windows(self):
        for manifest in self.manifests:
            self.assertEqual(manifest['status'], 'completed', manifest['failures'])
            self.assertEqual(manifest['completed_stages'], [2,4,6])
        self.assertEqual(self.report['counts']['expected'], 2)
        for task in self.report['tasks']:
            self.assertEqual(task['errors'], [])
            self.assertEqual(task['missing_stages'], [])
            self.assertTrue(all(w['available'] for w in task['windows'].values()), task['windows'])
            self.assertEqual(task['windows']['main']['start'], 3)
            self.assertEqual(task['windows']['main']['end'], 6)
            self.assertIn('B3_minus_B2', task['paired_drift'])
        for spec in self.specs:
            with np.load(self.out/'checkpoints'/spec['task_id']/'chunk_0000.npz', allow_pickle=False) as data:
                fields = data['final_fields']
                self.assertEqual(fields.shape[-1], (5 if spec['g']==4 else 7)*3**2)

    def test_resume_reuses_snapshots_and_extends_without_warmup(self):
        spec = self.specs[0]
        manifest = run.run_task(spec, self.out, runner=lambda **k: self.fail('completed task re-executed'))
        self.assertEqual(manifest['completed_stages'], [2,4,6])
        extended = run.run_task(spec, self.out, resume_to=8)
        self.assertEqual(extended['completed_stages'], [2,4,6,8], extended['failures'])
        path = self.out/'checkpoints'/spec['task_id']/'chunk_0000.npz'
        with np.load(path, allow_pickle=False) as data:
            meta = json.loads(str(data['meta_json'].item()))
            resumed_fields = np.array(data['final_fields'])
            resumed_corr = np.array(data['c2_singlet_S'])
        self.assertEqual(meta['done_sweeps'], 8)
        self.assertTrue(meta['done_warmup'])
        self.assertEqual(meta['warmup'], 2)
        # The same batch boundaries without stage invocations must be bit exact.
        from so5_sphere_qmc.parallel import run_parallel
        with tempfile.TemporaryDirectory(prefix='delta_s_direct_') as directory:
            cfg = {k:v for k,v in spec['cfg'].items() if k not in ('dt','task_id','suite')}
            cfg.update(sweeps=8, checkpoint_dir=directory, resume=True)
            run_parallel(**cfg)
            with np.load(Path(directory)/'chunk_0000.npz', allow_pickle=False) as data:
                np.testing.assert_array_equal(data['final_fields'], resumed_fields)
                np.testing.assert_array_equal(data['c2_singlet_S'], resumed_corr)

    def test_corrupted_stage_and_foreign_raw_lineage_fail(self):
        spec = self.specs[1]
        stage = json.loads((self.out/(spec['task_id']+'_cum0006.json')).read_text())
        wrong = copy.deepcopy(stage)
        wrong['correlator_cumulative']['chunks'][0]['meta']['seed_entropy'] += 1
        wrong['correlator_cumulative']['sha256'] = raw._digest(
            {k:v for k,v in wrong['correlator_cumulative'].items() if k!='sha256'})
        with self.assertRaisesRegex(ValueError, 'seed/layout'):
            run.validate_stage(wrong, spec, 6)
        wrong = copy.deepcopy(stage)
        earlier = json.loads((self.out/(spec['task_id']+'_cum0002.json')).read_text())
        wrong['correlator_cumulative'] = earlier['correlator_cumulative']
        with self.assertRaisesRegex(ValueError, 'progress'):
            run.validate_stage(wrong, spec, 6)

    def test_reconstructed_full_summary_matches_sampler_and_pair_weights(self):
        from so5_sphere_qmc.correlators import summarize_correlators
        spec = self.specs[0]
        stage = json.loads((self.out/(spec['task_id']+'_cum0006.json')).read_text())
        data = raw.subtract_cumulative(stage['correlator_cumulative'])
        reconstructed = summarize_correlators(data, deterministic_weights=False, calibration_diagnostics=True)
        self.assertEqual(reconstructed, stage['result']['correlators'])
        early = json.loads((self.out/(spec['task_id']+'_cum0002.json')).read_text())
        window = raw.subtract_cumulative(stage['correlator_cumulative'], early['correlator_cumulative'])
        self.assertEqual(window['count'], 4)
        self.assertEqual(data['chain_ids'], window['chain_ids'])

    def test_afterany_partial_missing_failure_still_writes_all_reports(self):
        with tempfile.TemporaryDirectory(prefix='delta_s_partial_') as directory:
            out = Path(directory)
            run.hr.atomic_json(out/'delta_s_plan.json', run.make_plan(self.specs))
            failed = dict(self.manifests[0], status='failed', failures=[{'stage':4,'error':'synthetic bare cut'}])
            run.hr.atomic_json(out/('scan_manifest_'+self.specs[0]['task_id']+'.json'), failed)
            code = analysis.main(['--out-dir', str(out)])
            self.assertEqual(code, 2)
            report = json.loads((out/'delta_s_scan_report.json').read_text())
            self.assertEqual(report['counts']['failed'], 1)
            self.assertEqual(report['counts']['missing'], 1)
            self.assertTrue((out/'delta_s_scan_report.md').is_file())
            self.assertTrue((out/'delta_s_scan_report.csv').is_file())


class SubmitDryRunTests(unittest.TestCase):
    def test_bash_dry_run_stub_has_70_jobs_afterany_and_no_submission(self):
        bash = shutil.which('bash')
        if os.name == 'nt' and Path('C:/Program Files/Git/bin/bash.exe').exists():
            bash = 'C:/Program Files/Git/bin/bash.exe'
        if not bash:
            self.skipTest('bash unavailable')
        with tempfile.TemporaryDirectory(prefix='delta_s_submit_') as directory:
            base = Path(directory)
            fixtures = [base/'v4', base/'v3']
            for root in fixtures:
                for sub in ('cluster','cpp_cpu','so5_sphere_qmc'):
                    (root/sub).mkdir(parents=True)
                    for src in (ROOT/sub).glob('*.py'):
                        shutil.copy2(src, root/sub/src.name)
                # Deliberately invalid mock binary: DRY_RUN must never load it.
                (root/'cpp_cpu/libdqcp_cpu.so').write_bytes(b'DRY_RUN_NATIVE_STUB_NOT_LOADABLE')
            out = base/'output'
            env = dict(os.environ, PQMC_WORKDIR_V4=str(fixtures[0]), PQMC_WORKDIR_V3=str(fixtures[1]),
                       PQMC_PYTHON=sys_executable(), PQMC_OUT_DIR=str(out), DRY_RUN='1',
                       PYTHONDONTWRITEBYTECODE='1', OPENBLAS_NUM_THREADS='1')
            env['PYTHONPATH'] = os.pathsep.join(str(Path(p).resolve()) for p in
                os.environ.get('PYTHONPATH', '').split(os.pathsep) if p)
            command = [bash, str(ROOT/'cluster/submit_delta_s_scan.sh')]
            answer = subprocess.run(command, env=env, capture_output=True, text=True, timeout=60)
            self.assertEqual(answer.returncode, 0, answer.stdout+'\n'+answer.stderr)
            receipt = json.loads((out/'submission_receipt.json').read_text())
            self.assertEqual(len(receipt['jobs']), 70)
            self.assertEqual(receipt['status'], 'dry_run')
            self.assertEqual(receipt['analysis_job']['dependency'].count('DRY_'), 70)
            self.assertTrue(receipt['analysis_job']['dependency'].startswith('afterany:'))
            for job in receipt['jobs']:
                cmd = job['command']
                self.assertIn('--threads-per-core=1', cmd)
                self.assertIn('--hint=nomultithread', cmd)
                self.assertEqual(sum('--cpus-per-task=' in x for x in cmd), 1)
                self.assertNotIn('--workers', ' '.join(cmd))
                self.assertIn('OPENBLAS_NUM_THREADS=1', cmd[-1])
            self.assertNotIn(b'\r\n', (ROOT/'cluster/submit_delta_s_scan.sh').read_bytes())
            receipt['dry_run'] = False
            run.hr.atomic_json(out/'submission_receipt.json', receipt)
            again = subprocess.run(command, env=env, capture_output=True, text=True, timeout=60)
            self.assertNotEqual(again.returncode, 0)
            self.assertIn('refusing duplicate', again.stderr)
            self.assertFalse((out/'.delta_s_submission.lock').exists())


def sys_executable():
    import sys
    return sys.executable.replace('\\','/')


@unittest.skipUnless(os.name == 'posix' and (ROOT/'cpp_cpu/libdqcp_cpu.so').is_file(),
                     'requires frozen Linux native library; no build or WSL launch')
class NativeSmokeTests(unittest.TestCase):
    def test_focus9_native_strang_g1_g4_midpoint_and_unequal_time(self):
        with tempfile.TemporaryDirectory(prefix='delta_s_native_') as directory:
            tasks = design.build_tasks(smoke=True)
            run.hr.atomic_json(Path(directory)/'delta_s_plan.json', run.make_plan(tasks))
            for spec in tasks:
                outcome = run.run_task(spec, directory)
                self.assertEqual(outcome['status'], 'completed', outcome['failures'])
            report = analysis.analyze_campaign(directory)
            for row in report['tasks']:
                self.assertEqual(row['errors'], [])
                self.assertTrue(row['windows']['main']['available'])


if __name__ == '__main__':
    unittest.main()
