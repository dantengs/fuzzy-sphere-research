"""Step 2 acceptance entry point: runner, analysis and dry scheduler tests.

Run python -m unittest cluster.test_fss_step2_controls. Native C++ smoke is
separate; these tests never replace or compile a frozen library.
"""
from __future__ import annotations

import contextlib
import io
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

from cluster.run_cpp_fss_step2_controls import build_control_specs, build_control_plan

ROOT = Path(__file__).resolve().parents[1]
SUBMIT = ROOT/'cluster/submit_fss_step2_controls.sh'


class SubmitterTests(unittest.TestCase):
    def prepare(self, root):
        v4, v3, out = root/'v4', root/'v3', root/'new_campaign'
        required = ('cluster/run_cpp_fss_step2_controls.py','cluster/analyze_fss_step2_controls.py',
                    'cluster/run_cpp_high_rank_spectrum.py',
                    'cluster/fss_step1_windows.py','cluster/analyze_fss_phase_a.py',
                    'cluster/run_cpp_fss_phase_a.py',
                    'cluster/analyze_fss_phase_a2.py','cluster/fss_g_cal_analysis.py',
                    'so5_sphere_qmc/parallel.py','cpp_cpu/libdqcp_cpu.so')
        for wd in (v4,v3):
            for rel in required:
                p = wd/rel
                p.parent.mkdir(parents=True, exist_ok=True)
                p.write_bytes(b'synthetic preflight fixture only\n')
        source = root/'step1.json'
        rows = [dict(n=n,target_g=g,observable=k) for n in (24,32) for g in (.96,1.15)
                for k in ('R_perp','R_tilde','Binder','lambda_pi2')]
        source.write_text(json.dumps(dict(ed_used=False,local_sensitivities=dict(results=rows),
            gate=dict(checks=dict(input_identity_and_completeness=True)))),encoding='utf-8')
        return v4,v3,out,source

    def execute(self, fixture, dry=True, fail_at=None):
        v4,v3,out,source = fixture
        script = SUBMIT.read_text(encoding='utf-8').split("<<'PY'\n",1)[1].rsplit('\nPY',1)[0]
        calls = []
        cleanup = []
        def fake_run(command, **kwargs):
            if command[0] != 'sbatch':
                dest = Path(command[command.index('--write-plan')+1])
                dest.write_text(json.dumps(build_control_plan(build_control_specs())),encoding='utf-8')
                return subprocess.CompletedProcess(command,0,'')
            calls.append(command)
            if fail_at is not None and len(calls) == fail_at:
                raise subprocess.CalledProcessError(1, command, stderr='synthetic scheduler refusal')
            return subprocess.CompletedProcess(command,0,str(9000+len(calls))+';cluster\n')
        env = dict(DRY_RUN='1' if dry else '0')
        argv = ['-',str(v4),str(v3),sys.executable,'--out-dir',str(out),'--step1-report',str(source)]
        with patch.dict(os.environ,env),patch.object(sys,'argv',argv),patch('subprocess.run',side_effect=fake_run),patch('atexit.register',side_effect=lambda f: cleanup.append(f)):
            with contextlib.redirect_stdout(io.StringIO()),contextlib.redirect_stderr(io.StringIO()):
                try:
                    exec(compile(script,str(SUBMIT),'exec'),{'__name__':'__main__'})
                except SystemExit as exc:
                    status = exc.code
                else:
                    status = 0
                finally:
                    for callback in reversed(cleanup):
                        callback()
        return status,calls

    def test_dry_run_receipt_mapping_lpt_and_afterany(self):
        with tempfile.TemporaryDirectory() as tmp:
            fixture = self.prepare(Path(tmp))
            status,calls = self.execute(fixture)
            self.assertEqual(status,0)
            self.assertEqual(calls,[])  # No scheduler invocation even once.
            r = json.loads((fixture[2]/'submission_receipt.json').read_text())
            self.assertEqual(len(r['jobs']),16)
            self.assertTrue(r['dry_run'])
            self.assertTrue(r['analysis_job']['dependency'].startswith('afterany:'))
            self.assertEqual(len(r['analysis_job']['dependency'].split(':'))-1,16)
            estimates = [j['nominal_minutes'] for j in r['jobs']]
            self.assertEqual(estimates,sorted(estimates,reverse=True))
            self.assertAlmostEqual(r['scheduling_estimate']['epyc9755']['nominal_makespan_minutes'],284.553,places=2)
            for j in r['jobs']:
                wrap = next(a for a in j['command'] if a.startswith('--wrap='))
                self.assertNotIn('--workers',wrap)
                self.assertIn(str(fixture[1] if j['arch']=='v3' else fixture[0]),wrap)
            self.assertNotIn(b'\r\n',SUBMIT.read_bytes())

    def test_partial_submission_still_schedules_afterany_and_records_failure(self):
        with tempfile.TemporaryDirectory() as tmp:
            fixture = self.prepare(Path(tmp))
            status,calls = self.execute(fixture,dry=False,fail_at=3)
            self.assertEqual(status,1)
            r = json.loads((fixture[2]/'submission_receipt.json').read_text())
            self.assertEqual(len(r['jobs']),2)
            self.assertEqual(r['status'],'submission_failed')
            self.assertEqual(r['analysis_job']['dependency'],'afterany:9001:9002')
            self.assertEqual(len(r['submission_errors']),1)
            self.assertEqual(len(calls),4)
            again,_ = self.execute(fixture,dry=True)
            self.assertEqual(again,2)  # Existing real receipt cannot be overwritten.

    def test_python_mismatch_rejected_before_scheduler(self):
        with tempfile.TemporaryDirectory() as tmp:
            fixture = self.prepare(Path(tmp))
            (fixture[1]/'so5_sphere_qmc/parallel.py').write_text('different hook')
            status,calls = self.execute(fixture)
            self.assertEqual(status,2)
            self.assertFalse(calls)

    def test_lock_refuses_duplicate_and_historical_guard_is_prewrite(self):
        with tempfile.TemporaryDirectory() as tmp:
            fixture = self.prepare(Path(tmp))
            fixture[2].mkdir()
            lock = fixture[2]/'.step2_submission.lock'
            lock.write_text('existing owner')
            status,calls = self.execute(fixture)
            self.assertEqual(status,2)
            self.assertFalse(calls)
            self.assertEqual(lock.read_text(),'existing owner')
            old = Path(tmp)/'fss_phase_a2_g1.15'
            status,calls = self.execute((fixture[0],fixture[1],old,fixture[3]))
            self.assertEqual(status,2)
            self.assertFalse(old.exists())

    def test_bash_syntax(self):
        gitbash = Path('C:/Program Files/Git/bin/bash.exe')
        bash = str(gitbash) if gitbash.exists() else shutil.which('bash')
        if not bash:
            self.skipTest('bash unavailable')
        subprocess.run([bash,'-n',str(SUBMIT)],check=True,capture_output=True,text=True)

    def test_actual_shell_dry_run_never_calls_scheduler(self):
        gitbash = Path('C:/Program Files/Git/bin/bash.exe')
        bash = str(gitbash) if gitbash.exists() else shutil.which('bash')
        if not bash:
            self.skipTest('bash unavailable')
        with tempfile.TemporaryDirectory() as tmp:
            v4,v3,out,source = self.prepare(Path(tmp))
            literal = repr(json.dumps(build_control_plan(build_control_specs())))
            stub = ("import sys\nfrom pathlib import Path\n"
                    "Path(sys.argv[sys.argv.index('--write-plan')+1]).write_text("+literal+",encoding='utf-8')\n")
            for wd in (v4,v3):
                (wd/'cluster/run_cpp_fss_step2_controls.py').write_text(stub,encoding='utf-8')
            env = dict(os.environ,DRY_RUN='1',PQMC_WORKDIR_V4=str(v4),PQMC_WORKDIR_V3=str(v3),
                       PQMC_PYTHON=Path(sys.executable).as_posix())
            result = subprocess.run([bash,str(SUBMIT),'--out-dir',str(out),'--step1-report',str(source)],
                                    env=env,check=False,capture_output=True,text=True)
            self.assertEqual(result.returncode,0,result.stdout+result.stderr)
            receipt = json.loads((out/'submission_receipt.json').read_text())
            self.assertTrue(receipt['dry_run'])
            self.assertEqual(len(receipt['jobs']),16)
            self.assertTrue(all(j['job_id'].startswith('DRY_') for j in receipt['jobs']))
            self.assertFalse((out/'.step2_submission.lock').exists())


def load_tests(loader, tests, pattern):
    for name in ('cluster.test_fss_step2_runner','cluster.test_fss_step2_analysis'):
        tests.addTests(loader.loadTestsFromName(name))
    return tests


if __name__ == '__main__':
    unittest.main()
