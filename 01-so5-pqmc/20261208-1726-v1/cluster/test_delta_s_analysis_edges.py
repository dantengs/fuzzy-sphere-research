"""Production-shape edge audits; no reference data or native library required."""
from __future__ import annotations

import copy
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from cluster import analyze_delta_s_scan as analysis
from cluster import delta_s_design as design
from cluster import run_cpp_delta_s_scan as runner
from cluster.analyze_fss_core_therm import _synthetic_result_from_exact
from cluster.fss_step1_windows import summarize_window


def fss_stages(n, zero_angular_denominator=False):
    stages = {}
    for sweeps in (800, 1600, 2400):
        weights = [sweeps*(i+1) for i in range(4)]
        rows = []
        for i, weight in enumerate(weights):
            multipoles = [0, 0, 0] if zero_angular_denominator else [10+i, 2, 1]
            values = multipoles*2 + [0, 1, 0] + [240+8*i]
            rows.append([weight*v for v in values])
        raw = _synthetic_result_from_exact({'n': n}, (weights,0,rows,0,3), 'edge')
        raw.update(n=n, fss_lmax=2, sweeps=sweeps,
                   energy_chain_means=[-n+.125*i for i in range(4)])
        stages[sweeps] = json.loads(json.dumps(raw, allow_nan=False))
    return stages


class MidpointWidthTests(unittest.TestCase):
    def test_all_seven_sizes_lmax_two_all_production_windows(self):
        for n in design.SIZES:
            for label, (start, end) in analysis.WINDOWS.items():
                with self.subTest(n=n, window=label):
                    summary = summarize_window(fss_stages(n), n, start, end)
                    self.assertEqual(summary['exact'][-1], 3)
                    self.assertEqual(summary['n_chains'], 4)
                    for name in ('A_rel','R_perp','R_iso','Binder','lambda_pi2','energy'):
                        self.assertTrue(summary['obs'][name]['available'], name)
                        self.assertEqual(summary['loo'][name].shape, (4,))
                    self.assertEqual(summary['obs']['A_rel']['mean'], 0.)
                    json.dumps(analysis.json_safe(summary), allow_nan=False)

    def test_zero_truncated_angular_denominator_is_unavailable_not_exception(self):
        for n in design.SIZES:
            window = summarize_window(fss_stages(n, True), n, 801, 2400)
            self.assertFalse(window['obs']['lambda_pi2']['available'])
            self.assertFalse(window['obs']['R_perp']['available'])
            self.assertFalse(window['obs']['Binder']['available'])
            self.assertTrue(window['obs']['energy']['available'])
            clean = analysis.json_safe(window)
            self.assertIsNone(clean['obs']['lambda_pi2']['mean'])
            json.dumps(clean, allow_nan=False)


class ExecutionIdentityAnalysisTests(unittest.TestCase):
    def test_real_two_task_different_source_hashes_remain_analyzable(self):
        with tempfile.TemporaryDirectory(prefix='delta_s_identity_') as directory:
            out = Path(directory)
            tasks = copy.deepcopy(design.build_tasks(smoke=True))
            for i, task in enumerate(tasks):
                task['cfg']['engine'] = 'python'
                task['cfg']['anchor_grid_step'] = None
                task['task_id'] += '_python'
                task['cfg']['task_id'] = task['task_id']
                outcome = runner.run_task(task, out)
                self.assertEqual(outcome['status'], 'completed', outcome['failures'])
                # Source identities are per-run audit metadata, not a global
                # condition that independent tasks used identical exporter code.
                path = out/('scan_manifest_'+task['task_id']+'.json')
                manifest = json.loads(path.read_text(encoding='utf-8'))
                manifest['execution_identity'] = {'native_sha256':'frozen',
                    'python_sources_sha256': {'cluster/delta_s_chain_data.py': str(i)*64}}
                runner.hr.atomic_json(path, manifest)
            runner.hr.atomic_json(out/'delta_s_plan.json', runner.make_plan(tasks))
            report = analysis.analyze_campaign(out)
            self.assertEqual(report['counts']['expected'], 2)
            self.assertEqual(report['counts']['missing'], 0)
            self.assertEqual(report['counts']['failed'], 0)
            for row in report['tasks']:
                self.assertEqual(row['errors'], [])
                self.assertTrue(all(w['available'] for w in row['windows'].values()))
                self.assertIn('B3_minus_B2', row['paired_drift'])
            analysis.write_report(report, out)
            data = json.loads((out/'delta_s_scan_report.json').read_text(encoding='utf-8'))
            self.assertEqual(data['counts'], report['counts'])
            for suffix in ('csv','md'):
                self.assertGreater((out/('delta_s_scan_report.'+suffix)).stat().st_size, 0)


if __name__ == '__main__':
    unittest.main()
