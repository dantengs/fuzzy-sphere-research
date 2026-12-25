"""Synthetic tests of paired spectral inference and after-any reporting."""
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from cluster import analyze_delta_s_scan as a


class PairedInferenceTests(unittest.TestCase):
    def test_ratio_identity_cancels_common_chain_noise(self):
        j = a.estimate(2., np.array([1.7, 2.1, 2.3, 1.9]))
        s = a.estimate(3., 1.5*j['_replicates'])
        ratio = a.paired_ratio(s, j, 2.)
        self.assertAlmostEqual(ratio['mean'], 3.)
        self.assertLess(ratio['se'], 1.e-14)
        self.assertGreater(s['se'], .1)

    def test_gls_recovers_scale_with_joint_covariance(self):
        rng = np.random.default_rng(41)
        n = 40
        alpha = .7
        levels = {'phi_perp': .5, 'dphi': 1.5, 'ddphi': 2.5,
                  'current_J': 2., 'dJ': 3., 'tensor_T': 1.2, 'dT': 2.2,
                  'singlet_S': 1.8, 'phi_para': .5}
        common = rng.normal(0, .01, n)
        gaps = {k: a.estimate(v*alpha, v*(alpha+common)+rng.normal(0, .002, n))
                for k, v in levels.items()}
        fit = a.descendant_gls(gaps)
        self.assertAlmostEqual(fit['mean'], alpha, places=12)
        h = np.array([1., 2., 1., 1.])
        self.assertAlmostEqual(fit['weights'].dot(h), 1.)
        np.testing.assert_allclose(fit['_replicates'],
            np.column_stack([gaps[x]['_replicates']-gaps[y]['_replicates']
                for x, y in [('dphi', 'phi_perp'), ('ddphi', 'phi_perp'),
                             ('dJ', 'current_J'), ('dT', 'tensor_T')]]).dot(fit['weights']))
        self.assertEqual(fit['covariance_rank'], 4)
        self.assertGreater(fit['se'], 0.)
        self.assertAlmostEqual(a.paired_ratio(gaps['singlet_S'], fit)['mean'], 1.8)

    def test_drift_uses_paired_chain_difference(self):
        noise = np.array([-.3, -.1, .1, .3])
        before = {'x': a.estimate(1., 1+noise)}
        after = {'x': a.estimate(1.2, 1.2+noise+np.array([-.01, .01, -.01, .01]))}
        drift = a.paired_drift(after, before)['x']
        self.assertAlmostEqual(drift['mean'], .2)
        self.assertAlmostEqual(drift['se'], np.sqrt(3.)*.01)
        self.assertGreater(drift['z_paired'], 5.)
        self.assertLess(drift['se'], np.hypot(before['x']['se'], after['x']['se'])/5.)

    def test_invalid_selected_gap_never_falls_back_to_diagonal(self):
        summary = {'channels': {'singlet_S': {'gap': None, 'gap_method': None,
                    'v2_pair_raw_gap': .9}, 'current_J': {'gap': 2.}},
                   'gap_jackknife': {'channels': ['current_J'], 'estimates': [2.],
                                     'replicates': [[1.9], [2.1], [2.]]}}
        obs, _ = a.spectral_observables(summary)
        self.assertFalse(obs['E_S']['available'])
        self.assertFalse(obs['DeltaS_J']['available'])
        self.assertFalse(obs['DeltaS_desc']['available'])

    def test_selected_alias_value_mismatch_is_rejected(self):
        summary = {'channels': {'singlet_S': {'gap': 1.}},
                   'gap_jackknife': {'channels': ['singlet_S'], 'estimates': [2.],
                                     'replicates': [[1.9], [2.1]]}}
        with self.assertRaisesRegex(ValueError, 'central value differ'):
            a.spectral_observables(summary)


class AfterAnyReportTests(unittest.TestCase):
    def test_smoke_windows_are_explicit_and_production_is_fixed(self):
        smoke = {'cfg': {'suite': 'delta_s_focus9_smoke'}, 'sweep_stages': [2, 4, 6]}
        self.assertEqual(a.task_windows(smoke)['main'], (3, 6))
        self.assertEqual(a.task_windows(smoke)['B2'], (3, 4))
        self.assertEqual(a.task_windows({'sweep_stages': [2, 4, 6]})['main'], (801, 2400))

    def test_plan_only_metadata_does_not_change_task_identity(self):
        spec = {'task_id': 't', 'cfg': {'n': 3}}
        self.assertEqual(a.bare_task(dict(spec, fingerprint='abc', operators=['x'])), spec)

    def test_missing_and_failed_tasks_still_write_all_artifacts(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            tasks = [{'task_id': 'missing', 'n': 8, 'g': .1},
                     {'task_id': 'failed', 'n': 10, 'g': .1}]
            (root/'delta_s_plan.json').write_text(json.dumps({'tasks': tasks}), encoding='utf-8')
            (root/'scan_manifest_failed.json').write_text(json.dumps({
                'task': tasks[1], 'task_id': 'failed', 'status': 'failed',
                'failures': ['worker failed']}), encoding='utf-8')
            # Endpoint availability is checked before any raw-data fitting.
            with patch.object(a, 'analyze_window', side_effect=ValueError('missing endpoints')):
                code = a.main(['--out-dir', str(root)])
            self.assertEqual(code, 2)
            report = json.loads((root/'delta_s_scan_report.json').read_text(encoding='utf-8'))
            self.assertEqual(report['counts']['expected'], 2)
            self.assertEqual(report['counts']['failed'], 1)
            self.assertEqual(report['counts']['missing'], 1)
            self.assertFalse(report['all_valid'])
            for ext in ('json', 'csv', 'md'):
                self.assertGreater((root/('delta_s_scan_report.'+ext)).stat().st_size, 20)
            self.assertEqual(report['fixed_g_trajectories']['0.1'], ['missing', 'failed'])

    def test_corrupt_partial_stage_is_counted_and_reported(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root/'broken_cum0800.json').write_text('{broken', encoding='utf-8')
            with patch.object(a, 'analyze_window', side_effect=ValueError('missing endpoints')):
                report = a.analyze_campaign(root)
            self.assertEqual(report['counts']['missing'], 1)
            self.assertTrue(report['tasks'][0]['errors'])
            a.write_report(report, root)
            json.loads((root/'delta_s_scan_report.json').read_text(encoding='utf-8'))

    def test_empty_campaign_is_not_success(self):
        with tempfile.TemporaryDirectory() as tmp:
            self.assertEqual(a.main(['--out-dir', tmp]), 2)


if __name__ == '__main__':
    unittest.main()
