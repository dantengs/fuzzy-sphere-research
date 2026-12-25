"""Item 1b aggregate acceptance suite; native tests run on Linux with the ABI.

Run this module to include the focused runner and analyzer tests as well.
Windows exercises the numerical analysis and Python integration; it explicitly
skips native ELF execution rather than substituting a mock for a C++ sweep.
"""
from __future__ import annotations

import hashlib
import inspect
import json
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

from cpp_cpu import operators as op
from cluster import run_cpp_high_rank_spectrum as hr


def assert_measured_covariances(test, result, require_gaps=False):
    from cluster.bracket_spectroscopy_analysis import _point
    corr = result['correlators']
    test.assertIn('gap_covariance', corr)
    test.assertIn('dimension_covariance', corr['self_calibrated'])
    labels = corr['gap_covariance']['channels']
    valid = [name for name, ch in corr['channels'].items() if ch.get('gap') is not None]
    test.assertEqual(set(labels), set(valid))
    if require_gaps:
        test.assertTrue(labels)
        test.assertTrue(corr['self_calibrated']['dimension_covariance']['channels'])
    if labels:
        np.testing.assert_allclose(np.diag(corr['gap_covariance']['matrix']),
            [corr['channels'][name]['gap_se']**2 for name in labels], rtol=2e-13, atol=1e-30)
        point = _point(result, [], {'gc_bracket': [.9, 1., 1.1]}, .01)
        test.assertEqual(point['gap_covariance_status'], 'measured')
    for ch in corr['channels'].values():
        if 'eff_gap' not in ch:
            continue
        test.assertIn('eff_gap_covariance', ch)
        cov = ch['eff_gap_covariance']
        if cov['indices']:
            np.testing.assert_allclose(np.diag(cov['matrix']),
                [ch['eff_gap_se'][i]**2 for i in cov['indices']], rtol=2e-13, atol=1e-30)
    dims = corr['self_calibrated']['dimensions']
    cov = corr['self_calibrated']['dimension_covariance']
    if cov['channels']:
        np.testing.assert_allclose(np.diag(cov['matrix']),
            [dims[name]['Delta_se']**2 for name in cov['channels']], rtol=2e-13, atol=1e-30)


class BracketIntegrationTests(unittest.TestCase):
    def test_legacy_presets_unchanged_and_tower_plan(self):
        # Recorded before Item 1b: function bodies, ordering and normalization
        # of all four existing presets must remain byte-for-byte unchanged.
        hashes = {
            'standard_operators': '81e3760bc74f030d3f160097d5f56c7f5d19a3c960970516cb895ff3610fe51e',
            'higher_order_operators': 'a0b99b045764f640efdaba3cb2b5e36a534e65afab496dd2b76c62401e97d31f',
            'extended_high_rank_operators': 'ec0f702bc6920e271f0833ff18229f8f45382a2ffb4974bb9b659d7bb375f628',
            'calibration_operators': '311c2da67e4afe0afa0d1dd4f223fadfa6faa146b8f377bd159e2678f184b8ec',
        }
        for name, expected in hashes.items():
            self.assertEqual(hashlib.sha256(inspect.getsource(getattr(op, name)).encode()).hexdigest(), expected)
        names = ('phi_perp', 'phi_para', 'dphi', 'dphi_para', 'ddphi', 'current_J',
                 'dJ', 'tensor_T', 'dT', 't3', 'dt3', 't4', 'dt4')
        from cpp_cpu.wrapper import CompiledPlan
        for n in (1, 2, 3, 4, 5, 12, 24, 48):
            for avg in (True, False):
                towers = op.onebody_tower_operators(n, avg_spatial=avg)
                self.assertTrue(all(not isinstance(x, (op.PairSingletBlock, op.PairStress, op.PairStressGEVP)) for x in towers))
                available = {x.name: x for x in op.higher_order_operators(n, avg_spatial=avg)
                             if getattr(x, 'L', 0) < n and getattr(x, 'rank', 1) <= n}
                self.assertEqual(towers, [available[k] for k in names if k in available])
                self.assertEqual(CompiledPlan(n, towers, avg).width, len(towers))
                if n >= 5:
                    self.assertEqual(tuple(x.name for x in towers), names)
            resolved, payload = hr.resolve_operators(n, 'onebody_towers', [])
            self.assertEqual(resolved, tuple(op.onebody_tower_operators(n)))
            self.assertEqual(payload, [op.operator_spec(x) for x in resolved])
        for invalid in (0, True, 3.5):
            with self.assertRaises(ValueError):
                op.onebody_tower_operators(invalid)

    def test_exact_fss_anisotropy_matches_legacy(self):
        from so5_sphere_qmc.angular import summarize_fss, summarize_multipoles
        from so5_sphere_qmc.parallel import _fss_projection_diagnostics
        rng = np.random.default_rng(128)
        samples = rng.uniform(.7, 1.3, (5, 7, 13))  # Lmax=3
        weights = rng.uniform(.2, 1.1, (5, 7))
        fss = summarize_fss(samples, lmax=3, weights=weights)
        diag = _fss_projection_diagnostics(fss)
        mp = summarize_multipoles(samples[..., [0, 1, 2, 4, 5, 6]], weights=weights)
        for key in diag:
            self.assertEqual(diag[key], mp[key])
        # Ignore rounded display columns; authoritative dyadic terms determine
        # both the pooled estimate and every leave-one-chain replicate.
        fss['s_para'] = [float('nan')]*4
        fss['fss_chain_means']['s_para'] = [[float('nan')]*4]*7
        self.assertEqual(diag, _fss_projection_diagnostics(fss))

    def test_measured_chain_covariances_opt_in_and_plan_renaming(self):
        from dataclasses import replace
        from so5_sphere_qmc.correlators import summarize_correlators
        from cpp_cpu.wrapper import summarize_plan_correlators
        rng = np.random.default_rng(921)
        taus = np.arange(21)*.04
        specs = op.onebody_tower_operators(4)
        curves = {x.name: np.exp(-(1.+i*.2+rng.normal(0, .003, 12))[:, None]*taus)
                  for i, x in enumerate(specs)}
        data = dict(n=4, theta=4., dt=.04, slices=100, taus=taus,
                    singlet_labels=[], means_2pt=curves)
        legacy = summarize_correlators(data)
        self.assertEqual(legacy, summarize_correlators(data, calibration_diagnostics=False))
        self.assertNotIn('gap_covariance', legacy)
        self.assertNotIn('dimension_covariance', legacy['self_calibrated'])
        self.assertTrue(all('eff_gap_covariance' not in ch for ch in legacy['channels'].values()))
        for summary in (summarize_correlators(data, calibration_diagnostics=True),
                        summarize_plan_correlators(data, specs, calibration_diagnostics=True)):
            assert_measured_covariances(self, dict(n=4, g=1., theta=4., dt=.04,
                correlators=summary, fss={'so5_rel_anisotropy': 0.}), require_gaps=True)
        # Independent weighted delete-one log fits on the exported frozen
        # windows verify cross-channel entries as well as the marginal errors.
        weights = np.linspace(.4, 1.7, 12)
        weighted = summarize_correlators(dict(data, chain_weights=weights), calibration_diagnostics=True)
        cov = weighted['gap_covariance']
        replicates = []
        for deleted in range(len(weights)):
            keep = np.arange(len(weights)) != deleted
            row = []
            for name in cov['channels']:
                window = weighted['channels'][name]['fit_window_taus']
                indices = [list(taus).index(t) for t in window]
                curve = np.average(curves[name][keep], axis=0, weights=weights[keep])
                row.append(-np.polyfit(taus[indices], np.log(curve[indices]), 1)[0])
            replicates.append(row)
        replicates = np.asarray(replicates)
        scatter = replicates-replicates.mean(axis=0)
        np.testing.assert_allclose(cov['matrix'], (11./12.)*scatter.T@scatter, rtol=2e-8, atol=1e-17)
        # A reserved name with different physics is internally renamed, then
        # restored in both covariance label lists without altering matrix order.
        renamed_specs = [replace(x, scale=2.) if x.name == 'phi_perp' else x for x in specs]
        renamed = summarize_plan_correlators(data, renamed_specs, calibration_diagnostics=True)
        for cov in (renamed['gap_covariance'], renamed['self_calibrated']['dimension_covariance']):
            self.assertIn('phi_perp', cov['channels'])
            self.assertFalse(any(name.startswith('operator:') for name in cov['channels']))
        assert_measured_covariances(self, dict(n=4, g=1., theta=4., dt=.04,
            correlators=renamed), require_gaps=True)

    def test_block_calibration_exports_measured_covariance_without_opt_in(self):
        from cpp_cpu.test_stress_integration import synthetic
        assert_measured_covariances(self, synthetic(.04), require_gaps=True)

    def test_python_combined_midpoint_and_unequal_time(self):
        from so5_sphere_qmc.parallel import run_parallel
        result = run_parallel(n=2, g=.95, theta=.32, slices=8, warmup=1, sweeps=2,
            chains=2, seed=921, step=.2, workers=1, engine='python', backend='banded',
            method='pcn', propagator='strang4', fss_lmax=1, multipoles=False,
            correlator_tau_steps=[0, 1, 2], n_anchors=2,
            min_buffer=1, bridge_weight=.25, monitor_interval=.01)
        self.assertIn('so5_rel_anisotropy', result['fss'])
        self.assertIn('current_J', result['correlators']['channels'])
        self.assertEqual(result['correlators']['n_anchors'], 2)
        self.assertNotIn('multipoles', result)
        assert_measured_covariances(self, result)


@unittest.skipUnless(sys.platform.startswith('linux'), 'native C++ ELF library requires Linux/WSL')
class NativeBracketIntegrationTests(unittest.TestCase):
    def test_native_both_presets_checkpoint_and_merge(self):
        from so5_sphere_qmc.parallel import run_parallel, merge_shard_files
        for preset in ('onebody_towers', 'calibration'):
            specs, _ = hr.resolve_operators(4, preset, [])
            args = dict(n=4, g=.95, theta=.32, slices=8, warmup=1, chains=2,
                seed=901, step=.2, workers=1, engine='cpp', backend='banded', method='pcn',
                propagator='strang4', fss_lmax=3, multipoles=False, angular=False,
                correlator_tau_steps=[0, 1, 2], n_anchors=2, anchor_grid_step=1,
                min_buffer=1, bridge_weight=.25, bridge_theta0=.9,
                auto_tune_step=True, batch_sweeps=2, monitor_interval=.01, operators=specs)
            with tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp)
                run_parallel(**args, sweeps=2, checkpoint_dir=root/'checkpoint')
                resumed = run_parallel(**args, sweeps=4, checkpoint_dir=root/'checkpoint',
                                       resume=True, shard_export_path=root/'a.gz')
                direct = run_parallel(**args, sweeps=4)
                for result in (resumed, direct):
                    assert_measured_covariances(self, result)
                self.assertEqual(resumed['fss_chain_means'], direct['fss_chain_means'])
                self.assertEqual(resumed['fss'], direct['fss'])
                for name in (x.name for x in specs):
                    # Block summaries may expose a GEVP suffix as well.
                    self.assertIn(name, direct['correlators']['channels'])
                    key = 'C_matrix' if 'C_matrix' in direct['correlators']['channels'][name] else 'C'
                    np.testing.assert_array_equal(resumed['correlators']['channels'][name][key],
                                                  direct['correlators']['channels'][name][key])
                other = run_parallel(**dict(args, seed=902), sweeps=4, shard_export_path=root/'b.gz')
                merged = merge_shard_files([root/'a.gz', root/'b.gz'], operators=specs)
                reversed_merge = merge_shard_files([root/'b.gz', root/'a.gz'], operators=specs)
                for result in (merged, reversed_merge):
                    assert_measured_covariances(self, result)
                self.assertEqual(merged['chains'], 4)
                self.assertEqual(merged['fss_lmax'], 3)
                self.assertEqual(merged['propagator'], 'strang4')
                self.assertEqual(merged['fss']['so5_rel_anisotropy'], reversed_merge['fss']['so5_rel_anisotropy'])
                for field in ('s_para', 's_perp', 's_curr'):
                    values = resumed['fss_chain_means'][field]+other['fss_chain_means'][field]
                    weights = resumed['fss_chain_means']['weights']+other['fss_chain_means']['weights']
                    np.testing.assert_allclose(merged['fss'][field], np.average(values, axis=0, weights=weights), atol=2e-14)
                for name in (x.name for x in specs):
                    key = 'C_matrix' if 'C_matrix' in merged['correlators']['channels'][name] else 'C'
                    np.testing.assert_allclose(merged['correlators']['channels'][name][key],
                                              reversed_merge['correlators']['channels'][name][key], atol=2e-13)

    def test_native_smoke_campaign_analyze_and_shards(self):
        from cluster import run_cpp_bracket_spectroscopy as runner
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            common = ['--suite', 'bracket_smoke', '--couplings', '.9', '1.', '1.1',
                      '--allow-manual-couplings', '--workers', '1', '--chains', '4',
                      '--sweeps', '2', '--warmup', '1', '--batch-sweeps', '1']
            direct_args = common+['--out-dir', str(root/'direct')]
            self.assertEqual(runner.main(direct_args), 0)
            self.assertEqual(runner.main(direct_args+['--analyze']), 0)
            reports = list((root/'direct').glob('bracket_spectroscopy_frozen_*.json'))
            self.assertEqual(len(reports), 1)
            report = json.loads(reports[0].read_text())
            self.assertTrue(report['tuning_frozen'])
            self.assertIs(report['ed_used'], False)
            self.assertEqual(len(report['per_point']), 6)
            shard_args = common+['--out-dir', str(root/'sharded'), '--only-n', '4',
                                 '--only-branch', 'center', '--shard-count', '2']
            for i in range(2):
                self.assertEqual(runner.main(shard_args+['--shard-index', str(i)]), 0)
            self.assertEqual(runner.main(shard_args+['--merge-shards']), 0)
            self.assertEqual(runner.main(shard_args+['--analyze']), 0)


def load_tests(loader, standard_tests, pattern):
    standard_tests.addTests(loader.loadTestsFromName('cluster.test_bracket_analysis'))
    standard_tests.addTests(loader.loadTestsFromName('cluster.test_bracket_runner'))
    return standard_tests


if __name__ == '__main__':
    unittest.main()
