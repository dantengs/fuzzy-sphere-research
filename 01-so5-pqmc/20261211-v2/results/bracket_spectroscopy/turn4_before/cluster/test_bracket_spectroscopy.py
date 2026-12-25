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
                self.assertEqual(resumed['fss_chain_means'], direct['fss_chain_means'])
                self.assertEqual(resumed['fss'], direct['fss'])
                for name in (x.name for x in specs):
                    # Block summaries may expose a GEVP suffix as well.
                    self.assertIn(name, direct['correlators']['channels'])
                    np.testing.assert_array_equal(resumed['correlators']['channels'][name]['C'],
                                                  direct['correlators']['channels'][name]['C'])
                other = run_parallel(**dict(args, seed=902), sweeps=4, shard_export_path=root/'b.gz')
                merged = merge_shard_files([root/'a.gz', root/'b.gz'], operators=specs)
                reversed_merge = merge_shard_files([root/'b.gz', root/'a.gz'], operators=specs)
                self.assertEqual(merged['chains'], 4)
                self.assertEqual(merged['fss_lmax'], 3)
                self.assertEqual(merged['propagator'], 'strang4')
                self.assertEqual(merged['fss']['so5_rel_anisotropy'], reversed_merge['fss']['so5_rel_anisotropy'])
                for field in ('s_para', 's_perp', 's_curr'):
                    values = resumed['fss_chain_means'][field]+other['fss_chain_means'][field]
                    weights = resumed['fss_chain_means']['weights']+other['fss_chain_means']['weights']
                    np.testing.assert_allclose(merged['fss'][field], np.average(values, axis=0, weights=weights), atol=2e-14)
                for name in (x.name for x in specs):
                    np.testing.assert_allclose(merged['correlators']['channels'][name]['C'],
                                              reversed_merge['correlators']['channels'][name]['C'], atol=2e-13)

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
