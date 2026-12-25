"""Synthetic-only tests for portable raw differences and paired jackknives."""
from __future__ import annotations

import copy
import json
import tempfile
import unittest
from fractions import Fraction
from pathlib import Path

import numpy as np

from cluster import delta_s_chain_data as raw


def checkpoint(directory, *, count=2, weights=(.5, .75), exponent=4, value=1., chunk_id=0):
    meta = dict(chunk_id=chunk_id, seed_entropy=123 + chunk_id, chains=2,
                done_sweeps=count, measure_every=1, n=4, theta=1., slices=10,
                g=1., acc_worker_wall_s=float(count))
    corr = dict(count=count, n=4, theta=1., slices=10, dt=.1,
                taus=[.1, .2], tau_steps=[1, 2], unique_times=[3, 4, 5],
                step_map={'1': [[3, 4]], '2': [[3, 5]]}, singlet_labels=['a'],
                keys_2pt=['singlet_S'], keys_1pt=['singlet_S'],
                keys_1pt_by_time=['singlet_S'])
    arrays = dict(acc_corr_w_sum=np.array(weights), acc_corr_w_exp=np.full(2, exponent, dtype=np.int64),
                  c2_singlet_S=np.full((2, 2, 1, 1), value),
                  c1t2_singlet_S=np.full((2, 2, 1), value),
                  c1t1_singlet_S=np.full((2, 2, 1), value),
                  c1bt_singlet_S=np.full((2, 3, 1), value))
    path = Path(directory) / ('chunk_%04d.npz' % chunk_id)
    np.savez(path, meta_json=json.dumps(meta), corr_meta_json=json.dumps(corr), **arrays)
    return path


class RawChainTests(unittest.TestCase):
    def test_roundtrip_preserves_endpoints_and_chain_identity(self):
        with tempfile.TemporaryDirectory() as d:
            checkpoint(d, chunk_id=1)
            checkpoint(d, chunk_id=0)
            pack = json.loads(json.dumps(raw.export_checkpoint_correlators(d)))
        result = raw.subtract_cumulative(pack)
        self.assertEqual(result['chain_ids'], [[0, 123, 0], [0, 123, 1], [1, 124, 0], [1, 124, 1]])
        self.assertEqual(result['raw_provenance']['later_sha256'], pack['sha256'])
        self.assertEqual(result['raw_provenance']['chunks'][0]['end_sweep'], 2)
        self.assertEqual(result['means_1pt_by_time']['singlet_S'].shape, (4, 3, 1))
        np.testing.assert_array_equal(result['means_2pt']['singlet_S'][:, 0, 0, 0], [2., 4./3, 2., 4./3])

    def test_exact_extreme_exponents_and_cancellation(self):
        # Ratios of normalized cumulants lose this difference. Recorded raw
        # dyadics retain it even when actual weights exceed binary64 range.
        with tempfile.TemporaryDirectory() as d:
            checkpoint(d, count=2, weights=(.5, .5), exponent=2000, value=.5)
            earlier = raw.export_checkpoint_correlators(d)
            next_half = np.nextafter(.5, 1.)
            next_one = np.nextafter(1., 2.)
            checkpoint(d, count=3, weights=(next_half, next_half), exponent=2000, value=next_one / 2.)
            later = raw.export_checkpoint_correlators(d)
        result = raw.subtract_cumulative(later, earlier)
        np.testing.assert_array_equal(result['means_2pt']['singlet_S'], np.ones((2, 2, 1, 1)))
        self.assertGreater(int(result['chain_weights_xf'][1][0]), 1024)
        difference = raw._difference(np.nextafter(1., 2.), 1070, 1., 1070)
        self.assertEqual(raw._ratio(difference, raw._difference(.5, 1020)), 1. / 2.)

    def test_exact_exponent_alignment_reference(self):
        for e, e0 in ((4, -20), (-4, 20), (2000, 1998)):
            a, exp = raw._difference(.625, e, .875, e0)
            actual = Fraction(a) * Fraction(2) ** exp
            expected = Fraction(.625) * Fraction(2) ** e - Fraction(.875) * Fraction(2) ** e0
            self.assertEqual(actual, expected)

    def test_scalar_weighted_roundtrip_and_ratio_rounding(self):
        with tempfile.TemporaryDirectory() as d:
            path = checkpoint(d, weights=(.625, .875), value=.9375)
            with np.load(path, allow_pickle=False) as stored:
                payload = {key: np.array(stored[key], copy=True) for key in stored.files}
            corr = json.loads(payload['corr_meta_json'].item())
            corr['keys_2pt'].append('phi_perp')
            payload['corr_meta_json'] = json.dumps(corr)
            scalar = np.array([[1./3., -1./7.], [1e100, 1e-100]])
            payload['c2_phi_perp'] = scalar
            np.savez(path, **payload)
            pack = json.loads(json.dumps(raw.export_checkpoint_correlators(d)))
        result = raw.subtract_cumulative(pack)
        actual = result['means_2pt']['phi_perp']
        expected = np.array([[float(Fraction(float(x))/Fraction(weight)) for x in row]
                             for row, weight in zip(scalar, (.625, .875))])
        np.testing.assert_array_equal(actual, expected)
        np.testing.assert_array_equal(result['chain_weights_xf'][0], [.625, .875])
        np.testing.assert_array_equal(result['chain_weights_xf'][1], [4, 4])

    def test_nonpositive_increment_and_changed_identity_fail(self):
        with tempfile.TemporaryDirectory() as d:
            checkpoint(d)
            early = raw.export_checkpoint_correlators(d)
            with self.assertRaisesRegex(ValueError, 'sweep increment'):
                raw.subtract_cumulative(early, early)
            checkpoint(d, count=3)
            late = raw.export_checkpoint_correlators(d)
            with self.assertRaisesRegex(ValueError, 'weight increment'):
                raw.subtract_cumulative(late, early)
            checkpoint(d, count=3, weights=(.75, .875))
            late = raw.export_checkpoint_correlators(d)
        late['chunks'][0]['meta']['seed_entropy'] += 1
        late['sha256'] = raw._digest({k: v for k, v in late.items() if k != 'sha256'})
        with self.assertRaisesRegex(ValueError, 'identity mismatch'):
            raw.subtract_cumulative(late, early)

    def test_metadata_and_array_corruption_fail(self):
        with tempfile.TemporaryDirectory() as d:
            checkpoint(d)
            pack = raw.export_checkpoint_correlators(d)
        bad = copy.deepcopy(pack)
        bad['chunks'][0]['corr_meta']['dt'] = .2
        with self.assertRaisesRegex(ValueError, 'SHA256'):
            raw.subtract_cumulative(bad)
        bad = copy.deepcopy(pack)
        bad['chunks'][0]['arrays']['acc_corr_w_sum']['sha256'] = 'bad'
        bad['sha256'] = raw._digest({k: v for k, v in bad.items() if k != 'sha256'})
        with self.assertRaisesRegex(ValueError, 'array SHA256'):
            raw.subtract_cumulative(bad)

    def test_jackknife_is_opt_in_and_covariance_diagonal(self):
        from dataclasses import replace
        from cpp_cpu.operators import onebody_tower_operators
        from cpp_cpu.wrapper import summarize_plan_correlators
        from so5_sphere_qmc.correlators import summarize_correlators
        rng = np.random.default_rng(92)
        taus = np.arange(21) * .04
        specs = onebody_tower_operators(4)
        curves = {op.name: np.exp(-(1. + i*.2 + rng.normal(0, .003, 12))[:, None]*taus)
                  for i, op in enumerate(specs)}
        data = dict(n=4, theta=4., dt=.04, slices=100, taus=taus,
                    singlet_labels=[], means_2pt=curves)
        for summarize in (lambda **kw: summarize_correlators(data, **kw),
                          lambda **kw: summarize_plan_correlators(data, specs, **kw)):
            default = summarize()
            explicit = summarize(return_jackknife=False)
            np.testing.assert_equal(default, explicit)
            exported = summarize(return_jackknife=True)
            jk = exported.pop('gap_jackknife')
            np.testing.assert_equal(default, exported)
            reps = np.asarray(jk['replicates'])
            self.assertTrue(jk['channels'])
            covariance = (len(reps)-1) / len(reps) * (reps-reps.mean(0)).T @ (reps-reps.mean(0))
            expected = [default['channels'][k]['gap_se']**2 for k in jk['channels']]
            np.testing.assert_allclose(np.diag(covariance), expected, rtol=1e-12, atol=1e-30)
        altered = [replace(specs[0], avg_spatial=False)]
        renamed = summarize_plan_correlators(data, altered, return_jackknife=True)
        self.assertEqual(renamed['gap_jackknife']['channels'], [specs[0].name])

    def test_pair_alias_jackknives_are_renamed_and_paired(self):
        from cpp_cpu.operators import PairSingletBlock
        from cpp_cpu.wrapper import summarize_plan_correlators
        taus = np.arange(21) * .04
        curves = np.exp(-(1. + np.arange(8)*.001)[:, None]*taus)[:, :, None, None]
        zeros = np.zeros((8, len(taus), 1))
        data = dict(n=4, theta=4., dt=.04, slices=100, taus=taus,
                    singlet_labels=['a'], means_2pt={'renamed': curves, 'alias': curves},
                    means_1pt_t2={'renamed': zeros, 'alias': zeros},
                    means_1pt_t1={'renamed': zeros, 'alias': zeros})
        result = summarize_plan_correlators(data, [PairSingletBlock('renamed'), PairSingletBlock('alias')],
                                            return_jackknife=True)
        jk = result['gap_jackknife']
        self.assertIn('renamed', jk['channels'])
        self.assertIn('alias', jk['channels'])
        self.assertNotIn('singlet_S', jk['channels'])
        np.testing.assert_equal(np.array(jk['replicates'])[:, jk['channels'].index('renamed')],
                                np.array(jk['replicates'])[:, jk['channels'].index('alias')])


if __name__ == '__main__':
    unittest.main()
