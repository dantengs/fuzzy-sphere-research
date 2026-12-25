"""SYNTHETIC ONLY. Fake grids and replay. No Hamiltonian or model evaluation."""
import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase, main
from unittest.mock import patch
from cryptography.fernet import Fernet
import numpy as np

import audit
import evidence
from transport import encode


def tag(run, i):
    return dict(run=run, dummy=i)


def dummy_prediction(i):
    return dict(identity=tag('a'*64, i),
                sectors={'dummy': dict(metric=[1, 1], energies=[10+i, 30+i],
                                       missing=0, unstable=True)},
                axes=[], matrix_cov=np.eye(32).tolist(), mean=np.ones((2, 4, 4)).tolist())


class SyntheticCustody(TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name).resolve()
        self.keys = {role: Fernet(Fernet.generate_key()) for role in ('mc', 'ed')}
        self.att = dict.fromkeys(('reviewed', 'attempts_reconciled', 'authorized',
                                  'locks_verified', 'scheduler_success', 'independent',
                                  'origins_verified'), True)
        for role, ch in [('mc', 'a'), ('ed', 'b')]:
            path = self.root/role
            path.mkdir()
            self.att[role] = dict(manifest=ch*64, files={}, folder=str(path), origins=['stub'])
        for context in (
            patch.multiple(evidence, CHAINS=1, BLOCKS=2, GRID=range(4), identity=tag,
                           analyze=lambda raw, mass, run, i: dummy_prediction(i)),
            patch.multiple(audit, COUNTS={'dummy': 2}, TIMES=[7, 7, 9, 9])):
            context.start()
            self.addCleanup(context.stop)
        self.put('mc', 'environment', dict(run='a'*64, origins=['stub']))
        self.put('mc', 'complete', dict(run='a'*64))
        for i in range(4):
            for b in range(2):
                self.put('mc', f'block-{i}-0-{b}', self.block(i, b))
            self.put('mc', f'prediction-{i}', dummy_prediction(i))
        self.put('ed', 'spectra', {'dummy': [9, 29]})
        self.put('ed', 'diagnostics', {'failures': ['synthetic']})
        self.m = dict(projected={'dummy': [11, 31]}, finite=[
            dict(beta=t, metric={'dummy': [1, 1]}, roots={'dummy': [8, 28]},
                 G=np.zeros((4, 4)).tolist(), K=np.zeros((4, 4)).tolist()) for t in (9, 7)])
        self.put('ed', 'matrices', self.m)

    def block(self, i, b):
        return dict(identity=tag('a'*64, i), chain=0, block=b,
                    real=np.ones((2, 4, 4)).tolist(), imag=np.zeros((2, 4, 4)).tolist(),
                    mass=[2]*4)

    def put(self, role, name, obj):
        data = self.keys[role].encrypt(encode(obj))
        file = self.root/role/(name+'.box')
        file.write_bytes(data)
        self.att[role]['files'][file.name] = hashlib.sha256(data).hexdigest()

    def inspect(self):
        result = audit.assess(self.keys['mc'], self.keys['ed'], self.att)
        self.assertEqual(result['status'], 'inconclusive')
        self.assertIn('rows', result)
        encode(result)
        return result

    def test_crash_between_blocks_and_lock(self):
        self.att['scheduler_success'] = False
        for name in ['prediction-0', 'complete', 'block-1-0-1', 'prediction-1']:
            (self.root/'mc'/(name+'.box')).unlink()
        self.put('mc', 'failure', {'stage': 'dummy'})
        r = self.inspect()
        d = r['mc_coverage']
        self.assertEqual(d['grids'][0]['source'], 'recovered')
        self.assertFalse(r['predictions'][1])
        self.assertEqual(d['failed']['failure']['stage'], 'dummy')
        self.assertIn('full', r['rows'][0]['grids'][0]['deltas'])
        self.assertFalse(evidence.intact(d))

    def test_quarantine_and_identity(self):
        (self.root/'mc'/'block-0-0-1.box').write_bytes(b'damaged')
        self.put('mc', 'block-1-0-1', self.block(1, 0))
        self.put('mc', 'block-2-0-0', dict(self.block(2, 0), mass=[0]*4))
        self.put('mc', 'prediction-3', dummy_prediction(1))
        (self.root/'ed'/'other.box').write_bytes(b'unknown')
        r = self.inspect()
        d = r['mc_coverage']
        self.assertIn('block-0-0-1.box', d['quarantined'])
        self.assertIn('block-1-0-1', d['invalid'])
        self.assertIn('block-2-0-0', d['invalid'])
        self.assertFalse(d['grids'][3]['identical'])
        self.assertEqual(d['grids'][3]['source'], 'recovered')
        self.assertIn('other.box', r['ed_coverage']['unexpected'])
        self.assertFalse(evidence.intact(d))

    def test_independent_deltas_and_union(self):
        self.m['finite'][1]['roots'] = {'dummy': [8], 'extra': [20, 21, 22]}
        self.m['projected']['other'] = [40]
        self.put('ed', 'matrices', self.m)
        r = self.inspect()
        self.assertEqual(len(r['rows']), 6)
        row = r['rows'][0]
        self.assertEqual(row['grids'][0]['deltas'], {'full': 1, 'projected': -1})
        self.assertEqual(row['grids'][2]['deltas']['finite-0'], 4)
        self.assertEqual(row['changes'][0]['delta'], -1)
        self.assertTrue(all('delta' in c for c in r['matrix_checks']))

    def test_groups_missing_beta_and_bad_matrix(self):
        self.m['finite'].pop()
        self.m['finite'][0]['roots']['dummy'] = [8, 8]
        self.m['finite'][0].pop('G')
        self.m['projected']['dummy'] = [5, 5]
        self.put('ed', 'matrices', self.m)
        r = self.inspect()
        for k in ('projected', 'finite-0'):
            self.assertEqual(r['coverage']['dummy']['targets'][k]['groups'], [[0, 1]])
        self.assertIn('delta', r['matrix_checks'][5])
        self.assertNotIn('delta', r['matrix_checks'][4])
        self.assertIn('full', r['rows'][0]['grids'][0]['deltas'])

    def test_extra_ordinal_in_existing_label(self):
        self.m['projected']['dummy'].append(50)
        self.put('ed', 'matrices', self.m)
        r = self.inspect()
        self.assertEqual(len(r['rows']), 3)
        self.assertIn('full', r['rows'][0]['grids'][0]['deltas'])
        self.assertFalse(r['rows'][2]['grids'][0]['deltas'])

    def test_duplicate_beta_and_missing_full(self):
        self.m['finite'][0]['beta'] = 7
        self.put('ed', 'matrices', self.m)
        (self.root/'ed'/'spectra.box').unlink()
        r = self.inspect()
        self.assertEqual(r['missing_or_ambiguous_beta'], [7, 9])
        self.assertEqual(r['rows'][0]['grids'][0]['deltas'], {'projected': -1})
        self.assertIn('delta', r['rows'][0]['changes'][1])

    def writer_failure(self, stage):
        # Independent wire fixture, including the two checkpoints per time.
        from copy import deepcopy
        phases = ('key_read crypto_import key_init destination reference_import '
                  'spectra unsplit H0 projected finite_0_matrices finite_0 '
                  'finite_1_matrices finite_1 diagnostics assemble seal_spectra '
                  'seal_matrices seal_diagnostics').split()
        stop = phases.index(stage)
        checks = dict(residuals={}, failures=[])
        meta = dict(dimension=2, multiplicities={'dummy': 2})
        done = dict(spectra=dict(spectra={'dummy': [9, 29]}, **meta),
                    unsplit=checks, H0=np.eye(4).tolist(), projected=self.m['projected'])
        for i, t in enumerate((7, 9)):
            f = next(x for x in self.m['finite'] if x['beta'] == t)
            done[f'finite_{i}_matrices'] = deepcopy({k: f[k] for k in ('beta', 'G', 'K')})
            done[f'finite_{i}'] = deepcopy(f)
        done['diagnostics'] = dict(**meta, **checks)
        sealed = []
        for name in ('spectra', 'matrices', 'diagnostics'):
            if phases.index('seal_'+name) < stop:
                sealed.append(name)
            else:
                (self.root/'ed'/(name+'.box')).unlink()
                self.att['ed']['files'].pop(name+'.box')
        env = dict(eligible=False, failed=stage, unattempted=phases[stop+1:],
                   completed={k: v for k, v in done.items() if phases.index(k) < stop},
                   checks=checks, exception={'category': 'synthetic'}, sealed=sealed)
        self.put('ed', 'failure', env)
        return env

    def test_late_pencil_failure(self):
        env = self.writer_failure('finite_1')
        r = self.inspect()
        self.assertEqual(r['ed_coverage']['failed']['failure'], env)
        self.assertEqual(r['ed_conflicts'], [])
        self.assertEqual(r['ed_spectrum_metadata']['dimension'], 2)
        self.assertNotIn('diagnostics', r)
        self.assertEqual(r['matrices']['H0'], env['completed']['H0'])
        self.assertEqual(len(r['matrices']['finite']), 2)
        self.assertNotIn('roots', r['matrices']['finite'][1])
        self.assertTrue(r['ed_sources']['matrices']['finite-1'].endswith('finite_1_matrices'))
        self.assertTrue(all('delta' in c for c in r['matrix_checks']))
        for row in r['rows']:
            for i, g in enumerate(row['grids']):
                self.assertEqual(g['deltas']['full'], 1+i)
                self.assertEqual(g['deltas']['projected'], i-1)
                if i < 2:
                    self.assertEqual(g['deltas']['finite-0'], i+2)
                else:
                    self.assertNotIn('finite-1', g['deltas'])
                    self.assertIn('matrix-only', g['target_reasons']['finite'])

    def test_normal_output_write_failure(self):
        env = self.writer_failure('seal_matrices')
        env['completed']['spectra']['spectra']['dummy'] = [1, 2]
        env['completed']['finite_0_matrices']['K'][0][0] = 77
        self.put('ed', 'failure', env)
        r = self.inspect()
        self.assertEqual(r['ed_sources']['spectra'], 'spectra.box')
        self.assertIn('finite_0 checkpoint differs for K', r['ed_conflicts'])
        self.assertTrue(any('spectra.box' in c for c in r['ed_conflicts']))
        self.assertIn('diagnostics', r['partial_sections'])
        self.assertTrue(all('delta' in c for c in r['matrix_checks']))
        for row in r['rows']:
            for i, g in enumerate(row['grids']):
                self.assertEqual(g['deltas'], {'full': i+1, 'projected': i-1,
                                               f'finite-{i//2}': i+2})

    def test_normal_matrices_win_after_diagnostics_write_failure(self):
        self.m['finite'].reverse()
        self.m['H0'] = np.eye(4).tolist()
        self.put('ed', 'matrices', self.m)
        env = self.writer_failure('seal_diagnostics')
        env['completed']['finite_0']['roots']['dummy'] = [1, 2]
        self.put('ed', 'failure', env)
        with patch.object(audit, 'check_ed') as certificate:
            r = self.inspect()
            certificate.assert_not_called()
        self.assertEqual(r['ed_sources']['matrices'], 'matrices.box')
        self.assertEqual(r['partial_sections'], ['diagnostics'])
        self.assertEqual(r['matrices'], self.m)
        self.assertIn('matrices.box differs from completed finite', r['ed_conflicts'])
        self.assertEqual(r['rows'][0]['grids'][0]['deltas']['finite-0'], 2)

    def test_stage_and_beta_conflicts(self):
        env = self.writer_failure('finite_1')
        env['completed']['finite_0']['beta'] = 9
        env['completed']['finite_1'] = self.m['finite'][0]
        env['completed']['finite_1_matrices']['roots'] = {'dummy': [1, 2]}
        self.put('ed', 'failure', env)
        r = self.inspect()
        self.assertIn('finite_0 beta mismatch', r['ed_conflicts'])
        self.assertIn('unexpected stage finite_1', r['ed_conflicts'])
        self.assertEqual([f['beta'] for f in r['matrices']['finite']], [7, 9])
        self.assertTrue(all('roots' not in f for f in r['matrices']['finite']))
        self.assertTrue(all('delta' in c for c in r['matrix_checks']))

    def test_failure_only_role(self):
        del self.att['mc']
        self.writer_failure('finite_0_matrices')
        r = self.inspect()
        self.assertEqual(r['rows'][0]['deterministic']['projected'], 2)
        self.assertTrue(r['mc_coverage']['unavailable'])
        self.assertTrue(r['rows'][0]['grids'][0]['target_reasons']['finite'])

    def test_unauthenticated_failure(self):
        self.writer_failure('seal_spectra')
        self.att['ed']['files']['failure.box'] = '0'*64
        r = self.inspect()
        self.assertIn('failure.box', r['ed_coverage']['quarantined'])
        self.assertFalse(r['partial_sections'])
        self.assertNotIn('spectra', r)


    def test_unavailable_role(self):
        del self.att['ed']
        r = self.inspect()
        self.assertTrue(r['ed_coverage']['unavailable'])
        self.assertEqual(r['rows'][0]['changes'][0]['delta'], -1)

    def test_eligibility_veto_with_otherwise_passing_stub(self):
        # Stub ED checks and all local test flags to isolate the global veto.
        stub = dict(status='inconclusive', spectra={}, matrices={}, diagnostics={},
                    rows=[dict(grids=[dict(passed=True)], changes=[])],
                    matrix_checks=[dict(passed=True)], coverage={},
                    predictions=[dict(axes=['a', 'b', 'c', 'd'], sectors={},
                                      phase=[1], denominator=[1]) for _ in range(4)],
                    attestation=dict(scheduler_success=True),
                    mc_coverage=dict(grids=[dict(source='verified') for _ in range(4)]),
                    ed_coverage=dict(invalid={}))
        with patch.object(audit, 'check_ed'):
            audit.decide(stub)
            self.assertEqual(stub['status'], 'passed')
            for field, bad in (
                ('attestation', dict(scheduler_success=False)),
                ('mc_coverage', dict(grids=[dict(source='recovered')])),
                ('ed_coverage', dict(failed={'failure': {}})),
                ('coverage', {'x': dict(targets={'finite-1': dict(groups=[[0, 1]])})})):
                attempt = dict(stub, status='inconclusive')
                attempt[field] = bad
                with self.assertRaises(ValueError):
                    audit.decide(attempt)
                self.assertEqual(attempt['status'], 'inconclusive')

    def test_storage_failure_is_never_success(self):
        with patch.object(audit, 'save', side_effect=OSError('synthetic')):
            with self.assertRaises(OSError):
                audit.audit_once(self.root/'out', self.keys['mc'], self.keys['ed'],
                                 Fernet(Fernet.generate_key()), self.att)


if __name__ == '__main__':
    main()
