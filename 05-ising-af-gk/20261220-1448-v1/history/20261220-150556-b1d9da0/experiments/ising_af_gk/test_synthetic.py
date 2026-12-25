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

    def test_failure_only_role(self):
        del self.att['mc']
        (self.root/'ed'/'spectra.box').unlink()
        self.put('ed', 'failure', {'partial': {'spectra': {'dummy': [9, 29]}}})
        r = self.inspect()
        self.assertEqual(r['partial_sections'], ['spectra'])
        self.assertEqual(r['rows'][0]['deterministic']['projected'], 2)
        self.assertTrue(r['mc_coverage']['unavailable'])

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
