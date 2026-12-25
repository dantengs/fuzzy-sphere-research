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


REAL_TIMES, REAL_COUNTS = audit.TIMES, audit.COUNTS


def diagonal(a):
    if np.max(abs(a-np.diag(np.diag(a)))) > 1e-15:
        raise AssertionError('diagonal fixtures only')
    return np.diag(a)


def diagonal_stub(a):
    values = diagonal(a)
    order = np.argsort(values)
    return values[order], np.eye(len(a))[:, order]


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
        # Disposable custodian stand-in, never an execution receipt.
        self.att['registered_execution_sha256'] = 'd'*64
        self.att['frozen_ed_bundle_sha256'] = 'c'*64
        self.att['formal_ed'] = dict(verified=True, mapping_reviewed=True,
                                     package='FuzzifiED.jl', version='2.0.1',
                                     contract_sha256=audit.CONTRACT_SHA256,
                                     manifest='b'*64, bundle_sha256='c'*64,
                                     execution_sha256='d'*64)
        for context in (
            patch.multiple(np.linalg, eigvalsh=lambda a: np.sort(diagonal(a)), eigh=diagonal_stub),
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

        if role == 'ed' and 'formal_ed' in self.att:
            self.att['formal_ed']['inventory_sha256'] = hashlib.sha256(
                encode(self.att['ed']['files'])).hexdigest()

    def inspect(self):
        result = audit.assess(self.keys['mc'], self.keys['ed'], self.att)
        self.assertEqual(result['status'], 'inconclusive')
        self.assertIn('rows', result)
        encode(result)
        return result

    def certification(self):
        # Nonphysical diagonal arrays. No physical model, RNG or eigensolver.
        from copy import deepcopy
        from transport import decode
        levels = [41., 44., 47., 51.]
        def split(values):
            return {'L0+': list(values[:2]), 'L0-': [values[2]], 'L1-': [values[3]]}

        roots = split(levels)
        finite = []
        for t in (.02, .04):
            weights = np.exp(-t*np.array(levels))
            finite.append(dict(beta=t, metric={k: sorted(v) for k, v in split(weights).items()}, roots=deepcopy(roots),
                               G=np.diag(weights), K=np.diag(weights*levels)))
        names = ('hermiticity commutators orthonormality projection completeness '
                 'eigenpairs imaginary exponential spectral').split()
        self.ed = dict(spectra=roots, matrices=dict(H0=np.diag(levels),
                       projected=deepcopy(roots), finite=finite),
                       diagnostics=dict(dimension=6, failures=[], residuals=dict.fromkeys(names, 0),
                                        multiplicities={'L0+': 2, 'L0-': 1, 'L1+': 0, 'L1-': 3}))
        self.pred = []
        for i in range(4):
            f = finite[i//2]
            sectors = {}
            axes = []
            for label, values in roots.items():
                n = len(values)
                axes.extend(f'{label}/{j}' for j in range(n))
                sectors[label] = dict(energies=list(values), metric=f['metric'][label],
                                      missing=0, unstable=False, unresolved=[False]*(n-1),
                                      residual=0, se=[.01]*n, bias=[0]*n, chain_se=[.01]*n)
            self.pred.append(dict(identity=tag('a'*64, i), sectors=sectors, axes=axes,
                                  cov=np.eye(4)*.0001, matrix_cov=np.eye(32)*1e-6,
                                  phase=[1]*4, denominator=[1]*4, mean=np.stack((f['G'], f['K']))))

        def run(status):
            for name, data in self.ed.items():
                self.put('ed', name, data)
            for i, p in enumerate(self.pred):
                self.put('mc', f'prediction-{i}', p)
            with patch.multiple(audit, TIMES=REAL_TIMES, COUNTS=REAL_COUNTS), patch.object(
                    evidence, 'analyze', lambda raw, mass, run, i: self.pred[i]):
                # Substitute only the final POSIX directory-sync writer on Windows.
                import os
                from contextlib import nullcontext
                def portable_save(folder, name, key, value):
                    (folder/(name+'.box')).write_bytes(key.encrypt(encode(value)))
                writer = patch.object(audit, 'save', portable_save) if os.name == 'nt' else nullcontext()
                key = Fernet(Fernet.generate_key())
                with TemporaryDirectory(dir=self.root) as parent, writer:
                    target = Path(parent)/'private'
                    audit.audit_once(target, self.keys['mc'], self.keys['ed'], key, self.att)
                    result = decode(key.decrypt((target/'audit.box').read_bytes()))
            self.assertEqual(result['status'], status, result.get('error'))
            return result
        return run

    def test_complete_certification(self):
        run = self.certification()
        report = run('passed')
        self.assertEqual(len(report['rows']), 4)
        self.assertEqual(len(report['matrix_checks']), 8)
        for row in report['rows']:
            self.assertEqual(len(row['deterministic']), 4)
            self.assertEqual(len(row['grids']), 4)
            self.assertEqual(len(row['changes']), 3)
            self.assertTrue(all(g['passed'] for g in row['grids']+row['changes']))
        self.put('ed', 'failure', {})
        run('inconclusive')

    def test_direct_agreement_positive(self):
        run = self.certification()
        # Nonzero differences inside the direct tolerance must still certify.
        self.ed['spectra']['L0+'][0] += 8e-11
        report = run('passed')
        self.assertTrue(all(g['identical'] for g in report['mc_coverage']['grids']))
        deltas = report['rows'][0]['deterministic']
        for section in ('projected', 'finite-0', 'finite-1'):
            self.assertTrue(0 < abs(deltas[section]) <= 1e-10)

    def contradictory_section(self, section):
        run = self.certification()
        m = self.ed['matrices']
        sections = {'projected': m['projected'], 'finite-0': m['finite'][0]['roots'],
                    'finite-1': m['finite'][1]['roots']}
        self.ed['spectra']['L0+'][0] += 8e-11
        sections[section]['L0+'][0] -= 8e-11
        report = run('inconclusive')
        self.assertIn('in check_ed', report['error'])
        self.assertEqual(len(report['rows']), 4)
        self.assertTrue(all(g['identical'] for g in report['mc_coverage']['grids']))
        discrepancies = [(row['label'], row['index'], name) for row in report['rows']
                         for name, delta in row['deterministic'].items() if abs(delta) > 1e-10]
        self.assertEqual(discrepancies, [('L0+', 0, section)])

    def test_direct_projected_disagreement(self):
        self.contradictory_section('projected')

    def test_direct_first_finite_disagreement(self):
        self.contradictory_section('finite-0')

    def test_direct_second_finite_disagreement(self):
        self.contradictory_section('finite-1')

    def test_stream_namespace_without_sampling(self):
        from spectrum import identity
        streams = [tuple(seed) for i in range(4) for seed in identity('dummy', i)['streams']]
        self.assertEqual(streams, [(2026122505, i, j) for i in range(4) for j in range(8)])

    def test_wire_rejections(self):
        from copy import deepcopy
        from transport import decode
        with self.assertRaises(ValueError):
            decode(b'{"L1+":0,"L1+":0}')
        run = self.certification()
        original = deepcopy(self.ed)
        cases = [
            ('diagnostics.dimension', 6.), ('diagnostics.dimension', 5),
            ('diagnostics.failures', ['dummy']), ('diagnostics.residuals.spectral', 1.),
            ('matrices.H0.0.2', 1.), ('matrices.finite.0.beta', .04),
            ('matrices.finite.0.G.0.0', 2.), ('matrices.finite.1.K.0.0', 0.),
            ('matrices.finite.0.metric.L0-', [2]), ('matrices.finite.1.roots.L1-', []),
            ('matrices.projected.L0+', [44, 41]), ('spectra.L1-', [88]),
            ('spectra.L1+', []), ('spectra.L0+', None)]
        cases.extend(('diagnostics.multiplicities.'+k, v) for k, v in [
            ('L1+', None), ('L0-', None), ('L2+', 0), ('L1+', False), ('L1+', 0.),
            ('L0-', True), ('L0-', '1'), ('L1-', -1), ('L1+', 1), ('L1-', 1)])
        for path, value in cases:
            with self.subTest(path=path, value=value):
                self.ed = deepcopy(original)
                obj = self.ed
                for part in path.split('.'):
                    parent, key = obj, int(part) if part.isdigit() else part
                    obj = parent.get(key) if isinstance(parent, dict) else parent[key]
                if value is None:
                    del parent[key]
                else:
                    parent[key] = value
                result = run('inconclusive')
                self.assertIn('in check_ed', result['error'])

    def test_aggregate_rejections(self):
        run = self.certification()
        p = self.pred[0]
        s = p['sectors']['L0+']
        for obj, key, bad, status in [
                (p, 'phase', [0]*4, 'failed'), (p, 'denominator', [0]*4, 'failed'),
                (p, 'mean', np.zeros((2, 4, 4)), 'failed'),
                (p, 'matrix_cov', np.eye(32), 'failed'),
                (p, 'cov', np.eye(4), 'inconclusive'),
                (p, 'axes', [], 'inconclusive'),
                (s, 'bias', [1, 0], 'failed'), (s, 'chain_se', [1, 0], 'failed'),
                (s, 'residual', 1., 'failed'), (s, 'unresolved', [True], 'inconclusive'),
                (s, 'energies', [42., 44.], 'failed')]:
            with self.subTest(key=key):
                old, obj[key] = obj[key], bad
                run(status)
                obj[key] = old
        s['energies'][0] += .04
        self.pred[1]['sectors']['L0+']['energies'][0] -= .04
        row = run('failed')['rows'][0]
        self.assertTrue(all(g['passed'] for g in row['grids']))
        self.assertFalse(row['changes'][0]['passed'])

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
                                      phase=[1]*4, denominator=[1]*4) for _ in range(4)],
                    attestation=self.att,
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

    def test_joint_deletion_replay(self):
        """Real block analysis with artificial diagonal data and analytic stubs."""
        import spectrum
        from transport import decode
        self.certification()
        for name, data in self.ed.items():
            self.put('ed', name, data)
        run = self.att['mc']['manifest']
        with patch.multiple(audit, TIMES=REAL_TIMES, COUNTS=REAL_COUNTS), patch.multiple(
                spectrum, CHAINS=2, BLOCKS=4), patch.multiple(
                evidence, CHAINS=2, BLOCKS=4, identity=spectrum.identity, analyze=spectrum.analyze):
            for i, p in enumerate(self.pred):
                raw = np.tile(p['mean'], (2, 4, 1, 1, 1)).astype(complex)
                mass = raw[:, :, 0].real.diagonal(axis1=-2, axis2=-1).copy()
                meta = spectrum.identity(run, i)
                for j in range(2):
                    for b in range(4):
                        k = 2*j+b//2
                        raw[j, b, 1, k, k] += (-1)**b*.002
                        x = raw[j, b]
                        self.put('mc', f'block-{i}-{j}-{b}', dict(
                            identity=meta, chain=j, block=b, real=x.real, imag=x.imag, mass=mass[j,b]))
                self.put('mc', f'prediction-{i}', spectrum.analyze(raw, mass, run, i))

            def assess():
                return decode(encode(audit.assess(self.keys['mc'], self.keys['ed'], self.att)))

            result = assess()
            self.assertFalse(result['mc_coverage']['invalid'], result.get('error'))
            self.assertEqual(result['status'], 'passed', result.get('error'))
            self.assertEqual(len(result['rows']), 4)
            self.assertTrue(all(g['identical'] for g in result['mc_coverage']['grids']))
            self.assertEqual(result['predictions'][0]['axes'][-1], 'L1-/0')
            # Stream-only rank loss while the central average stays full rank.
            raw[0, :, 0, 3, 3] = 0
            for b in range(4):
                x = raw[0, b]
                self.put('mc', f'block-3-0-{b}', dict(identity=meta, chain=0, block=b,
                         real=x.real, imag=x.imag, mass=mass[0,b]))
            self.put('mc', 'prediction-3', spectrum.analyze(raw, mass, run, 3))
            failed = assess()
            self.assertEqual(failed['status'], 'inconclusive')
            self.assertFalse(failed['mc_coverage']['invalid'])
            self.assertTrue(failed['mc_coverage']['grids'][3]['identical'])
            self.assertIn('value', failed['rows'][-1]['grids'][3])
            self.assertIn('uncertainty_issue', failed['rows'][-1]['grids'][3])
            self.assertEqual(len(failed['predictions'][3]['cov']), 3)

    def test_cross_sector_covariance(self):
        import spectrum
        raw = np.tile(np.stack([np.eye(4), np.diag(np.arange(4))]), (2, 2, 1, 1, 1)).astype(complex)
        noise = np.array([[.001, -.001], [.002, -.002]])
        raw[:, :, 1, 0, 0] += noise
        raw[:, :, 1, 3, 3] -= 2*noise
        with patch.multiple(spectrum, CHAINS=2, BLOCKS=2):
            result = spectrum.analyze(raw, np.ones((2, 2, 4)), 'stub', 0)
        expected = -2*np.var(noise, ddof=1)/4
        self.assertAlmostEqual(result['cov'][0, 3], expected, places=14)
        self.assertAlmostEqual(result['matrix_cov'][16, 31], expected, places=14)

    def test_axis_permutation(self):
        run = self.certification()
        self.pred[0]['axes'].reverse()
        result = run('inconclusive')
        self.assertIn('analysis-0', result['mc_coverage']['invalid'])

    def test_absolute_and_direct_targets(self):
        for case in ('K.absolute','L0-.roots-H0','L0-.metric-G*','G.hermitian','K.hermitian'):
            with self.subTest(case=case):
                run = self.certification()
                m = self.ed['matrices']
                f = m['finite'][0]
                if case == 'K.absolute':
                    f['G'][2,2] += 8e-11
                    f['metric']['L0-'][0] += 8e-11
                    f['K'][2,2] = m['H0'][2,2]*f['G'][2,2]
                elif case == 'L0-.roots-H0':
                    self.ed['spectra']['L0-'][0] += 7e-11
                    f['K'][2,2] += 7e-11*f['G'][2,2]
                    f['roots']['L0-'][0] += 1.4e-10
                elif case == 'L0-.metric-G*':
                    f['G'][2,2] += 7e-11
                    f['metric']['L0-'][0] += 1.4e-10
                else:
                    f[case[0]][0,2] += 8e-11
                result = run('inconclusive')
                checks = result['ed_checks']
                self.assertEqual(checks['finite-0.'+case], 'failed')
                self.assertEqual(checks['finite-1.L1-.pencil-H0'], 'passed')
                self.assertEqual(len(result['rows']), 4)

    def test_asymmetric_lower_triangle_full_audit(self):
        run = self.certification()
        m = self.ed['matrices']
        h = m['H0']
        h[2,0], h[0,2] = 1.2e-10, 7e-11
        # Analytic rotation for the synthetic lower-triangle completion.
        theta = .5*np.arctan2(2*h[2,0], h[2,2]-h[0,0])
        c, s = np.cos(theta), np.sin(theta)
        v = np.eye(4)
        v[np.ix_([0,2],[0,2])] = [[c,s],[-s,c]]
        e = h.diagonal().copy()
        e[0] -= h[2,0]*np.tan(theta)
        e[2] += h[2,0]*np.tan(theta)
        for f in m['finite']:
            weights = np.exp(-f['beta']*e)
            f['G'] = (v*weights)@v.T
            f['K'] = (v*(e*weights))@v.T
        def synthetic(a):
            return (e,v) if a.shape == h.shape else diagonal_stub(a)
        with patch.object(np.linalg,'eigh',synthetic):
            result = run('inconclusive')
        checks = result['ed_checks']
        for key in ('H0.hermitian','H0.blocks','H0.singletons'):
            self.assertEqual(checks[key],'passed')
        self.assertEqual(checks['H0.off_sector'],'failed')
        self.assertIn('unattempted',checks['H0.decomposition'])
        self.assertEqual(len(result['rows']),4)

    def test_every_off_sector_coordinate_and_combined_norm(self):
        self.certification()
        m = self.ed['matrices']
        h = m['H0']
        def checks():
            return evidence.inspect_ed(self.ed['spectra'],m,self.ed['diagnostics'])
        groups = [0,0,1,2]
        coords = [(i,j) for i,j in np.ndindex(4,4) if groups[i] != groups[j]]
        self.assertEqual(len(coords),10)
        for i,j in coords:
            with self.subTest(i=i,j=j):
                h[i,j] = 1.2e-10
                self.assertEqual(checks()['H0.off_sector'],'failed')
                h[i,j] = 0
        for i,j in coords:
            h[i,j] = 4e-11
        log = checks()
        self.assertEqual(log['H0.hermitian'],'passed')
        self.assertEqual(log['H0.blocks'],'passed')
        self.assertEqual(log['H0.off_sector'],'failed')
        for i,j in coords:
            h[i,j] = 2e-11
        self.assertEqual(checks()['H0.off_sector'],'passed')

    def test_independent_replicates_after_exception(self):
        import spectrum
        raw = np.tile(np.stack([np.eye(4),np.diag(np.arange(4))]),(8,64,1,1,1)).astype(complex)
        original = spectrum.solve
        for index in (0,1,2):
            count = 0
            def fail_once(m):
                nonlocal count
                count += 1
                if count == index+1:
                    raise np.linalg.LinAlgError()
                return original(m)
            with patch.object(spectrum,'solve',fail_once):
                p = spectrum.analyze(raw,np.ones((8,64,4)),'dummy',0)
            s = p['sectors']['L0+']
            self.assertTrue(s['unstable'])
            self.assertEqual(len(s['replicates']),520)
            self.assertEqual(len(s['unsupported']),1)
            self.assertEqual('se' in s['descriptive'],index != 2)
            self.assertEqual('chain_se' in s['descriptive'],index != 1)
            self.assertEqual(len(p['axes']),2)
            self.assertEqual(len(p['descriptive_axes']),2 if index==2 else 4)
            expected = ['L0+/0','L0+/1','L0-/0','L1-/0']
            info = audit.root_correlations(p,expected,descriptive=True)
            absent = expected[:2] if index == 2 else []
            self.assertEqual(info['unsupported'],absent)
            self.assertEqual(list(info['missing_covariance_axes']),absent)
            for axis in absent:
                self.assertEqual(info['missing_correlation_axes'][axis],
                                 {'delete-0-0':'LinAlgError'})
            self.assertEqual(info['missing_correlation_axes']['L1-/0'],'zero variance')

    def test_malformed_locked_only_and_missing_targets(self):
        (self.root/'mc'/'block-0-0-0.box').unlink()
        self.put('mc','prediction-0',dict(identity=tag('a'*64,0),sectors={'dummy':None},
                                          axes=[{}],mean=False,matrix_cov='broken'))
        self.put('ed','matrices',{'H0':None,'finite':[None,{'beta':{}}]})
        r = self.inspect()
        self.assertEqual(r['mc_coverage']['grids'][0]['source'],'locked-only')
        self.assertIn('se',r['matrix_checks'][2])
        self.assertIn('reason',r['grid_checks'][0]['root_correlation'])
        self.assertIn('unattempted',r['ed_checks']['finite-1.K.absolute'])
        self.assertGreater(len(r['exceptions']['ed_checks']),5)
        corr = audit.correlations([[0,0],[0,1]],['x','y'])
        self.assertEqual(corr['undefined'],['x'])
        self.assertEqual(corr['values'],[[None,None],[None,1.]])

    def test_external_provenance_required(self):
        run = self.certification()
        proof = self.att['formal_ed']
        for key, bad in [('package','Python ED'),('verified',1),('version','auxiliary'),
                         ('mapping_reviewed',False),('manifest','f'*64),
                         ('contract_sha256','e'*64),('bundle_sha256','0'*64),
                         ('execution_sha256','f'*64)]:
            with self.subTest(key=key), patch.dict(proof,{key:bad}):
                report = run('inconclusive')
                self.assertEqual(report['gates']['formal_ed'],'failed')
                self.assertEqual(len(report['rows']),4)
        with patch.dict(proof,inventory_sha256='0'*64):
            self.assertFalse(audit.formal_reference(self.att))
        del self.att['formal_ed']
        self.assertIn('formal_ed',run('inconclusive')['exceptions']['gates'])

    def test_completed_only(self):
        env = self.writer_failure('finite_1')
        env['partial'] = {'finite_1':dict(metric={'dummy':[1,1]}, roots={'dummy':[8,28]})}
        self.put('ed','failure',env)
        r = self.inspect()
        self.assertNotIn('roots', r['matrices']['finite'][1])
        self.assertEqual(r['ed_coverage']['failed']['failure'],env)
        del env['completed']['projected']
        self.put('ed','failure',env)
        r = self.inspect()
        self.assertIn('missing stage projected',r['ed_conflicts'])
        self.assertNotIn('finite',r['matrices'])

    def test_contract_and_namespace(self):
        from spectrum import identity
        root = Path(__file__).parent
        data = (root/'CONTRACT.md').read_bytes()
        self.assertEqual(data,(root/'REFERENCE.md').read_bytes())
        self.assertEqual(hashlib.sha256(data).hexdigest(),audit.CONTRACT_SHA256)
        for i in range(4):
            meta = identity('stub',i)
            self.assertEqual(meta['version'],'ising-af-gk-v3-r1')
            for seed in meta['streams']:
                self.assertNotIn(seed[0],(2026122057,2026122202,2026122303,2026122404,63009411,7301,69396,81573))

    def test_random_nonphysical_joint_errors(self):
        # Unrelated diagonal arrays. The only random numbers are fixture noise.
        import spectrum
        z = np.random.default_rng(81573).normal(size=(8,64,3))
        noise = .001*np.concatenate((z, z[:,:,:1]-2*z[:,:,1:2]), axis=2)
        raw = np.tile(np.stack([np.eye(4),np.diag([10.,20.,30.,40.])]),
                      (8,64,1,1,1)).astype(complex)
        idx = np.arange(4)
        raw[:,:,1,idx,idx] += noise
        p = spectrum.analyze(raw,np.ones((8,64,4)), 'synthetic', 0)
        centered = noise.reshape(-1,4)-noise.mean(axis=(0,1))
        expected = centered.T@centered/(512*511)
        np.testing.assert_allclose(p['cov'],expected,rtol=1e-8,atol=1e-16)
        np.testing.assert_allclose(p['descriptive_cov'],expected,rtol=1e-8,atol=1e-16)
        estimated = np.concatenate([p['sectors'][k]['chain_se'] for k in REAL_COUNTS])
        np.testing.assert_allclose(estimated,noise.mean(axis=1).std(axis=0,ddof=1)/np.sqrt(8),
                                   rtol=1e-8,atol=1e-14)

    def test_storage_failure_is_never_success(self):
        with patch.object(audit, 'save', side_effect=OSError('synthetic')):
            with self.assertRaises(OSError):
                audit.audit_once(self.root/'out', self.keys['mc'], self.keys['ed'],
                                 Fernet(Fernet.generate_key()), self.att)


if __name__ == '__main__':
    main()
