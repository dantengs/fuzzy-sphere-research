"""Self-contained acceptance and score-precision tests. No Julia or SSH."""
import importlib.util
import itertools
import json
import math
from pathlib import Path
import sys
import tempfile
import unittest

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
from objective import objective
from score_bound import ENERGY_NAMES, score_error_bound, score_resolution

SPEC = importlib.util.spec_from_file_location('o5_fit_driver_review', HERE / 'fit_driver.py')
driver = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(driver)


def physical_energies():
    return dict(vacuum=.5, phi=.551, S=.667, T2=.612, J=.705, stress=.801,
                dphi=.650, dS=.764, dT2=.713, ddphi=.753)


class ScoreResolutionTests(unittest.TestCase):
    def test_bound_covers_all_signed_energy_perturbations(self):
        E = physical_energies()
        epsilon = 2e-5
        q = objective(E)["Q_protected"]
        bound = score_error_bound(E, epsilon)
        # All 1024 corners of independent energy intervals, refitting alpha each
        # time. This checks the profiled nonlinear objective, not a fixed scale.
        largest = 0.0
        for signs in itertools.product((-1, 1), repeat=len(ENERGY_NAMES)):
            perturbed = {k: E[k]+s*epsilon for k, s in zip(ENERGY_NAMES, signs)}
            shift = abs(objective(perturbed)["Q_protected"]-q)
            largest = max(largest, shift)
            self.assertLessEqual(shift, bound+1e-14)
        self.assertGreater(largest, 0)
        self.assertEqual(score_resolution(E, epsilon), 10*bound)

    def test_scale_covariance_and_common_energy_shift(self):
        E = physical_energies()
        b = score_error_bound(E, 1e-7)
        self.assertAlmostEqual(score_error_bound({k: 7*v+2 for k,v in E.items()}, 7e-7), b, places=15)
        self.assertEqual(score_error_bound(E, 0), 0)

    def test_rejects_invalid_or_unresolved_precision(self):
        E = physical_energies()
        for epsilon in (-1, float('nan'), float('inf'), True, '1e-7', 1):
            with self.subTest(epsilon=epsilon), self.assertRaises(ValueError):
                score_error_bound(E, epsilon)
        for bad in (float('nan'), float('inf'), True):
            altered = dict(E, phi=bad)
            with self.subTest(phi=bad), self.assertRaises(ValueError):
                score_error_bound(altered, 1e-8)
        del E['phi']
        with self.assertRaises(ValueError):
            score_error_bound(E, 1e-8)


def scalar(value):
    if isinstance(value, str):
        return json.dumps(value)
    if isinstance(value, bool):
        return str(value).lower()
    if isinstance(value, list):
        return '[' + ', '.join(scalar(v) for v in value) + ']'
    return repr(value)


class ReceiptAcceptanceTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='fit_driver_test_', dir=HERE)
        self.addCleanup(self.tmp.cleanup)
        self.report = Path(self.tmp.name) / 'phi.result.toml'
        self.point = {'id': 'test-point', 'U1': .197, 'h1': -.0985}
        self.cfg = {'n': 6, 'L': 0, 'q1': 1, 'q2': 0, 'p': 1, 'c2': 2.0,
                    'count': 1, 'threads': 4, 'points': [dict(self.point)]}
        worker = str((driver.HERE/'worker.jl').resolve())
        self.sources = {worker: 'a'*64}
        self.row = {**self.point, 'status': 'accepted', 'energies': [.551],
                    'max_H_residual': 1e-11, 'max_C2_residual': 1e-10,
                    'orthogonality': 1e-12, 'independent_energy_error': 1e-12,
                    'span_min_singular_value': 1.0, 'method': 'dual_block_certified'}

    def write(self, *, status='complete', sources=None):
        lines = ['status = ' + scalar(status), '[source_sha256]']
        lines += [f'{scalar(k)} = {scalar(v)}' for k,v in (self.sources if sources is None else sources).items()]
        lines += ['[config]']
        lines += [f'{k} = {scalar(v)}' for k,v in self.cfg.items() if k != 'points']
        for point in self.cfg['points']:
            lines += ['[[config.points]]'] + [f'{k} = {scalar(v)}' for k,v in point.items()]
        lines += ['[[points]]'] + [f'{k} = {scalar(v)}' for k,v in self.row.items()]
        self.report.write_text('\n'.join(lines)+'\n', encoding='utf-8')
        Path(str(self.report)+'.sha256').write_text(driver.core.sha_file(self.report)+'\n', encoding='ascii')

    def validate(self):
        return driver.validate(self.report, self.cfg, self.sources)

    def test_accepts_complete_matching_evidence(self):
        for method in ('dense_exact_irrep', 'dual_block_certified'):
            self.row['method'] = method
            self.write()
            self.assertEqual(self.validate()['points'][0]['energies'], [.551])

    def test_rejects_nonfinite_certificate_or_energy(self):
        for field in ('max_H_residual', 'max_C2_residual', 'orthogonality', 'independent_energy_error', 'span_min_singular_value'):
            original = self.row[field]
            for value in (float('nan'), float('inf')):
                with self.subTest(field=field, value=value):
                    self.row[field] = value
                    self.write()
                    with self.assertRaises(ValueError): self.validate()
            self.row[field] = original
        self.row['energies'] = [float('nan')]
        self.write()
        with self.assertRaises(ValueError): self.validate()

    def test_rejects_fake_completion_method_and_candidate_identity(self):
        self.write(status='running')
        with self.assertRaises(ValueError): self.validate()
        for field, value in [('status', 'converged'), ('method', 'single_lanczos'), ('id', 'wrong-point'), ('U1', .162)]:
            old = self.row[field]
            self.row[field] = value
            self.write()
            with self.subTest(field=field), self.assertRaises(ValueError): self.validate()
            self.row[field] = old

    def test_rejects_stale_sha_source_and_configuration(self):
        self.write()
        self.report.write_text(self.report.read_text(encoding='utf-8')+'\n', encoding='utf-8')
        with self.assertRaises(ValueError): self.validate()
        for sources in ({}, {'relative/worker.jl': 'a'*64}, {next(iter(self.sources)): 'b'*64},
                        {**self.sources, '/unfrozen/source.jl': 'c'*64}):
            self.write(sources=sources)
            with self.subTest(sources=sources), self.assertRaises(ValueError): self.validate()
        self.write()
        self.cfg['L'] = 1
        with self.assertRaises(ValueError): self.validate()


if __name__ == '__main__':
    unittest.main()
