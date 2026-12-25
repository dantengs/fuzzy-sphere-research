"""Algebraic masked-score fixtures. No optimizer, files of samples or study labels."""

import json
import unittest

import numpy as np

from validation.masked_scores import _fit_state, check_scores


def metrics(x=None):
    if x is None:
        return dict(cov=None, diag=None, mse=None)
    return dict(cov=x[0], diag=x[1], mse=x[2:].tolist())


def report(scores, paired=False):
    # Eight identical deletions of each sign. Training SE is an opaque input.
    va = np.sqrt(15) * abs(scores[1] - scores[2]) / 2
    tr = np.linspace(.01, .05, 5)
    warnings = [] if paired else ['high_prediction_loss']
    return dict(**metrics(scores[0]), train_se=metrics(tr), validation_se=metrics(va), warnings=warnings,
                se=metrics(np.sqrt(tr**2 + va**2)), delete_failures=dict(train=[], validation=[]))


def score(r, variance):
    # The shrunken covariance is variance * (I + ones) / 2.
    diag = np.mean(r**2) / variance
    cov = 2 * (diag - r.sum()**2 / (variance * r.size * (r.size + 1)))
    return np.r_[cov, diag, (r**2).mean(0)]


def summarize(result):
    result['warnings'] = []
    for name, row in result['windows'].items():
        row['warnings'] = []
        for key in ('K2', 'K3', 'K3_minus_K2'):
            model = row[key]
            if key != 'K3_minus_K2':
                model['warnings'] = [s + '.' + w for s in ('train', 'validation', 'prediction')
                                     for w in model[s]['warnings']]
            row['warnings'].extend(key + '.' + w for w in model['warnings'])
        result['warnings'].extend(name + '.' + w for w in row['warnings'])


def fixture():
    train = np.arange(96) % 3 == 0
    w = np.empty(96)
    c = np.empty((96, 8, 2, 2))
    for mask, size, unit in [(train, 2, 1), (~train, 4, 2)]:
        signs = np.repeat([1., -1.] * 8, size)
        c[mask] = signs[:, None, None, None]
        w[mask] = unit * (1 - .5 * signs)
    result = dict(n_train=32, n_validation=64, groups=16, windows={})
    for name, lo, hi in [('full', 1, 7), ('drop_first', 2, 7), ('drop_last', 1, 6)]:
        result['windows'][name] = row = dict(t=[lo, hi])
        values = {}
        for k in (2, 3):
            q = np.array([.75, .5, .25])[:k]
            v = np.array([[2., -1.], [1., 2.], [.25, .125]])[:k]
            a, b = v.T
            curve = q**np.arange(hi-lo+1)[:, None] @ np.column_stack((a*a, a*b, b*b))
            fit = dict(energy=(-np.log(q)).tolist(), overlap_at_lo=v.tolist(),
                       converged=True, curve=curve.tolist(), delete_warnings={},
                       se=[.01]*k, drift=None, drift_se=None, warnings=['high_fit_loss'])
            if name != 'full':
                fit.update(drift=[0.]*k, drift_se=[.002]*k)
            # Both ratio means vanish. Deleting +/- yields means -1/31 or +1/29.
            values[k] = np.array([score(curve - y, 1.5/31) for y in (0., -1/31, 1/29)])
            row['K'+str(k)] = dict(train=dict(fit, loss=score(curve, 1/31)[0]),
                                   validation=dict(fit, loss=score(curve, 1/252)[0]),
                                   prediction=report(values[k]))
            for role in ('train', 'validation'):
                item = row['K'+str(k)][role]
                item['solver'] = [dict(status=1, loss=item['loss'])]
        row['K3_minus_K2'] = report(values[3] - values[2], paired=True)
    summarize(result)
    return c, w, train, json.loads(json.dumps(result, allow_nan=False))


class MaskedScores(unittest.TestCase):
    def test_known_rank_one_noise(self):
        args = fixture()
        unchanged = json.dumps(args[-1])
        for x in args[:3]:
            x.flags.writeable = False
        out = check_scores(*args)
        self.assertEqual(out, dict(curves_checked=12, fit_losses_checked=12,
                                   predictions_checked=6, paired_differences_checked=3,
                                   validation_se_checked=9, train_deletions_recomputed=False))
        json.dumps(out, allow_nan=False)
        self.assertEqual(unchanged, json.dumps(args[-1]))

    def test_tampering(self):
        for path in ('K2.train.energy.0', 'K3.validation.overlap_at_lo.1.0',
                     'K2.validation.loss', 'K3.train.curve.0.0', 'K2.prediction.cov',
                     'K3.prediction.diag', 'K2.prediction.mse.2', 'K3_minus_K2.cov',
                     'K3_minus_K2.validation_se.mse.0', 'K2.prediction.validation_se.diag',
                     'K3.prediction.se.cov'):
            with self.subTest(path=path):
                args = fixture()
                obj = args[-1]['windows']['drop_first']
                *prefix, last = [int(s) if s.isdigit() else s for s in path.split('.')]
                for key in prefix:
                    obj = obj[key]
                obj[last] += .01
                with self.assertRaises(ValueError):
                    check_scores(*args)

    def test_failed_deletion(self):
        args = fixture()
        row = args[-1]['windows']['full']
        row['K3']['train'].update(delete_warnings={'5': ['not_converged']}, se=None)
        row['K3']['train']['warnings'] += ['delete_fit_failure', 'delete_not_converged', 'se_unavailable']
        for name in ('drop_first', 'drop_last'):
            fit = args[-1]['windows'][name]['K3']['train']
            fit['drift_se'] = None
            fit['warnings'].append('paired_drift_unavailable')
        for r in (row['K3']['prediction'], row['K3_minus_K2']):
            r['delete_failures']['train'] = [5]
            r.update(train_se=metrics(), se=metrics())
            r['warnings'].append('train_delete_score_unavailable')
        summarize(args[-1])
        self.assertEqual(check_scores(*args)['validation_se_checked'], 9)
        row['K3_minus_K2']['se'] = metrics(np.zeros(5))
        with self.assertRaises(ValueError):
            check_scores(*args)

    def test_extra_window_and_infinite_se(self):
        args = fixture()
        windows = args[-1]['windows']
        windows['extra'] = windows['full']
        with self.assertRaises(ValueError):
            check_scores(*args)
        del windows['extra']
        windows['full']['K2']['prediction']['train_se']['diag'] = np.inf
        with self.assertRaises(ValueError):
            check_scores(*args)

    def test_nonconvergence(self):
        args = fixture()
        row = args[-1]['windows']['full']
        for key, split in (('K3', 'train'), ('K2', 'validation')):
            fit = row[key][split]
            fit.update(converged=False, energy=None, overlap_at_lo=None, loss=None, solver=[],
                       curve=None, se=None, warnings=['not_converged'])
            for name in ('drop_first', 'drop_last'):
                other = args[-1]['windows'][name][key][split]
                other.update(drift=None, drift_se=None)
                other['warnings'].append('paired_drift_unavailable')
        for r in (row['K3']['prediction'], row['K3_minus_K2']):
            r.update(**metrics(), train_se=metrics(), validation_se=metrics(), se=metrics())
            r['delete_failures']['validation'] = list(range(16))
            r['warnings'] = ['score_unavailable', 'train_delete_score_unavailable',
                             'validation_delete_score_unavailable']
        summarize(args[-1])
        self.assertEqual(check_scores(*args)['validation_se_checked'], 7)
        row['K3']['prediction']['cov'] = 0.
        with self.assertRaises(ValueError):
            check_scores(*args)

    def test_level_errors_and_warnings(self):
        for key, invalid in [('se', None), ('se', [0]), ('se', [-1, 0]), ('se', [0, np.nan]),
                             ('drift_se', None), ('drift_se', [0, np.inf]), ('drift_se', [0, -1]),
                             ('drift', [1, 0]), ('drift', [0]), ('drift', [0, np.nan]),
                             ('delete_warnings', {'16': ['weak_identification']}),
                             ('warnings', ['not_converged'])]:
            with self.subTest(key=key, invalid=invalid):
                args = fixture()
                args[-1]['windows']['drop_first']['K2']['validation'][key] = invalid
                summarize(args[-1])
                with self.assertRaises(ValueError):
                    check_scores(*args)

    def test_summary_order(self):
        for path in ((), ('windows', 'full'), ('windows', 'full', 'K3')):
            args = fixture()
            obj = args[-1]
            for key in path:
                obj = obj[key]
            obj['warnings'].reverse()
            with self.assertRaises(ValueError):
                check_scores(*args)

    def test_consistent_but_false_summaries(self):
        for role, key, value in [('train', 'solver', [{'status': 0, 'loss': 0.}]),
                                 ('train', 'warnings', []), ('prediction', 'warnings', []),
                                 ('validation', 'drift_se', [1e6, 1e6])]:
            with self.subTest(role=role, key=key):
                args = fixture()
                args[-1]['windows']['drop_first']['K2'][role][key] = value
                summarize(args[-1])
                with self.assertRaises(ValueError):
                    check_scores(*args)

    def test_log_rounding_at_boundary(self):
        fit = fixture()[-1]['windows']['full']['K2']['validation']
        lim = 2.**-26
        for q in (lim, 1-lim, np.nextafter(lim,0.), np.nextafter(1-lim,1.)):
            fit['energy'] = sorted([-np.log(q), .5])
            fit['se'] = [1e-11]*2
            fit['warnings'] = ['high_fit_loss']
            if min(q, 1-q)<lim:
                fit['warnings'] += ['boundary_mode','weak_identification']
            _fit_state(fit,None,2,'boundary')
        fit['warnings'].remove('weak_identification')
        with self.assertRaises(ValueError):
            _fit_state(fit,None,2,'boundary')

    def test_level_warnings_with_matching_summaries(self):
        codes = ['boundary_mode', 'unstable_energy', 'window_drift']
        args = fixture()
        windows = args[-1]['windows']
        fit = windows['drop_first']['K2']['validation']
        original = fit['warnings']
        for code in codes:
            with self.subTest(spurious=code):
                fit['warnings'] = original + [code]
                summarize(args[-1])
                with self.assertRaisesRegex(ValueError, 'inconsistent level warnings'):
                    check_scores(*args)

        # A near-unit mode has energy below two SE and shifts far from the
        # full-window level. Rebuild this independent validation fit only.
        q = np.array([1 - 2.**-30, .5])
        a, b = np.asarray(fit['overlap_at_lo']).T
        curve = q**np.arange(len(fit['curve']))[:, None] @ np.column_stack((a*a, a*b, b*b))
        energy = -np.log(q)
        drift = energy - windows['full']['K2']['validation']['energy']
        loss = score(curve, 1/252)[0]
        fit.update(energy=energy.tolist(), drift=drift.tolist(), curve=curve.tolist(), loss=loss)
        fit['solver'][0]['loss'] = loss
        expected = original + ['boundary_mode', 'weak_identification', 'unstable_energy', 'window_drift']
        fit['warnings'] = expected
        summarize(args[-1])
        check_scores(*args)
        for code in codes:
            with self.subTest(missing=code):
                fit['warnings'] = [c for c in expected if c != code]
                summarize(args[-1])
                with self.assertRaisesRegex(ValueError, 'inconsistent level warnings'):
                    check_scores(*args)

    def test_paired_train_se_bounds_even_with_updated_total(self):
        for index in range(5):
            for high in (False, True):
                with self.subTest(index=index, high=high):
                    args = fixture()
                    row = args[-1]['windows']['full']
                    obj = row['K3_minus_K2'] if high else row['K3']['prediction']
                    tr = np.linspace(.01, .05, 5)
                    tr[index] *= 3
                    va = obj['validation_se']
                    obj['train_se'] = metrics(tr)
                    obj['se'] = metrics(np.hypot(tr, [va['cov'], va['diag'], *va['mse']]))
                    with self.assertRaisesRegex(ValueError, 'impossible paired training error'):
                        check_scores(*args)


if __name__ == '__main__':
    unittest.main()
