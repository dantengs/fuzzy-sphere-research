"""Synthetic checks for the fixed blind analysis. No study inputs."""

import json
from pathlib import Path
import runpy
import unittest

import numpy as np


ms = runpy.run_path(str(Path(__file__).resolve().parents[1] / 'frontend' / 'masked_spectrum.py'))
analyze = ms['analyze']


def synthetic():
    rng = np.random.default_rng(101)
    n, nt = 96, 15
    v = np.array([[1., .5], [.15, -.8], [.8, -.1]])
    e = np.array([.11, .32, .8])
    signal = np.einsum('ti,ia,ib->tab', np.exp(-np.outer(np.arange(nt), e)), v, v)
    w = rng.uniform(.5, 1.5, n)
    noise = rng.normal(size=(n, nt, 2, 2)) * .001
    c = (signal + (noise + noise.transpose(0, 1, 3, 2)) / 2) * w[:, None, None, None]
    return c, w, np.arange(n) % 3 != 2, e


def error(replicates):
    return np.std(replicates, axis=0) * np.sqrt(15)


class MaskedSpectrum(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.c, cls.w, cls.train, cls.energy = synthetic()
        cls.result = analyze(cls.c, cls.w, cls.train)
        cls.windows = cls.result['windows']

    def test_real_overlap_jacobian(self):
        model = ms['_model']
        lag = np.arange(7)
        for k in (2, 3):
            x = np.linspace(.7, .2, 3*k)
            x[-1] *= -1
            numerical = [model(x + 1j * h, lag).imag.ravel() / 1e-25
                         for h in 1e-25 * np.eye(len(x))]
            np.testing.assert_allclose(model(x, lag, True), np.array(numerical).T,
                                       rtol=1e-12, atol=1e-15)

    def test_spectrum_and_windows(self):
        json.dumps(self.result, allow_nan=False)
        for name, times in [('full', [1, 14]), ('drop_first', [2, 14]), ('drop_last', [1, 13])]:
            row = self.windows[name]
            self.assertEqual(row['t'], times)
            self.assertIn('K2.train.high_fit_loss', row['warnings'])
            self.assertLess(row['K3_minus_K2']['cov'], 0)
            for split in ('train', 'validation'):
                fit = row['K3'][split]
                self.assertTrue(fit['converged'])
                np.testing.assert_allclose(fit['energy'], self.energy, atol=.02)
                e, v = np.array(fit['energy']), np.array(fit['overlap_at_lo'])
                lag = np.arange(times[1] - times[0] + 1)
                predicted = np.einsum('ti,ia,ib->tab', np.exp(-np.outer(lag, e)), v, v)
                np.testing.assert_allclose(fit['curve'], predicted[:, [0, 0, 1], [0, 1, 1]],
                                           rtol=1e-12, atol=1e-15)
                if name != 'full':
                    diff = e - self.windows['full']['K3'][split]['energy']
                    np.testing.assert_allclose(fit['drift'], diff)

    def test_holdout_isolation(self):
        c = self.c.copy()
        c[:, 0] = np.nan
        c[~self.train] *= 2
        changed = analyze(c, self.w, self.train)
        for name in self.windows:
            for k in ('K2', 'K3'):
                old, new = self.windows[name][k], changed['windows'][name][k]
                self.assertEqual(old['train'], new['train'])
                self.assertNotEqual(old['prediction']['cov'], new['prediction']['cov'])
                np.testing.assert_allclose(np.array(old['validation']['curve']) * 2,
                                           new['validation']['curve'], rtol=1e-5)

    def test_prediction_and_paired_errors(self):
        # Independent score calculation from sample covariance and a dense solve.
        t, h = np.flatnonzero(self.train), np.flatnonzero(~self.train)
        c, w = self.c[:, 1:, [0, 0, 1], [0, 1, 1]], self.w

        def score(idx, held, curve):
            y = c[idx].sum(axis=0) / w[idx].sum()
            z = c[idx] - w[idx, None, None] * y
            cov = np.cov(z.reshape(len(idx), -1), rowvar=False) / w[idx].mean()**2
            cov *= 1/len(t) + 1/len(h)
            cov = (cov + np.diag(np.diag(cov))) / 2
            r = (curve - c[held].sum(axis=0) / w[held].sum()).ravel()
            return np.r_[r @ np.linalg.solve(cov, r) / r.size,
                         np.mean(r**2 / cov.diagonal()), np.mean(r.reshape(-1, 3)**2, axis=0)]

        def vector(obj):
            return np.r_[obj['cov'], obj['diag'], obj['mse']]

        row = self.windows['full']
        models = [row[k] for k in ('K2', 'K3')]
        for model in models:
            actual = score(t, h, np.array(model['train']['curve']))
            np.testing.assert_allclose(vector(model['prediction']), actual, rtol=1e-9)
        delta = row['K3_minus_K2']
        tr_delta, va_delta, drift = [], [], []
        for remove_t, remove_h in zip(np.split(t, 16), np.split(h, 16)):
            i, j = np.setdiff1d(t, remove_t), np.setdiff1d(h, remove_h)
            sample = ms['_sample'](c[i], w[i])
            f2, f3 = [ms['_fit'](sample, k) for k in (2, 3)]
            trimmed = ms['_fit'](ms['_sample'](c[i, 1:], w[i]), 3)
            drift.append(trimmed['energy'] - f3['energy'])
            tr_delta.append(score(i, h, f3['curve']) - score(i, h, f2['curve']))
            a, b = [score(t, j, np.array(o['train']['curve'])) for o in models]
            va_delta.append(b - a)
        np.testing.assert_allclose(vector(delta['train_se']), error(tr_delta), rtol=1e-7)
        np.testing.assert_allclose(vector(delta['validation_se']), error(va_delta), rtol=1e-7)
        np.testing.assert_allclose(vector(delta['se']), np.hypot(error(tr_delta), error(va_delta)),
                                   rtol=1e-7)
        np.testing.assert_allclose(self.windows['drop_first']['K3']['train']['drift_se'],
                                   error(drift), rtol=1e-6)

    def test_failed_deletion_does_not_fake_precision(self):
        c, w, train, _ = synthetic()
        c /= w[:, None, None, None]
        t = np.flatnonzero(train)
        c[t[4:], 1, 0, 0] = c[t, 1, 0, 0].mean()
        result = analyze(c, np.ones_like(w), train)
        json.dumps(result, allow_nan=False)
        full = result['windows']['full']
        self.assertTrue(full['K3']['train']['converged'])
        self.assertIsNone(full['K3']['train']['se'])
        self.assertIn('0', full['K3']['train']['delete_warnings'])
        self.assertIsNone(full['K3_minus_K2']['se']['cov'])
        self.assertIsNone(result['windows']['drop_first']['K3']['train']['drift_se'])
        self.assertIn('full.K3.train.delete_fit_failure', result['warnings'])

    def test_weak_identification(self):
        # Identical columns cannot separately resolve these two modes.
        q = np.array([.75, .75])
        x = np.r_[q, .8, .2, .8, .2]
        jac = ms['_model'](x, np.arange(10), True)
        self.assertTrue(ms['_weak'](jac, q, -np.log(q)))

    def test_training_weights_do_not_depend_on_holdout_scatter(self):
        c, w, train, _ = synthetic()
        h = np.flatnonzero(~train)
        first = self.windows['full']['K3']
        # Change covariance strongly, preserving the holdout ratio mean.
        c[h[::2], :, 0, 0] += .1
        c[h[1::2], :, 0, 0] -= .1
        after = analyze(c, w, train)['windows']['full']['K3']
        for key in ('cov', 'diag', 'mse'):
            np.testing.assert_allclose(first['prediction'][key], after['prediction'][key],
                                       rtol=1e-8)

    def test_no_variance_and_bad_split(self):
        result = analyze(np.zeros_like(self.c), self.w, self.train)
        json.dumps(result, allow_nan=False)
        self.assertIsNone(result['windows']['full']['K2']['prediction']['cov'])
        with self.assertRaises(ValueError):
            analyze(self.c[1:], self.w[1:], self.train[1:])


if __name__ == '__main__':
    unittest.main()
