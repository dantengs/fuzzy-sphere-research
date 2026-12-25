"""Independent checks of the CF1 estimator. No historical archive or ED input."""
import json
import unittest

import numpy as np
from scipy.optimize import minimize

from frontend import crossfit as cf
from frontend import crossfit_spectrum as spec
from frontend import masked_spectrum as ms
from validation.crossfit_archive import _odd_check
from validation.crossfit_synthetic import DT, generate


class Projection(unittest.TestCase):
    def test_paired_raw_and_odd_deletions_and_split(self):
        c, w = generate("three", 0)
        nt = c.shape[1]
        folds = list(zip(np.split(c.copy(), 2), np.split(w, 2)))
        out = cf._projection(folds, nt, DT)
        l, r = out["center_bounds"]
        idx = np.split(np.arange(len(w)), 2)
        raw, changes = [], []
        z = np.sin(np.arange(len(w)))[:, None]*np.arange(nt)
        c[:, :, 0, 1] += z
        c[:, :, 1, 0] -= z
        odd = _odd_check(c, w, DT)
        for drop in [None, *np.split(np.arange(len(w)), 32)]:
            sides = idx if drop is None else [np.setdiff1d(ix, drop) for ix in idx]
            vals, cv = [], []
            for a, b in (sides, sides[::-1]):
                cuts = []
                for t in (l, r):
                    u = c[:, t, 0, 0]
                    v = z[:, t]
                    y0, z0 = [f[a]-w[a]*f[a].sum()/w[a].sum() for f in (u, v)]
                    beta = (y0 @ z0)/(y0 @ y0 + 2*z0 @ z0)
                    cuts.append((u[b]-beta*v[b]).sum())
                vals.append(np.log(c[b, l, 0, 0].sum()/c[b, r, 0, 0].sum())/((r-l)*DT))
                cv.append(np.log(cuts[0]/cuts[1])/((r-l)*DT))
            raw.append(np.mean(vals))
            changes.append(np.mean(cv))
        row = out["center"]["raw"]
        np.testing.assert_allclose(np.r_[row["value"], row["deletes"]], raw, atol=1e-13)
        expected = np.sqrt(sum(15/16*np.sum((a-a.mean())**2) for a in np.split(np.array(raw[1:]), 2)))
        self.assertAlmostEqual(row["se"], expected)
        cv = odd["corrected"]
        np.testing.assert_allclose(np.r_[cv["value"], cv["deletes"]], changes, atol=1e-13)
        # Same-half training filters must be unchanged when only the other half changes.
        changed = cf._projection([folds[0], (folds[1][0]*2, folds[1][1])], nt, DT)
        self.assertEqual(cf._native(out["training"][0]), cf._native(changed["training"][0]))
        for batch in out["training"]:
            for plan in batch:
                risk = plan["central_risk"]
                self.assertLessEqual(risk[round(32*plan["alpha"])], risk[0])

    def test_simplex_and_secants(self):
        x, w = generate("two", 1)
        data = x[:32, 1:8, 0, 0]
        p = np.full(len(data), 1/len(data))

        def slope(q):
            y = (q @ data)/(q @ w[:len(q)])
            return np.array([np.log(y[3-i]/y[3+i])/(2*i) for i in (1, 2, 3)])

        h = 1e-5
        d = np.array([(slope(p+h*v)-slope(p-h*v))/(2*h*len(p)) for v in np.eye(len(p))])
        np.testing.assert_allclose(cf._secants(data), d, atol=1e-11)
        cov = d.T @ d
        cov = (cov + np.diag(cov.diagonal()))/cov.max()
        optimum = minimize(lambda u: u @ cov @ u, np.ones(3)/3, method="SLSQP",
                           bounds=[(0, 1)]*3, constraints=dict(type="eq", fun=lambda u: u.sum()-1),
                           options=dict(ftol=1e-13))
        self.assertTrue(optimum.success)
        np.testing.assert_allclose(cf._weights(data), optimum.x, atol=1e-6)

    def test_fail_closed_and_roundoff(self):
        c = np.broadcast_to(np.exp(-.1*np.arange(10))[:, None, None]*np.diag([1., .3]), (32, 10, 2, 2))
        w = np.ones(32)
        out = cf.analyze(c, w, .05)
        json.dumps(out, allow_nan=False)
        row = out["projection"]["center"]["raw"]
        self.assertNotIn("curvature", row["warnings"])
        self.assertIn("unresolved_error", row["warnings"])
        self.assertIsNone(out["spectrum"]["average"]["se"])
        self.assertEqual(len(out["spectrum"]["average"]["failed_rows"]), 33)
        for args in ((c, w, 0.), (c[:-1], w[:-1], .1), (c, -w, .1), (c*1j, w, .1)):
            with self.assertRaises(ValueError):
                cf.analyze(*args)
        rows = np.arange(33, dtype=float)
        rows[2] = np.nan
        self.assertIsNone(cf._estimate(rows)["se"])


class Spectrum(unittest.TestCase):
    def test_ratio_correlation_influence_against_central_difference(self):
        # Unequal weights expose the terms from differentiating the ratio mean.
        t = np.arange(16)
        w = 1+.8*np.cos(t)
        x = np.column_stack([np.cos(t)+.1*np.sin(t), np.sin(t)+.5*np.cos(t), np.cos(t+.8)])
        x += w[:, None]*[1, 2, 3]

        def correlation(p):
            v = x-w[:, None]*(p @ x)/(p @ w)
            cov = v.T @ (v*p[:, None])
            return cov/np.sqrt(np.outer(cov.diagonal(), cov.diagonal()))

        p = np.full(len(t), 1/len(t))
        r = correlation(p)
        h = 1e-6
        deriv = np.array([(correlation(p+h*v)-correlation(p-h*v))/(2*h) for v in np.eye(len(t))-p])
        expected = (deriv**2).mean(axis=0).sum()/(len(t)-1)/np.sum((r-np.eye(3))**2)
        _, (_, _, inv), shrink = spec._sample(x, w)
        self.assertAlmostEqual(shrink, expected, places=8)
        np.testing.assert_allclose(inv @ (r*(1-shrink)+shrink*np.eye(3)) @ inv.T, np.eye(3), atol=1e-13)

    def test_train_weights_and_predictive_loss(self):
        c, w = generate("three", 1)
        c = c[:, 1:, [0, 0, 1], [0, 1, 1]]
        train, test = np.split(c, 2)
        a, b = np.split(w, 2)
        first = spec._train(train, a)
        frozen = json.dumps(cf._native(first[0]), allow_nan=False)
        pred = spec._validate(first, spec._train(test, b))
        flipped = spec._validate(first, spec._train(test*2, b))
        self.assertEqual(frozen, json.dumps(cf._native(first[0]), allow_nan=False))
        self.assertNotEqual(pred["prediction"]["average"], flipped["prediction"]["average"])
        # Independent covariance, full-grid extrapolation and training-only model weights.
        y = train.sum(0)/a.sum()
        residual = train-a[:, None, None]*y
        cov = np.cov(residual.reshape(len(a), -1), rowvar=False)/len(a)/a.mean()**2
        cov = (cov + np.diag(cov.diagonal()))/2
        score = []
        for name in first[0]["weights"]:
            model = first[0]["fits"][name]
            j = model["bounds"][0]
            curve = np.array([sum(np.outer(v, v)*np.exp(-e*(t-j))
                                  for v, e in zip(model["overlap_at_lo"], model["energy"]))
                              for t in range(1, len(y)+1)])[:, [0, 0, 1], [0, 1, 1]]
            diff = (curve-y).ravel()
            score.append(diff @ np.linalg.solve(cov, diff) + 6*len(model["energy"]))
            diff = (curve-test.sum(0)/b.sum()).ravel()
            self.assertAlmostEqual(pred["prediction"][name], diff @ np.linalg.solve(cov, diff)/(2*y.size))
        weights = np.exp(-.5*(np.array(score)-min(score)))
        np.testing.assert_allclose(weights/weights.sum(), list(first[0]["weights"].values()), atol=1e-10)

    def test_small_loss_can_miss_a_weak_state(self):
        e = np.array([.04, .23, .53])
        v = np.array([[.001, .001], [1., -.4], [.35, .8]])
        ys = np.einsum("ti,ia,ib->tab", np.exp(-np.outer(np.arange(1, 17), e)), v, v)
        y = ys[:, [0, 0, 1], [0, 1, 1]]
        sample = (y, np.full(y.size, 1.e-4), np.eye(y.size))
        small = ms._fit(sample, 2)
        self.assertLess(small["loss"], 1e-4)
        self.assertGreater(small["energy"][0], 5*e[0])
        self.assertIn("weak_identification", ms._fit(sample, 3)["warnings"])
