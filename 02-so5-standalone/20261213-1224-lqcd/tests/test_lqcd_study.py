"""Exercise separation of tuning and evaluation, failure handling and pairing."""
import unittest
from unittest.mock import patch

import numpy as np

from frontend import lqcd_study as s
from frontend.lqcd_fit import failure


def sample(n, seed):
    r = np.random.default_rng(seed)
    v = np.array([[1., .3, -.2], [.5, .8, -.1], [.1, -.1, 1.]])
    signal = np.einsum("ta,ai,aj->tij", np.array([.82, .5, .2])**np.arange(17)[:, None], v, v)
    x = r.normal(size=(n, 17, 3, 3))
    w = r.uniform(.5, 2., n)
    return w[:, None, None, None]*(signal+.001*(x+x.swapaxes(-1, -2))), w


class Study(unittest.TestCase):
    def test_separation_and_size_penalty(self):
        trained = s.train(*sample(64, 3), .5)
        info = trained[0]
        self.assertEqual(len(info["models"]), 27)
        first = s.archive.identity(s._clean(info))
        for band, weights in info["weights"].items():
            self.assertAlmostEqual(sum(weights.values()), 1.)
            for name in weights:
                a = info["models"][name]
                self.assertAlmostEqual(a["score"]-a["loss"],
                                       8*a["states"]+12*(a["lo"]-s.WINDOWS[band][0][0]))
        x, w = sample(32, 19)
        y = s.evaluate(trained, x, w)
        self.assertTrue(np.isfinite(y["values"]["all.avg"]))
        # A held-side change must move the estimate, not any training quantity.
        z = s.evaluate(trained, x*.95**np.arange(17)[None, :, None, None], w)
        self.assertNotAlmostEqual(y["values"]["all.avg"], z["values"]["all.avg"])
        self.assertEqual(first, s.archive.identity(s._clean(info)))
        with patch.object(s, "fit", return_value=failure("fixture")):
            bad = s.evaluate(trained, x, w)
        self.assertTrue(np.isnan(bad["values"]["all.avg"]))
        self.assertTrue(np.isfinite(bad["values"]["late.pp5"]))

    def test_paired(self):
        a = np.arange(16.)
        out = s.estimate(4., {"train": a-a, "long": a, "short": -2*a}, 2)
        self.assertAlmostEqual(out["se"]**2, 15*5*a.var())
        self.assertEqual(out["variance"]["train"], 0.)
        a[4] = np.nan
        out = s.estimate(3., {"train": a})
        self.assertEqual(out["failed_deletes"], 1)
        self.assertTrue(np.isnan(out["se"]))
        self.assertEqual(s._bounds([-1., 2.]), (0., 2.))

    def test_full_shape(self):
        x, w = sample(32, 10)
        a, b = s._drop((x, w), 0)
        np.testing.assert_array_equal(a, x[2:])
        np.testing.assert_array_equal(b, w[2:])
        raw = s.raw_comparison(dict(short=(2*x, w), long=(x, w)))
        np.testing.assert_allclose(raw["delta"], raw["long"])
        self.assertEqual(raw["family"], 204)
