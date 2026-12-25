"""Synthetic-only verification. All operator overlaps, slopes and inputs are local."""

import json
import unittest

import numpy as np

from frontend.masked_projection import analyze


def _sample(nt=27, n=32, mixed=False):
    overlap = np.array([[1., .7], [.8, -1.]]) if mixed else np.eye(2)
    modes = np.exp(-np.array([.13, .6])[:, None] * np.arange(nt))
    matrix = np.einsum("ai,it,bi->tab", overlap, modes, overlap)
    c = np.broadcast_to(matrix, (n, *matrix.shape)).copy()
    return c, np.ones(n), np.arange(n) % 2 == 0


def _direct(c, w, train, window):
    """Independent generalized eigenproblem and paired delete-group reference."""
    groups = [np.split(np.flatnonzero(train == flag), 16) for flag in (True, False)]

    def mean(side, delete):
        chosen = np.concatenate([g for j, g in enumerate(groups[side]) if j != delete])
        return c[chosen].sum(0) / w[chosen].sum()

    def measure(drop_train=None, drop_holdout=None):
        a, b = mean(0, drop_train), mean(1, drop_holdout)
        lam, vectors = np.linalg.eig(np.linalg.solve(a[0], a[1]))
        # Some NumPy builds return complex dtype even for a real eigensystem.
        if np.any(lam.imag) or np.any(vectors.imag):
            raise AssertionError("expected a real reference spectrum and basis")
        v = vectors.real[:, np.argmax(lam.real)]
        i, j = window
        m = (i + j) // 2
        x, y, z = [v @ b[t] @ v for t in (i, m, j)]
        energy = np.log(x / z) / (j - i)
        drift = np.log(y * y / (x * z)) / (m - i)
        raw = np.log(b[i, 0, 0] / b[j, 0, 0]) / (j - i)
        return np.array([energy, drift, raw, energy - raw])

    def error(rows):
        values = np.array(rows)
        return np.sqrt(15 / 16 * ((values - values.mean(0))**2).sum(0))

    et = error([measure(drop_train=k) for k in range(16)])
    eh = error([measure(drop_holdout=k) for k in range(16)])
    return measure(), et, eh


class MaskedProjection(unittest.TestCase):
    def test_exact_mixed_spectrum_all_strengths_and_windows(self):
        result = analyze(*_sample(mixed=True))
        json.dumps(result, allow_nan=False)
        methods = result["methods"]
        self.assertEqual(list(methods), ["raw", "mix25", "mix50", "mix75", "gevp"])
        width = result["protocol"]["window_width"]
        for k, method in enumerate(methods.values()):
            self.assertEqual(method["alpha"], k / 4)
            self.assertEqual([r["window"] for r in method["windows"]],
                             [[i, i + width] for i in range(1, 27 - width)])
        full = methods["gevp"]
        self.assertEqual(full["status"], "candidate")
        self.assertAlmostEqual(full["energy"], .13)
        self.assertAlmostEqual(full["se"], 0.)
        for row in full["windows"]:
            self.assertAlmostEqual(row["energy"], .13)
            self.assertAlmostEqual(row["drift"], 0.)
        raw = methods["raw"]
        self.assertEqual(raw["status"], "rejected")
        self.assertIsNone(raw["energy"])
        self.assertIn("no_train_plateau", raw["reasons"])
        self.assertTrue(all(r["energy"] > .13 for r in raw["windows"]))
        self.assertTrue(all(r["drift"] < 0 for r in raw["windows"]))
        self.assertTrue(all(r["status"] == "rejected" for r in raw["windows"]))

    def test_holdout_can_veto_but_cannot_relock(self):
        c, w, train = _sample()
        clean = analyze(c, w, train)
        c[~train, -1] *= .7
        changed = analyze(c, w, train)
        self.assertEqual(clean["selection"], changed["selection"])
        for name, method in changed["methods"].items():
            self.assertEqual(method["window"], clean["methods"][name]["window"])
            self.assertEqual(method["window"][1], c.shape[1] - 1)
            self.assertEqual(method["windows"][0]["status"], "pass")
            self.assertIn("holdout_failed", method["reasons"])
            self.assertIsNone(method["energy"])
            self.assertGreater(method["windows"][-1]["energy"], .13)
            self.assertIn("drift_detected", method["windows"][-1]["holdout_failures"])

    def test_weighted_two_chain_groups_and_paired_uncertainty(self):
        c, w, train = _sample(n=64, mixed=True)
        rng = np.random.default_rng(98171)
        w[:] = rng.uniform(.3, 3., len(w))
        c *= w[:, None, None, None]
        c[:, :, 1, 1] *= rng.uniform(.96, 1.04, (len(w), 1))
        c[~train, :, 0, 0] *= .93
        c *= rng.uniform(.98, 1.02, (*c.shape[:2], 1, 1))
        result = analyze(c, w, train)
        json.dumps(result, allow_nan=False)
        row = result["methods"]["gevp"]["windows"][0]
        center, st, sh = _direct(c, w, train, row["window"])
        se = np.hypot(st, sh)
        self.assertGreater(st[0], 1.e-8)
        measured = [row[k] for k in ("energy", "drift", "delta_raw", "se", "se_train",
                                    "se_holdout", "drift_se", "delta_raw_se", "se_ratio")]
        expected = [center[0], center[1], center[3], se[0], st[0], sh[0], se[1], se[3],
                    se[0] / se[2]]
        np.testing.assert_allclose(measured, expected, rtol=1.e-9, atol=1.e-13)

    def test_window_selection_contributes_to_training_error(self):
        c, w, train = _sample()
        c[0, -1] *= 10  # only deleting training group zero recovers the final time
        c[~train, -1] *= 1.03
        result = analyze(c, w, train)
        plan, raw = result["selection"]["raw"], result["methods"]["raw"]
        self.assertEqual(plan["window"][1], 25)
        self.assertEqual([d["window"][1] for d in plan["deletions"]], [26] + [25] * 15)
        self.assertAlmostEqual(raw["windows"][-2]["se_train"], 0.)
        self.assertAlmostEqual(raw["se_train"], 15 / 16 * np.log(1.03) /
                               result["protocol"]["window_width"])
        self.assertAlmostEqual(raw["se_holdout"], 0.)

    def test_lock_instability_is_a_veto(self):
        c, w, train = _sample()
        c[0, -7:] *= 10
        raw = analyze(c, w, train)["methods"]["raw"]
        self.assertIn("unstable_window", raw["reasons"])
        self.assertIsNone(raw["energy"])
        self.assertIn("low_snr", raw["windows"][-1]["train_failures"])

    def test_invalid_delete_projection_preserves_fixed_estimates(self):
        c, w, train = _sample()
        c[2::2, :, 1, 1] = 0.
        result = analyze(c, w, train)
        json.dumps(result, allow_nan=False)
        full = result["methods"]["gevp"]
        self.assertIn("invalid_metric", full["reasons"])
        self.assertIsNone(full["energy"])
        self.assertAlmostEqual(full["windows"][0]["energy"], .13)
        self.assertIsNone(full["windows"][0]["se_train"])
        self.assertIn("invalid_jackknife", full["windows"][0]["holdout_failures"])
        self.assertEqual(result["methods"]["raw"]["status"], "candidate")

    def test_metric_failures_do_not_suppress_raw_or_replace_gevp(self):
        for factor, reason in ((0., "invalid_metric"), (1., "unresolved_mode")):
            c, w, train = _sample()
            c[..., 1, 1] = factor * c[..., 0, 0]
            result = analyze(c, w, train)
            self.assertEqual(result["methods"]["raw"]["status"], "candidate")
            for name in ("mix25", "mix50", "mix75", "gevp"):
                method = result["methods"][name]
                self.assertIn(reason, method["reasons"])
                self.assertIsNone(method["energy"])
                self.assertTrue(all(row["energy"] is None for row in method["windows"]))
            json.dumps(result, allow_nan=False)

    def test_bad_replicate_is_never_dropped(self):
        c, w, train = _sample()
        c[3::2, -1] *= -.01
        result = analyze(c, w, train)
        row = result["methods"]["raw"]["windows"][-1]
        self.assertIsNotNone(row["energy"])
        self.assertIsNone(row["se"])
        self.assertIn("invalid_jackknife", row["holdout_failures"])
        self.assertEqual(result["methods"]["raw"]["status"], "rejected")
        json.dumps(result, allow_nan=False)

    def test_unsupported_or_invalid_inputs(self):
        for nt in (2, 5, 6, 7):
            result = analyze(*_sample(nt=nt))
            json.dumps(result, allow_nan=False)
            for method in result["methods"].values():
                self.assertEqual(len(method["windows"]), max(nt - 5, 0))
                self.assertEqual(method["status"], "rejected")
        c, w, train = _sample()
        for args in ((c[:-1], w[:-1], train[:-1]), (c, w, train.astype(int)),
                     (c, -w, train), (c[:, :, :1], w, train), (c.astype(complex), w, train)):
            with self.assertRaises(ValueError):
                analyze(*args)
        c[0, 1, 0, 1] = 1.
        with self.assertRaises(ValueError):
            analyze(c, w, train)
        c[0, 1, 0, 1] = np.nan
        with self.assertRaises(ValueError):
            analyze(c, w, train)


if __name__ == "__main__":
    unittest.main()
