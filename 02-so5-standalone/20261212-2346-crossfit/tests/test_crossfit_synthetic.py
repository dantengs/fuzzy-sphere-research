"""Generator and accounting checks, without invoking the nonlinear optimizer."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from frontend.archive import digest
from validation import crossfit_synthetic as syn


class Synthetic(unittest.TestCase):
    def test_signal_weights_and_random_streams(self):
        streams = set()
        for case, (energies, overlaps) in syn.CASES.items():
            reference = np.array([sum(np.outer(a, a) * np.exp(-e * t * syn.DT)
                                      for e, a in zip(energies, overlaps))
                                  for t in range(syn.NT)])
            np.testing.assert_allclose(syn._signal(case), reference, atol=1e-15)
            for repeat in (0, 1):
                c, w = syn.generate(case, repeat)
                replica, weights = syn.generate(case, repeat)
                np.testing.assert_array_equal(w, weights)
                np.testing.assert_array_equal(c, replica)
                np.testing.assert_array_equal(c, c.swapaxes(-1, -2))
                self.assertEqual(c.shape, (syn.CHAINS, syn.NT, 2, 2))
                self.assertEqual(len(w) % 32, 0)
                self.assertTrue(np.all((w >= .25) & (w <= 1.)))
                self.assertNotIn(w.tobytes(), streams)
                streams.add(w.tobytes())
                noise = c / w[:, None, None, None] - reference
                x, y = noise[..., 0, 0], noise[..., 0, 1]
                self.assertLess(abs(x.std() / syn.SIGMA - 1), .2)
                self.assertAlmostEqual(np.corrcoef(x[:, 1:].ravel(), x[:, :-1].ravel())[0, 1],
                                       syn.RHO, delta=.12)
                self.assertGreater(np.corrcoef(x.ravel(), y.ravel())[0, 1], .2)

    def test_failure_denominators_and_nominal_coverage(self):
        issue = syn._score(dict(value=1., se=1e-20, warnings=["unresolved_error"]), 1.)
        partial = syn._score(dict(value=1., se=.2, warnings=[], failed_rows=[0, 1]), 1.)
        stats = syn._summary([issue, partial])
        self.assertEqual((stats["pipeline_failures"], stats["intervals"]), (2, 1))
        rows = [syn._score(dict(value=v, se=s, warnings=w), 1.) for v, s, w in
                [(1.5, .25, []), (0., .25, ["weak"]), (2., None, []), (None, None, [])]]
        self.assertEqual([r["covered_2se"] for r in rows], [True, False, None, None])
        summary = syn._summary(rows)
        self.assertEqual(summary["estimates"], 3)
        self.assertEqual(summary["failures"], 2)
        self.assertEqual(summary["warning_rate"], .25)
        self.assertEqual(summary["coverage_2se"], .5)
        self.assertEqual(summary["covered_per_attempt"], .25)
        self.assertAlmostEqual(summary["bias"], .5 / 3)
        self.assertAlmostEqual(summary["rmse"], np.sqrt(2.25 / 3))
        summary = syn._summary([rows[-1]])
        self.assertIsNone(summary["bias"])
        self.assertIsNone(summary["coverage_2se"])
        self.assertEqual(summary["failure_rate"], 1.)

    def test_complete_output_and_numerical_failure(self):
        calls = []

        def analyze(c, w, dt):
            self.assertEqual(dt, syn.DT)
            self.assertEqual(c.shape[0], len(w))
            calls.append(len(w))
            if len(calls) == 1:
                raise np.linalg.LinAlgError("simulation")
            fixed = dict(value=1., se=.2, warnings=["example"])
            return dict(projection=dict(center=dict.fromkeys(syn.PROJECTION, fixed)),
                        spectrum=dict.fromkeys(syn.SPECTRUM, fixed))

        with TemporaryDirectory() as tmp:
            out = Path(tmp) / "synthetic"
            with self.assertRaises(ValueError):
                syn.run(out, 0, analyze)
            pin = syn.run(out, 1, analyze)
            self.assertEqual(pin, digest(out / "summary.json"))
            summary = json.loads((out / "summary.json").read_bytes())
            self.assertEqual(summary["trials_sha256"], digest(out / "trials.json"))
            trials = json.loads((out / "trials.json").read_bytes())
            self.assertEqual(len(calls), len(syn.CASES))
            self.assertEqual(len(trials), len(calls))
            self.assertEqual(summary["status"], "SYNTHETIC_ONLY")
            self.assertEqual(summary["cases"]["two"]["raw"]["failure_rate"], 1.)
            for row in trials:
                self.assertEqual(row["detail_sha256"], digest(out / row["detail"]))
                self.assertEqual(set(row["scores"]), set(syn.PROJECTION + syn.SPECTRUM))
            self.assertIn("simulation", trials[0]["scores"]["average"]["warnings"][0])
            self.assertEqual(trials[-1]["scores"]["average"]["error"],
                             1. - syn.CASES[trials[-1]["case"]][0][0])
            with self.assertRaises(FileExistsError):
                syn.run(out, 1, analyze)


if __name__ == "__main__":
    unittest.main()
