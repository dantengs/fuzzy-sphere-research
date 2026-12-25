"""Synthetic checks only: no simulation files or external reference numbers."""
import json
import math
import unittest
from decimal import Decimal, localcontext

import numpy as np

from cluster.analyze_fss_phase_a2 import _block_r1_model, estimate_tau_exp_from_r1
from cluster.analyze_fss_core_therm import _synthetic_result_from_exact
from cluster.fss_step1_windows import (
    OBSERVABLES, analyze_staged_windows, summarize_window, paired_window_diagnostics,
)


def synthetic_stages(nblocks=6, energy=True):
    c, width = 8, 2
    wsum = [0]*c
    ysum = [[0]*(3*width+1) for _ in range(c)]
    esum = [0]*c
    raw = {}
    for block in range(1, nblocks+1):
        for i in range(c):
            w = 4+i+block
            vals = [100+3*i+block, 12+i, 100+2*i+block*2,
                    20+i+((i*block)%5), 10+i+block, 3+i, 20000+7*i+3*block]
            wsum[i] += w
            for j, value in enumerate(vals):
                ysum[i][j] += w*value
            esum[i] += w*(2*i+3*block)
        ex = (wsum.copy(), 0, [r.copy() for r in ysum], 0, width)
        result = _synthetic_result_from_exact({"n": 16, "g": 1.0}, ex, str(block))
        if energy:
            result["energy_chain_means"] = [e/w for e, w in zip(esum, wsum)]
        raw[block*800] = result
    return raw


class TauTests(unittest.TestCase):
    def test_model_limit_and_independent_decimal_reference(self):
        self.assertEqual(_block_r1_model(0), 1)
        self.assertEqual(_block_r1_model(math.inf), 0)
        for value in (1e-10, 1e-6, .001, .01, 1, 100):
            with localcontext() as ctx:
                ctx.prec = 80
                x = Decimal(str(value))
                ex = (-x).exp()
                ref = float((1-ex)**2/(2*(x-1+ex)))
            self.assertAlmostEqual(_block_r1_model(value), ref, delta=2e-14)

    def test_inverse_entire_positive_domain(self):
        for r in (np.nextafter(0., 1.), 1e-300, 1e-100, 1e-10, .499, .5, .7, .99,
                  1-1e-10, np.nextafter(1., 0.)):
            tau = estimate_tau_exp_from_r1(r)
            self.assertTrue(math.isfinite(tau) and tau > 0, (r, tau))
            if r > 1e-300:
                self.assertAlmostEqual(_block_r1_model(800/tau), r, delta=max(1e-14*r, 3e-15))
        r = np.nextafter(1., 0.)
        self.assertAlmostEqual(estimate_tau_exp_from_r1(r)*(1-r)/800, 2/3, places=12)

    def test_boundaries(self):
        for r in (-1, 0, 1.1, math.nan, math.inf):
            self.assertIsNone(estimate_tau_exp_from_r1(r))
        self.assertTrue(math.isinf(estimate_tau_exp_from_r1(1)))
        for length in (0, -1, math.inf):
            with self.assertRaises(ValueError):
                estimate_tau_exp_from_r1(.4, length)


class WindowTests(unittest.TestCase):
    def test_intervals_and_exact_additive_closure(self):
        raw = synthetic_stages()
        report, internal = analyze_staged_windows(raw, 16, bootstrap=8, return_internal=True)
        self.assertEqual(report["diagnostics"]["half_z"]["label"], "[2401..4800] - [1..2400]")
        self.assertEqual(report["diagnostics"]["tail_block_z"]["label"], "[4001..4800] - [3201..4000]")
        self.assertEqual(report["diagnostics"]["matched_block_z"]["label"], "[1601..2400] - [801..1600]")
        a = internal["windows"]["801..1600"]["exact"]
        b = internal["windows"]["1601..2400"]["exact"]
        total = internal["windows"]["801..2400"]["exact"]
        self.assertEqual([x+y for x, y in zip(a[0], b[0])], total[0])
        self.assertEqual([[x+y for x, y in zip(ra, rb)] for ra, rb in zip(a[2], b[2])], total[2])
        json.dumps(report, allow_nan=False)

    def test_paired_error_is_delete_one_difference(self):
        raw = synthetic_stages()
        a, b = summarize_window(raw, 16, 1601, 2400), summarize_window(raw, 16, 801, 1600)
        diag = paired_window_diagnostics(a, b)["observables"]
        for key in OBSERVABLES:
            diffs = a["loo"][key] - b["loo"][key]
            ref = math.sqrt(7/8*np.sum((diffs-diffs.mean())**2))
            self.assertAlmostEqual(diag[key]["se_diff_paired"], ref)
        self.assertEqual(diag["A_rel"], diag["rel_anisotropy"])

    def test_energy_weighted_cumulative_subtraction(self):
        raw = synthetic_stages()
        win = summarize_window(raw, 16, 1601, 2400)
        weights = np.array([4+i+3 for i in range(8)])
        energies = np.array([2*i+9 for i in range(8)])
        expected = np.dot(weights, energies)/sum(weights)
        self.assertAlmostEqual(win["obs"]["energy"]["mean"], expected, places=12)
        for i, val in enumerate(win["loo"]["energy"]):
            self.assertAlmostEqual(val, (np.dot(weights, energies)-weights[i]*energies[i])/
                                   (sum(weights)-weights[i]), places=12)

    def test_missing_half_and_energy_not_passed(self):
        report = analyze_staged_windows(synthetic_stages(3, energy=False), 16, bootstrap=8)
        self.assertFalse(report["diagnostics"]["half_z"]["available"])
        self.assertTrue(report["diagnostics"]["tail_block_z"]["available"])
        self.assertFalse(report["diagnostics"]["tail_block_z"]["observables"]["energy"]["available"])
        self.assertFalse(report["windows"]["801..4800"]["available"])
        self.assertFalse(report["windows"]["801..2400"]["obs"]["energy"]["available"])
        self.assertEqual(report["tau"]["late_pair_count"], 1)

    def test_tau_synchronized_bootstrap_reproducibility_and_gaps(self):
        raw = synthetic_stages()
        r1 = analyze_staged_windows(raw, 16, bootstrap=30, seed=44)
        r2 = analyze_staged_windows(raw, 16, bootstrap=30, seed=44)
        self.assertEqual(r1["tau"], r2["tau"])
        self.assertEqual(r1["tau"]["late_pair_count"], 4)
        np.testing.assert_allclose(r1["tau"]["observables"]["R_perp"]["r1_ci95"],
                                   r1["tau"]["observables"]["R_tilde"]["r1_ci95"], atol=1e-14)
        del raw[1600]
        gap = analyze_staged_windows(raw, 16, bootstrap=4)
        self.assertFalse(gap["diagnostics"]["matched_block_z"]["available"])
        self.assertEqual(gap["tau"]["late_pair_count"], 2)


if __name__ == "__main__":
    unittest.main()
