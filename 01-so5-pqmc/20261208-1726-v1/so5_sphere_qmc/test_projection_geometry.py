"""Projection geometry checks using synthetic data only."""

import copy
import math
import unittest

import numpy as np

from cluster.run_n5_12_ed_benchmark import (
    DIAG_MIN_BUFFER_COEFF,
    DIAG_THETA_COEFF,
    PRIMARY_MIN_BUFFER_COEFF,
    PRIMARY_THETA_COEFF,
    build_tasks,
)
from .correlators import build_time_pairs, summarize_correlators
from .critical_analysis import richardson_extrapolate_dt


CHANNELS = ("phi_perp", "phi_para", "dphi", "ddphi", "current_J", "dJ",
            "tensor_T", "dT", "stress_Tmn", "singlet_S")


def synthetic_run(dt, anchors=1, buffer_tau=0.4):
    theta = 4.0
    steps = [int(round(0.08 * k / dt)) for k in range(8)]
    slices = int(round(theta / dt))
    buffer = int(round(buffer_tau / dt))
    _, pairs = build_time_pairs(slices, steps, n_anchors=anchors, min_buffer=buffer)
    entry = dict(gap=1.0 + dt, gap_se=0.01,
                 fit_window_taus=[0.16, 0.24, 0.32], fit_weights=[1.0] * 3)
    channels = {name: dict(entry) for name in CHANNELS}
    channels["singlet_S"].update(
        gap_method="v2_pair_diff", diff_shift_tau=0.16,
        v2_pair_diff_fit_window_taus=[0.16, 0.24, 0.32],
        v2_pair_diff_fit_weights=[1.0] * 3,
    )
    return dict(n=5, g=0.7, theta=theta, dt=dt, correlators=dict(
        theta=theta, slices=slices, dt=dt, taus=[0.08 * k for k in range(8)],
        n_anchors=anchors, min_buffer=buffer, step_map=pairs, channels=channels,
        A_phi=1.0, A_phi_se=0.01,
        self_calibrated=dict(alpha_qmc=1.0, alpha_qmc_se=0.01, dimensions={
            name: dict(Delta=1.0, Delta_se=0.01) for name in CHANNELS + ("singlet_V2_diff",)
        }),
    ))


class ProjectionGeometryTests(unittest.TestCase):
    def test_reflection_buffer_and_large_exact_indices(self):
        for slices in (20, 100, 2**54 + 2):
            for anchors in (1, 2, 3, 5):
                _, mapping = build_time_pairs(slices, [0, 1, 2, 3, 8],
                                              n_anchors=anchors, min_buffer=2)
                for lag, pairs in mapping.items():
                    for left, right in pairs:
                        self.assertEqual(right - left, lag)
                        self.assertGreaterEqual(left, 2)
                        self.assertGreaterEqual(slices - right, 2)
                        self.assertIn((slices - right, slices - left), pairs)
        with self.assertRaises(ValueError):
            build_time_pairs(20, [17], min_buffer=2)

    def test_schedule_physical_grid_and_exterior_scaling(self):
        # Deliberately synthetic couplings: task construction never reads references.
        tasks = build_tasks({str(n): {"g_star": 0.7} for n in range(5, 13)}, workers=2)
        self.assertEqual(len(tasks), 24)
        primary = {}
        for cfg in tasks:
            n, dt = cfg["n"], cfg["dt"]
            coeff = DIAG_THETA_COEFF if cfg["campaign"] == "finite_theta_diag" else PRIMARY_THETA_COEFF
            buf_coeff = DIAG_MIN_BUFFER_COEFF if cfg["campaign"] == "finite_theta_diag" else PRIMARY_MIN_BUFFER_COEFF
            self.assertGreaterEqual(cfg["theta"], coeff * math.sqrt(n))
            self.assertLess(cfg["theta"] - coeff * math.sqrt(n), 0.08)
            self.assertAlmostEqual(cfg["theta"] / cfg["slices"], dt)
            _, mapping = build_time_pairs(cfg["slices"], cfg["tau_steps"],
                                          n_anchors=cfg["n_anchors"], min_buffer=cfg["min_buffer"])
            physical = []
            for lag, pairs in mapping.items():
                self.assertEqual(len(pairs), 1)
                left, right = pairs[0]
                self.assertGreaterEqual(min(left, cfg["slices"] - right) * dt, buf_coeff * math.sqrt(n))
                physical.append((lag * dt, left * dt, right * dt))
            if cfg["campaign"].startswith("primary"):
                if n in primary:
                    np.testing.assert_allclose(physical, primary[n], rtol=1e-14, atol=0)
                else:
                    primary[n] = physical

    def test_all_channels_match_and_legacy_reconstructs(self):
        coarse, fine = synthetic_run(0.04), synthetic_run(0.02)
        for legacy in (False, True):
            if legacy:
                for result in (coarse, fine):
                    for key in ("step_map", "slices", "dt", "taus"):
                        result["correlators"].pop(key)
            out = richardson_extrapolate_dt(coarse, fine)
            for value in out["gaps"].values():
                self.assertEqual(value["status"], "ok")
            for value in out["dimensions"].values():
                self.assertEqual(value["status"], "ok")

    def test_equal_anchor_counts_but_different_physical_geometry_rejected(self):
        out = richardson_extrapolate_dt(synthetic_run(0.04, 3), synthetic_run(0.02, 3))
        for value in list(out["gaps"].values()) + list(out["dimensions"].values()):
            self.assertEqual(value["status"], "insertion_geometry_mismatch")
        self.assertEqual(out["observables"]["A_phi"]["status"], "insertion_geometry_mismatch")
        self.assertEqual(out["observables"]["alpha_qmc"]["status"], "insertion_geometry_mismatch")

    def test_malformed_missing_shift_and_odd_lag_fail_closed(self):
        coarse, fine = synthetic_run(0.04), synthetic_run(0.02)
        bad = copy.deepcopy(fine)
        bad["correlators"]["step_map"][8] = [(94, 102)]
        out = richardson_extrapolate_dt(coarse, bad)
        self.assertEqual(out["gaps"]["phi_perp"]["status"], "invalid_insertion_geometry")
        bad = copy.deepcopy(fine)
        bad["correlators"]["taus"] = [0.0, 0.16, 0.24, 0.32]
        out = richardson_extrapolate_dt(coarse, bad)
        self.assertEqual(out["gaps"]["singlet_S"]["status"], "invalid_insertion_geometry")
        coarse, fine = synthetic_run(0.08), synthetic_run(0.04)
        out = richardson_extrapolate_dt(coarse, fine)
        self.assertEqual(out["gaps"]["phi_perp"]["status"], "insertion_geometry_mismatch")

    def test_summary_preserves_actual_pairs_without_one_point_data(self):
        run = synthetic_run(0.04)
        corr = run["correlators"]
        data = dict(n=5, theta=run["theta"], slices=corr["slices"], dt=run["dt"],
                    tau_steps=sorted(corr["step_map"]), taus=corr["taus"],
                    step_map=corr["step_map"], n_anchors=1, min_buffer=corr["min_buffer"],
                    singlet_labels=[], means_2pt={"phi_perp": np.zeros((3, 8))})
        summary = summarize_correlators(data)
        self.assertEqual(summary["step_map"], corr["step_map"])
        self.assertEqual(summary["slices"], corr["slices"])


if __name__ == "__main__":
    unittest.main()
