"""Deterministic tests for cross-platform resource telemetry and scaling fits."""

import time
import unittest

import numpy as np

from .resources import (
    PhaseTimer,
    ResourceMonitor,
    cpu_time_info,
    fit_scaling_model,
    host_hardware_info,
    predict_resources,
    process_memory_info,
)


class ResourceTests(unittest.TestCase):
    def test_memory_and_cpu_queries(self):
        mem = process_memory_info()
        self.assertGreater(mem["rss_bytes"], 0)
        self.assertGreaterEqual(mem["peak_rss_bytes"], mem["rss_bytes"])
        self.assertGreater(mem["sys_total_bytes"], 0)
        cpu = cpu_time_info()
        self.assertGreaterEqual(cpu["total_cpu_s"], 0.0)
        hw = host_hardware_info()
        self.assertGreaterEqual(hw["cpu_count_logical"], 1)

    def test_monitor_and_phase_timer(self):
        timer = PhaseTimer()
        with ResourceMonitor(interval_sec=0.05) as mon:
            with timer.phase("work"):
                x = np.ones((200, 200))
                _ = x @ x
                time.sleep(0.08)
        self.assertIsNotNone(mon.summary)
        self.assertGreater(mon.summary["wall_seconds"], 0.05)
        self.assertGreater(mon.summary["peak_rss_mib"], 0.0)
        self.assertGreaterEqual(mon.summary["samples_count"], 2)
        pt = timer.to_dict()
        self.assertIn("work", pt)
        self.assertEqual(pt["work"]["calls"], 1)
        self.assertAlmostEqual(pt["work"]["fraction"], 1.0, places=5)

    def test_scaling_model_fit_and_prediction(self):
        rows = []
        for n in (4, 6, 8, 12, 16):
            rows.append({
                "n": n,
                "slices": 80,
                "method": "mala",
                "chains_per_worker": 1,
                "slice_update_ms_per_chain": 0.02 + 1e-4 * n ** 2 + 5e-6 * n ** 3,
                "equal_measure_ms_per_chain": 0.05 + 2e-4 * n ** 3,
                "correlator_ms_per_tau_per_chain": 0.02 + 1e-4 * n ** 3 + 1e-6 * n ** 4,
                "worker_peak_rss_mib": 40.0 + 3.0 * (n ** 2) * 0.01,
            })
        model = fit_scaling_model(rows)
        self.assertLess(model["slice_update_ms_per_chain"]["mala"]["max_rel_error"], 1e-6)
        pred = predict_resources(
            model, n=32, slices=120, warmup=100, sweeps=400,
            chains=256, workers=256, n_taus=10, method="mala",
        )
        self.assertGreater(pred["predicted_wall_seconds"], 0.0)
        self.assertGreater(pred["predicted_aggregate_rss_gib"], 0.0)
        self.assertEqual(pred["chains_per_worker"], 1)


if __name__ == "__main__":
    unittest.main()
