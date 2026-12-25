"""Tests for multi-process chain execution, atomic checkpoint/resume, auto-tuning, and telemetry."""

import tempfile
import unittest
from pathlib import Path

import numpy as np

from .parallel import run_parallel


class ParallelTests(unittest.TestCase):
    def test_parallel_determinism_and_checkpoint_resume(self):
        with tempfile.TemporaryDirectory() as tmp:
            ckpt = Path(tmp) / "ckpt"
            res_part = run_parallel(
                n=2, g=1.0, theta=0.4, slices=8, warmup=4, sweeps=12,
                chains=4, seed=1357, step=0.85, method="mala", backend="banded",
                workers=2, batch_sweeps=6, checkpoint_dir=ckpt, resume=False,
                multipoles=True, correlator_tau_steps=[0, 2],
            )
            self.assertTrue((ckpt / "chunk_0000.npz").exists())
            self.assertTrue((ckpt / "chunk_0001.npz").exists())
            self.assertIn("resources", res_part)
            self.assertGreater(res_part["resources"]["workers_aggregate"]["max_worker_peak_rss_mib"], 0.0)
            self.assertGreater(res_part["resources"]["unit_costs"]["slice_update_ms_per_chain"], 0.0)

            res_resumed = run_parallel(
                n=2, g=1.0, theta=0.4, slices=8, warmup=4, sweeps=18,
                chains=4, seed=1357, step=0.85, method="mala", backend="banded",
                workers=2, batch_sweeps=6, checkpoint_dir=ckpt, resume=True,
                multipoles=True, correlator_tau_steps=[0, 2],
            )
            res_fresh = run_parallel(
                n=2, g=1.0, theta=0.4, slices=8, warmup=4, sweeps=18,
                chains=4, seed=1357, step=0.85, method="mala", backend="banded",
                workers=2, batch_sweeps=6, checkpoint_dir=None, resume=False,
                multipoles=True, correlator_tau_steps=[0, 2],
            )
            np.testing.assert_allclose(res_resumed["energy_chain_means"], res_fresh["energy_chain_means"], atol=1e-13)
            np.testing.assert_allclose(res_resumed["m2_chain_means"], res_fresh["m2_chain_means"], atol=1e-13)
            np.testing.assert_allclose(
                res_resumed["multipoles"]["s0_iso"], res_fresh["multipoles"]["s0_iso"], atol=1e-13
            )
            np.testing.assert_allclose(
                res_resumed["correlators"]["channels"]["phi_perp"]["C"],
                res_fresh["correlators"]["channels"]["phi_perp"]["C"],
                atol=1e-13,
            )

    def test_auto_tune_step_and_checkpoint_resume(self):
        with tempfile.TemporaryDirectory() as tmp:
            ckpt = Path(tmp) / "ckpt_tune"
            res_part = run_parallel(
                n=2, g=1.0, theta=0.4, slices=8, warmup=24, sweeps=6,
                chains=4, seed=2468, step=0.35, method="mala", backend="banded",
                workers=2, batch_sweeps=6, checkpoint_dir=ckpt, resume=False,
                auto_tune_step=True, multipoles=True,
            )
            self.assertNotAlmostEqual(res_part["tuned_step_mean"], 0.35, places=4)

            res_resumed = run_parallel(
                n=2, g=1.0, theta=0.4, slices=8, warmup=24, sweeps=12,
                chains=4, seed=2468, step=0.35, method="mala", backend="banded",
                workers=2, batch_sweeps=6, checkpoint_dir=ckpt, resume=True,
                auto_tune_step=True, multipoles=True,
            )
            res_fresh = run_parallel(
                n=2, g=1.0, theta=0.4, slices=8, warmup=24, sweeps=12,
                chains=4, seed=2468, step=0.35, method="mala", backend="banded",
                workers=2, batch_sweeps=6, checkpoint_dir=None, resume=False,
                auto_tune_step=True, multipoles=True,
            )
            self.assertAlmostEqual(res_resumed["tuned_step_mean"], res_fresh["tuned_step_mean"], places=13)
            np.testing.assert_allclose(res_resumed["energy_chain_means"], res_fresh["energy_chain_means"], atol=1e-13)


if __name__ == "__main__":
    unittest.main()
