"""Tests for multi-process chain execution, atomic checkpoint/resume, auto-tuning, and telemetry."""

import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

from .parallel import merge_shard_files, run_parallel


def _fixed_samples(values, weights=None):
    from .afqmc import run_chains_raw

    def sample_batch(*args, **kwargs):
        raw = run_chains_raw(*args, **kwargs)
        start = kwargs["measure_offset"]
        batch = slice(start, start + len(raw["samples"]))
        for key in ("samples", "angular_samples", "multipole_samples"):
            if raw.get(key) is not None:
                raw[key][:] = values[batch, :, None]
        if weights is not None:
            raw["weights"][:] = weights[batch]
        return raw

    return patch("so5_sphere_qmc.afqmc.run_chains_raw", side_effect=sample_batch)


class ParallelTests(unittest.TestCase):
    def test_energy_remainders_across_batches_and_resume(self):
        base = 2**53
        values = base + np.array([[0, 4], [2, 6], [2, 6], [2, 6]], dtype=float)
        args = dict(n=1, g=0.0, theta=0.2, slices=2, chains=2, warmup=0,
                    seed=11, step=0.5, method="pcn", multipoles=False)
        with _fixed_samples(values), tempfile.TemporaryDirectory() as tmp:
            single = run_parallel(**args, sweeps=4, batch_sweeps=4)
            split = run_parallel(**args, sweeps=4, batch_sweeps=2)
            run_parallel(**args, sweeps=2, batch_sweeps=2, checkpoint_dir=tmp)
            with np.load(Path(tmp) / "chunk_0000.npz", allow_pickle=False) as checkpoint:
                # Each chain has a half-ULP offset from its rounded reference.
                np.testing.assert_array_equal(checkpoint["hist_r"].sum(axis=0), np.zeros((2, 2)))
            resumed = run_parallel(**args, sweeps=4, batch_sweeps=2, checkpoint_dir=tmp, resume=True)
        for result in (single, split, resumed):
            self.assertEqual(result["energy"], base + 4)
            # Pooled residual squares sum to 40 and the jackknife SE is 2.
            self.assertAlmostEqual(result["energy_ess_estimate"], (40.0 / 7.0) / 4.0)

    def test_cancelling_scalar_and_multipole_chain_sums(self):
        base = 2**53
        values = np.array([[base, -base], [base + 2, -base]] * 2, dtype=float)
        args = dict(n=1, g=0.0, theta=0.2, slices=2, chains=2, warmup=0,
                    seed=11, step=0.5, method="pcn", angular=True, multipoles=True)
        with _fixed_samples(values), tempfile.TemporaryDirectory() as tmp:
            first = run_parallel(**args, sweeps=2, batch_sweeps=2, checkpoint_dir=tmp)
            split = run_parallel(**args, sweeps=4, batch_sweeps=1)
            resumed = run_parallel(**args, sweeps=4, batch_sweeps=2, checkpoint_dir=tmp, resume=True)
        for result in (first, split, resumed):
            self.assertEqual(result["energy"], 0.5)
            self.assertEqual(result["s0"], 0.5)
            for key in ("s0_para", "s0_perp", "s0_iso"):
                self.assertEqual(result["multipoles"][key], 0.5)

    def test_nonzero_weight_remainder_survives_resume(self):
        base = 2**53
        # The numerator is exactly 1. Its denominator, (1 + 1/base) + 1/base,
        # needs the low weight component from the first chain.
        weights = np.array([[1, 1 / base], [1 / base, 0], [0, 0]], dtype=float)
        values = np.array([[0, base], [0, 0], [0, 0]], dtype=float)
        args = dict(n=1, g=0.0, theta=0.2, slices=2, chains=2, warmup=0,
                    seed=11, step=0.5, method="pcn", angular=True, multipoles=True,
                    bridge_weight=0.1, batch_sweeps=2)
        expected = base / (base + 2)
        with _fixed_samples(values, weights), tempfile.TemporaryDirectory() as tmp:
            first = run_parallel(**args, sweeps=2, checkpoint_dir=tmp)
            resumed = run_parallel(**args, sweeps=3, checkpoint_dir=tmp, resume=True)
        for result in (first, resumed):
            self.assertEqual(result["energy"], expected)
            self.assertEqual(result["s0"], expected)
            self.assertEqual(result["multipoles"]["s0_para"], expected)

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

    def test_tau_int_rescaling(self):
        from .afqmc import run_chains_raw

        signs = np.repeat([1.0, -1.0] * 4, 4)

        def sample_blocks(*args, **kwargs):
            raw = run_chains_raw(*args, **kwargs)
            raw["samples"][:, :, 0] = signs[:, None] * 1e-200
            raw["samples"][:, :, 1] = signs[:, None] * 1e200
            return raw

        with patch("so5_sphere_qmc.afqmc.run_chains_raw", side_effect=sample_blocks):
            result = run_parallel(
                n=1, g=0.0, theta=0.2, slices=2, warmup=0, sweeps=32, chains=2,
                seed=11, step=0.5, method="pcn", multipoles=False,
            )
        self.assertAlmostEqual(result["tau_int_energy"], 31.0 / 7.0)
        self.assertAlmostEqual(result["tau_int_m2"], 31.0 / 7.0)

    def test_tau_history_headroom_across_batches(self):
        from .afqmc import run_chains_raw

        def sample_extremes(*args, **kwargs):
            raw = run_chains_raw(*args, **kwargs)
            sign = (-1) ** (kwargs["measure_offset"] // 4)
            raw["weights"][:] = 1e-200
            raw["samples"][:] = sign * 1.7e308
            return raw

        with patch("so5_sphere_qmc.afqmc.run_chains_raw", side_effect=sample_extremes):
            result = run_parallel(
                n=1, g=0.0, theta=0.2, slices=2, warmup=0, sweeps=32, chains=2,
                seed=11, step=0.5, method="pcn", multipoles=False,
                bridge_weight=0.1, batch_sweeps=1,
            )
        self.assertAlmostEqual(result["tau_int_energy"], 31.0 / 7.0)

    def test_checkpoint_requires_consistent_history_and_unit_weights(self):
        with tempfile.TemporaryDirectory() as tmp:
            args = dict(
                n=1, g=0.0, theta=0.2, slices=2, warmup=0, sweeps=1, chains=2,
                seed=11, step=0.5, method="pcn", angular=True, multipoles=True,
                correlator_tau_steps=[0], checkpoint_dir=tmp,
            )
            original = run_parallel(**args)
            path = Path(tmp) / "chunk_0000.npz"
            with np.load(path, allow_pickle=False) as checkpoint:
                baseline = dict(checkpoint)
            self.assertNotIn("block_energy_means", baseline)
            self.assertNotIn("block_m2_means", baseline)

            def check(changed):
                np.savez(path, **changed)
                with self.assertRaises(ValueError):
                    run_parallel(resume=True, **args)

            for key in ("hist_r", "pending_u_sum", "hist_beta_ref"):
                with self.subTest(missing=key):
                    check({k: v for k, v in baseline.items() if k != key})
            for size in (0, -1, 2):
                with self.subTest(hist_bin_size=size):
                    meta = json.loads(baseline["meta_json"].item())
                    meta["hist_bin_size"] = size
                    check(dict(baseline, meta_json=json.dumps(meta)))
            check(dict(baseline, acc_w_e=np.array([0, 1]), acc_su2_e=np.array([0, 1])))
            for key in ("acc_w_e", "acc_wy_e", "acc_ang_wy_e", "acc_mp_wy_e",
                        "acc_corr_w_exp", "hist_u_exp"):
                with self.subTest(fractional_exponent=key):
                    check(dict(baseline, **{key: baseline[key].astype(float) + 0.9}))

            for key in ("hist_u", "pending_u_sum"):
                with self.subTest(negative_history_weight=key):
                    negative = baseline[key].copy()
                    negative.flat[0] = -1.0
                    check(dict(baseline, **{key: negative}))

            low_keys = set()
            for prefix in ("acc_w_lo", "acc_wy_lo", "acc_ang_wy_lo", "acc_mp_wy_lo"):
                mantissa, exponent = prefix + "_m", prefix + "_e"
                low_keys.update((mantissa, exponent))
                with self.subTest(invalid_low_component=prefix):
                    check(dict(baseline, **{exponent: baseline[exponent].astype(float)}))
                    invalid_m = baseline[mantissa].copy()
                    invalid_m.flat[0] = 1.0
                    check(dict(baseline, **{mantissa: invalid_m}))
                    check({k: v for k, v in baseline.items() if k != mantissa})

            # Schema 5 predates remainders. With one unit-weight observation
            # per chain, zero is the exact remainder for every stored sum.
            legacy = {k: v for k, v in baseline.items() if k not in low_keys}
            meta = json.loads(legacy["meta_json"].item())
            meta["schema_version"] = 5
            legacy["meta_json"] = json.dumps(meta)
            np.savez(path, **legacy)
            resumed = run_parallel(resume=True, **args)
            self.assertEqual(resumed["energy"], original["energy"])
            self.assertEqual(resumed["s0"], original["s0"])
            self.assertEqual(resumed["multipoles"]["s0_iso"], original["multipoles"]["s0_iso"])

    def test_worker_correlator_batch_weight_span(self):
        from .afqmc import run_chains_raw

        for weights in ([1e160, 1e160, 1e-200], [1e-200, 1e160, 1e160]):
            def sample_batches(*args, **kwargs):
                raw = run_chains_raw(*args, **kwargs)
                weight = weights[kwargs["measure_offset"]]
                data = raw["correlator_data"]
                data["means_2pt"]["phi_perp"][:] = 1e300 if weight == 1e-200 else 0.0
                data["chain_weights"][:] = weight
                data["chain_weights_xf"] = np.frexp(data["chain_weights"])
                return raw

            with self.subTest(weights=weights), patch(
                "so5_sphere_qmc.afqmc.run_chains_raw", side_effect=sample_batches
            ):
                result = run_parallel(
                    n=2, g=1.0, theta=0.4, slices=4, warmup=0, sweeps=3, chains=3,
                    seed=7, step=0.5, method="pcn", batch_sweeps=1, multipoles=False,
                    bridge_weight=0.1, correlator_tau_steps=[0],
                )
                np.testing.assert_allclose(
                    result["correlators"]["channels"]["phi_perp"]["C"], [5e-61],
                    atol=0.0, rtol=1e-14,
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

    def test_shard_export_and_merge_exact(self):
        with tempfile.TemporaryDirectory() as tmp:
            s0 = Path(tmp) / "shard_0.pkl.gz"
            s1 = Path(tmp) / "shard_1.pkl.gz"
            common = dict(
                n=2, g=1.0, theta=0.8, slices=16, warmup=8, sweeps=10,
                chains=4, step=0.45, method="pcn", backend="banded",
                workers=2, angular=True, multipoles=True,
                correlator_tau_steps=[0, 2, 4], measure_every=2,
                n_anchors=1, min_buffer=2, bridge_weight=0.25,
            )
            r0 = run_parallel(seed=1001, shard_export_path=s0, **common)
            r1 = run_parallel(seed=2001, shard_export_path=s1, **common)
            merged = merge_shard_files([s0, s1])
            self.assertEqual(merged["chains"], 8)
            self.assertEqual(merged["sweeps"], 10)
            self.assertEqual(merged["shard_merge_info"]["shard_count"], 2)
            self.assertEqual(merged["shard_merge_info"]["shard_seeds"], [1001, 2001])
            np.testing.assert_allclose(
                merged["energy_chain_means"],
                r0["energy_chain_means"] + r1["energy_chain_means"],
                atol=1e-14,
            )
            self.assertIn("phi_perp", merged["correlators"]["channels"])
            self.assertTrue(np.isfinite(merged["multipoles"]["s0_iso"]))
            # Duplicate shard seed must fail closed
            with self.assertRaises(ValueError):
                merge_shard_files([s0, s0])


if __name__ == "__main__":
    unittest.main()
