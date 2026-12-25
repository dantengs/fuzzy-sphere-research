"""Backend selection and same-stream regressions through the production entry points."""
import argparse
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from dqcp_v2 import current_campaign, parallel, so5_pqmc
from dqcp_v2.native.runtime import resolve_measurement


PLAN = dict(N=3, g=1., dt=.04, slices=8, theta=.32, taus=[0., .08], n_anchors=2,
            pairs=[[2, 2], [6, 6], [2, 4], [4, 6]], relatives=[0, 2],
            multiplet_fit_window=[.04, .16])


class ComputeEntryTests(unittest.TestCase):
    def test_cli_preserves_environment_and_accepts_independent_overrides(self):
        parser = argparse.ArgumentParser()
        so5_pqmc._add_backend_arguments(parser)
        self.assertEqual(vars(parser.parse_args([])),
                         dict(layer_backend=None, sampler_backend=None, measurement_backend=None))
        self.assertEqual(vars(parser.parse_args(["--layer-backend", "numba", "--sampler-backend", "python",
                                                 "--measurement-backend", "cpp"])),
                         dict(layer_backend="numba", sampler_backend="python", measurement_backend="cpp"))

    def test_counts_once_per_worker_batch_and_reject_mixed_provenance(self):
        def batch(job):
            return ([dict(chain_id=c) for c in job["chain_ids"]],
                    dict(sampler_backend="cpp", measurement_backend="cpp"),
                    dict(reference_replays=2, near_replays=1, tensor_refinements=3))

        args = dict(n=3, g=1., dt=.04, slices=8, chain_ids=(3, 1, 2), chains_per_worker=2,
                    root_seed=31, task_id="batch", pairs=PLAN["pairs"], block_length=1, sampler="slice_pcn")
        with patch.object(parallel, "_batch_worker", side_effect=batch):
            run = parallel.run_singlet_chains(**args)
        self.assertEqual([c["chain_id"] for c in run["chains"]], [3, 1, 2])
        self.assertEqual(run["execution_backend"], dict(sampler_backend="cpp", measurement_backend="cpp",
                         reference_replays=4, near_replays=2, tensor_refinements=6))
        first = batch(dict(chain_ids=[3, 1]))
        second = batch(dict(chain_ids=[2]))
        second[1]["sampler_backend"] = "python"
        with patch.object(parallel, "_batch_worker", side_effect=[first, second]):
            with self.assertRaisesRegex(RuntimeError, "inconsistent"):
                parallel.run_singlet_chains(**args)

    def test_whole_path_has_no_native_sampler(self):
        args = dict(n=3, g=1., dt=.04, slices=8, chain_ids=(3,), root_seed=31, task_id="entry",
                    pairs=PLAN["pairs"], block_length=1, sampler="whole_path", measurement_backend="python")
        with self.assertRaisesRegex(ValueError, "slice"):
            parallel.run_singlet_chains(**args, sampler_backend="cpp")
        result = parallel.run_singlet_chains(**args, sampler_backend="auto")
        self.assertEqual(result["execution_backend"]["sampler_backend"], "python")
        self.assertEqual(result["chains"][0]["channel_raw_sums"], {})

    def test_python_overrides_environment_and_keeps_checkpoint_schema(self):
        # Exercise real worker batches. Analysis of a three-measurement chain
        # has no physical interpretation and is deliberately omitted.
        with tempfile.TemporaryDirectory() as tmp, patch.dict(os.environ, {
                "DQCP_V2_SAMPLER_BACKEND": "cpp", "DQCP_V2_MEASUREMENT_BACKEND": "cpp"}), patch.object(
                so5_pqmc, "analyze_so5_point", return_value={}):
            doc = so5_pqmc.run_resumable_point(
                dict(PLAN), n_chains=8, warmup=1, block_length=1, batch_chains=4, processes=2,
                output_json=Path(tmp) / "point.json", root_seed=31, task_id="entry",
                propagator_kwargs={"backend": "numpy"}, sampler_backend="python", measurement_backend="python")
            self.assertEqual(len(doc["checkpoint_files"]), 2)
            for row in doc["checkpoint_files"]:
                info = row["execution_backend"]
                self.assertEqual(info["layer_backend"], "numpy")
                for key in ("sampler_backend", "measurement_backend"):
                    self.assertEqual(info[key], "python")
                for key in ("reference_replays", "near_replays", "tensor_refinements"):
                    self.assertEqual(info[key], 0)
            arrays = so5_pqmc.load_verified_checkpoints(doc)
            self.assertFalse(set(info).intersection(arrays))
            np.testing.assert_array_equal(arrays["chain_ids"], np.arange(8))
            self.assertIn("B3_channel_tensor_T", arrays)

    def test_same_seed_production_raw_arrays_and_current_only(self):
        if resolve_measurement("auto") != "cpp":
            self.skipTest("C++ compute library unavailable")
        args = dict(n=3, g=1., dt=.04, slices=8, chain_ids=(3, 1), chains_per_worker=2,
                    root_seed=31, task_id="entry", pairs=PLAN["pairs"], warmup=1, block_length=1,
                    sampler="slice_pcn", bridge_weight=.25, collective_step=.25, all_channels=True,
                    propagator_kind="quadrature_strang2", propagator_kwargs={"backend": "numpy"})
        config = dict(plan=PLAN, seed=31, task_id="entry", propagator_kind="quadrature_strang2",
                      step=.3, warmup=1, block_length=1, measure_every=1, bridge_weight=.25,
                      bridge_theta0=.9, bridge_geometry="orbital_rotating", collective_step=.25,
                      init_mode="gaussian")
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "batch.npz"
            for sampler, measurement in (("python", "python"), ("cpp", "python"),
                                         ("python", "cpp"), ("cpp", "cpp")):
                run = parallel.run_singlet_chains(**args, sampler_backend=sampler, measurement_backend=measurement)
                meta = run["execution_backend"]
                self.assertEqual((meta["sampler_backend"], meta["measurement_backend"]), (sampler, measurement))
                so5_pqmc.save_batch_checkpoint(run, path)
                with np.load(path, allow_pickle=False) as data:
                    if (sampler, measurement) == ("python", "python"):
                        reference = dict(data)
                    self.assertEqual(set(data), set(reference))
                    for key, expected in reference.items():
                        if key.startswith("worst_"):
                            continue  # Tied diagnostic extrema can select different sweeps.
                        if key in ("chain_ids", "final_fields", "final_step", "series_accept"):
                            np.testing.assert_array_equal(data[key], expected, err_msg=key)
                        else:
                            np.testing.assert_allclose(data[key], expected, atol=2e-11, rtol=2e-11,
                                                       equal_nan=False, err_msg=key)
            row = current_campaign._save_chain(config, 3, tmp, "numpy", "cpp", "cpp")
            self.assertEqual(row["execution_backend"]["measurement_backend"], "cpp")
            self.assertEqual(row["execution_backend"]["tensor_refinements"], 0)
            with np.load(row["path"], allow_pickle=False) as data:
                self.assertFalse(set(row["execution_backend"]).intersection(data))
                for key in ("series_weight", "series_accept", "B1_channel_current_J",
                            "B2_channel_current_J", "B3_channel_current_J"):
                    np.testing.assert_allclose(data[key], reference[key][:1], atol=2e-11, rtol=2e-11,
                                               equal_nan=False, err_msg=key)
