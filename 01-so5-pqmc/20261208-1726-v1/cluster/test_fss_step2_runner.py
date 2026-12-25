"""Frozen-plan/runner contracts and tiny real Python-only initialization tests."""
import copy
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from cluster import run_cpp_fss_step2_controls as runner
from cluster.analyze_fss_core_therm import _synthetic_result_from_exact
from so5_sphere_qmc import parallel


def fake_sampler(**kwargs):
    n, c, sweeps = kwargs["n"], kwargs["chains"], kwargs["sweeps"]
    row = [10, 2]+[1]*(n-2)
    exact = ([sweeps]*c, 0, [[sweeps*x for x in row*3+[120]] for _ in range(c)], 0, n)
    result = _synthetic_result_from_exact({}, exact, "test")
    result.update({k: v for k, v in kwargs.items() if k not in ("operators", "progress_label", "checkpoint_dir", "resume")})
    result["dt"] = kwargs["theta"]/kwargs["slices"]
    ckpt = Path(kwargs["checkpoint_dir"])
    ckpt.mkdir(parents=True, exist_ok=True)
    for i in range(min(kwargs["workers"], c)):
        (ckpt/("chunk_%04d.npz" % i)).write_text("synthetic checkpoint placeholder")
    return result


class PlanTests(unittest.TestCase):
    def test_fixed_production_geometries_and_independent_seeds(self):
        specs = runner.build_control_specs()
        self.assertEqual(len(specs), 16)
        self.assertEqual(len({s["cfg"]["seed"] for s in specs}), 16)
        expected_long = {(24, .96): 19.6, (24, 1.15): 16.48,
                         (32, .96): 22.64, (32, 1.15): 19.04}
        for n in (24, 32):
            for g in (.96, 1.15):
                group = [s for s in specs if (s["cfg"]["n"], s["cfg"]["g"]) == (n, g)]
                self.assertEqual(len({(s["arch"], s["constraint"], s["cfg"]["workers"]) for s in group}), 1)
                self.assertEqual(len({s["cfg"]["step"] for s in group}), 1)
                byaxis = {s["axis"]: s for s in group}
                base, half = byaxis["baseline"]["cfg"], byaxis["dt_half"]["cfg"]
                self.assertEqual(base["theta"], half["theta"])
                self.assertEqual(2*base["slices"], half["slices"])
                self.assertEqual(byaxis["theta_long"]["cfg"]["theta"], expected_long[n, g])
                for s in group:
                    self.assertEqual(s["sweep_stages"], [800, 1600, 2400])
                    self.assertEqual(s["cfg"]["warmup"], 1500)
                    self.assertEqual(s["cfg"]["chains"], 256)
                    self.assertLessEqual(abs(s["geometry"]["dt_ulp_error"]), 1)
                    self.assertLessEqual(s["geometry"]["g_theta"], 25)

    def test_filter_and_frozen_execution_reject_mutation(self):
        specs = runner.build_control_specs()
        self.assertEqual(len(runner.select_specs(specs, init_mode="zeros")), 4)
        with self.assertRaises(ValueError):
            runner.select_specs(specs, [specs[0]["task_id"]], "zeros")
        bad = copy.deepcopy(specs[0]); bad["cfg"]["warmup"] = 1
        with self.assertRaises(ValueError):
            runner._validate_spec(bad)
        with self.assertRaises(ValueError):
            runner._guard_output(Path("fss_campaign_20261205")/"new")

    def test_plan_fingerprints(self):
        specs = runner.build_control_specs(smoke=True)
        plan = runner.build_control_plan(specs)
        self.assertEqual(plan["task_count"], 4)
        for s in plan["tasks"]:
            for st in s["sweep_stages"]:
                p = runner.stage_provenance(s, st)
                self.assertEqual(p["fingerprint"], s["stage_fingerprints"][str(st)])
                self.assertEqual(p["task"], s["stage_configs"][str(st)])


class RunnerTests(unittest.TestCase):
    def test_source_output_guard_precedes_directory_or_sampler_writes(self):
        spec = runner.build_control_specs(smoke=True)[0]
        with tempfile.TemporaryDirectory() as temp:
            for tag in ("cpp_cpu", "so5_sphere_qmc"):
                target = Path(temp)/tag/"should_not_exist"
                with self.assertRaises(ValueError):
                    runner.run_control_task(spec, target, lambda **k: self.fail("sampler must not execute"))
                self.assertFalse(target.parent.exists())

    def test_cumulative_reuse_and_partial_failure_manifest(self):
        spec = runner.build_control_specs(smoke=True)[0]
        calls = []
        def sample(**kw):
            calls.append((kw["sweeps"], kw["warmup"], kw["resume"]))
            if kw["sweeps"] == 4:
                raise FloatingPointError("unresolved occupied overlap at bare cut")
            return fake_sampler(**kw)
        with tempfile.TemporaryDirectory() as temp:
            first = runner.run_control_task(spec, temp, sample)
            self.assertEqual(first["completed_stages"], [2])
            self.assertEqual(first["failures"][0]["stage"], 4)
            self.assertTrue(first["failures"][0]["unresolved_bare_cut"])
            final = runner.run_control_task(spec, temp, fake_sampler)
            self.assertEqual(final["completed"], [spec["task_id"]])
            self.assertEqual(final["completed_stages"], [2, 4, 6])
            self.assertEqual(len(final["prior_failures"]), 1)
            with patch.object(runner.hr, "load_validated", wraps=runner.hr.load_validated) as reuse:
                runner.run_control_task(spec, temp, lambda **k: self.fail("completed task rerun"))
                self.assertEqual(reuse.call_count, 3)
        self.assertEqual(calls, [(2, 4, True), (4, 4, True)])

    def test_bad_metadata_and_missing_checkpoint_fail_closed(self):
        spec = runner.build_control_specs(smoke=True)[0]
        with tempfile.TemporaryDirectory() as temp:
            def bad(**kw):
                result = fake_sampler(**kw); result["seed"] += 1
                return result
            result = runner.run_control_task(spec, temp, bad)
            self.assertEqual(result["failures"][0]["exception_class"], "ValueError")
            self.assertFalse(list(Path(temp).glob("*_cum*.json")))
        with tempfile.TemporaryDirectory() as temp:
            def no_checkpoint(**kw):
                result = fake_sampler(**kw)
                for p in Path(kw["checkpoint_dir"]).glob("chunk_*.npz"):
                    p.unlink()
                return result
            result = runner.run_control_task(spec, temp, no_checkpoint)
            self.assertEqual(result["completed_stages"], [2])
            self.assertIn("refusing fresh re-warmup", result["failures"][0]["error"])

    def test_foreign_manifest_is_not_overwritten(self):
        spec = runner.build_control_specs(smoke=True)[0]
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp)/("step2_manifest_"+spec["task_id"]+".json")
            text = '{"task_id":"foreign"}'
            path.write_text(text)
            with self.assertRaises(ValueError):
                runner.run_control_task(spec, temp, fake_sampler)
            self.assertEqual(path.read_text(), text)


class InitializationTests(unittest.TestCase):
    def setUp(self):
        self.kw = dict(n=2, g=.96, theta=.08, slices=2, warmup=1, sweeps=2,
                       chains=2, seed=37, step=.2, method="pcn", backend="banded",
                       engine="python", workers=1, batch_sweeps=1, angular=False,
                       multipoles=False, propagator="strang4", fss_lmax=1, bridge_weight=.25)

    def test_default_and_explicit_gaussian_exact_output_and_metadata(self):
        tasks = []
        worker = parallel._worker_task
        def capture(task):
            tasks.append(task.copy())
            return worker(task)
        with patch.object(parallel, "_worker_task", side_effect=capture):
            old = parallel.run_parallel(**self.kw)
            explicit = parallel.run_parallel(**self.kw, init_mode="gaussian")
        self.assertEqual(tasks[0], tasks[1])
        self.assertNotIn("init_mode", tasks[0])
        self.assertNotIn("init_mode", parallel._expected_ckpt_meta(tasks[0]))
        self.assertEqual(old["fss_chain_means"], explicit["fss_chain_means"])
        self.assertEqual(old["energy_chain_means"], explicit["energy_chain_means"])

    def test_zero_dense_rejected_before_checkpoint_directory_creation(self):
        with tempfile.TemporaryDirectory() as temp:
            target = Path(temp)/"new_checkpoints"
            with self.assertRaisesRegex(ValueError, "requires backend='banded'"):
                parallel.run_parallel(**dict(self.kw, backend="dense", checkpoint_dir=str(target)), init_mode="zeros")
            self.assertFalse(target.exists())

    def test_zero_fields_real_sampler_resume_and_mode_mismatch(self):
        initial = []
        actual = parallel._get_run_chains_fn("python")
        def record(*args, **kwargs):
            initial.append(None if kwargs["initial_fields"] is None else kwargs["initial_fields"].copy())
            return actual(*args, **kwargs)
        with tempfile.TemporaryDirectory() as temp:
            args = dict(self.kw, checkpoint_dir=temp, resume=True)
            with patch.object(parallel, "_get_run_chains_fn", return_value=record):
                zero = parallel.run_parallel(**dict(args, sweeps=1), init_mode="zeros")
                resumed = parallel.run_parallel(**args, init_mode="zeros")
            self.assertTrue(np.all(initial[0] == 0))
            self.assertTrue(np.any(initial[1] != 0))
            with np.load(Path(temp)/"chunk_0000.npz", allow_pickle=False) as data:
                self.assertEqual(json.loads(str(data["meta_json"].item()))["init_mode"], "zeros")
            with self.assertRaisesRegex(ValueError, "init_mode mismatch"):
                parallel.run_parallel(**args)
            direct = parallel.run_parallel(**self.kw, init_mode="zeros")
            self.assertEqual(resumed["fss_chain_means"], direct["fss_chain_means"])
            gaussian = parallel.run_parallel(**self.kw)
            self.assertNotEqual(gaussian["fss_chain_means"], direct["fss_chain_means"])
        with tempfile.TemporaryDirectory() as temp:
            args = dict(self.kw, checkpoint_dir=temp, resume=True)
            parallel.run_parallel(**args)
            with self.assertRaisesRegex(ValueError, "init_mode mismatch"):
                parallel.run_parallel(**args, init_mode="zeros")


if __name__ == "__main__":
    unittest.main()
