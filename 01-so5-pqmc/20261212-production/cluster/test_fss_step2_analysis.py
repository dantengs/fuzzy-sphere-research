"""Synthetic controls only; no production data or reference inputs."""
from __future__ import annotations
import copy
import contextlib
import io
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from cluster.analyze_fss_step2_controls import (
    AXES, OBSERVABLES, PRIMARY, SECONDARY, BLOCK2, REQUIRED,
    _bootstrap_arm, _safe, _slope, analyze_dataset, evaluate_controls, independent_difference, inspect_task, main,
)
from cluster.run_cpp_fss_step2_controls import build_control_specs, stage_provenance, hr
from cluster.analyze_fss_core_therm import _synthetic_result_from_exact
from cluster.fss_step1_windows import summarize_window


def fake_arms():
    arms, slopes = [], []
    for n in (24, 32):
        for g in (.96, 1.15):
            for key in REQUIRED:
                slopes.append({"n": n, "target_g": g, "observable": key, "status": "accepted",
                               "derivative": 1. if n == 24 else 3., "derivative_se": .001,
                               "gof_p": .8, "reduced_chi2": 1., "lower_confidence_sensitivity": 999.})
            for axis in AXES:
                obs = {key: {"mean": .5 if key != "A_rel" else 0., "se": 1e-5, "available": True}
                       for key in OBSERVABLES}
                paired = {key: {"available": True, "diff": 0., "se_diff_paired": 1e-5}
                          for key in OBSERVABLES}
                arms.append({"n": n, "g": g, "axis": axis,
                             "windows": {w: {"obs": copy.deepcopy(obs)} for w in (PRIMARY, SECONDARY, BLOCK2)},
                             "paired": {p: {"observables": copy.deepcopy(paired)} for p in ("tail_drift", "window_shift")}})
    return arms, slopes


def write_task(root, spec, manifest=True, homogeneous=False):
    n, c = spec["cfg"]["n"], spec["cfg"]["chains"]
    for stage in spec["sweep_stages"]:
        wi = [(i+2)*stage for i in range(c)]
        yi = []
        for i, w in enumerate(wi):
            if homogeneous:
                i = 0
            spectrum = [100+i]+[max(1, 10-j) for j in range(n-1)]
            yi.append([w*v for v in spectrum+spectrum+[0]*n+[30000+i]])
        raw = _synthetic_result_from_exact({}, (wi, 0, yi, 0, n), "synthetic")
        prov = stage_provenance(spec, stage)
        raw.update(prov["task"], status="completed", provenance=prov,
                   energy_chain_means=[0. if homogeneous else float(i) for i in range(c)], tuned_step_by_chain=[.4]*c)
        (root/(spec["task_id"]+"_cum%04d.json" % stage)).write_text(json.dumps(raw), encoding="utf-8")
    if manifest:
        record = {"campaign": "fss_step2_controls", "task_id": spec["task_id"],
                  "axis": spec["axis"], "init_mode": spec["init_mode"],
                  "cfg_fingerprint": hr.fingerprint(spec["cfg"], []),
                  "completed": [spec["task_id"]], "completed_stages": spec["sweep_stages"],
                  "stage_files": [spec["task_id"]+"_cum%04d.json" % stage for stage in spec["sweep_stages"]],
                  "failures": []}
        (root/("step2_manifest_"+spec["task_id"]+".json")).write_text(json.dumps(record), encoding="utf-8")


class ControlsTests(unittest.TestCase):
    def test_pure_data_go_and_strict_serialization(self):
        arms, slopes = fake_arms()
        report = evaluate_controls(arms, slopes)
        self.assertEqual(report["status"], "GO_STEP2_CONTROLS")
        self.assertFalse(report["tuning_frozen"])
        self.assertEqual(len(report["single_curve_gates"]), 16)
        self.assertEqual(len(report["cross_size_gates"]), 8)
        self.assertEqual(len(report["independent_arm_contrasts"]), 4*9*2*3)
        self.assertTrue(all("absolute_difference_upper_2se" in r["difference"] for r in report["independent_arm_contrasts"]))
        json.dumps(_safe(report), allow_nan=False)

    def test_large_dt_shift_no_go(self):
        arms, slopes = fake_arms()
        arms[1]["windows"][PRIMARY]["obs"]["Binder"]["mean"] += .1
        report = evaluate_controls(arms, slopes)
        self.assertEqual(report["status"], "NO_GO")
        row = next(r for r in report["single_curve_gates"] if r["n"] == 24 and r["g"] == .96 and r["observable"] == "Binder")
        self.assertFalse(row["checks"]["dt"])

    def test_zero_and_uncertain_derivatives_fail_closed(self):
        arms, slopes = fake_arms()
        slopes[0]["derivative"] = 0.
        report = evaluate_controls(arms, slopes)
        self.assertEqual(report["status"], "NO_GO")
        self.assertEqual(report["single_curve_gates"][0]["status"], "UNCONSTRAINED")
        # Explicitly recompute 2-SE bound instead of accepting cached 1.96-SE.
        slopes[0].update(derivative=1.99, derivative_se=1.)
        self.assertFalse(_slope(slopes, 24, .96, "R_perp")["available"])

    def test_cross_size_slope_difference_is_separate_gate(self):
        arms, slopes = fake_arms()
        for row in slopes:
            row["derivative"] = 2.
        report = evaluate_controls(arms, slopes)
        self.assertEqual(report["control_screen"]["status"], "GO")
        self.assertEqual(report["status"], "NO_GO")
        self.assertTrue(all(r["status"] == "UNCONSTRAINED" for r in report["cross_size_gates"]))

    def test_independent_error_does_not_cancel_identical_chain_order(self):
        a = {"mean": 1., "se": .4}
        result = independent_difference(a, a)
        self.assertAlmostEqual(result["se"], np.sqrt(2)*.4)
        self.assertNotEqual(result["se"], 0.)

    def test_thermal_includes_all_tail_and_window_checks(self):
        arms, slopes = fake_arms()
        arms[2]["paired"]["tail_drift"]["observables"]["lambda_pi2"]["diff"] = .1
        report = evaluate_controls(arms, slopes)
        row = next(r for r in report["single_curve_gates"] if r["n"] == 24 and r["g"] == .96 and r["observable"] == "lambda_pi2")
        self.assertGreater(row["thermal"]["delta_g_upper"], .003)
        self.assertEqual(len(row["thermal"]["components"]), 9)

    def test_missing_binder_cannot_be_dropped(self):
        arms, slopes = fake_arms()
        slopes = [r for r in slopes if r["observable"] != "Binder"]
        report = evaluate_controls(arms, slopes)
        self.assertEqual(report["status"], "NO_GO")
        self.assertTrue(all(r["status"] == "UNCONSTRAINED" for r in report["single_curve_gates"] if r["observable"] == "Binder"))

    def test_shared_baseline_bootstrap_covariance(self):
        arms, slopes = fake_arms()
        draws = np.linspace(-.01, .01, 20)
        for arm in arms:
            arm["_draws"] = {w: {key: draws if arm["axis"] == "baseline" else np.zeros(20)
                                 for key in OBSERVABLES} for w in (PRIMARY, SECONDARY)}
        report = evaluate_controls(arms, slopes)
        cov = np.asarray(report["bootstrap_axis_covariance"][0]["covariance"])
        self.assertGreater(cov[0, 1], 0)
        self.assertAlmostEqual(cov[0, 1], cov[0, 0])
        self.assertTrue(any(r.get("sizes") == [24, 32] for r in report["bootstrap_axis_covariance"]))
        self.assertEqual(report["independent_arm_contrasts"][0]["bootstrap_valid_fraction"], 1.)
        self.assertGreater(report["independent_arm_contrasts"][0]["bootstrap_se"], 0)


class MetadataTests(unittest.TestCase):
    def test_full_production_geometry_raw_pipeline_synthetic_go(self):
        # Real 16-task/48-file/256-chain schema; known constant synthetic fields
        # isolate exact aggregation and gates, without any QMC or ED execution.
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for spec in build_control_specs():
                write_task(root, spec, homogeneous=True)
            _, slopes = fake_arms()
            source = root/'synthetic_step1.json'
            source.write_text(json.dumps(dict(ed_used=False, integrity_passed=True,
                local_sensitivities=dict(results=slopes))),encoding='utf-8')
            report = analyze_dataset(root, source, bootstrap=2)
            self.assertEqual(report['failure_counts']['failed_or_incomplete_tasks'],0)
            self.assertEqual(len(report['arms']),16)
            self.assertEqual(report['status'],'GO_STEP2_CONTROLS')
            self.assertFalse(report['tuning_frozen'])
            self.assertEqual(report['inventory']['expected_stages'],48)
            json.dumps(report,allow_nan=False)

    def test_joint_whole_chain_bootstrap_windows_and_independent_arms(self):
        spec = build_control_specs(smoke=True)[0]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_task(root, spec)
            record, raw = inspect_task(root, spec)
            self.assertTrue(record["passed"])
            windows = {"primary": summarize_window(raw, 4, 3, 6),
                       "secondary": summarize_window(raw, 4, 5, 6)}
            a = _bootstrap_arm(windows, 4, 20, 11)
            b = _bootstrap_arm(windows, 4, 20, 12)
            for key in OBSERVABLES:
                np.testing.assert_array_equal(a["primary"][key], a["secondary"][key])
            self.assertFalse(np.array_equal(a["primary"]["S0"], b["primary"]["S0"]))
            json.dumps(a, allow_nan=False)

    def test_manifest_metadata_and_missing_manifest(self):
        spec = build_control_specs(smoke=True)[0]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_task(root, spec, manifest=False)
            record, _ = inspect_task(root, spec)
            self.assertFalse(record["passed"])
            self.assertEqual(record["errors"][0]["kind"], "manifest")
            write_task(root, spec)
            record, _ = inspect_task(root, spec)
            self.assertTrue(record["passed"], record["errors"])
            path = root/(spec["task_id"]+"_cum0004.json")
            raw = json.loads(path.read_text())
            raw["warmup"] += 1
            path.write_text(json.dumps(raw))
            record, _ = inspect_task(root, spec)
            self.assertFalse(record["passed"])
            self.assertEqual(sum(not s["passed"] for s in record["stages"]), 1)

    def test_exact_increment_must_be_positive(self):
        spec = build_control_specs(smoke=True)[0]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_task(root, spec)
            first = json.loads((root/(spec["task_id"]+"_cum0002.json")).read_text())
            path = root/(spec["task_id"]+"_cum0004.json")
            second = json.loads(path.read_text())
            second["fss_chain_means"] = first["fss_chain_means"]
            path.write_text(json.dumps(second))
            record, _ = inspect_task(root, spec)
            self.assertFalse(record["passed"])
            self.assertTrue(any(e["kind"] == "continuity" for e in record["errors"]))

    def test_full_smoke_inventory_and_failure_counts(self):
        specs = build_control_specs(smoke=True)
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for spec in specs:
                write_task(root, spec)
            step1 = root/"fixed_step1.json"
            step1.write_text(json.dumps({"ed_used": False, "integrity_passed": True,
                                        "local_sensitivities": {"results": []}}))
            report = analyze_dataset(root, step1, bootstrap=2, smoke_only=True)
            self.assertEqual(report["status"], "SMOKE_VALIDATION_ONLY")
            self.assertEqual(report["failure_counts"]["failed_or_incomplete_tasks"], 0)
            history_path = root/("step2_manifest_"+specs[-1]["task_id"]+".json")
            history = json.loads(history_path.read_text())
            history["prior_failures"] = [{"unresolved_bare_cut": True, "error": "synthetic previous numerical failure"}]
            history_path.write_text(json.dumps(history))
            historical = analyze_dataset(root, step1, bootstrap=2, smoke_only=True)
            self.assertEqual(historical["status"], "NO_GO")
            self.assertFalse(historical["controls"]["checks"]["numerical_stability_failure_free"])
            self.assertEqual(historical["failure_counts"]["prior_unresolved_bare_cut_events"], 1)
            self.assertEqual(historical["failure_counts"]["total_bare_cut_events"], 1)
            spec = specs[0]
            manifest = root/("step2_manifest_"+spec["task_id"]+".json")
            data = json.loads(manifest.read_text())
            data.update(completed=[], failures=[{"stage": 4, "unresolved_bare_cut": True, "error": "synthetic unresolved bare cut"}])
            manifest.write_text(json.dumps(data))
            (root/(spec["task_id"]+"_cum0004.json")).unlink()
            report = analyze_dataset(root, step1, bootstrap=2, smoke_only=True)
            self.assertEqual(report["status"], "NO_GO")
            self.assertEqual(report["failure_counts"]["unresolved_bare_cut_events"], 1)
            self.assertEqual(report["failure_counts"]["missing_stage_files"], 1)
            self.assertEqual(report["failure_counts"]["failed_or_incomplete_tasks"], 1)
            self.assertEqual(report["failure_counts"]["total_bare_cut_events"], 2)
            json.dumps(report, allow_nan=False)

    def test_nested_reports_cli_missing_data_is_structured_no_go(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            step1 = root/"fixed_step1.json"
            step1.write_text(json.dumps({"ed_used": False, "integrity_passed": True,
                                        "local_sensitivities": {"results": []}}))
            with contextlib.redirect_stdout(io.StringIO()):
                code = main(["--raw-dir", str(root), "--step1-report", str(step1),
                             "--out-dir", str(root/"reports"), "--bootstrap", "2", "--smoke-only"])
            self.assertEqual(code, 2)
            report = json.loads((root/"reports"/"step2_control_report.json").read_text())
            self.assertEqual(report["status"], "NO_GO")
            self.assertEqual(report["failure_counts"]["missing_stage_files"], 12)
            self.assertTrue((root/"reports"/"step2_control_report.md").is_file())
            self.assertFalse(list((root/"reports").glob("*.tmp")))

    def test_step1_identity_and_blinding_are_required(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root/"fixed_step1.json"
            for fields in ({"ed_used": False}, {"integrity_passed": True},
                           {"ed_used": True, "integrity_passed": True}):
                source.write_text(json.dumps(dict(fields, local_sensitivities={"results": []})))
                with self.assertRaisesRegex(ValueError, "ed_used=false"):
                    analyze_dataset(root, source, bootstrap=2, smoke_only=True)


if __name__ == "__main__":
    unittest.main()
