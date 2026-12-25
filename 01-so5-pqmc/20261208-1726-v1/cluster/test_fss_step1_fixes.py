"""End-to-end synthetic Step 1 tests. No real campaign or reference input."""
from __future__ import annotations

import ast
import copy
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from cluster import audit_fss_step1 as audit
from cluster.analyze_fss_core_therm import _synthetic_result_from_exact
from cluster.fss_step1_windows import analyze_staged_windows


def fixture(root, n=4, g=.9, continued=False, seed=17):
    """Dyadic integer increments with common chain labels and noisy slow modes."""
    tid = "rf_N%02d_g%.2f_strang4_dt0.04" % (n, g)
    spec = dict(n=n, g=g, task_id=tid, continued=continued,
                parent="ct_N%02d_g%.2f_strang4_dt0.04" % (n, g) if continued else None,
                stages=list(range(800, 4801 if continued else 2401, 800)))
    rng = np.random.default_rng(seed)
    chains = 12
    weights = [0]*chains
    sums = [[0]*(3*n+1) for _ in range(chains)]
    energies = [0]*chains
    records = {}
    for stage in spec["stages"]:
        for c in range(chains):
            w = int(rng.integers(20, 40))
            s0 = 10000+int(rng.integers(-50, 51))
            first = 4000+int(1500*(g-1)*(n/4)**.7)+int(rng.integers(-30, 31))
            spectrum = [s0, first]+[int(5/(k*k))+int(rng.integers(-2, 3)) for k in range(2, n)]
            para = spectrum.copy()
            para[0] += int(rng.integers(-3, 4))
            current = [0]+[100//(k*k) for k in range(1, n)]
            row = para+spectrum+current+[20000+int(rng.integers(-30, 31))]
            weights[c] += w
            for k, y in enumerate(row):
                sums[c][k] += w*y
            energies[c] += w*(-100+c+int(rng.integers(-2, 3)))
        ex = (weights.copy(), 0, [r.copy() for r in sums], -14, n)
        raw = _synthetic_result_from_exact({}, ex, str(stage))
        cfg = dict(n=n, g=g, theta=4., slices=100, dt=.04, warmup=1000,
                   workers=2, chains=chains, seed=seed, step=.1, auto_tune_step=True,
                   bridge_weight=.25, bridge_theta0=.9, method="pcn", backend="banded",
                   engine="cpp", propagator="strang4", fss_lmax=n-1, sweeps=stage,
                   task_id=tid+"_cum%04d" % stage)
        raw.update(cfg)
        sampling = dict(mode="unsharded", seeds=[seed], chains=[chains], shard_count=1,
                        shard_index=None)
        raw["provenance"] = dict(task=cfg, operators=[], sampling=sampling,
            fingerprint=audit._fingerprint(cfg, []),
            sampling_fingerprint=audit._fingerprint(dict(cfg, sampling=sampling), []))
        raw["energy_chain_means"] = [e/w for e, w in zip(energies, weights)]
        raw["tuned_step_by_chain"] = [.1]*chains
        raw["fss"] = {"fss_chain_means": copy.deepcopy(raw["fss_chain_means"])}
        records[stage] = raw
        (root/(tid+"_cum%04d.json" % stage)).write_text(json.dumps(raw), encoding="utf-8")
    (root/("refine_manifest_"+tid+".json")).write_text(json.dumps(dict(
        campaign="refine_n16_32_5x11", completed=[tid], failures=[])), encoding="utf-8")
    return spec, records


class IntegrityTests(unittest.TestCase):
    def test_exact_campaign_inventory(self):
        specs = audit.expected_specs()
        self.assertEqual(len(specs), 55)
        self.assertEqual(sum(len(s["stages"]) for s in specs), 261)
        self.assertEqual(sum(s["continued"] for s in specs), 32)

    def test_exact_dyadic_encoding_and_shape(self):
        a = ([3, 5], -1, [[1]*7, [3]*7], -2, 2)
        b = ([6, 10], -2, [[2]*7, [6]*7], -3, 2)
        self.assertTrue(audit.exact_equal(a, b))
        self.assertTrue(audit.exact_equal(audit.exact_sum([a, a]),
                         ([6, 10], -1, [[2]*7, [6]*7], -2, 2)))
        self.assertFalse(audit.exact_equal(a, (b[0], b[1], [[2], [6]], -3, 2)))

    def test_fresh_closure_and_parent_requirement(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            spec, raw = fixture(root)
            record, _ = audit.audit_point(root, spec, {})
            self.assertTrue(record["passed"])
            self.assertTrue(all(r["closure"] and r["positive_increment"] for r in record["files"]))
            spec["continued"] = True
            spec["parent"] = "ct_missing"
            record, _ = audit.audit_point(root, spec, {})
            self.assertFalse(record["passed"])

    def test_parent_exact_comparison_and_chain_permutation(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            spec, raw = fixture(root, continued=True)
            parents = {}
            for stage in (800, 1600, 2400):
                p = root/(spec["parent"]+"_cum%04d.json" % stage)
                p.write_text(json.dumps(raw[stage]), encoding="utf-8")
                parents[p.name] = p
            record, _ = audit.audit_point(root, spec, parents)
            self.assertTrue(record["passed"])
            modified = copy.deepcopy(raw[1600])
            ex = modified["fss_chain_means"]["exact_dyadic"]
            ex["wy_terms"][0], ex["wy_terms"][1] = ex["wy_terms"][1], ex["wy_terms"][0]
            parents[spec["parent"]+"_cum1600.json"].write_text(json.dumps(modified))
            with self.assertRaisesRegex(ValueError, "parent exact"):
                audit.audit_point(root, spec, parents)

    def test_metadata_fingerprint_and_display_corruption(self):
        with tempfile.TemporaryDirectory() as directory:
            spec, records = fixture(Path(directory))
            for mode in ("metadata", "fingerprint", "display"):
                raw = copy.deepcopy(records[800])
                if mode == "metadata":
                    raw["warmup"] += 1
                elif mode == "fingerprint":
                    raw["provenance"]["fingerprint"] = "bad"
                else:
                    raw["fss_chain_means"]["s_perp"][0][0] += .1
                with self.assertRaises(ValueError):
                    audit.validate_cumulative(raw, spec, 800)

    def test_dt_computed_roundoff_is_recorded_but_mesh_change_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            spec, records = fixture(Path(directory))
            raw = copy.deepcopy(records[800])
            raw['theta'] = raw['provenance']['task']['theta'] = 9.2
            raw['slices'] = raw['provenance']['task']['slices'] = 230
            raw['dt'] = raw['theta']/raw['slices']
            cfg, prov = raw['provenance']['task'], raw['provenance']
            prov['fingerprint'] = audit._fingerprint(cfg, [])
            prov['sampling_fingerprint'] = audit._fingerprint(dict(cfg, sampling=prov['sampling']), [])
            _, report = audit.validate_cumulative(raw, spec, 800)
            self.assertTrue(report['dt_arithmetic_roundoff'])
            raw['dt'] = .040000001
            with self.assertRaisesRegex(ValueError, 'mismatch: dt'):
                audit.validate_cumulative(raw, spec, 800)

    def test_nonpositive_increment_and_incomplete_manifest(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            spec, records = fixture(root)
            bad = copy.deepcopy(records[800])
            bad["sweeps"] = bad["provenance"]["task"]["sweeps"] = 1600
            cfg, prov = bad["provenance"]["task"], bad["provenance"]
            prov["fingerprint"] = audit._fingerprint(cfg, [])
            prov["sampling_fingerprint"] = audit._fingerprint(dict(cfg, sampling=prov["sampling"]), [])
            (root/(spec["task_id"]+"_cum1600.json")).write_text(json.dumps(bad))
            with self.assertRaisesRegex(ValueError, "non-positive incremental"):
                audit.audit_point(root, spec, {})
            (root/("refine_manifest_"+spec["task_id"]+".json")).write_text('{"completed":[],"failures":[]}')
            with self.assertRaisesRegex(ValueError, "manifest"):
                audit.audit_point(root, spec, {})


class PipelineTests(unittest.TestCase):
    def test_valid_count_uses_points_and_excluded(self):
        from cluster.analyze_fss_refine_n16_32 import _run_cal_grid
        fake = {"points": [{"n": 16}, {"n": 20}], "excluded": [{"n": 24}],
                "summary": {"status": "incomplete_evidence"}}
        with tempfile.TemporaryDirectory() as directory:
            with patch("cluster.analyze_fss_refine_n16_32.fa.analyze_calibration", return_value=fake):
                result = _run_cal_grid([], Path(directory), "synthetic", 2)
        self.assertTrue(all(r["n_valid"] == 2 and r["n_total"] == 3 for r in result.values()))

    def test_whole_chain_bootstrap_keeps_all_windows_correlated(self):
        with tempfile.TemporaryDirectory() as directory:
            spec, records = fixture(Path(directory))
            _, internal = analyze_staged_windows(records, spec["n"], bootstrap=4, return_internal=True)
            w = internal["windows"]["801..2400"]
            central, draws = audit.bootstrap_windows({"a": w, "b": w}, spec["n"], spec["g"], 8, 4)
            self.assertEqual(central["a"], central["b"])
            for a, b in zip(draws["a"], draws["b"]):
                for key in audit.FIT_OBSERVABLES:
                    self.assertEqual(a[key], b[key])
            self.assertGreater(np.std([v["S0"] for v in draws["a"]]), 0)

    def test_synthetic_complete_pipeline_fail_closed(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            specs = [fixture(root, n=n, g=g, seed=100*n+i)[0]
                     for n in (4, 5) for i, g in enumerate((.7, .9, 1.1, 1.3, 1.5))]
            report = audit.audit_dataset(root, specs=specs, bootstrap=4, seed=6)
            self.assertTrue(report["integrity_passed"], report["input_errors"])
            self.assertEqual(len(report["per_point"]), 10)
            self.assertEqual(len(report["window_points"]["801..2400"]), 10)
            self.assertGreater(len(report["stationarity"]["tests"]), 0)
            self.assertEqual(report["gate"]["freeze_status"], "NO_GO_FREEZE")
            self.assertEqual(report["gate"]["status"], "UNIDENTIFIED")
            self.assertIn("LOSO", audit.markdown_report(report))
            json.dumps(report, allow_nan=False)

    def test_missing_files_are_machine_readable(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            spec, _ = fixture(root)
            (root/(spec["task_id"]+"_cum1600.json")).unlink()
            report = audit.audit_dataset(root, specs=[spec], bootstrap=2)
            self.assertFalse(report["integrity_passed"])
            self.assertEqual(len(report["inventory"]["missing_files"]), 1)
            self.assertEqual(report["gate"]["status"], "UNIDENTIFIED")

    def test_gate_never_freezes_and_missing_evidence_fails(self):
        crosses = {k: {"pairs": [{"existence_status": "GO"}]} for k in ("R_perp", "Binder")}
        report = audit.evaluate_gate(True, {"passed": True}, crosses, True, True)
        self.assertEqual(report["status"], "GO_STEP2_DESIGN")
        self.assertFalse(report["tuning_frozen"])
        crosses.pop("Binder")
        self.assertEqual(audit.evaluate_gate(True, {"passed": True}, crosses, True, True)["status"], "UNIDENTIFIED")

    def test_unresolved_sensitivity_cannot_pass(self):
        shift = dict(n=24, g=.9, observable="R_perp", difference=.001, paired_bootstrap_se=.001)
        row = dict(n=24, target_g=.9, observable="R_perp", status="accepted", lower_confidence_sensitivity=.2)
        valid = audit.propagate_shifts([shift], {"results": [row]}, .03)
        self.assertTrue(valid["passed"])
        self.assertAlmostEqual(valid["rows"][0]["delta_g_upper"], .015)
        row["lower_confidence_sensitivity"] = 0
        self.assertFalse(audit.propagate_shifts([shift], {"results": [row]}, .03)["passed"])

    def test_output_guard_and_forbidden_input_guard(self):
        with tempfile.TemporaryDirectory() as directory:
            with self.assertRaises(SystemExit):
                audit.main(["--raw-dir", directory, "--out-dir", directory])
            with self.assertRaises(ValueError):
                audit._allowed(Path(directory)/"tcc_reference"/"never_opened.json")

    def test_python39_syntax(self):
        for name in ("audit_fss_step1.py", "fss_step1_models.py", "fss_step1_windows.py",
                     "fss_g_cal_analysis.py", "analyze_fss_refine_n16_32.py", "analyze_fss_phase_a2.py"):
            source = (Path(__file__).parent/name).read_text(encoding="utf-8-sig")
            ast.parse(source, feature_version=(3, 9))


if __name__ == "__main__":
    unittest.main()
