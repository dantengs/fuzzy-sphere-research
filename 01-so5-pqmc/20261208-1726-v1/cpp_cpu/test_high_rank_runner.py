"""Runner control-flow and native end-to-end checks in temporary directories."""
import json
from pathlib import Path
import tempfile
import unittest
import sys
import types
from unittest.mock import patch

_ROOT = str(Path(__file__).resolve().parents[1])
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)
from cluster import run_cpp_high_rank_spectrum as runner


class RunnerTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.out=Path(self.tmp.name)
        self.cfg=runner.build_suite("smoke")[0][0]

    def fake(self,**kwargs):
        self.assertEqual(kwargs["engine"],"cpp")
        return {"energy":-1.,"energy_se":.1,"n":kwargs["n"],"g":kwargs["g"],
                "theta":kwargs["theta"],"correlators":{"channels":{
                    "t3":{"eff_gap":[1.,2.],"finite_theta_warning":True,
                          "window_min_exterior_buffer_tau":.1}}}}

    def test_smoke_and_exact_reuse(self):
        result=runner.run_task(self.cfg,(),[],self.out,runner=self.fake)
        reused=runner.run_task(self.cfg,(),[],self.out,runner=lambda **kw:self.fail("unexpected rerun"))
        self.assertEqual(result,reused)
        self.assertEqual(runner.extract_summary([result])["runs"][0]["correlators"],result["correlators"])

    def test_native_cli_and_summary(self):
        args = ["--suite", "smoke", "--preset", "extended", "--chains", "4", "--warmup", "1",
                "--sweeps", "2", "--out-dir", str(self.out), "--add-operator", "pure:extra:1"]
        self.assertEqual(runner.main(args), 0)
        self.assertEqual(runner.main(args + ["--extract-summary"]), 0)
        summary = json.loads((self.out / "summary.json").read_text(encoding="utf-8"))
        channels = summary["runs"][0]["correlators"]["channels"]
        self.assertTrue({"dt4", "ddt3", "t6", "extra"} <= channels.keys())
        self.assertIsNotNone(summary["runs"][0]["observables"]["energy"]["value"])

    def test_projected_ed_and_real_richardson_energy(self):
        tasks = []
        payloads = {}
        runs = []
        for factor in (1, 2):
            tid = "mesh%d" % factor
            task = dict(self.cfg, n=4, chains=4, sweeps=2, warmup=1, task_id=tid,
                        dt=.04/factor, slices=8*factor, min_buffer=factor,
                        correlator_tau_steps=[0, 2*factor], seed=751+factor)
            specs, payloads[tid] = runner.resolve_operators(4, "higher_order", [])
            runs.append(runner.run_task(task, specs, payloads[tid], self.out))
            tasks.append(task)
        records = runner.reconcile(tasks, [("N04", "mesh1", "mesh2")], payloads, self.out)
        energy = records[0]["result"]["observables"]["energy"]
        self.assertAlmostEqual(energy["value"], 2*runs[1]["energy"] - runs[0]["energy"])
        self.assertAlmostEqual(energy["se"], 2*runs[1]["energy_se"] + runs[0]["energy_se"])
        ed = runner.finite_theta_ed(runs[0])
        self.assertIn("t4", ed["correlator_comparison"])
        self.assertIn("singlet_S", ed["correlator_comparison"])

    def test_all_task_and_operator_changes_reject_reuse(self):
        runner.run_task(self.cfg,(),[],self.out,runner=self.fake)
        for key in ("seed","workers","sweeps","warmup","min_buffer","theta"):
            changed=dict(self.cfg); changed[key]+=1
            with self.assertRaisesRegex(ValueError,"fingerprint"):
                runner.run_task(changed,(),[],self.out,runner=self.fake)
        with self.assertRaisesRegex(ValueError,"fingerprint"):
            runner.run_task(self.cfg,(),[{"rank":3}],self.out,runner=self.fake)

    def test_atomic_failure_preserves_old_output(self):
        path=self.out/"output.json"
        runner.atomic_json(path,{"old":1})
        with patch.object(runner.os,"replace",side_effect=OSError("rename failed")):
            with self.assertRaises(OSError):runner.atomic_json(path,{"new":2})
        self.assertEqual(json.loads(path.read_text()),{"old":1})
        self.assertEqual(list(self.out.glob("*.tmp")),[])

    def test_failure_classification(self):
        self.assertEqual(runner.failure_kind(FloatingPointError("no strict Banach contraction")),"certificate_failure")
        self.assertEqual(runner.failure_kind(FloatingPointError("unexpected NaN")),"unexpected_failure")
        self.assertEqual(runner.failure_kind(RuntimeError("no strict Banach contraction")),"unexpected_failure")

    def test_failure_exit_and_manifest(self):
        with patch.object(runner,"resolve_operators",return_value=((),[])), patch.object(
                runner,"run_task",side_effect=FloatingPointError("no strict Banach contraction")):
            code=runner.main(["--out-dir",str(self.out)])
        self.assertEqual(code,1)
        data=json.loads((self.out/"manifest.json").read_text())
        self.assertEqual(data["failures"][0]["status"],"certificate_failure")

    def test_shard_mismatch_rejected_before_merger(self):
        path=self.out/"shards"/(self.cfg["task_id"]+"_s0of1.json")
        runner.atomic_json(path,{"status":"completed","provenance":{"fingerprint":"wrong"}})
        with self.assertRaisesRegex(ValueError,"fingerprint"):
            runner.merge_task(self.cfg,(),[],self.out,1,merger=lambda *a,**k:self.fail("merged invalid input"))

    def test_reconcile_loads_declared_pair_in_any_task_order(self):
        tasks,pairs=runner.build_suite("ed_verify")
        payloads={t["task_id"]:[] for t in tasks}
        for cfg in tasks:
            runner.run_task(cfg,(),[],self.out,runner=self.fake)
        fake=types.ModuleType("so5_sphere_qmc.critical_analysis")
        fake.richardson_extrapolate_dt=lambda a,b:{"observables":{"energy":{"value":-1.,"se":.2}},"gaps":{},"dimensions":{}}
        with patch.dict(sys.modules,{"so5_sphere_qmc.critical_analysis":fake}):
            records=runner.reconcile(list(reversed(tasks)),pairs,payloads,self.out)
        self.assertEqual([r["status"] for r in records],["completed","completed"])
        data=json.loads((self.out/"N05_richardson.json").read_text())
        self.assertAlmostEqual(data["observables"]["energy"]["se"],.3)

    def test_sampling_mode_count_and_raw_provenance(self):
        def fake_shard(**kwargs):
            Path(kwargs["shard_export_path"]).write_bytes(str(kwargs["seed"]).encode())
            return self.fake(**kwargs)
        for index in range(2):
            runner.run_task(self.cfg,(),[],self.out,index,2,runner=fake_shard)
        result=runner.merge_task(self.cfg,(),[],self.out,2,merger=lambda *a,**k:{"energy":-1.})
        self.assertEqual(result["provenance"]["sampling"]["seeds"],
                         [self.cfg["seed"], self.cfg["seed"]+1000003])
        self.assertEqual(len(result["provenance"]["raw_shards"]),2)
        with self.assertRaisesRegex(ValueError,"sampling provenance"):
            runner.merge_task(self.cfg,(),[],self.out,1,merger=lambda *a,**k:self.fail("reuse"))
        with self.assertRaisesRegex(ValueError,"sampling provenance"):
            runner.run_task(self.cfg,(),[],self.out,runner=self.fake)
        # Analysis accepts either internally consistent final sampling mode.
        runner.load_validated(self.out/(self.cfg["task_id"]+".json"),runner.fingerprint(self.cfg,[]))

    def test_checkpoint_namespaces_and_batch_fingerprint(self):
        seen=[]
        def fake(**kwargs):
            seen.append(kwargs)
            if "shard_export_path" in kwargs:
                Path(kwargs["shard_export_path"]).write_bytes(b"raw")
            return self.fake(**kwargs)
        runner.run_task(self.cfg,(),[],self.out,runner=fake)
        for index in range(2):
            runner.run_task(self.cfg,(),[],self.out,index,2,runner=fake)
        self.assertEqual(len({entry["checkpoint_dir"] for entry in seen}),3)
        self.assertTrue(all(entry["resume"] for entry in seen))
        self.assertTrue(all(entry["batch_sweeps"]==self.cfg["batch_sweeps"] for entry in seen))
        with self.assertRaisesRegex(ValueError,"fingerprint"):
            runner.run_task(dict(self.cfg,batch_sweeps=1),(),[],self.out,runner=fake)

    def test_richardson_summary_energy_diagnostics_and_composites(self):
        rich={"observables":{"energy":{"value":-3.,"se":.2}},
              "dimensions":{"t3":{"value":3.,"se":.1},"dt3":{"value":4.,"se":.2}},
              "source_diagnostics":{"coarse":{"eff_gap":[1],"finite_theta_warning":True}},
              "uncertainty_policy":"absolute weighted sum"}
        summary=runner.extract_summary([],richardson=[{"status":"completed","pair":"N5","result":rich}])
        row=summary["richardson"]["N5"]
        self.assertEqual(row["observables"]["energy"]["value"],-3.)
        self.assertEqual(row["source_diagnostics"],rich["source_diagnostics"])
        self.assertAlmostEqual(row["dimension_composites"]["dt3_minus_t3"]["se"],.3)

    def test_legacy_ed_schema_requires_coupling_and_matches_quantities(self):
        refs=runner.ed_entries({"5":{"g_star":1.,"E0":-20.,"channels":{"phi":{"gap":2.,"Delta":.8}}}})
        comparison=runner.compare_ed({"phi_perp":{"value":2.1,"se":.1}},
                                     {"phi_perp":{"value":.9,"se":.2}},refs,5,1.)
        self.assertAlmostEqual(comparison["channels"]["phi_perp"]["gap"]["difference"],.1)
        self.assertEqual(runner.compare_ed({}, {}, refs,5,.9)["status"],"unmatched")

    def test_finite_theta_ed_rejects_matrix_scalar_and_custom_alias(self):
        from cpp_cpu.operators import higher_order_operators, operator_spec
        cfg=dict(self.cfg,n=2)
        specs=[operator_spec(op) for op in higher_order_operators(2)]
        result={"energy":-1.,"provenance":{"task":cfg,"operators":specs},
                "correlators":{"taus":[0.,.08],"channels":{
                    "singlet_S":{"C":[1.,2.]},"phi_perp":{"C":[1.,2.]},
                    "phi_para":{"C":[1.,2.]}}}}
        ed=types.ModuleType("so5_sphere_qmc.ed_correlators")
        ed.exact_correlators=lambda *a,**k:{"energy":-1.,"channels":{
            "singlet_S":[[[1.]],[[2.]]],"phi_perp":[[[1.]],[[2.]]],"phi_para":[1.,2.]}}
        corr=types.ModuleType("so5_sphere_qmc.correlators")
        corr.build_time_pairs=lambda *a,**k:([],{0:[(4,4)],2:[(3,5)]})
        with patch.dict(sys.modules,{"so5_sphere_qmc.ed_correlators":ed,"so5_sphere_qmc.correlators":corr}):
            compared=runner.finite_theta_ed(result)
        self.assertIn("singlet_S",compared["skipped_channels"])
        self.assertIn("phi_perp",compared["skipped_channels"])
        self.assertEqual(compared["correlator_comparison"]["phi_para"]["difference"],[0.,0.])


if __name__=="__main__":
    unittest.main()
