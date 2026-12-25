"""Blind campaign geometry, provenance, checkpoint isolation and CLI regression tests."""
import json
import contextlib
import io
from pathlib import Path
import tempfile
import sys
import types
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cluster import run_cpp_g_calibration as cal
from cluster import run_cpp_high_rank_spectrum as hr
from so5_sphere_qmc.correlators import build_time_pairs


class CalibrationRunnerTests(unittest.TestCase):
    def test_grid_seeds_and_matching_physical_insertions(self):
        from so5_sphere_qmc.correlators import build_time_pairs
        tasks,pairs = cal.build_suite()
        self.assertEqual(len(tasks),32)
        self.assertEqual(len(pairs),16)
        self.assertEqual(len({t["seed"] for t in tasks}),32)
        self.assertEqual({t["measure_every"] for t in tasks},{1})
        self.assertEqual({t["n_anchors"] for t in tasks},{8})
        by_id = {t["task_id"]:t for t in tasks}
        def physical(cfg):
            _, mapping = build_time_pairs(cfg["slices"],cfg["correlator_tau_steps"],
                n_anchors=8,min_buffer=cfg["min_buffer"],anchor_grid_step=cfg["anchor_grid_step"])
            self.assertTrue(all(len(ps)==8 for ps in mapping.values()))
            return {round(d*cfg["dt"],12):[(round(a*cfg["dt"],12),round(b*cfg["dt"],12))
                for a,b in ps] for d,ps in mapping.items()}
        for _,coarse,fine in pairs:
            a,b = by_id[coarse],by_id[fine]
            self.assertEqual(physical(a),physical(b))
            actual = cal.validate_geometry(a)["minimum_actual_exterior_tau"]
            if not (a["n"] == 12 and a["theta"] == 6.24):
                self.assertGreaterEqual(actual+1e-12,5*.20*a["n"]**.5)
                alpha=.20*a["n"]**.5
                lags=[d*a["dt"] for d in a["correlator_tau_steps"]]
                self.assertGreaterEqual(max(lags)/alpha,.85)
                self.assertLessEqual(max(lags)/alpha,1.15)
                self.assertGreaterEqual(sum(t>=.5*alpha for t in lags),6)
        self.assertTrue(cal.geometry(12,6.24,.04)[2]["below_design_buffer"])

    def test_legacy_anchor_default_fingerprint_unchanged(self):
        default,pairs = hr.build_suite("ed_verify")
        explicit,_ = hr.build_suite("ed_verify",n_anchors=1)
        self.assertEqual(default,explicit)
        self.assertNotIn("anchor_grid_step",default[0])
        many,_ = hr.build_suite("ed_verify",n_anchors=8)
        self.assertEqual([t["anchor_grid_step"] for t in many],[1,2,1,2])
        self.assertNotEqual(hr.fingerprint(default[0],[]),hr.fingerprint(many[0],[]))

    def test_strict_selection_and_shards(self):
        with tempfile.TemporaryDirectory() as directory:
            base = ["--out-dir",directory]
            for extra in (["--only-task","typo"], ["--only-task","N05_g075_dt02","--only-task","typo"],
                    ["--shard-count","0"],["--shard-index","-1"],["--shard-index","1"],
                    ["--shard-count","2"],["--measure-every","2"],["--n-anchors","0"],
                    ["--shard-index","0","--analyze"],["--ed-reference","never-open.json"]):
                with self.subTest(extra=extra), contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                    cal.main(base+extra)
            self.assertEqual(list(Path(directory).iterdir()),[])

    def test_checkpoint_namespace_tracks_geometry_and_sampling(self):
        cfg = cal.build_suite()[0][0]
        observed=[]
        def fake(**kwargs):
            observed.append(kwargs)
            return {"n":kwargs["n"],"g":kwargs["g"],"theta":kwargs["theta"]}
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            hr.run_task(cfg,(),[],root,runner=fake)
            hr.run_task(cfg,(),[],root,runner=lambda **kw:self.fail("reran completed output"))
            self.assertTrue(observed[0]["resume"])
            self.assertEqual(observed[0]["anchor_grid_step"],1)
            (root/(cfg["task_id"]+".json")).unlink()
            changed=dict(cfg,n_anchors=6)
            hr.run_task(changed,(),[],root,runner=fake)
            self.assertNotEqual(observed[0]["checkpoint_dir"],observed[1]["checkpoint_dir"])
            with self.assertRaisesRegex(ValueError,"fingerprint"):
                hr.run_task(cfg,(),[],root,runner=fake)

    def test_ed_not_opened_when_run_fails(self):
        with tempfile.TemporaryDirectory() as directory, patch.object(hr,"resolve_operators",return_value=((),[])), \
                patch.object(hr,"load_validated",side_effect=ValueError("unavailable output")):
            code=cal.main(["--out-dir",directory,"--only-task","N05_g075_dt02","--analyze",
                "--ed-reference","missing-one.json","--ed-reference","missing-two.json"])
            self.assertEqual(code,1)
            manifest=json.loads((Path(directory)/"manifest_N05_g075_dt02.json").read_text())
            self.assertEqual(manifest["failures"][0]["error"],"unavailable output")
            self.assertFalse((Path(directory)/"calibration_ed_comparison.json").exists())

    def test_slurm_files_are_lf(self):
        for name in ("epyc9755_g_cal.sbatch","merge_g_cal.sbatch","submit_g_cal_n5_8_12_epyc9755.sh"):
            raw=(cal.ROOT/"cluster"/name).read_bytes()
            self.assertNotIn(b"\r",raw)
            self.assertTrue(raw.startswith(b"#!/bin/bash\n"))

    def test_analysis_freezes_before_both_reference_reads(self):
        events=[]
        module=types.ModuleType("cluster.g_cal_analysis")
        module.analyze_calibration=lambda results,**kw: events.append("tune") or {"frozen":True}
        with tempfile.TemporaryDirectory() as directory:
            out=Path(directory)
            def compare(frozen,paths):
                self.assertTrue((out/"calibration_frozen.json").exists())
                self.assertEqual([str(p) for p in paths],["first.json","second.json"])
                events.append("compare")
                return {"checked":2}
            module.load_blind_comparison=compare
            def fake_load(path,*args):
                return {"task_id":path.stem,"n":5,"g":.75,"theta":5.2,"dt":.02}
            with patch.dict(sys.modules,{"cluster.g_cal_analysis":module}), \
                    patch.object(hr,"resolve_operators",return_value=((),[])), \
                    patch.object(cal,"load_campaign_result",side_effect=lambda cfg,payload,path,count:fake_load(path)), \
                    patch.object(hr,"reconcile",return_value=[]):
                code=cal.main(["--out-dir",directory,"--only-task","N05_g075_dt02",
                    "--only-task","N05_g075_dt01","--analyze","--ed-reference","first.json",
                    "--ed-reference","second.json"])
            self.assertEqual(code,0)
            self.assertEqual(events,["tune","compare"])

    def test_real_preset_plan_and_slurm_arguments(self):
        with tempfile.TemporaryDirectory() as directory:
            out=Path(directory)
            plan=out/"plan.json"
            self.assertEqual(cal.main(["--out-dir",directory,"--shard-count","2",
                "--write-plan",str(plan),"--ed-reference","one.json","--ed-reference","two.json"]),0)
            data=json.loads(plan.read_text())
            self.assertEqual(len(data["sampled_table"]),32)
            self.assertEqual(len(data["production_commands"]),64)
            for row in data["sampled_table"]:
                self.assertIn("stress_Tmn_gevp",{op["name"] for op in row["operators"]})
                self.assertEqual(row["task"]["operator_preset"],"calibration")
                self.assertEqual(row["fingerprint"],hr.fingerprint(row["task"],row["operators"]))
            self.assertEqual(data["merge_analysis_command"][-4:],["--ed-reference","one.json","--ed-reference","two.json"])
            self.assertEqual(list(out.iterdir()),[plan])
        script=(cal.ROOT/"cluster/submit_g_cal_n5_8_12_epyc9755.sh").read_text()
        self.assertIn("--preset calibration",script)
        self.assertIn("--write-plan",script)
        self.assertIn("submission_commands.sh",script)
        self.assertIn("--analyze-calibration",(cal.ROOT/"cluster/merge_g_cal.sbatch").read_text())

    def test_actual_merged_payload_reconcile_and_analyze(self):
        tasks,pairs=cal.build_suite()
        tasks=tasks[:2]
        with tempfile.TemporaryDirectory() as directory:
            out=Path(directory)
            def fake(**kw):
                Path(kw["shard_export_path"]).write_bytes(b"mock shard; merger explicitly stubbed")
                return {"n":kw["n"],"g":kw["g"],"theta":kw["theta"],
                    "energy":-1.,"energy_se":.1,"dt":kw["theta"]/kw["slices"]}
            payloads={}
            for cfg in tasks:
                cfg.update(operator_preset="calibration",operator_additions=[])
                specs,payload=hr.resolve_operators(cfg["n"],"calibration",[])
                payloads[cfg["task_id"]]=payload
                for index in range(2):
                    hr.run_task(cfg,specs,payload,out,index,2,runner=fake)
                hr.merge_task(cfg,specs,payload,out,2,merger=lambda *a,**kw:
                    {"n":5,"g":.75,"theta":5.2,"dt":cfg["dt"],"energy":-1.,"energy_se":.1})
                result=cal.load_campaign_result(cfg,payload,out/(cfg["task_id"]+".json"),2)
                self.assertEqual(result["provenance"]["sampling"]["mode"],"merged")
                with self.assertRaisesRegex(ValueError,"shard_count"):
                    cal.load_campaign_result(cfg,payload,out/(cfg["task_id"]+".json"),1)
            records=hr.reconcile(tasks,pairs[:1],payloads,out,independent_meshes=True)
            self.assertEqual(records[0]["status"],"completed")
            self.assertAlmostEqual(records[0]["result"]["observables"]["energy"]["se"],.1*5**.5)
            args=["--out-dir",directory,"--shard-count","2","--only-task",tasks[0]["task_id"],
                "--only-task",tasks[1]["task_id"]]
            self.assertEqual(cal.main(args+["--reconcile-richardson"]),0)
            code=cal.main(args+["--analyze-calibration"])
            self.assertEqual(code,0,json.loads((out/"manifest.json").read_text())["failures"])
            self.assertTrue((out/"calibration_frozen.json").exists())

    def test_independent_reconcile_rejects_overlapping_streams(self):
        tasks,pairs=cal.build_suite()
        tasks=tasks[:2]
        tasks[1]["seed"]=tasks[0]["seed"]
        with tempfile.TemporaryDirectory() as directory:
            for cfg in tasks:
                hr.run_task(cfg,(),[],directory,runner=lambda **kw:{"n":kw["n"],"g":kw["g"],
                    "theta":kw["theta"],"energy":-1.,"energy_se":.1})
            payloads={t["task_id"]:[] for t in tasks}
            with self.assertRaisesRegex(ValueError,"disjoint seeds"):
                hr.reconcile(tasks,pairs[:1],payloads,directory,independent_meshes=True)
            legacy=hr.reconcile(tasks,pairs[:1],payloads,directory)
            self.assertAlmostEqual(legacy[0]["result"]["observables"]["energy"]["se"],.3)

    def test_deep_n8_n12_and_point_suites_geometry_and_disjoint_seeds(self):
        from so5_sphere_qmc.correlators import build_time_pairs, summarize_correlators
        t8, p8 = cal.build_suite("ed_g_cal_n8_deep", n_anchors=8)
        t12, p12 = cal.build_suite("ed_g_cal_n12_deep", n_anchors=2)
        tpt, ppt = cal.build_suite("ed_g_cal_point", n_anchors=2, point_n=12, point_g=0.9876, point_label="N12_gstarB")
        self.assertEqual((len(t8), len(p8), len(t12), len(p12), len(tpt), len(ppt)), (10, 5, 10, 5, 2, 1))
        all_tasks = t8 + t12 + tpt
        self.assertEqual(len({t["seed"] for t in all_tasks}), len(all_tasks))
        for suite_tasks, suite_pairs in ((t8, p8), (t12, p12), (tpt, ppt)):
            by_id = {t["task_id"]: t for t in suite_tasks}
            for _, coarse_id, fine_id in suite_pairs:
                a, b = by_id[coarse_id], by_id[fine_id]
                ga = cal.validate_geometry(a)
                gb = cal.validate_geometry(b)
                self.assertEqual(ga["physical_lags"], gb["physical_lags"])
                self.assertAlmostEqual(ga["minimum_actual_exterior_tau"], gb["minimum_actual_exterior_tau"], places=12)
                alpha = 0.20 * (a["n"] ** 0.5)
                self.assertGreaterEqual(ga["minimum_actual_exterior_tau"] + 1e-12, 5.0 * alpha)
                self.assertGreaterEqual(max(ga["physical_lags"]) / alpha, 1.30)
                _, ma = build_time_pairs(a["slices"], a["correlator_tau_steps"], n_anchors=a["n_anchors"],
                                         min_buffer=a["min_buffer"], anchor_grid_step=a["anchor_grid_step"])
                _, mb = build_time_pairs(b["slices"], b["correlator_tau_steps"], n_anchors=b["n_anchors"],
                                         min_buffer=b["min_buffer"], anchor_grid_step=b["anchor_grid_step"])
                pa = {round(d*a["dt"], 12): [(round(x*a["dt"], 12), round(y*a["dt"], 12)) for x, y in ps] for d, ps in ma.items()}
                pb = {round(d*b["dt"], 12): [(round(x*b["dt"], 12), round(y*b["dt"], 12)) for x, y in ps] for d, ps in mb.items()}
                self.assertEqual(pa, pb)
        # Verify deep-lag current_J window scaling AND singlet_S matched diff_shift_tau across coarse/fine meshes
        import numpy as np
        rng = np.random.default_rng(12345)
        taus = np.round(np.arange(0, 25) * 0.04, 12)
        chains = 16
        c_j = np.exp(-3.14 * taus)[None, :] * (1.0 + 1e-3 * rng.normal(size=(chains, len(taus))))
        c_phi = np.exp(-0.93 * taus)[None, :] * (1.0 + 1e-3 * rng.normal(size=(chains, len(taus))))
        s_mat = np.zeros((chains, len(taus), 3, 3))
        st_mat = np.zeros((chains, len(taus), 2, 2))
        for ti, tau in enumerate(taus):
            s_mat[:, ti] = np.diag([np.exp(-4.4 * tau), np.exp(-6.5 * tau), np.exp(-8.0 * tau)]) + 0.2
            st_mat[:, ti] = np.diag([np.exp(-4.7 * tau), np.exp(-7.4 * tau)])
        s_mat += 1e-4 * rng.normal(size=s_mat.shape)
        s_mat = 0.5 * (s_mat + s_mat.swapaxes(-1, -2))
        st_mat += 1e-4 * rng.normal(size=st_mat.shape)
        st_mat = 0.5 * (st_mat + st_mat.swapaxes(-1, -2))
        s1 = np.full((chains, len(taus), 3), 0.1)
        summaries = []
        for factor, dt in ((1, 0.04), (2, 0.02)):
            merged = {
                "n": 12, "dt": dt, "theta": 8.96, "slices": round(8.96 / dt),
                "anchor_grid_step": factor,
                "taus": taus.tolist(),
                "tau_steps": [i * factor for i in range(len(taus))],
                "singlet_labels": ["H_pair", "V2_pair", "V4_pair"],
                "block_metadata": {"stress_Tmn_gevp": {"kind": "PairStressGEVP", "labels": ["V0", "V2"], "component": "real"}},
                "means_2pt": {"current_J": c_j, "phi_perp": c_phi, "singlet_S": s_mat, "stress_Tmn_gevp": st_mat},
                "means_1pt_t2": {"singlet_S": s1}, "means_1pt_t1": {"singlet_S": s1},
            }
            summaries.append(summarize_correlators(merged))
        self.assertEqual(summaries[0]["channels"]["singlet_S"]["diff_shift_tau"], summaries[1]["channels"]["singlet_S"]["diff_shift_tau"])
        self.assertAlmostEqual(summaries[0]["channels"]["singlet_S"]["diff_shift_tau"], 0.08, places=12)
        self.assertEqual(summaries[0]["channels"]["current_J"]["fit_window_taus"], summaries[1]["channels"]["current_J"]["fit_window_taus"])
        self.assertAlmostEqual(summaries[0]["channels"]["current_J"]["fit_window_taus"][0], 0.56, places=12)
        self.assertAlmostEqual(summaries[0]["channels"]["phi_perp"]["fit_window_taus"][0], 0.44, places=12)


if __name__ == "__main__":
    unittest.main()
