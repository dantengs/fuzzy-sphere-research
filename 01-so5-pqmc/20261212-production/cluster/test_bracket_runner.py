"""Runner contract tests: synthetic files and mocked scheduler only."""
from __future__ import annotations
import contextlib
import copy
import io
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

from cluster import run_cpp_bracket_spectroscopy as runner
from cluster import run_cpp_high_rank_spectrum as hr
from so5_sphere_qmc.correlators import build_time_pairs

ROOT = Path(__file__).resolve().parents[1]


def frozen_fixture():
    return {"tuning_frozen": True, "ed_used": False,
            "summary": {"status": "ok", "gc": 1., "gc_bracket": [.9, 1., 1.1], "dg": .1, "gc_stat": .02}}


class FrozenSourceTests(unittest.TestCase):
    def test_strict_frozen_gate_and_digest(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"frozen.json"
            report = frozen_fixture()
            path.write_text(json.dumps(report))
            source = runner.load_frozen_fss(path)
            self.assertEqual(source["sha256"], hr.file_digest(path))
            self.assertEqual(source["summary"], report["summary"])
            for field, value in (("tuning_frozen", 1), ("tuning_frozen", False), ("ed_used", 0), ("ed_used", True)):
                bad = copy.deepcopy(report); bad[field] = value
                path.write_text(json.dumps(bad))
                with self.assertRaises(ValueError): runner.load_frozen_fss(path)
            for field, value in (("status", "failed"), ("dg", 0), ("dg", float("inf")),
                                 ("gc_bracket", [1, 1, 2]), ("gc_bracket", [0, 1, 2]),
                                 ("gc_bracket", [1, 2, 5]), ("gc_bracket", [1, float("nan"), 2])):
                bad = copy.deepcopy(report); bad["summary"][field] = value
                path.write_text(json.dumps(bad))
                with self.assertRaises(ValueError): runner.load_frozen_fss(path)

    def test_manual_requires_explicit_local_intent(self):
        with self.assertRaises(ValueError): runner.resolve_source(couplings=[.9,1,1.1])
        with self.assertRaises(ValueError): runner.resolve_source(couplings=[.9,1,1.1], allow_manual_couplings=True)
        source = runner.resolve_source(couplings=[.9,1,1.1], allow_manual_couplings=True, suite="bracket_smoke")
        self.assertTrue(source["manual_local_test"])
        source = runner.resolve_source(couplings=[.9,1,1.1], allow_manual_couplings=True, local_test_reason="synthetic integration")
        self.assertEqual(source["local_test_reason"], "synthetic integration")
        with self.assertRaises(ValueError): runner.resolve_source()
        with self.assertRaises(ValueError): runner.resolve_source("missing", [.9,1,1.1], True)

    def test_ed_guard_precedes_all_reference_reads(self):
        with patch.object(Path, "read_bytes", side_effect=AssertionError("ED opened")):
            for bad in ({}, {"tuning_frozen":1,"ed_used":False}, {"tuning_frozen":True,"ed_used":0}):
                with self.assertRaises(ValueError): runner.compare_ed(bad, ["never-open"])

    def test_ed_comparison_matches_exact_n_g_and_both_normalizations(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"ed.json"
            path.write_text(json.dumps({"runs":[{"n":4,"g":1.,"channels":{"phi":{"gap":.3,"Delta":.7}}}]}))
            point = {"n":4,"g":1.,"branch":"center", "gaps":{"phi_perp":{"value":.4,"se":.05}},
                     "delta_J2":{"phi_perp":{"value":.8,"se":.05}}, "free_r":{"phi_perp":{"value":.9,"se":.1}}}
            frozen = {"tuning_frozen":True,"ed_used":False,"per_point":[point, dict(point,g=1.01)]}
            result = runner.compare_ed(frozen, [path])
            self.assertEqual(result["status"], "matched")
            row = result["comparisons"][0]
            self.assertAlmostEqual(row["delta_J2"]["channels"]["phi_perp"]["gap"]["difference"], .1)
            self.assertAlmostEqual(row["free_r"]["channels"]["phi_perp"]["Delta"]["difference"], .2)
            self.assertEqual(result["comparisons"][1]["delta_J2"]["status"], "unmatched")
            self.assertEqual(runner.compare_ed({"tuning_frozen":True,"ed_used":False}, [path])["status"], "no_matching_spectrum")


class GeometryAndPlanTests(unittest.TestCase):
    def test_run_resume_retains_exact_source_and_sampling(self):
        with tempfile.TemporaryDirectory() as tmp:
            source = runner.resolve_source(couplings=[.9,1,1.1], allow_manual_couplings=True, suite="bracket_smoke")
            cfg = runner.build_suite("bracket_smoke", [.9,1,1.1], source_digest=source["sha256"], frozen_fss_source=source)[0]
            specs, payload = hr.resolve_operators(cfg["n"], cfg["operator_preset"], [])
            calls = []
            def fake(**kwargs):
                self.assertNotIn("branch", kwargs)
                self.assertNotIn("frozen_fss_source", kwargs)
                calls.append(kwargs)
                return {"n":kwargs["n"],"g":kwargs["g"]}
            first = hr.run_task(cfg, specs, payload, tmp, runner=fake)
            second = hr.run_task(cfg, specs, payload, tmp, runner=fake)
            self.assertEqual(len(calls), 1)
            self.assertEqual(first, second)
            self.assertEqual(first["provenance"]["task"]["frozen_fss_source"], source)
            self.assertEqual(first["provenance"]["sampling"]["mode"], "unsharded")
            with self.assertRaises(ValueError):
                hr.run_task(dict(cfg, sweeps=cfg["sweeps"]+1), specs, payload, tmp, runner=fake)

    def test_shard_merge_preserves_full_source_and_no_incomplete_analysis(self):
        with tempfile.TemporaryDirectory() as tmp:
            cfg = runner.build_suite("bracket_smoke", [.9,1,1.1])[0]
            specs, payload = hr.resolve_operators(cfg["n"], cfg["operator_preset"], [])
            def fake(**kwargs):
                Path(kwargs["shard_export_path"]).write_bytes(str(kwargs["seed"]).encode())
                return {"n":kwargs["n"],"g":kwargs["g"]}
            first = hr.run_task(cfg, specs, payload, tmp, 0, 2, runner=fake)
            self.assertEqual(first["provenance"]["sampling"]["mode"], "shard")
            with self.assertRaises(FileNotFoundError):
                hr.merge_task(cfg, specs, payload, tmp, 2, merger=lambda *a,**k:{})
            hr.run_task(cfg, specs, payload, tmp, 1, 2, runner=fake)
            merged = hr.merge_task(cfg, specs, payload, tmp, 2, merger=lambda *a,**k:{})
            self.assertEqual(merged["provenance"]["sampling"]["mode"], "merged")
            self.assertEqual(len(merged["provenance"]["raw_shards"]), 2)
            runner.load_campaign_result(cfg, payload, Path(tmp)/(cfg["task_id"]+".json"), 2)
            with self.assertRaises(ValueError):
                runner.load_campaign_result(cfg, payload, Path(tmp)/(cfg["task_id"]+".json"), 1)

    def test_analysis_and_merge_preserve_production_manifests(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            args = ['--suite', 'bracket_smoke', '--couplings', '.9', '1', '1.1',
                    '--allow-manual-couplings', '--out-dir', tmp, '--only-n', '4',
                    '--only-branch', 'center']
            def fake(task, *unused):
                return {'task_id': task['task_id'], 'provenance': {'task': task}}
            with patch.object(hr, 'run_task', side_effect=fake):
                self.assertEqual(runner.main(args), 0)
            production = {p.name: p.read_bytes() for p in root.glob('bracket_manifest_*.json')}
            self.assertEqual(len(production), 1)
            for modes in (['--analyze'], ['--merge-shards'], ['--merge-shards', '--analyze']):
                with patch.object(hr, 'merge_task', side_effect=fake), \
                     patch.object(runner, 'load_campaign_result', side_effect=fake), \
                     patch('cluster.bracket_spectroscopy_analysis.analyze_spectroscopy', return_value={}):
                    self.assertEqual(runner.main(args+modes), 0)
                self.assertEqual(production, {p.name: p.read_bytes() for p in root.glob('bracket_manifest_*.json')})
                for flag in modes:
                    mode = 'analysis' if flag == '--analyze' else 'merge'
                    summary = json.loads((root/('bracket_'+mode+'_manifest.json')).read_text())
                    self.assertEqual(len(summary['completed']), 1)
                    self.assertEqual(summary['failures'], [])
            with patch.object(runner, 'load_campaign_result', side_effect=FileNotFoundError('missing result')):
                self.assertEqual(runner.main(args+['--analyze']), 1)
            summary = json.loads((root/'bracket_analysis_manifest.json').read_text())
            self.assertEqual(summary['completed'], [])
            self.assertEqual(len(summary['failures']), 1)
            self.assertEqual(production, {p.name: p.read_bytes() for p in root.glob('bracket_manifest_*.json')})

    def test_suite_defaults_and_exact_time_pairs(self):
        for suite, (sizes, preset) in runner.SUITES.items():
            tasks = runner.build_suite(suite, [.9,1.,1.1])
            self.assertEqual(len(tasks), len(sizes)*3)
            self.assertEqual({t["n"] for t in tasks}, set(sizes))
            for task in tasks:
                self.assertEqual(task["operator_preset"], preset)
                self.assertEqual(task["fss_lmax"], task["n"]-1)
                self.assertEqual(task["propagator"], "strang4")
                self.assertFalse(task["multipoles"])
                self.assertTrue(task["avg_spatial"])
                _, mapping = build_time_pairs(task["slices"], task["correlator_tau_steps"],
                    n_anchors=task["n_anchors"], min_buffer=task["min_buffer"], anchor_grid_step=task["anchor_grid_step"])
                for pairs in mapping.values():
                    self.assertEqual(len(pairs), task["n_anchors"])
                    self.assertEqual(set(pairs), {(task["slices"]-b,task["slices"]-a) for a,b in pairs})
                if suite == "bracket_smoke":
                    self.assertEqual(task["theta"], .64)
                    self.assertEqual(task["sweeps"], 4)

    def test_dual_mesh_identical_physical_insertions(self):
        tasks = runner.build_suite("bracket_onebody", [.9,1.,1.1], dual_dt=True, dual_dt_n=[12])
        self.assertEqual(len(tasks), 18)
        for branch in runner.BRANCHES:
            pair = [t for t in tasks if t["n"] == 12 and t["branch"] == branch]
            physical = []
            for t in pair:
                points, _ = build_time_pairs(t["slices"], t["correlator_tau_steps"], n_anchors=t["n_anchors"], min_buffer=t["min_buffer"], anchor_grid_step=t["anchor_grid_step"])
                physical.append([(round(a*t["dt"],12),round(b*t["dt"],12)) for a,b in points])
            self.assertEqual(physical[0], physical[1])

    def test_ids_distinguish_exact_couplings_sources_and_sampling(self):
        a = runner.build_suite("bracket_smoke", [.9,1.,1.1], source_digest="a")
        b = runner.build_suite("bracket_smoke", [.90000000000001,1.,1.1], source_digest="a")
        c = runner.build_suite("bracket_smoke", [.9,1.,1.1], source_digest="b")
        self.assertNotEqual(a[0]["task_id"], b[0]["task_id"])
        self.assertNotEqual(a[0]["task_id"], c[0]["task_id"])
        self.assertEqual(a, runner.build_suite("bracket_smoke", [.9,1.,1.1], source_digest="a"))
        self.assertNotEqual(hr.fingerprint(a[0], []), hr.fingerprint(dict(a[0], workers=2), []))
        self.assertNotEqual(hr.sampling_fingerprint(a[0], [], hr.sampling_plan(a[0])),
                            hr.sampling_fingerprint(a[0], [], hr.sampling_plan(a[0], "shard", 1, 0)))

    def test_plan_uses_exact_fingerprints_and_source(self):
        with tempfile.TemporaryDirectory() as tmp:
            plan = Path(tmp)/"plan.json"
            args = ["--suite","bracket_smoke","--couplings",".9","1","1.1", "--allow-manual-couplings",
                    "--out-dir",tmp,"--write-plan",str(plan),"--shard-count","2"]
            self.assertEqual(runner.main(args), 0)
            data = json.loads(plan.read_text())
            self.assertEqual(len(data["production_commands"]), 12)
            for command in data["production_commands"]:
                self.assertEqual(command.count("--workers"), 1)
                self.assertEqual(command[command.index("--workers")+1], "1")
            for row in data["sampled_table"]:
                self.assertEqual(row["fingerprint"], hr.fingerprint(row["task"], row["operators"]))
                self.assertEqual(row["task"]["frozen_fss_source"], data["frozen_fss_source"])
            self.assertIn("--merge-shards", data["analysis_command"])
            self.assertIn("afterok:", data["analysis_command"][1])

    def test_invalid_geometry_and_counts(self):
        for kwargs in ({"dt":.03}, {"c_theta":0}, {"n_anchors":0}, {"n_anchors":3}, {"chains":1}, {"sizes":[4,4]}, {"fss_lmax":0}):
            with self.assertRaises(ValueError): runner.build_suite("bracket_smoke", [.9,1,1.1], **kwargs)
        self.assertEqual(runner.build_suite("bracket_smoke", [.9,1,1.1], fss_lmax=40)[0]["fss_lmax"],3)
        self.assertEqual(runner.build_suite("bracket_smoke", [.9,1,1.1], c_theta=.5)[0]["theta"],.96)


def bash_binary():
    git = Path("C:/Program Files/Git/bin/bash.exe")
    return str(git) if git.exists() else shutil.which("bash")


@unittest.skipUnless(bash_binary(), "bash unavailable")
class SlurmContractTests(unittest.TestCase):
    def test_syntax_lf_and_resources(self):
        for name in ("epyc9755_bracket_spec.sbatch", "analyze_bracket_spec.sbatch", "submit_bracket_spec_epyc9755.sh"):
            path = ROOT/"cluster"/name
            self.assertNotIn(b"\r", path.read_bytes())
            subprocess.run([bash_binary(), "-n", str(path)], check=True, capture_output=True)
        prod = (ROOT/"cluster/epyc9755_bracket_spec.sbatch").read_text()
        analysis = (ROOT/"cluster/analyze_bracket_spec.sbatch").read_text()
        for text in ("--cpus-per-task=256", "--mem=240G", "--hint=nomultithread", "--threads-per-core=1"):
            self.assertIn(text, prod)
        self.assertIn("--cpus-per-task=4", analysis)
        self.assertIn("--mem=32G", analysis)
        self.assertNotIn("worker_args=", analysis)

    def test_template_preserves_explicit_workers(self):
        with tempfile.TemporaryDirectory() as tmp:
            stub = Path(tmp)/"python_stub.sh"
            stub.write_bytes(b'#!/bin/bash\nprintf "%s\\n" "$@"\n')
            stub.chmod(0o755)
            env = dict(os.environ, PQMC_WORKDIR=str(ROOT), PQMC_PYTHON=str(stub), SLURM_CPUS_PER_TASK="256")
            env.pop("SLURM_JOB_ID", None)
            for name in ("epyc9755_bracket_spec.sbatch", "analyze_bracket_spec.sbatch"):
                result = subprocess.run([bash_binary(), str(ROOT/"cluster"/name), "--workers", "7"], env=env, check=True, capture_output=True, text=True)
                self.assertEqual(result.stdout.splitlines().count("--workers"), 1)
                self.assertNotIn("256", result.stdout.splitlines())
                self.assertEqual(result.stderr, "")
                result = subprocess.run([bash_binary(), str(ROOT/"cluster"/name), "--workers=7"], env=env, check=True, capture_output=True, text=True)
                self.assertEqual(result.stdout.splitlines().count("--workers=7"), 1)
                self.assertNotIn("--workers", result.stdout.splitlines())
                self.assertEqual(result.stderr, "")
                with_metadata = dict(env, SLURM_JOB_ID="123")
                result = subprocess.run([bash_binary(), str(ROOT/"cluster"/name)], env=with_metadata, check=True, capture_output=True, text=True)
                self.assertIn("JOB_ID=123", result.stderr)
                self.assertNotIn("JOB_ID=123", result.stdout)
                if name.startswith("epyc"):
                    self.assertEqual(result.stdout.splitlines().count("--workers"), 1)
                    self.assertIn("256", result.stdout.splitlines())
                else:
                    self.assertNotIn("--workers", result.stdout.splitlines())

    def test_submitter_dry_run_never_calls_sbatch(self):
        # Isolate .so existence check and shell artifacts from the working tree.
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            (work/"cluster").mkdir(); (work/"cpp_cpu").mkdir()
            (work/"cpp_cpu/libdqcp_cpu.so").write_bytes(b"synthetic existence sentinel")
            shutil.copy(ROOT/"cluster/submit_bracket_spec_epyc9755.sh", work/"cluster")
            script = work/"cluster/run_cpp_bracket_spectroscopy.py"
            script.write_text("import sys\nsys.path.insert(0,"+repr(str(ROOT))+")\nfrom cluster.run_cpp_bracket_spectroscopy import main\nraise SystemExit(main())\n")
            frozen = work/"frozen.json"; frozen.write_text(json.dumps(frozen_fixture()))
            env = dict(os.environ, PQMC_PYTHON=sys.executable, PQMC_BRACKET_SUITE="bracket_smoke",
                       PQMC_BRACKET_WORKERS="4", PQMC_BRACKET_CHAINS="4", DRY_RUN="1",
                       PYTHONPATH=os.pathsep.join(str(Path(x).resolve()) for x in sys.path if x))
            out = work/"chosen_output"
            result = subprocess.run([bash_binary(), str(work/"cluster/submit_bracket_spec_epyc9755.sh"),
                "--sizes", "4", "5", "--out-dir", "chosen_output", "--frozen-fss", frozen.as_posix()],
                env=env, text=True, encoding='utf-8', errors='replace', capture_output=True)
            self.assertEqual(result.returncode, 0, result.stdout+result.stderr)
            receipt = json.loads((out/"submission_receipt.json").read_text())
            jobs = receipt["production_jobs"]
            self.assertEqual(len(jobs), 6)
            self.assertTrue(jobs[0]["task_id"].startswith("N05_"))
            self.assertTrue(receipt["dry_run"])
            self.assertEqual(receipt["analysis_job"]["dependency"], "afterok:"+":".join(j["job_id"] for j in jobs))
            self.assertEqual(receipt["analysis_job"]["command"].count("--workers"), 1)
            self.assertTrue((out/"submission_commands.sh").exists())
            # Environment defaults and either explicit spelling produce exactly
            # one shard-count argument in production and afterok analysis.
            for index, (flags, default_shards, expected) in enumerate([
                    ([], '2', 2), (['--shard-count', '2'], '1', 2),
                    (['--shard-count=2'], '1', 2), (['--shard-count=1'], '2', 1)]):
                directory = 'shard_case_'+str(index)
                sharded_env = dict(env, PQMC_BRACKET_SHARDS=default_shards)
                result = subprocess.run([bash_binary(), str(work/'cluster/submit_bracket_spec_epyc9755.sh'),
                    '--sizes', '4', '5', '--out-dir', directory, '--frozen-fss', frozen.as_posix()]+flags,
                    env=sharded_env, text=True, encoding='utf-8', errors='replace', capture_output=True)
                self.assertEqual(result.returncode, 0, result.stdout+result.stderr)
                receipt = json.loads((work/directory/'submission_receipt.json').read_text())
                self.assertEqual(len(receipt['production_jobs']), 6*expected)
                commands = [j['command'] for j in receipt['production_jobs']]+[receipt['analysis_job']['command']]
                for command in commands:
                    self.assertEqual(sum(arg.split('=', 1)[0] == '--shard-count' for arg in command), 1)
                self.assertEqual('--merge-shards' in receipt['analysis_job']['command'], expected > 1)



if __name__ == "__main__":
    unittest.main()
