import unittest
from pathlib import Path

HERE=Path(__file__).resolve().parent


class ChargedWorkerStaticTests(unittest.TestCase):
    def test_fail_closed_identity_checks_precede_workspace_and_ed(self):
        text=(HERE/"charged_fg_minimal_worker.jl").read_text(encoding="utf-8")
        self.assertNotIn('open(path,"x")',text)
        self.assertNotIn('open(joinpath(stage,"SHA256SUMS"),"x")',text)
        frozen=text.index("function frozen_inputs")
        identity=text.index("executing worker differs from operator contract",frozen)
        produce=text.index("function produce")
        call=text.index("frozen_inputs(m)",produce)
        workspace=text.index("build_workspace(spec)",produce)
        diagonalize=text.index("diagonalize_sector",produce)
        self.assertLess(frozen,identity)
        self.assertLess(call,workspace)
        self.assertLess(workspace,diagonalize)

    def test_identity_provenance_and_runtime_threads_are_bound(self):
        text=(HERE/"charged_fg_minimal_worker.jl").read_text(encoding="utf-8")
        for token in ("manifest_sha256","operator_contract_sha256","generator_contract_sha256",
                      "project_toml_sha256","project_manifest_sha256","kproj_source_sha256",
                      "julia_version","fuzzified_version","slurm_job_id","provenance.csv"):
            self.assertIn(token,text)
        self.assertIn("Threads.nthreads()==threads",text)

    def test_pilot_invokes_both_python_and_julia_preflights(self):
        text=(HERE/"clusterseu_charged_fg_pilot.slurm.sh").read_text(encoding="utf-8")
        self.assertIn("validate_charged_fg_manifest.py",text)
        self.assertIn("charged_fg_manifest_preflight.jl",text)
        self.assertEqual(text.count("--compiled-modules=no"),2)
        self.assertIn("--check-deployment",text)
        self.assertIn("memory.swap.peak",text)
        self.assertIn("set -o noclobber",text)

    def test_production_script_requires_campaign_admission(self):
        text=(HERE/"clusterseu_charged_fg_production.slurm.sh").read_text(encoding="utf-8")
        self.assertIn("DQCP_CAMPAIGN_ADMISSION_ROOT",text)
        self.assertIn("validate_charged_campaign_task.py",text)
        self.assertIn("#SBATCH --cpus-per-task=4",text)
        self.assertIn("exec bash",text)


if __name__=="__main__":unittest.main()
