"""Static contract tests for the single-job N10 coarse cache-only release."""
from pathlib import Path
import unittest


class N10CoarsePointContractTests(unittest.TestCase):
    def setUp(self):
        root = Path(__file__).parent
        self.job = (root / "fitzpatrick_n10_coarse_point.slurm.sh").read_text(encoding="utf-8")
        self.submit = (root / "submit_fitzpatrick_n10_coarse_point.sh").read_text(encoding="utf-8")

    def test_job_is_exactly_the_requested_cache_only_point(self):
        for required in (
            "#SBATCH --partition=7day", "#SBATCH --nodelist=xeon8488c-1536-0",
            "#SBATCH --cpus-per-task=48", "#SBATCH --threads-per-core=1",
            "#SBATCH --exclusive", "#SBATCH --mem=1200G", "#SBATCH --time=36:00:00",
            "#SBATCH --no-requeue", "--nms=10", "--nstates=48 --target-nstates=48 --anchor-nstates=96",
            "--scale=current --scalar-delta-max=4.2 --eig-tol=1e-8 --ncv=0 --num-th=48",
            "--stage=point --cache-only=true --k2-threshold=0.25",
            "check_fitzpatrick_scale_point.py", "point_gate.json",
            "source /etc/profile.d/modules.sh", "module purge", "module load julia/1.11.7",
            'julia_executable=$(command -v julia)', "julia --version",
            '[[ "$julia_version" == \'julia version 1.11.7\' ]]',
            'julia_executable=%s', 'julia_version=%s', 'VERSION==v"1.11.7"',
            'julia_runtime_preflight.log',
        ):
            self.assertIn(required, self.job)
        self.assertNotIn("--stage=sectors", self.job)
        self.assertNotIn("fine_sector", self.job)
        self.assertNotIn("$shared/runtime/julia", self.job)
        self.assertIn('get("julia_version")=="1.11.7"', self.job)

    def test_source_and_resource_guards_fail_closed(self):
        self.assertIn("fitz_f7e1013", self.job)
        self.assertIn("n10scale_f7e1013_merge/mergedcache", self.job)
        self.assertIn("minimum_free_bytes=1319413953331", self.job)
        self.assertIn('df -B1 --output=avail "$run_parent"', self.job)
        self.assertNotIn("df -PB1 --output", self.job)
        self.assertIn("SBATCH_", self.job)
        self.assertIn("SLURM_ARRAY_JOB_ID", self.job)
        self.assertIn('"$(hostname -s)" == xeon8488c-1536-0', self.job)
        self.assertIn('[[ ! -e "$run_root" && ! -L "$run_root" ]]', self.job)
        self.assertIn("physical_accepted=false", self.job)
        self.assertIn("fine_released=false", self.job)
        self.assertNotIn("/tmp", self.job)
        self.assertNotIn("example-node-384-4", self.job)
        self.assertNotIn("xeon8474c-512-0", self.job)

    def test_submitter_has_safe_validation_modes_and_one_submit(self):
        self.assertIn("--dry-run|--test-only", self.submit)
        self.assertIn("mode=local-dry-run", self.submit)
        self.assertIn('df -B1 --output=avail "$run_parent"', self.submit)
        self.assertNotIn("df -PB1 --output", self.submit)
        self.assertIn("sbatch_clean --test-only", self.submit)
        self.assertEqual(self.submit.count("sbatch_clean --parsable"), 1)
        self.assertIn("scontrol show job -o", self.submit)
        self.assertIn("--hold", self.submit)
        self.assertIn("scontrol release", self.submit)
        self.assertIn("scancel", self.submit)
        self.assertIn("validate_fitzpatrick_n10_coarse_scontrol.py", self.submit)
        self.assertNotIn('"$effective" == *"NoRequeue=1"*', self.submit)
        self.assertIn("operations.sha256", self.submit)
        self.assertIn("post_submit.sha256", self.submit)
        self.assertIn("fitz_f7e1013_n10point_", self.submit)
        self.assertNotIn("--dependency", self.submit)
        self.assertNotIn("--nodelist=epyc", self.submit)
        self.assertNotIn("--nodelist=xeon8474c-512-0", self.submit)
        self.assertIn("ReqNodeList", (Path(__file__).with_name(
            "validate_fitzpatrick_n10_coarse_scontrol.py").read_text(encoding="utf-8")))
        self.assertIn("blocked: current merged-cache receipt is not a Julia-1.11.7 cohort", self.submit)


if __name__ == "__main__":
    unittest.main()
