"""Static and mock contracts for the fourteen held N10 resolution sectors."""
from pathlib import Path
import unittest

import check_fitzpatrick_n10_fine_sector as gate
import validate_fitzpatrick_n10_fine_scontrol as scontrol


class N10ResolutionSectorTests(unittest.TestCase):
    def setUp(self):
        root = Path(__file__).parent
        self.job = (root / "fitzpatrick_n10_fine_sector.slurm.sh").read_text(encoding="utf-8")
        self.submit = (root / "submit_fitzpatrick_n10_fine_sectors.sh").read_text(encoding="utf-8")

    def test_two_exact_cohorts_and_sector_counts(self):
        self.assertEqual(gate.COHORT_STATES["coarse"]["00m"], 96)
        self.assertEqual(gate.COHORT_STATES["fine"]["00m"], 128)
        self.assertEqual(gate.COHORT_STATES["fine"]["11m"], 24)
        for item in (
            "cohorts=(coarse fine)",
            "sectors=(00p 00m 10p 10m 20p 20m 11m)",
            "job_count=14",
            "source_states=48; target_states=48; anchor_states=96",
            "source_states=64; target_states=64; anchor_states=128",
            "sector_states=$anchor_states",
            "sector_states=24",
        ):
            self.assertIn(item, self.submit + self.job)

    def test_resources_leave_amd3_free_and_exclude_reserved_nodes(self):
        for item in (
            "coarse:00m) echo xeon8474c-512-0",
            "coarse:00p) echo xeon8474c-512-1",
            "fine:00m) echo xeon8488c-1536-0",
            "coarse:00m) echo 420G",
            "coarse:00p) echo 330G",
            "example-node-384-[1-2],xeon8474c-512-[0-1]",
        ):
            self.assertIn(item, self.submit)
        self.assertNotIn("example-node-384-0", self.submit)
        self.assertNotIn("example-node-384-3", self.submit)
        self.assertNotIn("example-node-384-4", self.submit)
        self.assertNotIn("example-node-384-3", scontrol.ALLOWED_NODES)

    def test_actual_submit_uses_immutable_deployed_script(self):
        self.assertIn('deployment="$shared/versions/fitz_f7e1013_n10resolution_', self.submit)
        self.assertIn('deployed_job="$deployment/fitzpatrick_n10_fine_sector.slurm.sh"', self.submit)
        self.assertIn('submit_one "$cohort" "$sector" "$deployed_job" --parsable', self.submit)
        self.assertIn('submit_one "$cohort" "$sector" "$job_script" --test-only', self.submit)
        self.assertIn("shift 3", self.submit)
        self.assertIn('install -m 0555 "$submitter"', self.submit)
        self.assertIn("plan.tsv > operations.sha256", self.submit)
        self.assertIn('chmod 0555 "$deployment"', self.submit)
        self.assertIn("sha256sum --strict -c operations.sha256", self.job)

    def test_release_barrier_prevents_partial_wave_writes(self):
        self.assertIn('scontrol release "${job_ids[@]}"', self.submit)
        self.assertIn('scancel "${job_ids[@]}"', self.submit)
        self.assertIn("--released", self.submit)
        self.assertIn('authorization="$control/start_authorized.tsv"', self.submit)
        self.assertIn('ln -- "$marker_tmp" "$authorization_marker"', self.submit)
        self.assertIn('[[ "$marker_digest" == "$data_digest" ]] && committed=true', self.submit)
        self.assertIn('if [[ "$committed" != true', self.submit)
        self.assertIn('rm -- "$authorization_tmp" "$marker_tmp" || true', self.submit)
        self.assertIn('authorization="$control/start_authorized.tsv"', self.job)
        self.assertIn("for _ in $(seq 1 600)", self.job)
        self.assertLess(self.job.index("authorization_marker"), self.job.index('mkdir -- "$run_root"'))
        self.assertNotIn("--dependency", self.submit + self.job)
        self.assertNotIn("--stage=point", self.job)

    def test_all_roots_are_preflighted_before_first_submit(self):
        self.assertIn("planned_roots=()", self.submit)
        self.assertIn('[[ "${#planned_roots[@]}" -eq 14 ]]', self.submit)
        self.assertLess(self.submit.index("planned_roots=()"), self.submit.index("mkdir -- \"$deployment\""))

    def test_candidate_scontrol_and_direct_nfs_guards(self):
        base = " ".join((
            "Partition=7day", "ReqNodeList=example-node-384-[1-2],xeon8474c-512-[0-1]", "NodeList=(null)",
            "NumNodes=1", "NumTasks=1", "CPUs/Task=48", "ReqB:S:C:T=0:0:*:1",
            "Requeue=0", "OverSubscribe=NO", "MinMemoryNode=300G",
            "TimeLimit=7-00:00:00", "Dependency=(null)",
        ))
        held = base + " JobState=PENDING Reason=JobHeldUser"
        released = base + " JobState=PENDING Reason=Resources"
        candidates = "example-node-384-[1-2],xeon8474c-512-[0-1]"
        self.assertTrue(scontrol.check(held, candidates, "300G", held=True))
        cluster_range = released.replace("NumNodes=1", "NumNodes=1-1")
        self.assertTrue(scontrol.check(
            cluster_range, candidates, "300G", released=True))
        multi_node_range = released.replace("NumNodes=1", "NumNodes=1-2")
        with self.assertRaises(ValueError):
            scontrol.check(
                multi_node_range, candidates, "300G", released=True)
        self.assertTrue(scontrol.check(
            released, candidates, "300G", released=True))
        with self.assertRaises(ValueError):
            scontrol.check(held, candidates, "300G", released=True)
        assigned_to_reserved_amd3 = released.replace(
            "NodeList=(null)", "NodeList=example-node-384-3")
        with self.assertRaises(ValueError):
            scontrol.check(
                assigned_to_reserved_amd3, candidates, "300G", released=True)
        self.assertIn('--cache-dir="$run_root/cache"', self.job)
        self.assertNotIn("/tmp", self.job)


if __name__ == "__main__":
    unittest.main()
