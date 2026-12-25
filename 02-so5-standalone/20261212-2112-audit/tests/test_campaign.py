"""Frozen miniature campaign. Only the submission boundary is mocked."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from frontend import archive, campaign
from tests import test_analysis


class CampaignTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name).resolve()
        self.out = root/"out"
        self.release = root/"release"
        self.blas = root/"blas.so"
        self.exe = self.release/"build"/"dqcp_cpu"
        self.cfg = self.release/"src"/"configs"
        for path in (self.blas,self.exe,self.release/"src"/"cluster"/"chain.sbatch"):
            archive.atomic(path,path.name.encode())
        base = json.loads((Path(__file__).resolve().parents[1]/"configs"/"tiny.json").read_text())
        for g in (1,2):
            archive.write_json(self.cfg/f"g{g}.json",dict(base,g=g,task_id=f"test{g}"))
        (self.cfg/"campaign.json.json").write_bytes((self.cfg/"g2.json").read_bytes())
        self.plan = dict(points=[dict(config=f"g{g}.json",chains=[0,2]) for g in (1,2)])
        manifest = [f"{archive.digest(p)}  {p.relative_to(self.release).as_posix()}"
                    for p in self.release.rglob("*") if p.is_file()]
        manifest.append(f"{archive.digest(self.blas)}  {self.blas}")
        (self.release/"freeze.sha256").write_text("\n".join(manifest)+"\n",encoding="utf8")

    def check_plan(self, **kwargs):
        return campaign.campaign(self.release,self.blas,self.out,self.plan,**kwargs)

    @patch("frontend.campaign.submit.submit")
    def test_reserved_output_rejected_before_first_job(self, submit):
        self.plan["points"][1]["config"] = "campaign.json.json"
        for mode in ("dry-run", "submit"):
            with self.assertRaisesRegex(ValueError, r"output conflicts with campaign\.json"):
                self.check_plan(mode=mode)
        self.assertFalse(self.out.exists())
        submit.assert_not_called()

    @patch("frontend.campaign.submit.submit")
    def test_preflight_all_before_submission(self, submit):
        record = self.check_plan()
        self.assertFalse(self.out.exists())
        self.assertEqual(list(record["points"]),["g1","g2"])
        for bad in (dict(config="../g2.json",chains=[1]),dict(config="g1.json",chains=[1]),
                    dict(config="g2.json",chains=[1,1]),dict(config="g2.json",chains=[False])):
            self.plan["points"][1] = bad
            with self.assertRaises(ValueError):
                self.check_plan(mode="submit")
        self.plan["points"][1] = dict(config="g2.json",chains=[1])
        (self.cfg/"g2.json").write_text("{}")
        with self.assertRaisesRegex(ValueError,"checksum"):
            self.check_plan(mode="submit")
        self.assertFalse(self.out.exists())
        submit.assert_not_called()

    def populate(self, job, cid, incomplete=False):
        fixture = test_analysis.OfflineAnalysis()
        fixture.cfg = json.loads((self.cfg/job.config).read_text())
        fixture.root = job.out
        folder = fixture.chain(cid,incomplete=incomplete)
        gen = folder/"checkpoints"/"1"
        receipt = json.loads((gen/"manifest.json").read_text())
        receipt.update(binary_sha256=archive.digest(self.exe),blas_sha256=archive.digest(self.blas))
        archive.write_json(gen/"manifest.json",receipt)
        archive.atomic(gen/"COMPLETE",archive.digest(gen/"manifest.json").encode())
        folder.rename(job.out/f"chain-{cid}")

    @patch("frontend.campaign.submit.submit")
    def test_independent_reports_and_binding(self, submit):
        record = self.check_plan(mode="submit",node="test")
        self.assertEqual(submit.call_count,2)
        with self.assertRaises(FileExistsError):
            self.check_plan(mode="submit")
        for call in submit.call_args_list:
            job = call.args[0]
            self.assertEqual(job.expected_snapshot,record["release_sha256"])
            self.assertEqual(job.node,"test")
            for cid in job.chains:
                self.populate(job,cid)
        reports = self.check_plan(mode="analyze")["reports"]
        self.assertEqual([r["n_chains"] for r in reports.values()],[2,2])
        self.assertNotEqual(reports["g1"]["problem_id"],reports["g2"]["problem_id"])
        (self.out/"g1"/"chain-0").rename(self.out/"old")
        (self.out/"g2"/"chain-0").rename(self.out/"g1"/"chain-0")
        with self.assertRaisesRegex(ValueError,"unexpected configuration"):
            self.check_plan(mode="analyze")
        self.plan["points"].pop()
        with self.assertRaisesRegex(ValueError,"plan or release"):
            self.check_plan(mode="analyze")

    @patch("frontend.campaign.submit.submit")
    def test_incomplete_rejected(self, submit):
        self.check_plan(mode="submit")
        job = submit.call_args_list[0].args[0]
        self.populate(job,0)
        self.populate(job,2,incomplete=True)
        with self.assertRaisesRegex(ValueError,"incomplete production chain"):
            self.check_plan(mode="analyze")
