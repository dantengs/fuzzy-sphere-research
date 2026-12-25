"""Submit without contacting Slurm. Simulate queue-time changes before launch."""
import json
import os
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from frontend.archive import digest,pack,read
from frontend.config import prepare
from frontend.frozen import frozen_config
from frontend.submit import submit


class FrozenConfigTests(unittest.TestCase):
    def setUp(self):
        temp=TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root=Path(temp.name).resolve()
        self.release=self.root/"release"
        self.dir=self.release/"src"/"configs"
        self.dir.mkdir(parents=True)
        self.config=self.dir/"tiny.json"
        self.config.write_bytes((Path(__file__).resolve().parents[1]/"configs"/"tiny.json").read_bytes())
        self.blas=self.root/"blas.so"
        self.blas.write_bytes(b"mock")
        self.manifest=self.release/"freeze.sha256"
        self.manifest.write_text(f"{digest(self.config)}  src/configs/tiny.json\n{digest(self.blas)}  {self.blas}\n")
        self.snapshot=digest(self.manifest)
        self.expected=digest(self.config)
        self.args=SimpleNamespace(command="run",release=self.release,blas=self.blas,out=self.root/"out",
                                 node=None,config="tiny.json",chains=[3,9],legacy=None)

    def test_submitted_identity_matches_worker(self):
        with patch("frontend.submit.subprocess.run",return_value=SimpleNamespace(
                returncode=0,stdout="mock-job",stderr="")) as run:
            submit(self.args)
        cmd=run.call_args.args[0]
        self.assertEqual(cmd[0],"sbatch")
        self.assertEqual(cmd[-1],str(self.config))
        env=run.call_args.kwargs["env"]
        cfg,h=frozen_config(self.release,Path(cmd[-1]),env["DQCP_SNAPSHOT"],env["DQCP_CONFIG_SHA256"])
        record=json.loads(next((self.args.out/"audit").glob("*.json")).read_text())
        self.assertEqual((record["config"],record["config_sha256"],record["chain_ids"]),(cfg,h,[3,9]))
        self.assertEqual(h,self.expected)

    def test_added_config_rejected_before_sbatch_and_on_worker(self):
        extra=self.dir/"extra.json"
        extra.write_bytes(self.config.read_bytes())
        self.args.config=extra.name
        with patch("frontend.submit.subprocess.run") as run:
            with self.assertRaisesRegex(ValueError,"exactly once"):
                submit(self.args)
            self.assertEqual([c.args[0][0] for c in run.call_args_list],["sha256sum"])
        with self.assertRaisesRegex(ValueError,"exactly once"):
            frozen_config(self.release,extra,self.snapshot,self.expected)

    def test_queue_changes_rejected(self):
        self.config.write_text(self.config.read_text().replace('"n": 3','"n": 5'))
        with self.assertRaisesRegex(ValueError,"checksum"):
            frozen_config(self.release,self.config,self.snapshot,self.expected)
        self.manifest.write_text(self.manifest.read_text().replace(self.expected,digest(self.config)))
        with self.assertRaisesRegex(ValueError,"manifest changed"):
            frozen_config(self.release,self.config,self.snapshot,self.expected)
        with self.assertRaisesRegex(ValueError,"checksum"):
            frozen_config(self.release,self.config,digest(self.manifest),self.expected)

    def test_same_bytes_are_checked_and_parsed(self):
        read=Path.read_bytes
        def race(path):
            data=read(path)
            if path==self.config:
                path.write_bytes(b"{}")
            return data
        with patch.object(Path,"read_bytes",race):
            cfg,_=frozen_config(self.release,self.config,self.snapshot,self.expected)
        self.assertEqual(cfg["n"],3)

    def test_external_and_duplicate_entries_rejected(self):
        other=self.root/"tiny.json"
        other.write_bytes(self.config.read_bytes())
        with self.assertRaisesRegex(ValueError,"regular frozen config"):
            frozen_config(self.release,other,self.snapshot,self.expected)
        self.manifest.write_text(self.manifest.read_text()*2)
        with self.assertRaisesRegex(ValueError,"exactly once"):
            frozen_config(self.release,self.config,digest(self.manifest),self.expected)

    @unittest.skipUnless("DQCP_TEST_EXE" in os.environ,"requires native solver")
    def test_native_refuses_old_or_mismatched_input_before_sampling(self):
        path=self.root/"run"
        prepare(json.loads(self.config.read_text()),path)
        data=read(path/"input.bin")
        old=data["integers"][:-1]
        wrong=data["integers"].copy()
        wrong[-1]=3
        for i,ints in enumerate((old,wrong)):
            file=self.root/f"bad{i}.bin"
            file.write_bytes(pack(dict(data,integers=ints)))
            result=subprocess.run([os.environ["DQCP_TEST_EXE"],file,path,os.environ["DQCP_TEST_BLAS"],
                                   "bad-version",digest(file),"--stop-after","1"],
                                  capture_output=True,text=True)
            self.assertNotEqual(result.returncode,0)
            self.assertIn("implementation revision",result.stderr)
            self.assertFalse((path/"checkpoints").exists())

    @unittest.skipUnless("DQCP_TEST_EXE" in os.environ,"requires native solver")
    def test_archive_never_mutated_by_native_entry(self):
        path=self.root/"archive"
        prepare(json.loads(self.config.read_text()),path)
        for marker in ("summary.npz","summary.json","COMPLETE"):
            file=path/marker
            file.write_bytes(b"marker")
            before={p.name:digest(p) for p in path.iterdir()}
            inp=path/"input.bin"
            result=subprocess.run([os.environ["DQCP_TEST_EXE"],inp,path,os.environ["DQCP_TEST_BLAS"],
                                   "refuse",digest(inp)],capture_output=True,text=True)
            self.assertNotEqual(result.returncode,0)
            self.assertIn("read-only",result.stderr)
            self.assertEqual(before,{p.name:digest(p) for p in path.iterdir()})
            file.unlink()


if __name__=="__main__":
    unittest.main()
