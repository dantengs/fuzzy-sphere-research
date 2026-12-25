"""Exercise plan construction and provenance on copied DMRG metadata, never on the live parent."""
from contextlib import redirect_stdout
from copy import deepcopy
import io
import json
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import tarfile
import unittest

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
sys.path[:0]=[str(HERE),str(HERE.parent),str(ROOT/"v0.3.0")]
sys.path[:0]=[str(HERE.parent/p) for p in ("cal14","fastg","physics_jt","calibration")]
from advance import next_point
from plans import identity
from policy import ROLES,digest,read
import warm_schedule as schedule


class Check(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.inputs=Path(os.environ.get("STEP_INPUTS",HERE.parents[1]/"results_cluster/warm_spectrum"))

    def setUp(self):
        old=Path.cwd()
        temp=TemporaryDirectory(dir=ROOT,prefix=".warm-test-")
        self.addCleanup(temp.cleanup)
        self.addCleanup(os.chdir,old)
        os.chdir(temp.name)
        self.seal=read(HERE/"anchors.json")["10"]
        self.root=Path("cold")
        source=self.inputs/"cf10a-44901.tar.gz"
        self.assertEqual(digest(source),self.seal["receipt"])
        with tarfile.open(source) as f:
            for member in f:
                if member.name.startswith("logs/cold/") and member.name.endswith(".json"):
                    dst=Path(member.name.removeprefix("logs/"))
                    self.assertTrue(member.isfile() and not dst.is_absolute() and ".." not in dst.parts)
                    dst.parent.mkdir(parents=True,exist_ok=True)
                    dst.write_bytes(f.extractfile(member).read())
        Path("inputs.sha256").write_bytes(b"new version for metadata tests")
        Path("readout.sha256").write_bytes(b"new readout for metadata tests")

    def create(self,tag="graduated",g=.9441,**options):
        with redirect_stdout(io.StringIO()):
            next_point(tag,"cold",ROLES,g,profile=tag,parent_seal=self.seal,**options)
        return read(Path(tag)/"plan.json")

    def test_source_and_profile(self):
        a,b=[self.create(k) for k in ("strict","graduated")]
        self.assertEqual(a["settings"],b["settings"])
        self.assertEqual(a["caps"],b["caps"])
        self.assertEqual(a["warm_start"]["first_ab"],1e-14)
        self.assertEqual(b["warm_start"]["first_ab"],1e-10)
        for role in ROLES:
            p,meta,_,prev,_=identity(Path("graduated"),role,"test",16)
            self.assertEqual(meta["upstream"],self.seal["source"])
            self.assertNotEqual(meta["source"],meta["upstream"])
            self.assertEqual(p["caps"][role],[prev["M"]])

    def test_no_unpinned_migration(self):
        with self.assertRaises(ValueError):
            next_point("test","cold",ROLES,.9441,profile="strict")
        self.seal["results"]["stress"]="0"*64
        with self.assertRaises(ValueError):
            self.create()
        self.assertFalse(Path("graduated").exists())

    def test_reject_altered_model_or_schedule(self):
        p=self.create()
        for key,field,value in (("settings","threshold",1e-10),("settings","keep_one",False),
                                ("caps","pair",[1200]),("warm_start","first_pair",.1)):
            q=deepcopy(p)
            q[key][field]=value
            with self.assertRaises(ValueError):
                schedule.validate(q,self.root)
        for g in (.943593547472115,.948):
            with self.assertRaises(ValueError):
                self.create("strict",g)
        with self.assertRaises(ValueError):
            self.create("strict",pair=[3000])

    def test_unstable_label_fails_even_with_valid_hash(self):
        path=self.root/"stress/result.json"
        data=read(path)
        data["rows"][-1]["L2"]=[6.2]
        path.write_text(json.dumps(data))
        self.seal["results"]["stress"]=digest(path)
        with self.assertRaisesRegex(ValueError,"upstream last returns"):
            self.create()


if __name__=="__main__":
    unittest.main()
