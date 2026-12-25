"""Synthetic pipeline with real input/receipt formats and a mocked scheduler."""
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from frontend import analysis, archive, blind, protocol
from tests import test_analysis


class Workflow(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.parent = self.root/"build"
        self.blas = self.root/"blas"
        self.blas.write_bytes(b"test")
        archive.atomic(self.parent/"build"/"dqcp_cpu", b"mock")
        src = protocol.SOURCE
        for p in [src/"cluster"/"chain.sbatch", *(src/"frontend").glob("*.py")]:
            dest = self.parent/"src"/p.relative_to(src)
            dest.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(p,dest)
        lines = [archive.digest(p)+"  "+p.relative_to(self.parent).as_posix()
                 for p in self.parent.rglob("*") if p.is_file()]
        lines.append(archive.digest(self.blas)+"  "+str(self.blas))
        (self.parent/"freeze.sha256").write_text("\n".join(lines)+"\n",encoding="utf8")
        self.base = protocol.load(src/"configs"/"tiny.json")
        self.base["pairs"] = [[3,5],[2,6],[1,7],[0,8]]
        self.rules = dict(window=3, padding=2, pilot_chains=3, chains=3, warmup=4, block_length=2,
                          z=2, min_snr=3, max_relative_se=.1)
        self.p, self.prod, self.results = [self.root/k for k in ("pilot","prod","results")]
        self.pin = blind.pilot(self.base,self.rules,self.parent,self.blas,self.p)

    def populate(self, folder, pin, mismatch=False, no_signal=False):
        with patch("frontend.campaign.submit.submit") as submit:
            protocol.dispatch(folder,pin,None)
        binding = protocol.load(folder/"runs"/"campaign.json")
        runtime = protocol.runtime()
        self.assertEqual(submit.call_count,len(binding["points"]))
        for label,point in binding["points"].items():
            cfg = point["cfg"]
            t = np.array([(b-a)*cfg["dt"] for a,b in cfg["pairs"]])
            sample = test_analysis.OfflineAnalysis()
            sample.cfg = cfg
            sample.root = folder/"runs"/label
            for cid in point["chains"]:
                def insert(data):
                    slope = 1 + (cid-1)*.01
                    x = np.exp(-slope*t)
                    if no_signal:
                        x *= -1
                    for b in analysis.BLOCKS:
                        w = data[b+"_weight"][0]
                        spin = np.tile(w*x[:,None],(1,8)).astype(complex)
                        if mismatch:
                            if label=="deep_cold":
                                spin[:,0] = w*np.exp(-(slope+1)*t)
                            spin[:,1] = w*np.exp(-(slope+1)*t)
                        # One channel has no plateau and is never rescued.
                        spin[:,4] = -w*abs(x)
                        data[b+"_spin"] = spin
                        data[b+"_spin_one"] = np.zeros((2*len(t),8),complex)
                        data[b+"_singlet_one"] = np.zeros((2*len(t),2),complex)
                        data[b+"_singlet_two"] = (w*x[:,None,None]*np.eye(2)).astype(complex)
                temp = sample.chain(cid,edit=insert)
                gen = temp/"checkpoints"/"1"
                r = protocol.load(gen/"manifest.json")
                r.update({k:binding[k] for k in ("binary_sha256","blas_sha256")})
                archive.write_json(gen/"manifest.json",r)
                archive.atomic(gen/"COMPLETE",archive.digest(gen/"manifest.json").encode())
                log = dict(status="COMPLETE",exit_code=0,snapshot=pin,config_sha256=point["config_sha256"],
                           python=runtime["python"],scipy=runtime["scipy"],numpy=runtime["numpy"],
                           attempt_id="fixture",run_id=r["run_id"],binary_sha256=r["binary_sha256"],
                           blas_sha256=r["blas_sha256"])
                archive.write_json(temp/"logs"/"fixture.json",log)
                temp.rename(sample.root/f"chain-{cid}")

    def test_lock_fit_freeze_then_compare(self):
        self.populate(self.p,self.pin)
        stage,pin = blind.lock(self.p,self.pin,self.prod)
        self.assertEqual(stage,"production")
        with self.assertRaises(FileNotFoundError):
            blind.finalize(self.prod,pin,self.results)
        self.assertFalse(self.results.exists())
        self.populate(self.prod,pin,mismatch=True)
        with patch("frontend.design.choose",wraps=blind.design.choose) as scan:
            result = blind.finalize(self.prod,pin,self.results)
        for call in scan.call_args_list:
            self.assertEqual(set(call.args[0]),{"pilot","pilot_deep","pilot_deeper"})
        rows = blind.read_results(self.results,result)["channels"]
        self.assertEqual(rows["phi_perp"]["status"],"CONTROL_MISMATCH")
        self.assertIsNone(rows["phi_perp"]["gap"])
        self.assertEqual(rows["dphi"]["status"],"PILOT_NOT_REPRODUCED")
        self.assertEqual(rows["dJ"]["status"],"NO_PILOT_PLATEAU")
        self.assertEqual(rows["current_J"]["status"],"PASS")
        self.assertEqual(len(rows["current_J"]["checks"]),15)
        self.assertAlmostEqual(rows["current_J"]["gap"],1,delta=.01)
        with self.assertRaises(ValueError):
            blind.read_results(self.results,"0"*64)
        from validation.compare import compare
        ref = dict(schema="dqcp-ed-gaps/1",source="synthetic only",model=dict(n=3,g=1,unit="V0",
                   relatives=[0,2],model="SO5-contact-v2",convention="LLL-spin-v2"),
                   channels={"current_J":dict(level="mock",weight=1,ell=1,delta_sz=1,gap=1)})
        ed = self.root/"ref.json"
        archive.write_json(ed,ref)
        report = compare(self.results,result,ed,self.root/"compared.json")
        self.assertEqual(report["channels"]["current_J"]["status"],"COMPARED")
        self.assertEqual(archive.digest(self.results/"results.json"),result)
        # A re-hashed invalid report still fails before touching the reference.
        forged = self.root/"forged"
        for key in ("error","receipt","policy","controls"):
            bad = protocol.load(self.results/"results.json")
            if key=="error":
                bad["channels"]["current_J"]["fits"]["base_hot"]["se"] = 100.
            elif key=="receipt":
                del bad["sources"]["deep_cold"][0]["input_sha256"]
            elif key=="policy":
                bad["policy"]["selection"]["current_J"]["indices"] = [0,1,2]
            else:
                del bad["sources"]["half_hot"]
            archive.write_json(forged/"results.json",bad)
            new_pin = archive.digest(forged/"results.json")
            archive.atomic(forged/"COMPLETE",new_pin.encode())
            with self.subTest(key=key),self.assertRaises(ValueError):
                compare(forged,new_pin,self.root/"absent.json",self.root/"bad.json")
        with self.assertRaises(FileExistsError):
            blind.finalize(self.prod,pin,self.results)

    def test_extra_times_are_sealed_but_never_used_to_rescue_fits(self):
        rules = dict(self.rules,retain_full_grid=True)
        folder = self.root/"full"
        pin = blind.pilot(self.base,rules,self.parent,self.blas,folder)
        self.populate(folder,pin)
        stage,pin = blind.lock(folder,pin,self.prod)
        self.assertEqual(stage,"production")
        self.populate(self.prod,pin)
        digest = blind.finalize(self.prod,pin,self.results)
        report = blind.read_results(self.results,digest)
        for point in report["curves"].values():
            self.assertEqual(len(point["dJ"][0][0]),4)
        self.assertEqual(report["channels"]["dJ"],dict(status="NO_PILOT_PLATEAU",gap=None,se=None))
        times = blind.design._times(self.base)
        self.assertEqual(report["channels"]["current_J"]["times"],times[1:])
        policy = report["policy"]
        policy["rules"]["retain_full_grid"] = False
        with self.assertRaises(ValueError):
            blind.seals.verify_policy(policy)

    def test_no_selection_no_production(self):
        self.populate(self.p,self.pin,no_signal=True)
        stage,pin = blind.lock(self.p,self.pin,self.prod)
        self.assertEqual(stage,"NO_PLATEAU")
        with self.assertRaises(ValueError):
            protocol.dispatch(self.prod,pin,None)
        self.assertFalse((self.prod/"runs").exists())

    def test_no_foreign_snapshot_or_rule_changes(self):
        for value in (0,1,None,"false"):
            with self.subTest(value=value), self.assertRaises(ValueError):
                protocol.check_rules(dict(self.rules,retain_full_grid=value))
        with self.assertRaises(ValueError):
            protocol.check_rules(dict(self.rules,extra=1))
        with self.assertRaises(ValueError):
            protocol.dispatch(self.p,"0"*64,None)
        self.populate(self.p,self.pin)
        log = self.p/"runs"/"pilot_deeper"/"chain-1"/"logs"/"fixture.json"
        original = protocol.load(log)
        archive.write_json(log,dict(original,numpy="unregistered"))
        with self.assertRaisesRegex(ValueError,"worker version"):
            blind.lock(self.p,self.pin,self.prod)
        archive.write_json(log,dict(original,snapshot="other"))
        with self.assertRaisesRegex(ValueError,"provenance"):
            blind.lock(self.p,self.pin,self.prod)
        path = self.p/"release"/"plan.json"
        path.chmod(0o600)
        archive.write_json(path,dict(protocol.load(path),rules=dict(self.rules,z=3)))
        with self.assertRaisesRegex(ValueError,"checksum"):
            blind.lock(self.p,self.pin,self.prod)
        self.assertFalse(self.prod.exists())

    def test_empty_resume_cannot_replace_publisher_log(self):
        self.populate(self.p,self.pin)
        logs = self.p/"runs"/"pilot"/"chain-0"/"logs"
        original = logs/"fixture.json"
        good = protocol.load(original)
        archive.write_json(logs/"retry.json", dict(good,attempt_id="retry"))
        for change in (dict(status="RUNNING"),dict(status="FAILED"),dict(exit_code=1),
                       dict(benchmark_coretype="Zen")):
            archive.write_json(original,dict(good,**change))
            with self.subTest(change=change), self.assertRaisesRegex(ValueError,"launch provenance"):
                protocol.observations(self.p,self.pin,"pilot")

    def test_worker_uses_pinned_tables_before_sampling(self):
        from frontend.frozen import worker_tables
        folder = self.p/"release"
        frozen = worker_tables(folder,self.pin,"pilot",2)
        cfg = dict(protocol.load(folder/"plan.json")["configs"]["pilot"],chain_id=2)
        with patch("frontend.config.static_tables",side_effect=AssertionError("regenerated")):
            meta = protocol.config.prepare(cfg,self.root/"private",frozen=frozen)
        self.assertEqual(meta["input_sha256"],frozen[1])
        with self.assertRaisesRegex(ValueError,"unregistered worker"):
            protocol.config.prepare(dict(cfg,chain_id=1),self.root/"wrong",frozen=frozen)
        self.assertFalse((self.root/"wrong").exists())
        tables = folder/"tables.bin"
        tables.chmod(0o600)
        frozen[0]["w0"][0,0] *= .5
        tables.write_bytes(archive.pack(frozen[0]))
        with self.assertRaisesRegex(ValueError,"static tables"):
            worker_tables(folder,self.pin,"pilot",2)

    def test_one_deeper_point_has_different_operator_table(self):
        tensors = protocol.config.tensors
        def substitute(cfg):
            arrays = tensors(cfg)
            if cfg["task_id"].endswith(".pilot_deeper"):
                arrays["op_value"] *= 2
            return arrays
        with patch("frontend.config.tensors",side_effect=substitute):
            self.populate(self.p,self.pin)
        with self.assertRaisesRegex(ValueError,"input bytes"):
            blind.lock(self.p,self.pin,self.prod)
        self.assertFalse(self.prod.exists())

    def test_no_spectrum_import_in_fit_process(self):
        code = ("import sys; from frontend import blind, plateau, protocol; "
                "assert not any(k.split('.')[0] in ('reference','validation') for k in sys.modules)")
        subprocess.run([sys.executable,"-B","-c",code],cwd=protocol.SOURCE,check=True)
