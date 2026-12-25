"""Synthetic fixtures for the sealed exploratory path. No production archives."""
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import sys
import unittest

import numpy as np

from frontend import masked
from validation import mask_archive as custodian
from validation import masked_audit


class MaskRoundTrip(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        root = Path(temp.name)
        self.source, self.study, self.output = root/"input", root/"sealed", root/"tables"
        self.source.mkdir()
        for n in (8,12):
            count,nt = 64,10
            cfg = dict(n=n,g=1,dt=.125,pairs=[[0,j] for j in range(nt) for _ in range(4)])
            (self.source/f"n{n}.json").write_bytes(masked.encode(dict(config=cfg,window=[1,2])))
            rng = np.random.default_rng(n)
            w = rng.uniform(.5,1,(count,3))
            v = np.array([[1,.5],[-.4,1],[.2,.3]])
            y = np.einsum("ta,ai,aj->tij",np.exp(-np.outer(np.arange(nt),[.1,.4,1.])),v,v)
            noise = rng.normal(size=(count,3,nt,2,2))*.001
            c = (y+noise+noise.swapaxes(-1,-2))*w[:,:,None,None,None]
            np.savez(self.source/f"new{n}.npz",id=np.arange(count),
                     streams=np.array([f"{n}-{i}" for i in range(count)]),weight=w,
                     **{ch:c for ch in custodian.CHANNELS})

    def pin(self):
        hashes = [f"{masked.digest(p.read_bytes())}  {p.name}\n" for p in sorted(self.source.glob("*.np*"))]
        hashes += [f"{masked.digest(p.read_bytes())}  {p.name}\n" for p in sorted(self.source.glob("*.json"))]
        raw = "".join(hashes).encode()
        (self.source/"SHA256SUMS").write_bytes(raw)
        return masked.digest(raw)

    def test_holdout_magnitude_cannot_change_training(self):
        item,c,w = next(custodian._imports(self.source,self.pin()))
        p = self.source/"new8.npz"
        with np.load(p) as z:
            data = dict(z)
        data[item["channel"]][item["holdout_ids"]] *= 1000.
        np.savez(p,**data)
        item2,c2,w2 = next(custodian._imports(self.source,self.pin()))
        self.assertEqual(item,item2)
        np.testing.assert_array_equal(c[:32],c2[:32])
        np.testing.assert_array_equal(w,w2)
        self.assertFalse(np.array_equal(c[32:],c2[32:]))

    def test_seals_and_anonymous_fields(self):
        pin = custodian.prepare(self.source,self.pin(),self.study)
        folder = self.study/"anonymous"
        plan = masked.verify(folder,pin)
        with self.assertRaises(ValueError):
            masked.verify(folder,"wrong")
        with self.assertRaises(FileExistsError):
            custodian.prepare(self.source,self.pin(),self.study)
        with np.load(folder/"samples.npz") as z:
            stream = io.BytesIO()
            np.savez(stream,reference=1.,**dict(z))
        b = stream.getvalue()
        plan["files"]["samples.npz"] = masked.digest(b)
        with self.assertRaises(ValueError):
            list(masked.samples(b,plan))
        (folder/"masked_spectrum.py").write_bytes(b"changed")
        with self.assertRaises(ValueError):
            masked.verify(folder,pin)

    def test_venv_dependencies_load_before_audit(self):
        # Simulate packages installed outside the base interpreter, in a fresh
        # process because the audit hook cannot be removed.
        code = """
import runpy, sys
from pathlib import Path
worker = runpy.run_path(sys.argv[1])
sys.base_prefix = str(Path.cwd() / "base")
worker["restrict"](Path.cwd())
from scipy.linalg import eigh, solve_triangular
from scipy.optimize import least_squares

for event, args in [("open", ("identity.json", "r", 0)), ("open", ("other", "w", 0)),
                    ("socket.connect", ()), ("subprocess.Popen", ())]:
    try:
        sys.audit(event, *args)
    except RuntimeError:
        continue
    raise AssertionError((event, args))
"""
        run = subprocess.run([sys.executable, "-I", "-B", "-c", code, masked.__file__],
                             cwd=self.source, text=True, capture_output=True)
        self.assertEqual(run.returncode, 0, run.stderr[-1500:])

    def test_end_to_end(self):
        pin = custodian.prepare(self.source,self.pin(),self.study)
        folder = self.study/"anonymous"
        cmd = [sys.executable,"-I","-B",str(folder/"masked.py"),pin]
        run = subprocess.run(cmd,cwd=folder,text=True,capture_output=True)
        self.assertEqual(run.returncode,0,run.stderr[-1500:])
        answer = run.stdout.split()[-1]
        r = json.loads((folder/"estimates.json").read_bytes())
        self.assertEqual(r["status"],"EXPLORATORY_REUSED_CHAINS")
        self.assertEqual(len(r["cases"]),8)
        with self.assertRaises(ValueError):
            masked_audit.audit(folder,pin,"wrong")
        report = masked_audit.audit(folder,pin,answer)
        self.assertEqual(set(report["cases"]),set(r["cases"]))
        for item in report["cases"].values():
            self.assertEqual(item["projection"]["fixed_windows"],25)
            self.assertFalse(item["spectrum"]["train_deletions_recomputed"])
        _,c,w,train = next(masked.samples((folder/"samples.npz").read_bytes(),
                                          masked.verify(folder,pin)))
        proj = r["cases"]["0"]["projection"]
        method = proj["methods"]["raw"]
        rows = method["windows"]
        method["reasons"].append("holdout_failed")
        with self.assertRaises(ValueError):
            masked_audit.check_projection(c,w,train,proj)
        method["reasons"].pop()
        rows[0]["holdout_failures"].append("drift_detected")
        with self.assertRaises(ValueError):
            masked_audit.check_projection(c,w,train,proj)
        rows[0]["holdout_failures"].pop()
        rows[0]["energy"] += .1
        with self.assertRaises(ValueError):
            masked_audit.check_projection(c,w,train,proj)
        rows[0]["energy"] -= .1
        rows.pop()
        with self.assertRaises(ValueError):
            masked_audit.check_projection(c,w,train,proj)
        with self.assertRaises(ValueError):
            custodian.restore(self.study,pin,"wrong",self.output)
        custodian.restore(self.study,pin,answer,self.output)
        for name,count in [("projection",40),("matrix",96),("prediction",72)]:
            table = (self.output/(name+".csv")).read_text(encoding="utf-8-sig")
            self.assertEqual(len(table.splitlines()),count+1)
        (self.study/"identity.json").write_bytes(b"{}")
        with self.assertRaises(ValueError):
            custodian.restore(self.study,pin,answer,self.output)
        self.assertNotEqual(subprocess.run(cmd,cwd=folder,capture_output=True).returncode,0)

    def test_constant_chains_have_no_error_ratio(self):
        from frontend.masked_projection import analyze
        w = np.ones(64)
        train = np.arange(64)<32
        c = np.zeros((64,10,2,2))
        c[:,:,0,0] = .5**np.arange(10)
        c[:,:,1,1] = .25**np.arange(10)
        proj = analyze(c,w,train)
        self.assertEqual(masked_audit.check_projection(c,w,train,proj)["candidates"],5)
        proj["methods"]["raw"]["se_ratio"] = 1.
        with self.assertRaises(ValueError):
            masked_audit.check_projection(c,w,train,proj)

    def test_zero_signal_and_training_record(self):
        from frontend.masked_projection import analyze
        w = np.ones(64)
        train = np.arange(64)<32
        c = np.zeros((64,10,2,2))
        c[:,:,0,0] = .5**np.arange(10)
        c[:,:,1,1] = .25**np.arange(10)
        c[~train,3,0,0] = 0
        proj = analyze(c,w,train)
        masked_audit.check_projection(c,w,train,proj)
        proj["protocol"]["min_snr"] = 0
        with self.assertRaises(ValueError):
            masked_audit.check_projection(c,w,train,proj)
        proj["protocol"]["min_snr"] = 5.
        proj["methods"]["raw"]["windows"][0]["train"]["energy"] = -1e8
        with self.assertRaises(ValueError):
            masked_audit.check_projection(c,w,train,proj)
        c[~train,3,0,0] = .125
        proj = analyze(c,w,train)
        proj["selection"]["raw"]["reasons"] = ["holdout_failed"]
        proj["methods"]["raw"].update(reasons=["holdout_failed"],energy=None,status="rejected")
        with self.assertRaises(ValueError):
            masked_audit.check_projection(c,w,train,proj)
