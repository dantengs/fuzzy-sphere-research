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
            custodian.restore(self.study,pin,"wrong",self.output)
        custodian.restore(self.study,pin,answer,self.output)
        for name,count in [("projection",40),("matrix",96),("prediction",72)]:
            table = (self.output/(name+".csv")).read_text(encoding="utf-8-sig")
            self.assertEqual(len(table.splitlines()),count+1)
        (self.study/"identity.json").write_bytes(b"{}")
        with self.assertRaises(ValueError):
            custodian.restore(self.study,pin,answer,self.output)
        self.assertNotEqual(subprocess.run(cmd,cwd=folder,capture_output=True).returncode,0)
