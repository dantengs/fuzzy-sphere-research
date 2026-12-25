"""End-to-end comparison of recorded Green blocks and decoded fields."""
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from frontend import archive, compact, remeasure


class ReplayOrderTests(unittest.TestCase):
    def test_legacy_and_collective_fallback(self):
        data = dict(collective_accept=np.array([0,1,1],"u1"))
        np.testing.assert_array_equal(archive.weight_midpoint(data),[0,1,1])
        data["weight_midpoint"] = np.array([0,1,0],"u1")
        np.testing.assert_array_equal(archive.weight_midpoint(data),[0,1,0])
        for invalid in ([1,1,0],[0,2,1],[0,1]):
            data["weight_midpoint"] = np.array(invalid,"u1")
            with self.assertRaises(ValueError):
                archive.weight_midpoint(data)


@unittest.skipUnless("DQCP_TEST_EXE" in os.environ, "requires native solver, fields and spot")
class RemeasureTests(unittest.TestCase):
    def setUp(self):
        from frontend.run import launch
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.live,self.packed = self.root/"chain",self.root/"packed"
        binary = os.environ["DQCP_TEST_EXE"]
        blas = os.environ["DQCP_TEST_BLAS"]
        self.tools = dict(fields=binary+"_fields",spot=binary+"_spot",blas=blas)
        cfg = json.loads((Path(__file__).resolve().parents[1]/"configs/tiny.json").read_text())
        cfg.update(slices=12,pairs=[[5,7],[4,8],[3,9],[2,10]])
        launch(cfg,self.live,binary,blas)
        compact.compact(self.live,self.packed,top_k=1)

    def test_origin_and_magnetic_components_round_trip(self):
        direct = self.root/"direct"
        shifted = self.root/"shifted"
        remeasure.remeasure(self.live,direct)
        remeasure.remeasure(self.packed,shifted,shift=1,promote=True,**self.tools)
        self.assertEqual({p.name for p in shifted.iterdir()},{"COMPLETE","matrices.npz","report.json"})
        report = json.loads((shifted/"report.json").read_text())
        self.assertEqual(report["bridge_order_source"],"weight_midpoint")
        _,raw = archive.generation(self.live)
        _,small = archive.generation(self.packed)
        self.assertEqual(raw["_state"][2],0)
        np.testing.assert_array_equal(raw["collective_accept"],small["weight_midpoint"])
        self.assertEqual(report["promotions"],6)
        self.assertIn("sample_components",report["errors"])
        with np.load(direct/"matrices.npz") as x, np.load(shifted/"matrices.npz") as y:
            for name in remeasure.CHANNELS:
                self.assertEqual(y[name].shape[1],12)
                np.testing.assert_allclose(x[name],y[name][:,:4],atol=1e-10,rtol=1e-10)
        with self.assertRaisesRegex(ValueError,"duplicate"):
            remeasure.fit([direct]*3,[direct]*3,0,1,[0,1,2])
        with self.assertRaisesRegex(ValueError,"mixed"):
            remeasure.fit([direct]*3,[shifted]*3,0,1,[0,1,2])
        with self.assertRaises(FileExistsError):
            remeasure.remeasure(self.live,direct)

    def test_inconsistent_compact_row_is_not_published(self):
        # A structurally intact archive can still disagree with its decoded fields.
        payload = self.packed/"summary.npz"
        with np.load(payload,allow_pickle=False) as z:
            data = dict(z)
        data["sample_components"][0,0,0] += 100.
        np.savez_compressed(payload,**data)
        report = self.packed/"summary.json"
        archive.write_json(report,dict(json.loads(report.read_text()),summary_sha256=archive.digest(payload)))
        (self.packed/"COMPLETE").write_text(archive.digest(report))
        destination = self.root/"invalid"
        with self.assertRaisesRegex(ArithmeticError,"sample_components"):
            remeasure.remeasure(self.packed,destination,**self.tools)
        self.assertFalse(destination.exists())

    def test_numerical_failure_saves_only_a_diagnostic_field(self):
        # Finite but deliberately oversized operator. The first measurement
        # must fail after sweep 4 has already been committed.
        path = self.root/"failed"
        path.mkdir()
        original = archive.read(self.live/"input.bin")
        original["op_value"][0] *= 1e200
        src = path/"input.bin"
        src.write_bytes(archive.pack(original))
        cmd = [os.environ["DQCP_TEST_EXE"],src,path,self.tools["blas"],"overflow",archive.digest(src)]
        result = subprocess.run(cmd,capture_output=True,text=True)
        self.assertNotEqual(result.returncode,0)
        receipt,_ = archive.generation(path)
        self.assertEqual((receipt["sweep"],receipt["measurements"]),(4,0))
        dump = path/"failure_dumps"/"overflow-5"
        fixed = archive.read(dump/"fixed.bin")
        self.assertIn((dump/"reason.txt").read_text().strip(),result.stderr)
        self.assertEqual((dump/"input.sha256").read_text().strip(),archive.digest(src))
        self.assertEqual((dump/"sha256.txt").read_text().split()[0],archive.digest(dump/"fixed.bin"))
        _,raw = archive.generation(self.live)
        self.assertEqual(sha256(fixed["fields"].tobytes()).digest(),raw["field_sha256"][0].tobytes())
        np.testing.assert_array_equal(fixed["failed_rng"],raw["rng_words"][4])
        self.assertFalse((dump/"COMPLETE").exists())
