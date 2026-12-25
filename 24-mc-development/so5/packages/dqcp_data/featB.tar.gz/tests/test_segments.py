"""Checkpoint history must survive a damaged last segment without losing rows."""
import json
import os
from pathlib import Path
import tempfile
import unittest

import numpy as np

from frontend import archive


class SegmentTests(unittest.TestCase):
    def test_ambiguous_archive(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)
            (p/"summary.json").write_text("{}")
            with self.assertRaisesRegex(ValueError,"incomplete"):
                archive.generation(p)
            (p/"checkpoints").mkdir()
            with self.assertRaisesRegex(ValueError,"mixed"):
                archive.generation(p)

    @unittest.skipUnless("DQCP_TEST_EXE" in os.environ,"requires native solver")
    def test_corrupt_segment_then_resume_and_compact(self):
        from frontend.run import launch
        from frontend.compact import compact
        from frontend.analysis import analyze
        cfg=json.loads((Path(__file__).resolve().parents[1]/"configs/tiny.json").read_text())
        exe,blas=map(Path,(os.environ["DQCP_TEST_EXE"],os.environ["DQCP_TEST_BLAS"]))
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/"chain"
            launch(cfg,p,exe,blas)
            first,raw=archive.generation(p)
            root=p/"checkpoints"
            state=archive.read(root/str(first["generation"])/"state.bin")
            self.assertTrue(archive.TRACE_NAMES.isdisjoint(state))
            key=state["_trace_head"].tobytes().decode("ascii")
            segment=root/"segments"/(key+".bin")
            self.assertGreater(len(list(segment.parent.glob("*.bin"))),1)
            segment.write_bytes(b"corruption")
            with self.assertRaisesRegex(ValueError,"damaged generation"):
                archive.generation(p)
            launch(cfg,p,exe,blas)
            last,restored=archive.generation(p)
            self.assertGreater(last["generation"],first["generation"])
            self.assertEqual(first["sha256"],last["sha256"])
            self.assertEqual(set(raw),set(restored))
            for k,x in raw.items():
                self.assertEqual(x.shape,restored[k].shape,k)
                self.assertEqual(x.dtype,restored[k].dtype,k)
                self.assertEqual(x.tobytes(),restored[k].tobytes(),k)
            output=p.parent/"compact"
            compact(p,output,top_k=1)
            self.assertEqual(analyze([p],1),analyze([output],1))
            _,small=archive.generation(output)
            self.assertEqual(raw["field_sha256"].tobytes(),small["field_sha256"].tobytes())
            for target in ("energy","m2"):
                i=analyze([p],1)["influence"][target]["top"][0]["measurement"]
                self.assertIn(i,small["sample_indices"])
            with self.assertRaises(FileExistsError):
                compact(p,output)

    def test_broken_prefix(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)
            path=p/"segments"
            path.mkdir()
            segment=path/"segment"
            segment.write_bytes(archive.pack(dict(_range=np.array([1,2],dtype="<i4"),
                                                  spin=np.ones((1,1,1)))))
            key=archive.digest(segment)
            segment.rename(path/(key+".bin"))
            state={"_trace_head":np.frombuffer(key.encode(),dtype=np.uint8)}
            with self.assertRaisesRegex(ValueError,"broken segment"):
                archive._restore_traces(p,state,2)
