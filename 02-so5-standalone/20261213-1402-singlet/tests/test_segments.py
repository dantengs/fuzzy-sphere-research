"""Checkpoint history must survive a damaged last segment without losing rows."""
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from frontend import archive


class SegmentTests(unittest.TestCase):
    @unittest.skipIf(os.name=="nt","POSIX directory replacement")
    def test_shared_filesystem_publication(self):
        from frontend.compact import _reserve_and_rename
        with tempfile.TemporaryDirectory() as tmp:
            stage=Path(tmp)/"scratch"
            dest=Path(tmp)/"published"
            stage.mkdir()
            (stage/"COMPLETE").write_text("validated")
            dest.mkdir()
            with self.assertRaises(FileExistsError):
                _reserve_and_rename(stage,dest)
            dest.rmdir()
            _reserve_and_rename(stage,dest)
            self.assertEqual((dest/"COMPLETE").read_text(),"validated")
            self.assertFalse(stage.exists())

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
    def test_final_checkpoint_survives_lost_completion_log(self):
        from frontend import analysis, protocol, run
        cfg=protocol.load(protocol.SOURCE/"configs"/"tiny.json")
        exe,blas=os.environ["DQCP_TEST_EXE"],os.environ["DQCP_TEST_BLAS"]

        def lose_completion(path,record):
            if record["status"]=="COMPLETE":
                raise TimeoutError("lost final log")
            archive.write_json(path,record)

        with tempfile.TemporaryDirectory() as tmp:
            folder=Path(tmp)/"chain"
            with patch.object(run,"write_json",side_effect=lose_completion), self.assertRaises(TimeoutError):
                run.launch(cfg,folder,exe,blas)
            meta,source=analysis._load(folder)[:2]
            logs=folder/"logs"
            original=logs/(source["attempt"]+".json")
            before=original.read_bytes()
            self.assertEqual(protocol.load(original)["status"],"RUNNING")
            run.launch(cfg,folder,exe,blas)
            self.assertEqual(analysis._load(folder)[1],source)
            self.assertEqual(original.read_bytes(),before)
            retry=next(p for p in logs.glob("*.json") if p!=original)
            record=protocol.load(retry)
            self.assertEqual(record["status"],"COMPLETE")
            self.assertEqual(record["solver"]["resumed"],record["solver"]["sweeps"])
            self.assertNotEqual(record["attempt_id"],source["attempt"])
            self.assertEqual(len(list(logs.glob("*.json"))),2)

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
            from validation.replay import replay
            summary=replay(output,Path(str(exe)+"_fields"),p.parent/"replay",top_k=1)
            self.assertTrue(summary["measurement_digests_verified"])
            self.assertEqual(summary["measurements"],len(raw["field_sha256"]))
            with self.assertRaises(FileExistsError):
                compact(p,output)

    @unittest.skipUnless("DQCP_TEST_EXE" in os.environ,"requires native solver")
    def test_n12_fixed_field_precision(self):
        from frontend.run import launch
        from frontend.compact import compact
        from validation.replay import replay
        cfg=json.loads((Path(__file__).resolve().parents[1]/"configs/tiny.json").read_text())
        cfg.update(n=12,relatives=list(range(0,12,2)),task_id="n12_fixed_field",trace=0)
        exe,blas=map(Path,(os.environ["DQCP_TEST_EXE"],os.environ["DQCP_TEST_BLAS"]))
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            launch(cfg,root/"chain",exe,blas)
            compact(root/"chain",root/"compact")
            report=replay(root/"compact",Path(str(exe)+"_fields"),root/"replay",
                          spot=Path(str(exe)+"_spot"),blas=blas)
            self.assertTrue(report["measurement_digests_verified"])
            self.assertTrue(any(not row["precision"]["previously_promoted"] for row in report["selected"]))
            for row in report["selected"]:
                checks=row["precision"]["comparisons"]
                for key in ("energy","m2","weight"):
                    self.assertLess(checks[key]["archive_scaled"],1e-9,key)
                for key in ("energy","m2","weight","spin","components","singlet_one","singlet_two"):
                    self.assertLess(checks[key]["max_scaled"],1e-9,key)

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
