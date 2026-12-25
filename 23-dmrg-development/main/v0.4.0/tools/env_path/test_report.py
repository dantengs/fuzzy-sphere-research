"""Negative receipt tests. Reseal the outer inventory in memory, never edit an archive."""
import io
import json
from pathlib import Path
import sys
import tarfile
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parent))
import report


class Copy:
    def __init__(self,files):
        self.files=files

    def read_bytes(self):
        data=io.BytesIO()
        self.files["receipts.sha256"]="".join(
            f"{report.sha(raw)}  {name}\n" for name,raw in sorted(self.files.items())
            if name!="receipts.sha256").encode()
        with tarfile.open(fileobj=data,mode="w") as archive:
            for name,raw in self.files.items():
                item=tarfile.TarInfo(name)
                item.size=len(raw)
                archive.addfile(item,io.BytesIO(raw))
        return data.getvalue()


class Guards(unittest.TestCase):
    def setUp(self):
        self.files=report.unpack((report.BASE/"a1-44755.tar.gz").read_bytes())

    def change(self,key,file,fn):
        name=f"logs/{key}/{file}.json"
        value=json.loads(self.files[name])
        fn(value)
        self.files[name]=json.dumps(value).encode()

    def test_repacked_same(self):
        report.verify(Copy(self.files))

    def test_parent(self):
        self.change("b2","config",lambda r:r.update(parent="unrelated"))
        with self.assertRaisesRegex(ValueError,"settings"):
            report.verify(Copy(self.files))

    def test_measurement(self):
        self.change("b2","result",lambda r:r["measured"]["slope"].reverse())
        with self.assertRaisesRegex(ValueError,"drift"):
            report.verify(Copy(self.files))

    def test_guard(self):
        self.change("a1","guard",lambda r:r["counters"].update(forbidden=1))
        with self.assertRaisesRegex(ValueError,"provider"):
            report.verify(Copy(self.files))

    def test_missing_tiles(self):
        self.change("b2","result",lambda r:r["steps"][1].update(rect_tiles=0))
        with self.assertRaisesRegex(ValueError,"profile"):
            report.verify(Copy(self.files))

    def test_edited_checkpoint(self):
        self.change("b2","generation_00000002",lambda r:r.update(sha256="different"))
        with self.assertRaisesRegex(ValueError,"generation"):
            report.verify(Copy(self.files))

    def test_changed_peak(self):
        self.change("b2","result",lambda r:r.update(final_kib=1))
        with self.assertRaisesRegex(ValueError,"peak"):
            report.verify(Copy(self.files))

    def test_boundary(self):
        for case,key,wrong in (("batch","flush",[8191,2]),("out-262144","large",1),
                               ("panel-262145","via_views",0),("row-slice","tiles",0),
                               ("spill-eviction","matrices",[1,1,1]),("cache-cross","cached",[1,1]),
                               ("negative","digest","0"*64)):
            with self.subTest(case=case):
                self.files=report.unpack((report.BASE/"e1-44758.tar.gz").read_bytes())
                for mode in ("a","b"):
                    self.change(mode,"edge",lambda r:r[case].update({key:wrong}))
                with self.assertRaisesRegex(ValueError,"boundary"):
                    report.verify(Copy(self.files))

    def test_promotion(self):
        data=[dict(N=10,job=1,mode=mode,sweep_s=ratio,wall_s=ratio,peak_mib=peak)
              for mode,ratio,peak in zip(("a1","b2","b3","a4"),(1,.94,.94,1),(1,1,1,1))]
        self.assertTrue(report.decision(data)["recommend_new_trial"])
        for key,x in (("peak_mib",1.06),("wall_s",.999),("sweep_s",1.)):
            failed=[dict(p) for p in data]
            for row in failed[1:3]:
                row[key]=x
            self.assertFalse(report.decision(failed)["recommend_new_trial"])


if __name__=="__main__":
    unittest.main()
