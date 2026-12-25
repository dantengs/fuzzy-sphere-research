"""Only fake reports, no experimental or reference data."""
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from validation import physical_plot as plot


class PublishedPoints(unittest.TestCase):
    def test_axes_missing_and_provenance(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)

            def write(name, data):
                payload = json.dumps(data).encode("utf8")
                (root/name).write_bytes(payload)
                return sha256(payload).hexdigest()

            files = {}
            for n in (8,12):
                for ch,methods in plot.METHODS.items():
                    row = dict(conditional_snr=list(range(17)),
                               snr=dict(se=3,failed_boot=0,failed_deletes=0),
                               windows=[dict(value=i,se=1) if i!=7 else
                                        dict(value=None,failed_boot=30) for i in range(12)])
                    name = f"n{n}_{ch}.json"
                    files[name] = write(name,dict(rows=dict.fromkeys(methods,row),
                        train=128,hold=256,bootstrap=8192,primary=methods[-1]))
            key = write("report.json",dict(status="PP1_PAIRED_FINITE_TIME_ONLY",files=files))
            (root/"COMPLETE").write_text(key,encoding="ascii")
            values = list(plot.points(root,key))
            self.assertEqual(len(values),174)
            self.assertEqual(sum(p["bootstrap_se"]==3 for p in values),6)
            self.assertEqual([p["j"] for p in values if p["value"] is None],[10]*6)
            self.assertEqual([p["failed_boot"] for p in values if p["j"]==10
                              and p["channel"]=="tensor_T"],[30]*6)
            self.assertEqual([p["j"] for p in values[-12:]],list(range(3,15)))
            (root/"n8_dJ.json").write_text("{}",encoding="ascii")
            with self.assertRaisesRegex(ValueError,"changed n8_dJ"):
                list(plot.points(root,key))
