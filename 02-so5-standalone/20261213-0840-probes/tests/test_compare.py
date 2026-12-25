"""Synthetic frozen results and ED labels exercise the post-freeze interface."""
from copy import deepcopy
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

from frontend.config import VERSIONS
from validation.compare import compare


class OfflineComparison(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name)
        self.results, self.ed, self.out = root/"frozen", root/"ed.json", root/"report.json"
        self.results.mkdir()
        self.sha = "a"*64
        model = dict(n=3, g=1., unit="V0", relatives=[0, 2])
        self.frozen = dict(model=dict(model, versions=VERSIONS), channels={
            "phi_perp": dict(status="PASS", gap=2., se=.25),
            "dphi": dict(status="PASS", gap=2.5, se=.125),
            "singlet_2": dict(status="NO_PLATEAU", gap=None, se=None),
            "tensor_T": dict(status="PASS", gap=1., se=.1),
        })
        self.read = Mock(return_value=self.frozen)
        module = SimpleNamespace(read_results=self.read)
        patches = patch.dict("sys.modules", {"frontend.blind": module})
        patches.start()
        self.addCleanup(patches.stop)
        self.table = dict(schema="dqcp-ed-gaps/1", source="Synthetic test table",
                          model=dict(model, model="SO5-contact-v2", convention="LLL-spin-v2"),
                          channels={
                              "phi_perp": dict(level="A", ell=0, delta_sz=1, weight=.3, gap=3.),
                              "dphi": dict(level="B", ell=1, delta_sz=1, weight=.1, gap=2.),
                              "singlet_2": dict(level="C", ell=0, delta_sz=0, weight=.5, gap=.8),
                          })
        self.ed.write_bytes(json.dumps(self.table).encode() + b"\n")

    def test_verification_precedes_even_path_conversion(self):
        class Unavailable:
            def __fspath__(self):
                raise AssertionError("ED path touched before verification")

        self.read.side_effect = ValueError("bad seal")
        with self.assertRaisesRegex(ValueError, "bad seal"):
            compare(str(self.results), self.sha, Unavailable(), self.out)
        self.read.assert_called_once_with(self.results, self.sha)
        self.assertFalse(self.out.exists())

    def test_by_name_with_missing_and_failed_channels(self):
        original = deepcopy(self.frozen)
        report = compare(self.results, self.sha, self.ed, self.out)
        self.assertEqual(json.loads(self.out.read_bytes()), report)
        self.assertEqual(report["results_sha256"], self.sha)
        self.assertEqual(report["ed_sha256"], sha256(self.ed.read_bytes()).hexdigest())
        self.assertEqual(report["source"], self.table["source"])
        rows = report["channels"]
        self.assertEqual(rows.keys(), self.frozen["channels"].keys())
        self.assertEqual(rows["phi_perp"]["ed"]["level"], "A")  # B is numerically closer.
        self.assertEqual(rows["phi_perp"]["difference"], -1.)
        self.assertEqual(rows["phi_perp"]["pqmc_se"], .25)
        self.assertEqual(rows["dphi"]["difference"], .5)
        self.assertEqual(rows["singlet_2"]["status"], "PQMC_NOT_PASS")
        self.assertEqual(rows["singlet_2"]["pqmc_status"], "NO_PLATEAU")
        self.assertIsNone(rows["singlet_2"]["difference"])
        self.assertEqual(rows["tensor_T"]["status"], "MISSING_ED")
        self.assertIsNone(rows["tensor_T"]["difference"])
        self.assertEqual(report["counts"], dict(COMPARED=2, MISSING_ED=1, PQMC_NOT_PASS=1))
        self.assertEqual(self.frozen, original)

    def test_early_insertion_sectors(self):
        # ell is the rank of the whole operator. Pair mode k is internal.
        sectors = {"phi_perp": (0, 1), "dphi": (1, 1), "ddphi": (2, 1),
                   "current_J": (1, 1), "dJ": (2, 1), "phi_para": (0, 0),
                   "tensor_T": (0, 2), "dT": (1, 2), "singlet_0": (0, 0), "singlet_2": (0, 0)}
        for name, (ell, change) in sectors.items():
            self.frozen["channels"][name] = dict(status="PASS", gap=2., se=.1)
            self.table["channels"][name] = dict(level=name, ell=ell, delta_sz=change, weight=1, gap=2.)
        self.ed.write_bytes(json.dumps(self.table).encode())
        report = compare(self.results, self.sha, self.ed, self.out)
        self.assertEqual(report["counts"], {"COMPARED": len(sectors)})
        self.assertTrue(all(r["difference"] == 0 for r in report["channels"].values()))

    def test_invalid_table(self):
        for path, changes in [
                ((), dict(source=" ", schema="other", levels=[], channels=[])),
                (("model",), dict(n=4, g=1.0000001, model="other", convention="other",
                                unit="E0", relatives=[2, 0])),
                (("channels",), dict(phi=None, singlet_0=None)),
                (("channels", "singlet_2"), dict(ell=2, delta_sz=1, level="", gap=0)),
                (("channels", "phi_perp"), dict(weight=0, gap=float("inf"), extra="")),
                (("model",), dict(n=3., g=True, relatives=[False, 2])),
                (("channels", "dphi"), dict(delta_sz=True, ell=1., weight=float("nan"), gap=True))]:
            for key, value in changes.items():
                with self.subTest(path=path, key=key, value=value):
                    tab = deepcopy(self.table)
                    row = tab
                    for part in path:
                        row = row[part]
                    row[key] = value
                    self.ed.write_bytes(json.dumps(tab).encode())
                    with self.assertRaises(ValueError):
                        compare(self.results, self.sha, self.ed, self.out)
                    self.assertFalse(self.out.exists())

    def test_duplicate_and_missing_keys(self):
        raw = self.ed.read_bytes()
        for changed in (raw.replace(b'"gap": 3.0', b'"gap": 1, "gap": 3.0'),
                        raw.replace(b'"level": "A", ', b"")):
            self.ed.write_bytes(changed)
            with self.assertRaises(ValueError):
                compare(self.results, self.sha, self.ed, self.out)
        self.assertFalse(self.out.exists())

    def test_exclusive_report_outside_results(self):
        self.out.write_bytes(b"preexisting")
        for path in (self.ed, self.out):
            data = path.read_bytes()
            with self.assertRaises(FileExistsError):
                compare(self.results, self.sha, self.ed, path)
            self.assertEqual(data, path.read_bytes())
        with self.assertRaises(ValueError):
            compare(self.results, self.sha, self.ed, self.results/"new.json")
        self.assertEqual(list(self.results.iterdir()), [])
