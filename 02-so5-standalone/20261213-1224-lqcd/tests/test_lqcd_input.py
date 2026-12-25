"""Synthetic PP1 receipts. No archived observations required."""
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from frontend import archive, lqcd_input as li


class Import(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.results = self.root / "results"
        self.results.mkdir()
        self.plan = dict(schema=li.pp.PLAN, operators={"tensor_T": ["global", "dipoles", "contact"]},
                         points={})
        self.seal = dict(chains={})
        self.checks = {}
        for n in (8, 12):
            rows = [dict(stream=f"s{n}.{i}", input=f"x{n}.{i}", run=f"r{n}.{i}") for i in range(384)]
            order = sorted(range(384), key=lambda i:
                           sha256(f"pp1-split/s{n}.{i}".encode()).hexdigest())
            self.plan["points"][str(n)] = dict(config=li.pp.settings(n), streams=rows,
                                                train=order[:128], hold=order[128:])
            self.seal["chains"][str(n)] = [
                dict(chain=dict(chain_id=i, run_id=row["run"], input_sha256=row["input"]))
                for i, row in enumerate(rows)]
            self.checks[n] = dict(role_order=order, per_chain=[dict(chain=i) for i in order])
        self.x = np.zeros((384, 3, 17, 3, 3), complex)
        self.x[:, 0, 0, 1, 2] = np.arange(384)
        self.x[:, 2, 0, 2, 1] = 6+8j
        self.x[:, 1, 16, 0, 0] = 5
        self.w = np.ones((384, 3))
        self.w[:, 1] = np.arange(384)+1

    def freeze(self, n=8):
        def save(p, value):
            archive.write_json(p, value)
            return archive.digest(p)
        self.seal["plan"] = save(self.root / "plan.json", self.plan)
        seal = save(self.root / "seal.json", self.seal)
        name, checks = f"n{n}_blocks.npz", f"n{n}_checks.json"
        np.savez(self.results/name, tensor_T=self.x, weight=self.w)
        files = {name: archive.digest(self.results/name), checks: save(self.results/checks, self.checks[n])}
        digest = save(self.results/"report.json", dict(status=li.pp.STATUS, files=files,
                                                      plan=self.seal["plan"], seal=seal))
        (self.results/"COMPLETE").write_bytes(digest.encode())
        return patch.object(li, "REPORT", digest)

    def test_weight_once_and_order(self):
        for n in (8, 12):
            with self.freeze(n):
                x, w = li.load_pp1(self.root, n)
            self.assertEqual(x.shape, (384, 17, 3, 3))
            np.testing.assert_array_equal(x, x.swapaxes(-1, -2))
            np.testing.assert_array_equal(x[:, 0, 1, 2], np.arange(384)/2+3)
            np.testing.assert_array_equal(x[:, 16, 0, 0], 5)
            np.testing.assert_array_equal(w, np.arange(384)+3)

    def test_tampering(self):
        for path in ("plan.json", "seal.json", "results/report.json", "results/COMPLETE",
                     "results/n8_checks.json", "results/n8_blocks.npz"):
            with self.subTest(file=path), self.freeze():
                with (self.root/path).open("ab") as f:
                    f.write(b" ")
                with self.assertRaises(ValueError):
                    li.load_pp1(self.root, 8)

    def test_inconsistent_metadata(self):
        point = self.plan["points"]["8"]
        for container, key, value in [(point["config"], "dt", .02),
                                      (point["hold"], 0, point["train"][0]),
                                      (self.checks[8]["role_order"], 0, point["hold"][0]),
                                      (point["streams"][0], "stream", "s12.0"),
                                      (self.seal["chains"]["8"][0]["chain"], "run_id", "r8.3")]:
            orig, container[key] = container[key], value
            with self.subTest(key=key), self.freeze(), self.assertRaises(ValueError):
                li.load_pp1(self.root, 8)
            container[key] = orig

    def test_bad_blocks(self):
        self.x[0, 0, 0, 0, 0] = np.nan
        with self.freeze(), self.assertRaisesRegex(ValueError, "invalid"):
            li.load_pp1(self.root, 8)
        self.x = self.x[:, 1:]
        with self.freeze(), self.assertRaisesRegex(ValueError, "invalid"):
            li.load_pp1(self.root, 8)
