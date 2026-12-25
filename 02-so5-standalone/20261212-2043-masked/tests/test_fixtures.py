"""Synthetic byte fixtures for integrity checks. No solver or old chain required."""
from contextlib import redirect_stdout
from hashlib import sha256
from io import StringIO
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from . import fixtures


class FixtureTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.source = self.root/"data"
        self.source.mkdir()
        self.stage = self.root/"private"
        self.data = {}
        for names, key in ((fixtures.REQUIRED, "file"), (fixtures.OPTIONAL, "sha256")):
            for payload, meta in names.values():
                self.data[payload] = payload.encode()
                self.data[meta] = json.dumps({key: sha256(self.data[payload]).hexdigest()}).encode()
        self.assertEqual(set(fixtures.pins()), set(self.data))
        self.manifest = self.root/"synthetic.sha256"
        self.manifest.write_text(self.listing(self.data), encoding="ascii")
        mock = patch.object(fixtures, "MANIFEST", self.manifest)
        mock.start()
        self.addCleanup(mock.stop)
        self.write(self.data)

    @staticmethod
    def listing(data):
        return "".join(f"{sha256(raw).hexdigest()}  fixtures/{name}\n" for name,raw in data.items())

    def write(self, data):
        for name, raw in data.items():
            (self.source/name).write_bytes(raw)

    def test_full_and_minimal(self):
        self.assertEqual(fixtures.verified(self.source), self.data)
        self.assertEqual(len(fixtures.verified(self.source,spot_only=True)), 2)
        for names in fixtures.OPTIONAL.values():
            for name in names:
                (self.source/name).unlink()
        self.assertEqual(len(fixtures.verify(self.source)), 8)
        with self.assertRaisesRegex(ValueError, "missing"):
            fixtures.verified(self.source,spot_only=True)

    def test_every_missing_member_and_single_file_change(self):
        for name, raw in self.data.items():
            with self.subTest(name=name):
                path = self.source/name
                path.unlink()
                with self.assertRaisesRegex(ValueError, "missing"):
                    fixtures.verify(self.source, self.stage)
                path.write_bytes(raw+b" ")
                with self.assertRaisesRegex(ValueError, "SHA-256"):
                    fixtures.verify(self.source, self.stage)
                self.assertFalse(self.stage.exists())
                path.write_bytes(raw)

    def test_self_consistent_substitution(self):
        for names, key in ((fixtures.REQUIRED,"file"),(fixtures.OPTIONAL,"sha256")):
            for payload,meta in names.values():
                with self.subTest(payload=payload):
                    replacement = b"replacement"
                    other = dict(self.data)
                    other[payload] = replacement
                    other[meta] = json.dumps({key:sha256(replacement).hexdigest()}).encode()
                    self.write(other)
                    # Even a complete local checksum file is not a trust root.
                    (self.source/"fixtures.sha256").write_text(self.listing(other),encoding="ascii")
                    with self.assertRaisesRegex(ValueError, "SHA-256"):
                        fixtures.verify(self.source)

    def test_stage_copies_the_checked_bytes_once(self):
        read = Path.read_bytes
        def replace_after_read(path):
            raw = read(path)
            if path.parent == self.source:
                path.write_bytes(b"changed after read")
            return raw
        with patch.object(Path, "read_bytes", replace_after_read):
            result = fixtures.verify(self.source, self.stage)
        self.assertEqual(result, fixtures.pins())
        self.assertEqual(fixtures.verified(self.stage), self.data)
        if os.name == "posix":
            self.assertEqual(self.stage.stat().st_mode & 0o077, 0)
        self.write(self.data)
        with self.assertRaises(FileExistsError):
            fixtures.verify(self.source, self.stage)
        with self.assertRaises(ValueError):
            fixtures.verify(self.source, self.source/"subdir")

    def test_invalid_repository_manifest(self):
        listing = self.listing(self.data)
        for bad in (listing+listing, listing.split("\n",1)[1], listing.replace("fixtures/","../")):
            self.manifest.write_text(bad,encoding="ascii")
            with self.assertRaises(ValueError):
                fixtures.verify(self.source)

    def test_spot_requires_both_pins_before_execution(self):
        from . import spot
        (self.source/"spot_meta.json").write_bytes(self.data["spot_meta.json"]+b" ")
        with self.assertRaisesRegex(ValueError, "SHA-256"):
            spot.run(self.stage, self.root/"exe", self.root/"blas", fixtures=self.source)
        with self.assertRaises(FileExistsError):
            spot.extract(self.root/"unused", self.source, {})

    @unittest.skipUnless(os.name=="posix", "the cluster launcher uses fcntl")
    def test_benchmark_checks_all_inputs_before_starting(self):
        from . import benchmark
        (self.source/"n8_probe-python.json").write_bytes(b"{}")
        with patch.object(benchmark, "trial") as trial, redirect_stdout(StringIO()):
            self.assertFalse(benchmark.benchmark(self.source,self.stage,self.root/"exe",self.root/"blas"))
            trial.assert_not_called()
        report = json.loads((self.stage/"benchmark.json").read_text())
        self.assertIn("SHA-256", report["error"])


if __name__ == "__main__":
    unittest.main()
