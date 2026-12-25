"""Nonphysical binding and schema tests. No solver imports."""
from hashlib import sha256
import json
from pathlib import Path
import unittest
from unittest.mock import patch

import binding
from sector_contract import validate
from test_sector_contract import sample


def synthetic(cell):
    obj = sample()
    diag = obj["diagnostics"]
    diag["cell"] = cell.copy()
    if cell["n"] == 2:
        diag.update(dimension=6, multiplicities={"L0+": 2, "L0-": 1, "L1+": 0, "L1-": 3})
        m = obj["matrices"]
        m["H0"] = [[0]*4 for _ in range(4)]
        maps = [obj["spectra"], m["projected"]]
        for row in m["finite"]:
            row.update(G=m["H0"], K=m["H0"])
            maps.extend([row["metric"], row["roots"]])
        for mapping in maps:
            mapping.clear()
            mapping.update({"L0+": [1, 2], "L0-": [1], "L1-": [1]})
    return obj


class BindingTests(unittest.TestCase):
    def test_every_cell(self):
        for split in (0, 1):
            for n in (2, 3):
                for point in range(9):
                    cell = binding.canonical(split, n, point)
                    self.assertEqual(cell["h_milli"], 2844 + 316*(point//3))
                    self.assertEqual(cell["V1_milli"], 1800 + 200*(point % 3))
                    self.assertEqual(cell["V0_milli"], 9500)
                    data = synthetic(cell)
                    self.assertFalse(validate(data, cell))
                    for other in (binding.canonical(1-split, n, point),
                                  binding.canonical(split, n, (point+1) % 9)):
                        self.assertIn("cell/mismatch", validate(data, other))

    def test_empty(self):
        cell = binding.canonical(1, 2, 7)
        data = synthetic(cell)
        data["spectra"]["L1+"] = []
        del data["diagnostics"]["multiplicities"]["L1+"]
        self.assertEqual(set(validate(data, cell)), {"spectra/keys", "multiplicities/keys", "multiplicities/L1+"})

    def test_no_fallback(self):
        cell = binding.canonical(0, 2, 0)
        for key, value in cell.items():
            bad = cell.copy()
            del bad[key]
            with self.assertRaises(ValueError):
                binding.checked(bad)
            for wrong in (False, float(value) if type(value) is int else "old", -1, None):
                with self.assertRaises(ValueError):
                    binding.checked({**cell, key: wrong})
        for wrong in (dict(point=9), dict(n=4), dict(split=2), dict(extra=0),
                      dict(h_milli=3160), dict(V0_milli=9501), dict(V1_milli=2000)):
            with self.assertRaises(ValueError):
                binding.checked({**cell, **wrong})

    def test_source(self):
        pin = sha256((binding.ROOT / "SHA256SUMS").read_bytes()).hexdigest()
        binding.verify_source(pin)
        with self.assertRaises(ValueError):
            binding.verify_source("0"*64)

    def test_manifest(self):
        directory = binding.ROOT
        path = directory / "stub.json"
        cell = binding.canonical(1, 3, 8)
        manifest = dict(role="ed", cell=cell, contract_sha256=binding.CONTRACT,
                        source_sha256="stub", attempt_dir=str(directory))

        def read(raw, pin=None):
            with patch.object(Path, "read_bytes", return_value=raw), patch.object(
                    binding, "verify_source"):
                return binding.bind(path, pin or sha256(raw).hexdigest(), directory)

        raw = json.dumps(manifest).encode()
        self.assertEqual(read(raw), cell)
        with self.assertRaises(ValueError):
            read(raw, "wrong")
        with self.assertRaises(ValueError):
            read(raw.replace(b'"n":', b'"n": 3, "n":'))
        for bad in (dict(role="other"), dict(contract_sha256="wrong"),
                    dict(attempt_dir="other"), dict(extra=True)):
            with self.assertRaises(ValueError):
                read(json.dumps({**manifest, **bad}).encode())


if __name__ == "__main__":
    unittest.main()
