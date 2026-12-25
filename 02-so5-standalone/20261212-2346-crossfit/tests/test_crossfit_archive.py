"""Synthetic, unequal-weight, asymmetric block archives. No production reads."""
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from frontend import config, rng
from validation.crossfit_archive import CHANNELS, load


def _fixture(n, count):
    cfg = json.loads((Path(__file__).resolve().parents[1] / "configs/n8.json").read_bytes())
    cfg.update(n=n, task_id=f"synthetic-{n}", block_length=2, pairs=cfg["pairs"][:32])
    generator = np.random.default_rng(n)
    fields = generator.integers(256, size=(count, 6, 32), dtype=np.uint8)
    fields[0, 1] = fields[0, 0]  # allowed within a chain
    streams = []
    for i in range(count):
        state = rng.initial_state(cfg["root_seed"], cfg["task_id"], i)
        hashes = config.encode(dict(cfg, chain_id=i), {"rng_state": state})[3]
        streams.append(hashes["rng_state"])
    r = generator.uniform(.1, .9, size=(count, 3, 2))
    w = r.sum(axis=2)
    x = generator.standard_normal((count, 3, 8, 2, 2)).astype(complex) * w[:, :, None, None, None]
    z = dict(id=np.arange(count, dtype="<i8"), streams=streams, field_sha256=fields,
             trajectory=[sha256(row.tobytes()).hexdigest() for row in fields],
             weight=w, w2=(r*r).sum(axis=(1, 2)), wall=np.ones(count), probe_time=np.full(count, .25),
             energy=x[:, :, 0, 0, 0], m2=x[:, :, 1, 0, 0], error_energy=np.zeros(count))
    for name in ("run", "checkpoint"):
        z[name] = [sha256(f"{n}/{name}/{i}".encode()).hexdigest() for i in range(count)]
    for i, key in enumerate(CHANNELS, 1):
        z[key] = i*x
        z["native_" + key] = i*x[..., 0, 0]
        for prefix in ("", "sum_", "weighted_"):
            z["error_" + prefix + key] = np.zeros(count)
    return cfg, z


class CrossfitArchive(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.first = _fixture(8, 384)
        cls.second = _fixture(12, 768)

    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.path = Path(folder.name)

    def _write(self, first=None, second=None):
        manifest = []
        for cfg, z in (first or self.first, second or self.second):
            n = cfg["n"]
            a, b = self.path / f"n{n}.json", self.path / f"new{n}.npz"
            a.write_text(json.dumps(dict(config=cfg, ignored="no model inputs")))
            np.savez(b, **z)
            for f in (a, b):
                manifest.append(f"{sha256(f.read_bytes()).hexdigest()}  {f.name}")
        data = "\n".join(manifest).encode()
        (self.path / "SHA256SUMS").write_bytes(data)
        return sha256(data).hexdigest()

    def test_weighted_order_native_and_paired_drift(self):
        cases = load(self.path, self._write())
        self.assertEqual(len(cases), 8)
        for j, (meta, c, w) in enumerate(cases):
            cfg, z = (self.first, self.second)[j//4]
            json.dumps(meta, allow_nan=False)
            self.assertEqual((meta["n"], meta["channel"]), (cfg["n"], CHANNELS[j%4]))
            keys = [sha256(("archive-split-v1/" + s).encode()).digest() for s in z["streams"]]
            order = sorted(range(len(w)), key=keys.__getitem__)
            self.assertEqual(meta["order"], order)
            self.assertEqual(meta["wall_s"], len(w))
            self.assertEqual(meta["probe_s"], len(w)/4)
            np.testing.assert_array_equal(w, z["weight"][order].sum(axis=1))
            x = z[meta["channel"]].real[order]
            np.testing.assert_allclose(c, ((x + x.swapaxes(-1, -2)) / 2).sum(axis=1))
        meta = cases[0][0]
        z = self.first[1]

        def delta(rows):
            return np.diff(z["energy"][rows].real.sum(0)[::2] / z["weight"][rows].sum(0)[::2])[0]

        rows = z["id"]
        drift = meta["last_minus_first"]["energy"]
        self.assertAlmostEqual(drift["delta"], delta(rows))
        self.assertAlmostEqual(drift["se"], np.std([delta(rows[rows != i]) for i in rows])
                               * np.sqrt(len(rows)-1))

    def test_digest_and_grid_integrity(self):
        pin = self._write()
        with self.assertRaisesRegex(ValueError, "pin"):
            load(self.path, "bad")
        (self.path/"new8.npz").write_bytes(b"corrupt")
        with self.assertRaisesRegex(ValueError, "digest"):
            load(self.path, pin)
        cfg, z = self.first
        for pairs in (cfg["pairs"][::-1], [[1, 1]] + cfg["pairs"][1:]):
            with self.assertRaises(ValueError):
                load(self.path, self._write(first=(dict(cfg, pairs=pairs), z)))

    def test_resealed_invalid_rows(self):
        cfg, z = self.first
        for name, reason in (("streams", "stream"), ("trajectory", "trajectory"), ("wall", "timing"),
                             ("weight", "weight"), ("w2", "weight"), ("native_dJ", "native"),
                             ("error_energy", "replay")):
            data = z[name].copy()
            if isinstance(data, list):
                data[0], data[1] = data[1], data[0]
            else:
                data[0] = 1. if name == "error_energy" else 0.
            with self.subTest(key=name), self.assertRaisesRegex(ValueError, reason):
                load(self.path, self._write(first=(cfg, dict(z, **{name: data}))))

    def test_partial_copy_across_sizes(self):
        cfg, z = self.second
        fields = z["field_sha256"].copy()
        fields[-1, -1] = self.first[1]["field_sha256"][0, 1]
        trajectory = [sha256(row.tobytes()).hexdigest() for row in fields]
        pin = self._write(second=(cfg, dict(z, field_sha256=fields, trajectory=trajectory)))
        with self.assertRaisesRegex(ValueError, "shared"):
            load(self.path, pin)
