"""Synthetic producer objects only. No numerical kernel imports."""
import json
import unittest

from sector_contract import sector_failures
from sealed import _encode


def sample():
    def mapping():
        return {"L0+": [0, 0], "L0-": [0], "L1-": [0]}

    return dict(dimension=6, counts={"L0+": 2, "L0-": 1, "L1+": 0, "L1-": 3},
                spectra=mapping(), projected=mapping(),
                finite=[dict(beta=t, metric=mapping(), roots=mapping())
                        for t in (0.02, 0.04)])


class SectorTests(unittest.TestCase):
    def test_wire(self):
        def unique(pairs):
            self.assertEqual(len(dict(pairs)), len(pairs))
            return dict(pairs)

        data = json.loads(_encode(sample()), object_pairs_hook=unique)
        self.assertEqual(sector_failures(**data), [])
        self.assertIs(type(data["counts"]["L1+"]), int)
        with self.assertRaises(ValueError):
            _encode([float("nan")])

    def test_counts(self):
        for value in (6., True, -1, 5, None):
            data = sample()
            data["dimension"] = value
            self.assertIn("dimension", sector_failures(**data))
        for key, count in sample()["counts"].items():
            for value in (float(count), bool(count), -1, count + 1, None):
                data = sample()
                data["counts"][key] = value
                self.assertIn("multiplicities/" + key, sector_failures(**data))
            data = sample()
            del data["counts"][key]
            self.assertIn("multiplicities/labels", sector_failures(**data))
        data = sample()
        data["counts"]["unknown"] = 0
        self.assertIn("multiplicities/labels", sector_failures(**data))
        data = sample()
        data["counts"].update({"L0-": 3, "L1-": 1})
        self.assertTrue(sector_failures(**data))

    def test_all_maps_preserve_evidence(self):
        for i in range(6):
            for key, values in (("L1+", []), ("L1+", [0]), ("unknown", []),
                                ("L0+", [1, 0]), ("L0+", [False, 0]),
                                ("L0-", []), ("L1-", [0, 0]), ("L0+", None)):
                data = sample()
                maps = [data["spectra"], data["projected"]] + [
                    row[k] for row in data["finite"] for k in ("metric", "roots")]
                if values is None:
                    del maps[i][key]
                else:
                    maps[i][key] = values
                before = _encode(data)
                self.assertTrue(sector_failures(**data))
                self.assertEqual(before, _encode(data))

    def test_grid(self):
        data = sample()
        data["finite"].reverse()
        self.assertIn("finite/grid", sector_failures(**data))


if __name__ == "__main__":
    unittest.main()
