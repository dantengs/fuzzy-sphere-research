"""Invented JSON for interface tests. Never import the physical kernel."""
import json
import unittest

from sealed import _encode
from binding import canonical
from sector_contract import RESIDUALS, TOL, validate as validate_cell

CELL = canonical(0, 3, 0)


def validate(data):
    return validate_cell(data, CELL)


def sample():
    def rows():
        return [[0]*8 for _ in range(8)]

    def mapping():
        return {"L" + str(j) + p: list(range(1, size+1))
                for p in "+-" for j, size in enumerate((2, 1, 1))}

    finite = [dict(beta=t, G=rows(), K=rows(), metric=mapping(), roots=mapping())
              for t in (0.02, 0.04)]
    return dict(spectra=mapping(), matrices=dict(H0=rows(), projected=mapping(), finite=finite),
                diagnostics=dict(cell=CELL.copy(), dimension=20, failures=[], residuals=dict.fromkeys(RESIDUALS, 0),
                                 multiplicities={"L0+": 2, "L1+": 3, "L2+": 5,
                                                 "L0-": 2, "L1-": 3, "L2-": 5}))


class ContractTests(unittest.TestCase):
    def test_wire(self):
        def unique(pairs):
            self.assertEqual(len(dict(pairs)), len(pairs))
            return dict(pairs)

        self.assertFalse(validate(json.loads(_encode(sample()), object_pairs_hook=unique)))
        with self.assertRaises(ValueError):
            _encode(float("inf"))

    def test_counts(self):
        for bad in (True, 20., 19):
            data = sample()
            data["diagnostics"]["dimension"] = bad
            self.assertIn("dimension", validate(data))
        for bad in (True, 3., -1, 0):
            data = sample()
            data["diagnostics"]["multiplicities"]["L1-"] = bad
            self.assertIn("multiplicities/L1-", validate(data))

    def test_maps(self):
        for i in range(6):
            for key, value in (("L3+", []), ("L2+", None), ("L2-", []),
                               ("L1+", [1, 2]), ("L0-", [2, 1]), ("L1-", [True])):
                data = sample()
                m = data["matrices"]
                maps = [data["spectra"], m["projected"]] + [
                    row[k] for row in m["finite"] for k in ("roots", "metric")]
                if value is None:
                    del maps[i][key]
                else:
                    maps[i][key] = value
                before = _encode(data)
                self.assertTrue(validate(data))
                self.assertEqual(before, _encode(data))

    def test_thresholds(self):
        data = sample()
        row = data["matrices"]["finite"][1]
        row["metric"]["L0+"] = [1, 1]
        self.assertFalse(validate(data))
        row["metric"]["L0+"] = [1e-9, 1]
        self.assertIn("finite/1/metric/L0+/rank", validate(data))
        row["roots"]["L0-"] = [0, TOL]
        self.assertIn("finite/1/roots/L0-/unresolved", validate(data))

    def test_structure(self):
        data = sample()
        row = data["matrices"]["finite"][0]
        row["unknown"] = 0
        row["G"][0].pop()
        row["K"][0][0] = False
        row["beta"] = None
        data["diagnostics"]["residuals"]["projection"] = -1
        data["diagnostics"]["failures"].append("stub")
        self.assertEqual(len(validate(data)), 6)


if __name__ == "__main__":
    unittest.main()
