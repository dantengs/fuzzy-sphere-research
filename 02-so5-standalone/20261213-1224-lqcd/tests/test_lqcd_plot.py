"""Synthetic report format tests. No fitting or plotting dependencies."""
import json
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from validation import lqcd_plot


class PlotInput(unittest.TestCase):
    def test_short_holdout_missing_error_and_pins(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)

            def save(name, obj):
                data = json.dumps(obj).encode()
                (root/name).write_bytes(data)
                return sha256(data).hexdigest()

            weights = {f"all.{j}.{k}": 1/15 for j in (1, 3, 5, 7, 9) for k in (1, 2, 3)}
            values = {key: float(i) for i, key in enumerate(
                ("drift.pp5", "drift.pp8", "drift.avg", "all.k1", "all.k2", "all.k3", "all.avg"))}
            models = {f"all.1.{k}": {"warnings": []} for k in (1, 2, 3)}
            short_values = dict(values, **{"all.k3": 4.e-15})
            center = dict(deleted=None, shrink=.5, train=dict(n=128, weights={"all": weights}),
                          long=dict(n=256, values=values, models=models),
                          short=dict(n=16, values=short_values,
                                     models={**models, "all.1.3": {"warnings": ["boundary"]}}))
            summary = {side: {k: dict(value=v, se=.1, failed_deletes=0)
                              for k, v in values.items()} for side in ("long", "short")}
            summary["short"]["all.avg"].update(se=None, failed_deletes=1)
            summary["short"]["all.k3"].update(value=4.e-15, se=0.)
            files = {f"n{n}_fits.json": save(f"n{n}_fits.json", [center]+[{}]*50) for n in (8, 12)}
            pin = save("report.json", dict(schema="lqcd-t/1", depth="pin", seal="seal",
                                           sizes={"8": summary, "12": summary}, files=files))
            (root/"COMPLETE").write_bytes(pin.encode())
            rows = list(lqcd_plot.points(root, pin))
            self.assertEqual(len(rows), 58)
            self.assertEqual(sum(r["role"] == "train" for r in rows), 30)
            self.assertEqual(sum(bool(r["lower_boundary"]) for r in rows), 2)
            for r in rows:
                if (r["role"], r["key"]) == ("short", "all.avg"):
                    self.assertEqual((r["theta"], r["value"], r["se"], r["failed_deletes"]),
                                     (7.68, 6., None, 1))
            with self.assertRaises(ValueError):
                list(lqcd_plot.points(root, "unregistered"))
            (root/"n12_fits.json").write_bytes(b"[]")
            with self.assertRaises(ValueError):
                list(lqcd_plot.points(root, pin))
