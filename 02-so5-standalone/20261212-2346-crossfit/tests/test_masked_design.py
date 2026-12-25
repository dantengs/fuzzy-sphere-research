"""Synthetic native controls only. No production files, solver or submission."""
from unittest import TestCase, mock

from frontend import blind, design, masked_design, protocol


REQUEST = dict(n=5, g=0.75, steps_per_unit=5, points=4, pilot_chains=3, chains=4,
               pilot_warmup=2, pilot_block_length=3, warmup=4, block_length=5,
               measure_every=2, checkpoint_every=3, window=3, z=2,
               min_snr=2.5, max_relative_se=0.2)


class MaskedDesignTests(TestCase):
    def test_new_pilot_and_independent_streams(self):
        base, rules = masked_design.generate(REQUEST)
        self.assertEqual(base["relatives"], [0, 2, 4])
        self.assertEqual(base["pairs"], [[7, 9], [6, 10], [5, 11], [4, 12]])
        self.assertEqual(base["dt"], 0.2)
        with mock.patch.object(protocol, "freeze") as freeze:
            blind.pilot(base, rules, None, None, None)
        spec = freeze.call_args.args[-1]
        pilots = spec["configs"]
        for name, length in zip(("pilot", "pilot_deep", "pilot_deeper"), (16, 24, 32)):
            cfg = pilots[name]
            self.assertEqual(cfg["slices"], length)
            self.assertEqual([a+b for a, b in cfg["pairs"]], [length]*4)
            self.assertEqual([b-a for a, b in cfg["pairs"]], [2, 4, 6, 8])
        selection = {"synthetic": dict(status="PASS", depth=2, indices=[1, 2, 3])}
        controls = design.production_configs(base, rules, selection)
        self.assertEqual(controls["half_hot"]["slices"], 64)
        self.assertEqual(controls["deep_hot"]["slices"], 40)
        self.assertEqual(design._times(controls["half_hot"]), design._times(base))
        streams = set()
        for group, count in ((pilots, 3), (controls, 4)):
            for cfg in group.values():
                for i in range(count):
                    streams.add(protocol.rng.initial_state(cfg["root_seed"], cfg["task_id"], i).tobytes())
        self.assertEqual(len(streams), 3*3 + 6*4)
        again, _ = masked_design.generate(REQUEST)
        self.assertNotEqual(again["task_id"], base["task_id"])

    def test_no_external_inputs_or_overrides(self):
        for field in ("energy", "gap", "target", "dt", "pairs", "times", "slices", "padding",
                      "relatives", "bridge_geometry", "base", "archive", "task_id", "root_seed"):
            with self.subTest(field=field), self.assertRaises(ValueError):
                masked_design.generate({**REQUEST, field: 1})

    def test_invalid_budget_or_grid(self):
        for change in (dict(points=2), dict(points=2**31), dict(steps_per_unit=True),
                       dict(steps_per_unit=0), dict(pilot_warmup=0), dict(chains=2),
                       dict(n=1), dict(block_length=2**30), dict(z=float("nan"))):
            with self.subTest(change=change), self.assertRaises(ValueError):
                masked_design.generate({**REQUEST, **change})
