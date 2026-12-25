"""Numerical checks of moment constraints, native spin sums and held-out coefficients."""
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from frontend import analysis, archive, config, probe_study, protocol, remeasure, time_filter
from validation.crossfit_synthetic import DT, generate


class TimeFilter(unittest.TestCase):
    def test_moments_and_independent_kkt(self):
        c, w = generate("three", 1)
        x = c[:, 1:, 0, 0]
        result = time_filter.analyze(x, w, DT, nested=True)
        log = result["log_variance_gain"]
        self.assertAlmostEqual(np.exp(log["value"]), result["variance_gain"])
        self.assertGreater(log["se"], 0)
        l, r = result["indices"]
        b = np.zeros(x.shape[1])
        b[l-1], b[r-1] = 1/(r-l), -1/(r-l)
        n = len(x)//2
        # Lagrange multipliers rather than a nullspace basis.
        poly = np.vander(np.linspace(-1, 1, len(b)), 4)
        y = x[:n]/x[:n].sum(0) - w[:n, None]/w[:n].sum()
        v = y.T @ y
        reg = np.sqrt(len(b)/n)*np.diag(np.diag(v))
        mat = np.block([[v+reg, poly], [poly.T, np.zeros((4, 4))]])
        ref = np.linalg.solve(mat, np.r_[reg @ b, poly.T @ b])[:-4]
        coeff = np.array(result["training"][0][0]["coefficients"])
        np.testing.assert_allclose(coeff, ref, atol=1e-12)
        np.testing.assert_allclose(poly.T @ (b-coeff), 0., atol=1e-14)
        for degree in range(4):
            signal = np.exp(.1*poly[:, degree])
            self.assertAlmostEqual(coeff @ np.log(signal), b @ np.log(signal))
        x[n:, -1] *= .9
        after = time_filter.analyze(x, w, DT)
        self.assertEqual(result["training"][0], after["training"][0])
        self.assertNotEqual(result["filtered"]["value"], after["filtered"]["value"])
        x[n:, -1] = -.1
        failed = time_filter.analyze(x, w, DT)
        self.assertIsNone(failed["filtered"]["se"])
        self.assertIsNotNone(failed["raw"]["se"])
        self.assertIn("incomplete", failed["filtered"]["warnings"])

    def test_probe_adapter_averages_anchors_and_M_once(self):
        c, w = generate("two", 1)
        spec = dict(config=dict(dt=.1), pairs=[[20-t+d, 20+t+d] for t in range(17) for d in (-1, 1)])
        rows = []
        for i in range(len(c)):
            x = c[i, :, None, None, :, :]*np.array([.5, 1.5])[None, :, None, None, None]
            x = x*np.array([.5, 1., 1.5])[None, None, :, None, None]
            rows.append(dict.fromkeys(remeasure.CHANNELS, x.reshape(34, 3, 2, 2)))
            rows[-1].update(weight=w[i], streams=str(i), sha256=str(i), trajectory=str(i))
        with patch.object(probe_study.anchor_measure, "_inputs", return_value=(spec, rows)), \
                patch.object(probe_study.crossfit, "analyze", return_value={}) as cf:
            out = probe_study.analyze([])
        self.assertEqual(cf.call_count, 4)
        z, rw, dt = cf.call_args.args
        np.testing.assert_allclose(z, c)
        np.testing.assert_array_equal(rw, w)
        self.assertEqual(dt, DT)
        self.assertEqual(set(out["channels"]), set(remeasure.CHANNELS))
        json.dumps(out, allow_nan=False)

    def test_native_input_and_repeated_field_guard(self):
        # Hand-constructed solver format. No pCN or new Monte Carlo sample.
        base = protocol.load(protocol.SOURCE/"configs/tiny.json")
        base.update(slices=16, pairs=[[8-i, 8+i] for i in range(1, 8)], trace=0)
        c, weights = generate("two", 0)
        with tempfile.TemporaryDirectory() as root:
            dirs = []
            for i in range(32):
                folder = Path(root)/str(i)
                cfg = dict(base, chain_id=i)
                meta = config.prepare(cfg, folder)
                dirs.append(folder)
                w = weights[i]
                data = dict(energy=np.ones(6, complex), m2=np.ones(6, complex),
                            weight=np.full(6, w), accept=np.full(6, .5),
                            field_sha256=np.full((6, 32), i, np.uint8))
                for key in analysis.BLOCKS:
                    for name, shape in analysis._shapes(cfg).items():
                        data[key+"_"+name] = np.full(shape, 2*w, complex)
                    data[key+"_spin"][:] = 2*c[i, 1:8, 0, 0, None]
                    data[key+"_weight"] = np.array([2*w])
                    data[key+"_count"] = np.array([2], np.int32)
                gen = folder/"checkpoints"/"1"
                archive.atomic(gen/"state.bin", archive.pack(data))
                receipt = {k: meta[k] for k in ("problem_id", "run_id", "input_sha256")}
                receipt.update(schema=config.VERSIONS["schema"], mode="full/-1/-1", attempt="fixture",
                               implementation=config.VERSIONS["implementation"],
                               binary_sha256="a"*64, blas_sha256="b"*64,
                               generation=1, sha256=archive.digest(gen/"state.bin"),
                               measurements=6, sweep=15)
                archive.write_json(gen/"manifest.json", receipt)
                archive.atomic(gen/"COMPLETE", archive.digest(gen/"manifest.json").encode())
                archive.atomic(gen.parent/"latest", b"1\n")
            result = time_filter.from_chains(reversed(dirs))
            order = [r["chain_id"] for r in result["chains"]]
            est = time_filter.analyze(c[order, 1:8, 0, 0], weights[order], .08)
            self.assertAlmostEqual(est["filtered"]["value"], result["channels"]["dJ"]["filtered"]["value"])
            with self.assertRaisesRegex(ValueError, "shared"):
                time_filter.from_chains([dirs[1], dirs[1]])
