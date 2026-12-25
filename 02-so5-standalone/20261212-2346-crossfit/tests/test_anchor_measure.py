"""Manufactured probe packages, counterexamples and a direct finite-path check."""
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from frontend import analysis, anchor_measure, archive, config, operators, protocol, remeasure, vertices
from validation.fock import generators
from validation.path import bridges, layers, measure, segment
from validation.variational import fixed_field


class AnchorTests(unittest.TestCase):
    def test_reflected_nonzero_field(self):
        # A deterministic field, without pCN, Markov samples or spectral inputs.
        n, g, length = 3, 1, 6
        pairs = [(0, 2), (2, 4), (4, 6)]
        x = np.sin(np.arange(length*8*n*(2*n-1)).reshape(length, -1)*np.sqrt(2))
        sign = np.array([1 if k < 0 else -1 for _, k, _ in generators(n, g)])
        reflected = x[::-1, ::-1]*np.r_[sign, sign[::-1]]
        p, q = (layers(n, g, .04, y) for y in (x, reflected))
        np.testing.assert_allclose(q, p[::-1].conj().transpose(0, 2, 1), atol=1e-12, rtol=0)

        def weights(path):
            left = segment(path, length//2, length)[::2]
            right = segment(path, 0, length//2)[:, ::2]
            w = abs(np.linalg.det(left @ np.stack(bridges(n, .9)) @ right))**2
            return w[0], w[0]/(w[0] + .125*(w[1]+w[2]))

        wp, rp = weights(p)
        wq, rq = weights(q)
        self.assertAlmostEqual(wp, wq, places=11)
        self.assertGreater(abs(rp-rq), .01)

        def check(path):
            packed = []
            for a, b in pairs:
                f = segment(path, a, b)
                left = segment(path, b, length)[::2]
                right = segment(path, 0, a)[:, ::2]
                h = right @ np.linalg.solve(left @ f @ right, left)
                packed.append([f @ h, h @ f, f-f @ h @ f, h])
            actual = vertices.measure(n, g, packed)
            reference = fixed_field(path, pairs, g)
            for name in remeasure.CHANNELS:
                np.testing.assert_allclose(actual[name], reference[name], rtol=1e-11, atol=1e-11)
            return reference

        a, b = check(p), check(q)
        for name in remeasure.CHANNELS:
            partner = a[name][::-1].conj().swapaxes(-1, -2)
            self.assertGreater(np.max(abs(a[name]-partner)), .1)
            np.testing.assert_allclose(b[name], partner, rtol=1e-11, atol=1e-11)

    def test_improvement_and_mismatched_fold_counterexample(self):
        fold = np.arange(8)//4
        z = np.tile([-3., -1., 1., 3.], 2)
        x = np.zeros((8, 3, 2, 2), complex)
        x[:, :, 0, 1] = z[:, None]
        x[:, :, 1, 0] = -z[:, None]
        for sign, ratio in ((1, 2.25), (-1, .5625)):
            x[:, :, 0, 0] = (10 + z*np.where(fold == 0, 1, sign))[:, None]
            r = anchor_measure._lag(x, [[0, 2], [2, 4], [4, 6]], np.ones(8), fold)
            self.assertAlmostEqual(r["variance_ratio_raw_over_corrected"], ratio)
            np.testing.assert_allclose(r["beta_by_held_fold"], [[sign/3, 0], [1/3, 0]])
            self.assertEqual(r["corrected_00"]["value"], 10.)

    def test_fold_isolation_and_retraining(self):
        fold = (np.arange(7) >= 3).astype(int)
        y = np.array([1., 4., 2., 5., 3., 9., 6.])
        w = np.linspace(.7, 1., 7)
        z = np.arange(7.)[:, None]
        x = np.zeros((7, 1, 2, 2), complex)
        x[:, 0, 0, 0], x[:, 0, 0, 1] = y, 2*z[:, 0]
        result = anchor_measure._lag(x, [[1, 3]], w, fold)
        _, beta = anchor_measure._crossfit(y + 20*(fold == 0), z, w, fold)
        np.testing.assert_array_equal(beta[0], result["beta_by_held_fold"][0])
        # Recompute all seven predictions in a scalar, unscaled implementation.
        for i in range(7):
            keep = np.arange(7) != i
            estimate = 0.
            for k in (0, 1):
                train = keep & (fold != k)
                held = keep & (fold == k)
                a, b = [v[train] - w[train]*sum(v[train])/sum(w[train]) for v in (y, z[:, 0])]
                slope = (a @ b)/(a @ a + 2*(b @ b))
                estimate += sum(y[held] - slope*z[held, 0])
            self.assertAlmostEqual(result["corrected_00"]["delete_one"][i],
                                   estimate/sum(w[keep]))

    def test_weighted_package_order_and_reuse(self):
        cfg = protocol.load(protocol.SOURCE/"configs/tiny.json")
        cfg.update(pairs=[[3, 5], [4, 4]])
        pairs = remeasure._geometry(cfg, 1)
        spec = dict(config={k: v for k, v in cfg.items() if k not in analysis.STREAM},
                    pairs=pairs, shift=1, schema=remeasure.SCHEMA, versions=config.VERSIONS,
                    runtime=protocol.runtime(), solver="a"*64, library="b"*64, promote=False,
                    tools=dict(fields="c"*64, spot="d"*64, blas="b"*64))
        errors = dict.fromkeys((*remeasure.CHANNELS, "energy", "m2", "target", "weight"), 0.)
        errors.update({"block_" + k: 0. for k in remeasure.OBS})
        work = TemporaryDirectory()
        self.addCleanup(work.cleanup)
        folders, expected, total = [], 0., 0.
        for i in range(6):
            folder = Path(work.name)/str(i)
            folder.mkdir()
            folders.append(folder)
            cfg["chain_id"] = i
            source, _, run, hashes = config.encode(cfg, config.tensors(cfg))
            spec["tables"] = {k: hashes[k] for k in config.static_tables(cfg)}
            chain = {k: cfg[k] for k in analysis.STREAM}
            chain.update(run_id=run, checkpoint_sha256=archive.identity(i),
                         input_sha256=sha256(source).hexdigest(), binary_sha256="a"*64, blas_sha256="b"*64)
            w = np.linspace(.1, .6, 6) + i*.05
            fields = np.full((6, 32), i, np.uint8)
            data = dict(weight=w, field_sha256=fields)
            for name, width in operators.widths(3):
                if name in remeasure.CHANNELS:
                    shape = (6, len(pairs), width, 2, 2)
                    data[name] = np.arange(np.prod(shape)).reshape(shape) + i*(2+3j)
            expected += sum(w[j]*data["dJ"][j, [2, 0, 4]] for j in range(6))
            total += w.sum()
            np.savez(folder/"matrices.npz", **data)
            info = dict(spec=spec, stream=hashes["rng_state"], chain=chain, errors=errors,
                        measurements=6, sha256=archive.digest(folder/"matrices.npz"))
            archive.write_json(folder/"report.json", info)
            (folder/"COMPLETE").write_text(archive.digest(folder/"report.json"))

        output = Path(work.name)/"anchors.json"
        with patch("sys.argv", ["anchor_measure", *map(str, folders[::-1]), "--output", str(output)]):
            anchor_measure.main()
            with self.assertRaises(FileExistsError):
                anchor_measure.main()
        report = protocol.load(output)
        zero, lag = report["channels"]["dJ"]
        self.assertEqual([zero["tau"], lag["tau"]], [0., .08])
        self.assertEqual(lag["pairs"], [[2, 4], [3, 5], [4, 6]])
        value = lag["anchors"]["value"]
        got = np.array(value["real"]) + 1j*np.array(value["imag"])
        np.testing.assert_allclose(got, expected.mean(axis=1)/total)
        self.assertAlmostEqual(lag["all_minus_center_00"]["value"],
                               (got[:, 0, 0].mean()-got[1, 0, 0]).real)
        residual = lag["reflection_residual"]["value"]
        np.testing.assert_allclose(np.array(residual["real"]) + 1j*np.array(residual["imag"]),
                                   got-got[::-1].conj().swapaxes(-2, -1), atol=1e-12)
        streams = [r["streams"] for r in report["chains"]]
        self.assertEqual(streams, sorted(streams, key=lambda s: sha256(("archive-split-v1/"+s).encode()).digest()))
        self.assertEqual([r["fold"] for r in report["chains"]], [0, 0, 0, 1, 1, 1])
        with self.assertRaisesRegex(ValueError, "duplicate"):
            anchor_measure.analyze(folders + folders[:1])
        # Even six equally incomplete and internally sealed reports must fail.
        for key in ("runtime", "solver", "tables", "tools", "promote"):
            broken = {k: v for k, v in spec.items() if k != key}
            archive.write_json(folder/"report.json", dict(info, spec=broken))
            (folder/"COMPLETE").write_text(archive.digest(folder/"report.json"))
            with self.subTest(missing=key), self.assertRaisesRegex(ValueError, "provenance|identity"):
                anchor_measure.analyze([folder]*6)
        for failed in ({}, dict(errors, block_spin=1.1e-9), dict(errors, dJ=-1.)):
            archive.write_json(folder/"report.json", dict(info, errors=failed))
            (folder/"COMPLETE").write_text(archive.digest(folder/"report.json"))
            with self.assertRaisesRegex(ValueError, "probe checks"):
                anchor_measure.analyze([folder]*6)
        fields[0] = 0
        np.savez(folder/"matrices.npz", **data)
        info["sha256"] = archive.digest(folder/"matrices.npz")
        archive.write_json(folder/"report.json", info)
        (folder/"COMPLETE").write_text(archive.digest(folder/"report.json"))
        with self.assertRaisesRegex(ValueError, "shared field"):
            anchor_measure.analyze(folders)

    def test_v4_trace_producer(self):
        # A manufactured trace=2 checkpoint from one fixed path repeated three
        # times. Exercise the unmodified v4 writer without sampling a new chain.
        cfg = protocol.load(protocol.SOURCE/"configs/tiny.json")
        cfg["block_length"] = 1
        x = np.sin(np.arange(8*120).reshape(8, 120)*np.sqrt(2))
        row = measure(cfg, layers(3, 1, cfg["dt"], x))
        data = {k: np.stack([v]*3).astype("<c16") for k, v in row.items()}
        data.update(field_sha256=np.tile(np.frombuffer(sha256(x.tobytes()).digest(), "u1"), (3, 1)),
                    weight=np.ones(3), accept=np.zeros(3), dd=np.zeros(3, "u1"))
        for block in analysis.BLOCKS:
            data[block+"_count"] = np.ones(1, "<i4")
            data[block+"_weight"] = np.ones(1)
            for key in remeasure.OBS:
                data[block+"_"+key] = np.atleast_1d(data[key][0])
        with TemporaryDirectory() as tmp:
            source, probe = Path(tmp)/"synthetic", Path(tmp)/"probe"
            meta = config.prepare(cfg, source)
            gen = source/"checkpoints"/"1"
            archive.atomic(gen/"state.bin", archive.pack(data))
            receipt = {k: meta[k] for k in ("input_sha256", "run_id", "problem_id")}
            receipt.update(schema="DQCP1", mode="full/-1/-1", generation=1, measurements=3,
                           implementation=config.VERSIONS["implementation"], attempt="synthetic",
                           sweep=cfg["warmup"] + 3*cfg["measure_every"], binary_sha256="a"*64,
                           blas_sha256="b"*64, sha256=archive.digest(gen/"state.bin"))
            archive.write_json(gen/"manifest.json", receipt)
            archive.atomic(gen/"COMPLETE", archive.digest(gen/"manifest.json").encode())
            archive.atomic(gen.parent/"latest", b"1")
            pin = remeasure.remeasure(source, probe)
            self.assertEqual(pin, remeasure._read(probe)[1]["sha256"])
            anchor_measure._check_report(probe, pin)
