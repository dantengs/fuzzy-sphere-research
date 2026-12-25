"""LQ1 depth controls, immutable input checks and a separate N=3 native stream."""
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from frontend import archive, lqcd_depth as depth, physical_study as pp, protocol


class DepthControls(unittest.TestCase):
    def test_only_geometry_and_stream_change(self):
        with TemporaryDirectory() as tmp:
            points = depth._points(Path(tmp), True)
            self.assertEqual(set(points), {"8", "12"})
            for n in (8, 12):
                row = points[str(n)]
                self.assertEqual(row["train"], [])
                self.assertEqual(row["hold"], list(range(16)))
                self.assertEqual(row["config"], dict(
                    pp.settings(n), slices=192, root_seed=2026121302,
                    pairs=[[96-j, 96+j] for j in range(17)], task_id=f"lq1-depth-n{n}-l192"))
            for item in ("stream", "input", "run"):
                self.assertEqual(len({s[item] for x in points.values() for s in x["streams"]}), 32)
            self.assertEqual(points, depth._points(Path(tmp), False))
            (Path(tmp)/"n8.bin").write_bytes(b"tampered")
            with self.assertRaisesRegex(ValueError, "static tables"):
                depth._points(Path(tmp), False)

    def test_reuse_pp1_stream_rejected(self):
        with TemporaryDirectory() as tmp, patch.object(depth, "settings", pp.settings):
            with self.assertRaisesRegex(ValueError, "duplicate"):
                depth._points(Path(tmp), True)

    def test_freeze_and_recheck(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)/"study"
            paths = {}
            for name, suffix in (("solver", ""), ("fields", "_fields"), ("spot", "_spot"),
                                 ("blas", "_lib")):
                paths[name] = Path(tmp)/("test"+suffix)
                paths[name].write_bytes(name.encode())
            with self.assertRaisesRegex(ValueError, "PP1 tools"):
                depth.freeze(root, paths["solver"], paths["blas"])
            tools = {k: archive.digest(p) for k, p in paths.items()}
            with patch.object(depth, "PP1_TOOLS", tools):
                pin = depth.freeze(root, paths["solver"], paths["blas"])
                depth.inspect(root, pin)
                with self.assertRaisesRegex(ValueError, "digest"):
                    depth.inspect(root, "0"*64)
                with self.assertRaises(FileExistsError):
                    depth.freeze(root, paths["solver"], paths["blas"])
                with patch.object(depth, "_sources", return_value={}):
                    with self.assertRaisesRegex(ValueError, "source"):
                        depth.inspect(root, pin)
                paths["spot"].write_bytes(b"changed")
                with self.assertRaisesRegex(ValueError, "PP1 tools"):
                    depth.inspect(root, pin)


@unittest.skipUnless("DQCP_TEST_EXE" in os.environ, "requires native Linux build")
class NativeDepth(unittest.TestCase):
    def test_small_depth(self):
        exe, blas = os.environ["DQCP_TEST_EXE"], os.environ["DQCP_TEST_BLAS"]
        tools = dict(solver=exe, fields=exe+"_fields", spot=exe+"_spot", blas=blas)
        cfg = dict(pp.settings(3), slices=40, pairs=[[20-j, 20+j] for j in range(17)],
                   task_id="test-lq1-depth-only", warmup=3, block_length=2,
                   checkpoint_every=5, measure_every=1)
        with TemporaryDirectory() as tmp, patch.multiple(
                depth, SIZES=(3,), CHAINS=2, settings=lambda n: cfg,
                PP1_TOOLS={k: archive.digest(p) for k, p in tools.items()}):
            root = Path(tmp)/"study"
            pin = depth.freeze(root, exe, blas)
            with self.assertRaises(FileNotFoundError):
                depth.seal(root, pin)
            depth.run_local(root, pin, 2)
            seal = depth.seal(root, pin)
            with self.assertRaisesRegex(ValueError, "unsealed"):
                depth.run_local(root, pin, 2)
            with self.assertRaisesRegex(ValueError, "seal"):
                depth.export(root, pin, "invalid")
            digest = depth.export(root, pin, seal)
            dest = root/"results"
            self.assertEqual(digest, archive.digest(dest/"report.json"))
            self.assertEqual((dest/"COMPLETE").read_text(), digest)
            self.assertEqual(protocol.load(dest/"n3_checks.json")["role_order"], [0, 1])
            with self.assertRaises(FileExistsError):
                depth.export(root, pin, seal)
            x, w = depth.load_depth(root, pin, seal, 3)
            with np.load(dest/"n3_blocks.npz", allow_pickle=False) as b:
                self.assertEqual(b["tensor_T"].shape, (2, 3, 17, 3, 3))
                self.assertEqual(b["weight"].shape, (2, 3))
                np.testing.assert_array_equal(b["weight"].sum(1), w)
                ref = b["tensor_T"].sum(1).real
                np.testing.assert_array_equal(.5*(ref+ref.transpose(0, 1, 3, 2)), x)
            # Independent fieldwise sum verifies the single application of bridge weights.
            for i in range(2):
                _, probe = pp._job(root, 3, i)
                with np.load(probe/"matrices.npz", allow_pickle=False) as b:
                    self.assertAlmostEqual(w[i], b["weight"].sum())
                    y = np.tensordot(b["weight"], b["tensor_T"][:, :, 0], axes=(0, 0)).real
                    np.testing.assert_allclose(x[i], (y+y.transpose(0, 2, 1))/2, atol=1e-12)
            (probe/"matrices.npz").write_bytes(b"changed")
            with self.assertRaisesRegex(ValueError, "digest"):
                depth.load_depth(root, pin, seal, 3)
