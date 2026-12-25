import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from dqcp_v2 import propagator


class TestLayerSelection(unittest.TestCase):
    def test_selection_and_legacy_options(self):
        make = propagator.QuadratureStrang2
        with patch.dict(os.environ, {"DQCP_V2_LAYER_BACKEND": "numpy"}):
            self.assertEqual(make(2, 1, .04).backend, "numpy")
            self.assertEqual(make(2, 1, .04, use_numba=False).backend, "numpy")
            expected = "numba" if propagator._HAS_NUMBA else "numpy"
            self.assertEqual(make(2, 1, .04, use_numba=True).backend, expected)
        with patch.object(propagator, "_HAS_NUMBA", False):
            with self.assertRaisesRegex(RuntimeError, "requires numba"):
                make(2, 1, .04, backend="numba")
        with self.assertRaises(ValueError):
            make(2, 1, .04, backend="unknown")
        with self.assertRaises(ValueError):
            make(2, 1, .04, backend="cpp", use_numba=False)

    def test_missing_configured_library_does_not_fall_back_silently(self):
        with tempfile.TemporaryDirectory() as tmp:
            explicit_path = str(Path(tmp) / "missing.so")
            with patch.dict(os.environ, {"DQCP_V2_LAYER_LIB": explicit_path}):
                for backend in ("auto", "cpp"):
                    with self.assertRaisesRegex(RuntimeError, "missing.so"):
                        propagator.QuadratureStrang2(2, 1, .04, backend=backend)


class TestCppQuadrature(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        # Slurm validation uses the production build supplied by the job itself.
        configured = os.environ.get("DQCP_V2_LAYER_LIB")
        if configured:
            return
        if not (sys.platform.startswith("linux") and shutil.which("make") and shutil.which("g++")):
            raise unittest.SkipTest("requires configured C++ library or Linux build tools")
        temp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(temp.cleanup)
        lib = Path(temp.name) / "libdqcp_v2_layer.so"
        src = Path(__file__).resolve().parents[1] / "native"
        subprocess.run(["make", "-C", str(src), "layer", f"OUTPUT={lib}"], check=True, capture_output=True)
        env = patch.dict(os.environ, {"DQCP_V2_LAYER_LIB": str(lib)})
        env.start()
        cls.addClassCleanup(env.stop)

    def test_batched_rank_one_layer(self):
        rng = np.random.default_rng(1211)
        for n in (1, 6, 8, 12):
            for g in (0., 1., 4.):
                with self.subTest(n=n, g=g):
                    native = propagator.make_propagator("quadrature_strang2", n, g, .04, backend="auto")
                    dense = propagator.QuadratureStrang2(n, g, .04, backend="numpy")
                    self.assertEqual(native.backend, "cpp")
                    x = rng.normal(size=(2, native.n_fields * 2))[:, ::2]
                    x[0] = 0.0
                    layer = native.layer(x)
                    np.testing.assert_array_equal(layer[0], np.eye(2*n))
                    np.testing.assert_allclose(layer, dense.layer(x), rtol=2e-13, atol=2e-13)
                    if propagator._HAS_NUMBA:
                        ref = propagator.QuadratureStrang2(n, g, .04, backend="numba")
                        np.testing.assert_allclose(layer, ref.layer(x), rtol=2e-13, atol=2e-13)

    def test_shapes_and_nonfinite_inputs(self):
        engine = propagator.QuadratureStrang2(2, 1, .04, backend="cpp")
        self.assertEqual(engine.layer(np.empty((0, engine.n_fields))).shape, (0, 4, 4))
        with self.assertRaises(ValueError):
            engine.layer(np.empty((2, engine.n_fields-1)))
        x = np.zeros((1, engine.n_fields))
        x[0, 3] = np.nan
        with self.assertRaisesRegex(ValueError, "finite"):
            engine.layer(x)
