"""Same-field checks of raw spin multiplets and the tensor precision guard."""
import os
import unittest
from itertools import combinations
from unittest.mock import patch

import numpy as np
from numpy.testing import assert_allclose

from dqcp_v2 import correlators as co, propagator
from dqcp_v2.native import spin
from dqcp_v2.native.runtime import resolve_measurement


KEYS = ("density_t2", "density_t1", "G_t2_t1", "H_t1_t2")


def diagonal_pair(*diagonals):
    g = np.stack([np.diag(d) for d in diagonals])
    return {k: g if k == "G_t2_t1" else np.zeros_like(g) for k in KEYS}


@unittest.skipUnless(resolve_measurement("auto") == "cpp", "requires native compute library")
class CppSpinTests(unittest.TestCase):
    def check_channels(self, actual, reference):
        for key in ("components", "two_point", "early_one_point", "late_one_point"):
            self.assertEqual(actual[key].keys(), reference[key].keys())
            for name, ref in reference[key].items():
                assert_allclose(actual[key][name], ref, atol=2e-11, rtol=2e-12,
                                err_msg=f"{key} {name}")
        for key in ("normalization", "status"):
            self.assertEqual(actual[key], reference[key])

    def test_all_m_and_endpoints(self):
        rng = np.random.default_rng(96238)
        for n in (2, 3, 5, 8, 12):
            # Noncontiguous, non-Hermitian inputs also exercise the packed ABI.
            shape = (2, 4, 2, 2*n, 4*n)
            data = .2*(rng.normal(size=shape) + 1j*rng.normal(size=shape))
            pairs = [dict(zip(KEYS, arr)) for arr in data[..., ::2]]
            rows, guard = spin.multiplets(n, pairs)
            self.assertEqual(guard["rows"], 4)
            current = spin.current(n, pairs)
            for i, pair in enumerate(pairs):
                with self.subTest(n=n, pair=i):
                    ref = co.spin_channels_multiplet(n, *pair.values(), measurement_backend="python")
                    self.check_channels(rows[i], ref)
                    width = sum(c.shape[1] for c in rows[i]["components"].values())
                    self.assertEqual(width, 12 if n == 2 else 22)
                    assert_allclose(current[:, i], ref["two_point"]["current_J"],
                                    rtol=2e-12, atol=2e-12)

    def test_measurements_share_the_same_layers(self):
        rng = np.random.default_rng(8704)
        layer = propagator.QuadratureStrang2(3, 1., .04, backend="numpy")
        fields = rng.normal(scale=.25, size=(6, 2, layer.n_fields))
        layers = np.stack([layer.layer(x) for x in fields])
        pairs = ((1, 3), (3, 5), (3, 3))
        py = co.measure_spin_all(layers, pairs, 1., measurement_backend="python")
        cpp = co.measure_spin_all(layers, pairs, 1., measurement_backend="cpp")
        self.assertNotIn("tensor_guard", py)
        self.assertEqual(cpp["tensor_guard"]["rows"], 6)
        self.assertEqual(cpp["tensor_refinements"], cpp["tensor_guard"]["refined"])
        for row, ref in zip(cpp["spin_channels"], py["spin_channels"]):
            self.check_channels(row, ref)
        for key in ("energy", "m2", "S_L"):
            assert_allclose(cpp["equal_time"][key], py["equal_time"][key], atol=2e-11, rtol=2e-12)
        expected = np.stack([r["two_point"]["current_J"] for r in py["spin_channels"]], axis=1)
        for backend in ("python", "cpp"):
            current = co.measure_spin_current(layers, pairs, measurement_backend=backend)
            assert_allclose(current["current_J"], expected, atol=2e-11, rtol=2e-12)
            single = co.measure_spin_singlets(layers, pairs, measurement_backend=backend)
            for key in ("one_point", "two_point"):
                for result in (single, cpp["singlet"]):
                    assert_allclose(result[key], py["singlet"][key], atol=2e-11, rtol=2e-12)

    def test_guard_includes_cancellation_between_m_components(self):
        # For JG = s diag(1,1,-1,0), dT/s^4 = (-2,4,-2)/3.
        # Only the average cancels. Only s=8 crosses the absolute scale gate.
        diag = np.array([1., -1., -1., 0.])
        pair = diagonal_pair(diag, 8*diag)
        for mode, refined in (("plain", 0), ("guarded", 1)):
            with patch.dict(os.environ, {"DQCP_V2_TENSOR_MODE": mode}):
                rows, guard = spin.multiplets(2, [pair])
            self.assertEqual(guard, dict(mode=mode, rows=2, refined=refined))
            assert_allclose(rows[0]["components"]["dT"][1], 8**4*np.array([-2., 4., -2.])/3,
                            atol=1e-11, rtol=2e-14)
            assert_allclose(rows[0]["two_point"]["dT"], 0., atol=1e-11)

    def test_nearly_rank_one_tensor_against_positive_sum(self):
        diag = np.array([1536.123, .111, .3, .4])
        with patch.dict(os.environ, {"DQCP_V2_TENSOR_MODE": "guarded"}):
            rows, guard = spin.multiplets(2, [diagonal_pair(diag)])
        self.assertEqual(guard["refined"], 1)
        # For diagonal G, the antisymmetrized result has a cancellation-free form.
        exact = 4*sum(abs(a*b)**2 for a, b in combinations(diag, 2))
        assert_allclose(rows[0]["two_point"]["tensor_T"], exact, rtol=2e-11)

    def test_reject_invalid_blocks(self):
        for diag in ([1., 1.], [0., 1., 1., np.nan]):
            with self.assertRaises(ValueError):
                spin.multiplets(2, [diagonal_pair(diag)])
        with self.assertRaises(ValueError):
            spin.current(1, [diagonal_pair([1., 1.])])
