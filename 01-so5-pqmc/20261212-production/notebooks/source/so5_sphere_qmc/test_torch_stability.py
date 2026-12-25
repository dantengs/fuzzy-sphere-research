"""Absolute principal-angle guards must not confuse scale with conditioning."""
import unittest

try:
    import torch
except ImportError as exc:
    raise unittest.SkipTest("torch not installed") from exc

from .torch_gpu import COMPLEX, TorchPropagatorCache, _check_cut_overlap, _coordinates


class TestTorchCutStability(unittest.TestCase):
    def test_uniformly_small_overlap_fails_despite_unit_condition(self):
        eye = torch.eye(4, dtype=COMPLEX)
        left, complement = eye[:, :2], eye[:, 2:]
        eps = 1e-12
        right = eps * left + (1 - eps**2)**0.5 * complement
        self.assertEqual(torch.linalg.cond(left.mH @ right).item(), 1.)
        with self.assertRaisesRegex(FloatingPointError, "principal angle"):
            _coordinates(left[None], right[None])

    def test_scale_does_not_change_cut_angle(self):
        eye = torch.eye(4, dtype=COMPLEX)
        left = eye[:, :2]
        _check_cut_overlap(1e-20 * left[None], 1e20 * left[None], normalized=False)

    def test_opposing_23_layer_boosts_fail_at_internal_cut(self):
        tx = torch.tensor([[0., 1.], [1., 0.]], dtype=COMPLEX)
        layers = torch.stack([torch.linalg.matrix_exp(tx)[None]] * 23 +
                             [torch.linalg.matrix_exp(-tx)[None]] * 23)
        for mode in ("udv", "qr"):
            with self.subTest(stabilization=mode):
                with self.assertRaisesRegex(FloatingPointError, "principal angle"):
                    TorchPropagatorCache(layers, stabilization=mode)


if __name__ == "__main__":
    unittest.main()
