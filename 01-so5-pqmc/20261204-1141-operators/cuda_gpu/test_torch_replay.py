"""Replay identical field/noise/uniform arrays through Torch and native CUDA.

The reference's actual _run_chunk proposal and decision code is executed without
modification. Only random draws are supplied and selected outputs are observed.
"""
import inspect
import os
import unittest
from unittest.mock import patch

import numpy as np
import torch

from so5_sphere_qmc import torch_gpu as tg
try:
    from .wrapper import CudaEngine
except ImportError:
    from wrapper import CudaEngine


def assert_absolute(actual, expected, err_msg=""):
    actual, expected = np.asarray(actual), np.asarray(expected)
    np.testing.assert_equal(actual.shape, expected.shape, err_msg=err_msg)
    error = np.abs(actual-expected)
    np.testing.assert_array_less(error, np.full_like(error, 1e-12), err_msg=err_msg)

def torch_replay(n, coupling, dt, initial, noise, uniforms, *, method,
                 bridge_weight=.25, step=.15, warmup=0, tau_steps=(0, 1)):
    slices, chains, nf = initial.shape
    total_sweeps = len(noise)
    channels = tg.TorchBandedChannels(n, coupling, dt, "cuda:0")
    contact = tg.TorchContactMeasurement(n, coupling, "cuda:0")
    draw_index = 0
    uniform_index = 0
    decisions = []
    retained_fields = initial.copy()
    original_where = torch.where

    def draw_normal(*shape, **kwargs):
        nonlocal draw_index
        expected_shape = tuple(shape[0]) if len(shape) == 1 else tuple(shape)
        if draw_index == 0:
            values = initial
        else:
            index = draw_index-1
            values = noise[index//slices, index % slices]
        if values.shape != expected_shape:
            raise AssertionError(f"unexpected Torch normal draw {expected_shape}; expected {values.shape}")
        draw_index += 1
        return torch.tensor(values, dtype=kwargs.get("dtype", torch.float64),
                            device=kwargs.get("device", "cuda:0"))

    def draw_uniform(*shape, **kwargs):
        nonlocal uniform_index
        expected_shape = tuple(shape[0]) if len(shape) == 1 and not isinstance(shape[0], int) else tuple(shape)
        values = uniforms[uniform_index//slices, uniform_index % slices]
        if values.shape != expected_shape:
            raise AssertionError(f"unexpected Torch uniform draw {expected_shape}")
        uniform_index += 1
        return torch.tensor(values, dtype=kwargs.get("dtype", torch.float64),
                            device=kwargs.get("device", "cuda:0"))

    def observe_where(condition, *args, **kwargs):
        result = original_where(condition, *args, **kwargs)
        caller = inspect.currentframe().f_back
        if (caller.f_code.co_name == "_run_chunk" and len(args) == 2
                and tuple(result.shape) == (chains, nf)
                and tuple(condition.shape) == (chains, 1)):
            decisions.append(condition[:, 0].detach().cpu().numpy().copy())
            retained_fields[(len(decisions)-1) % slices] = result.detach().cpu().numpy()
        return result

    with patch.object(torch, "randn", draw_normal), patch.object(torch, "rand", draw_uniform), \
            patch.object(torch, "where", observe_where), torch.no_grad():
        result = tg._run_chunk(
            channels, contact, dt*slices, slices, warmup, total_sweeps-warmup,
            chains, torch.Generator(device="cuda:0"), step, method, "full_qr",
            True, True, list(tau_steps), 1, 0, 1, 0, True, False,
            bridge_weight, .9, True)
    if draw_index != 1+total_sweeps*slices or uniform_index != total_sweeps*slices:
        raise AssertionError("Torch did not consume the complete replay stream")
    result["decisions"] = np.asarray(decisions).reshape(total_sweeps, slices, chains)
    result["final_fields"] = retained_fields
    return result


class TorchTrajectoryReplay(unittest.TestCase):
    def test_requested_sizes_pcn_and_mala(self):
        if not torch.cuda.is_available():
            self.fail("CUDA is required; this replay test never substitutes CPU execution")
        sizes = tuple(map(int, os.environ.get("DQCUDA_TEST_N", "5,16,24,32,33,48").split(",")))
        for n in sizes:
            for method in ("pcn", "mala"):
                with self.subTest(n=n, method=method):
                    self.compare_case(n, method)

    def compare_case(self, n, method):
        rng = np.random.default_rng(710+n)
        slices, chains, sweeps, dt = 4, 2, 2, .015
        nf = tg.BandedChannels(n, 1., dt).n_fields
        initial = .25*rng.normal(size=(slices, chains, nf))
        noise = rng.normal(size=(sweeps, slices, chains, nf))
        uniforms = rng.uniform(.05, .95, size=(sweeps, slices, chains))
        expected = torch_replay(n, 1., dt, initial, noise, uniforms, method=method)
        actual = CudaEngine(n, 1., dt).run(
            initial.copy(), noise, uniforms, method=method, step=.15,
            bridge_weight=.25, tau_steps=[0, 1], n_anchors=1)
        np.testing.assert_array_equal(actual["decisions"], expected["decisions"])
        assert_absolute(actual["final_fields"], expected["final_fields"])
        assert_absolute(actual["weights"], expected["weights"])
        assert_absolute(actual["samples"], expected["samples"])
        assert_absolute(actual["multipole_samples"], expected["multipoles"])
        assert_absolute(actual["angular_samples"], expected["angular"])
        for key in tg._MEANS:
            self.assertEqual(actual["correlator_data"][key].keys(), expected["corr"][key].keys())
            for name, values in expected["corr"][key].items():
                np.testing.assert_allclose(
                    actual["correlator_data"][key][name], values,
                    rtol=1e-12, atol=1e-12, err_msg=f"{key}/{name}")


if __name__ == "__main__":
    unittest.main()
