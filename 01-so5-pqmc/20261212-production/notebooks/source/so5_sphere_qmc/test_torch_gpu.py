"""Configuration-level FP64 parity, stabilization regressions and sampler integration."""

import json
import unittest

import numpy as np
try:
    import torch
except ImportError as exc:
    raise unittest.SkipTest("torch not installed") from exc

from .angular import angular_qmc, multipole_qmc
from .banded import BandedChannels
from .contact_measure import ContactMeasurement
from .correlators import CorrelatorAccumulator, CorrelatorEstimator, PropagatorCache, build_time_pairs
from .critical_analysis import richardson_extrapolate_dt
from .mala import _batched_expm, determinant_force
from .torch_gpu import (
    TorchBandedChannels, TorchContactMeasurement, TorchCorrelatorAccumulator,
    TorchCorrelatorEvaluator, TorchPropagatorCache, _factor, _logabsdet, _qr_logabsdet,
    _solve, _target, run_gpu, torch_angular_qmc, torch_multipole_qmc,
)


DEVICES = ["cpu"] + (["cuda"] if torch.cuda.is_available() else [])


def _layers(n, slices, theta):
    ref = BandedChannels(n, 1., theta/slices)
    fields = np.random.default_rng(391).normal(size=(slices, 2, ref.n_fields))
    return np.stack([_batched_expm(ref.assemble(x)) for x in fields])


class TestTorchGPU(unittest.TestCase):
    def parity(self, actual, expected, tol=1e-12):
        if isinstance(actual, torch.Tensor):
            self.assertIn(actual.dtype, (torch.float64, torch.complex128))
            actual = actual.resolve_conj().cpu().numpy()
        self.assertEqual(actual.shape, expected.shape)
        self.assertLess(np.max(np.abs(actual - expected)), tol)

    def test_banded_channels_parity(self):
        rng = np.random.default_rng(271)
        for device in DEVICES:
            for n in (3, 5):
                for g in (0., 1.05, 4.):
                    with self.subTest(device=device, n=n, g=g):
                        ref = BandedChannels(n, g, .04)
                        gpu = TorchBandedChannels(n, g, .04, device)
                        f = rng.normal(size=(4, ref.n_fields))
                        k = rng.normal(size=(4, 2*n, 2*n)) + 1j*rng.normal(size=(4, 2*n, 2*n))
                        self.parity(gpu.assemble(f), ref.assemble(f))
                        self.parity(gpu.traces(k), ref.traces(k))

    def test_midpoint_observables_and_multipoles_parity(self):
        for n in (3, 5):
            rho = PropagatorCache(_layers(n, 8, .4)).equal_time(4)[0]
            for device in DEVICES:
                with self.subTest(device=device, n=n):
                    r = torch.tensor(rho, device=device)
                    self.parity(TorchContactMeasurement(n, 1., device)(r), ContactMeasurement(n, 1.)(rho))
                    self.parity(torch_angular_qmc(r), angular_qmc(rho))
                    for avg in (False, True):
                        self.parity(torch_multipole_qmc(r, avg), multipole_qmc(rho, avg_spatial=avg))

    def test_correlator_all_channels_parity(self):
        steps = [0, 1, 2, 3]
        pairs, _ = build_time_pairs(8, steps, n_anchors=3)
        for n in (3, 5):
            layers = _layers(n, 8, .4)
            cache = PropagatorCache(layers)
            for device in DEVICES:
                x = torch.tensor(layers, device=device)
                gpu = TorchPropagatorCache(x)
                for avg in (True, False):
                    ev = TorchCorrelatorEvaluator(n, 1., device, avg_spatial=avg)
                    ref = CorrelatorEstimator(n, 1., avg_spatial=avg)
                    for pair, gr in gpu.iter_pairs(pairs):
                        with self.subTest(n=n, pair=pair, device=device, avg=avg):
                            cpu = cache.displaced_pair(*pair)
                            for a, b in zip(gr, cpu):
                                self.parity(a, b, 1e-11)
                            for out, baseline in zip(ev.evaluate_pair(gr), ref.evaluate_pair(cpu)):
                                self.assertEqual(out.keys(), baseline.keys())
                                for key in out:
                                    self.parity(out[key], baseline[key], 1e-11)
                cpu_acc = CorrelatorAccumulator(n, 1., 8, .05, steps, n_anchors=3)
                gpu_acc = TorchCorrelatorAccumulator(n, 1., 8, .05, steps, device, n_anchors=3)
                for config in (layers, layers[::-1].copy()):
                    cpu_acc.accumulate(config)
                    gpu_acc.accumulate(torch.tensor(config, device=device))
                cpu_raw, raw = cpu_acc.export_chain_means(), gpu_acc.export_chain_means()
                for key in ("step_map", "unique_times", "count", "singlet_labels"):
                    self.assertEqual(raw[key], cpu_raw[key])
                for key in ("means_2pt", "means_1pt_by_time", "means_1pt_t2", "means_1pt_t1"):
                    for channel, baseline in cpu_raw[key].items():
                        self.parity(raw[key][channel], baseline, 1e-11)

    def test_udv_vs_qr_and_deep_theta_unlock(self):
        layers = _layers(5, 60, 3.)
        for device in DEVICES:
            x = torch.tensor(layers, device=device)
            caches = [TorchPropagatorCache(x, stabilization=s) for s in ("udv", "qr")]
            overlaps = []
            for cache in caches:
                right, factors = cache.q_up, cache.g_up
                for t, factor in enumerate(factors):
                    self.assertLess((x[t] @ right[t] - right[t+1] @ factor).abs().max().item(), 1e-12)
                # The entire complex overlap includes the unitary gauge of every factor.
                phase, logabs = torch.linalg.slogdet(right[0].mH @ right[-1])
                signs, scales = torch.linalg.slogdet(torch.stack(factors))
                overlaps.append((phase * signs.prod(0), logabs + scales.sum(0)))
            for a, b in zip(*overlaps):
                self.parity(a, b.cpu().numpy(), 1e-11)
            for pair in ((30, 30), (18, 41), (21, 53)):
                for a, b in zip(*(cache.displaced_pair(*pair) for cache in caches)):
                    self.parity(a, b.resolve_conj().cpu().numpy(), 1e-11)
            with self.assertRaises(FloatingPointError):
                _factor(torch.zeros_like(x[0, :, :, :5]), "udv")
            deep = run_gpu(12, 1.0092383457693275, 10., 200, 2, 2, 2, device=device)
            self.assertLess(deep["cross_slice_max_err"], 1e-10)
            self.assertLess(deep["idempotency_max_err"], 1e-12)

    def test_mala_endpoint_force(self):
        ref = BandedChannels(3, 1., .05)
        fields = np.random.default_rng(192).normal(size=(3, ref.n_fields))
        layers = _batched_expm(ref.assemble(fields))
        right = np.linalg.qr(layers[:, :, ::2])[0]
        left = np.linalg.qr(layers.conj().transpose(0, 2, 1)[:, :, ::2])[0]
        force = determinant_force(fields, ref, left, right, layers)
        for device in DEVICES:
            ch = TorchBandedChannels(3, 1., .05, device)
            args = [torch.tensor(a, device=device) for a in (left, right, layers, fields)]
            weight, drift = _target(ch, *args, mala=True)
            self.parity(drift, force-fields)
            self.parity(weight, 2*np.linalg.slogdet(left.conj().transpose(0, 2, 1) @ layers @ right)[1])

    def test_run_gpu_end_to_end_and_richardson(self):
        for device in DEVICES:
            runs = []
            for scale, method in ((1, "pcn"), (2, "mala")):
                r = run_gpu(3, 1., .6, 12*scale, 4, 6, 24, seed=408+scale,
                            step=.35, method=method, device=device, chunk_chains=13,
                            angular=True, correlator_tau_steps=[0, 2*scale, 4*scale],
                            n_anchors=1, measure_every=2)
                json.dumps(r, allow_nan=False)
                self.assertEqual(len(r["multipoles"]["multipole_chain_means"]), 24)
                self.assertEqual(len(r["s0_chain_means"]), 24)
                self.assertGreater(r["acceptance"], 0.)
                self.assertGreater(r["slice_update_ms_per_chain"], 0.)
                self.assertGreater(r["correlator_ms_per_pair_per_chain"], 0.)
                self.assertNotEqual(r["tuned_step_mean"], .35)
                runs.append(r)
            result = richardson_extrapolate_dt(*runs)
            for group, name in (("observables", "energy"), ("gaps", "current_J"),
                                ("dimensions", "phi_perp")):
                entry = result[group][name]
                self.assertTrue(np.isfinite(entry["value"]), entry)
                self.assertTrue(np.isfinite(entry["se"]), entry)
            self.assertEqual(runs[0]["correlators"]["taus"], runs[1]["correlators"]["taus"])

    def test_large_n_batched_linalg(self):
        rng = np.random.default_rng(719)
        a_np = rng.normal(size=(8, 24, 24)) + 1j * rng.normal(size=(8, 24, 24))
        b_np = rng.normal(size=(8, 24, 48)) + 1j * rng.normal(size=(8, 24, 48))
        ld_ref = np.linalg.slogdet(a_np)[1]
        x_ref = np.linalg.solve(a_np, b_np)
        for device in DEVICES:
            a = torch.tensor(a_np, device=device)
            b = torch.tensor(b_np, device=device)
            self.parity(_logabsdet(a), ld_ref, 1e-11)
            self.parity(_qr_logabsdet(a), ld_ref, 1e-11)
            self.parity(_solve(a, b), x_ref, 1e-11)
            for n in (24, 32):
                with self.subTest(device=device, n=n):
                    r = run_gpu(n, 1., .4, 4, 0, 1, 8, seed=900 + n, step=.25,
                                method="mala", device=device,
                                correlator_tau_steps=[0, 2], n_anchors=1, measure_every=1)
                    self.assertTrue(np.isfinite(r["energy"]))
                    self.assertLess(r["cross_slice_max_err"], 1e-10)
                    self.assertLess(r["idempotency_max_err"], 1e-12)


if __name__ == "__main__":
    unittest.main()
