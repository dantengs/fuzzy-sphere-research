"""Configuration-level FP64 parity, full-space QR / bridge parity, and sampler integration."""

import json
import math
import unittest
from unittest.mock import patch

import numpy as np
try:
    import torch
except ImportError as exc:
    raise unittest.SkipTest("torch not installed") from exc

from .afqmc import _make_unitary_bridges, _trial
from .angular import angular_qmc, multipole_qmc
from .banded import BandedChannels
from .contact_measure import ContactMeasurement
from .correlators import CorrelatorAccumulator, CorrelatorEstimator, PropagatorCache, build_time_pairs
from .critical_analysis import richardson_extrapolate_dt
from .ed import exact
from .ed_correlators import exact_correlators
from .mala import _batched_expm, determinant_force, eval_bridged_log_weights_and_drift
from .stabilization import FrameTransport
from . import torch_gpu
from .torch_gpu import (
    COMPLEX, REAL, TorchBandedChannels, TorchContactMeasurement, TorchCorrelatorAccumulator,
    TorchCorrelatorEvaluator, TorchFrameTransport, TorchPropagatorCache,
    _check_layers, _eval_bridged_target, _factor, _logabsdet, _metric, _qr_logabsdet,
    _solve, _target, run_gpu, torch_angular_qmc, torch_multipole_qmc,
)


DEVICES = ["cpu"] + (["cuda"] if torch.cuda.is_available() else [])


def _layers(n, slices, theta):
    ref = BandedChannels(n, 1., theta / slices)
    fields = np.random.default_rng(391).normal(size=(slices, 2, ref.n_fields))
    return np.stack([_batched_expm(ref.assemble(x)) for x in fields])


class TestTorchGPU(unittest.TestCase):
    def parity(self, actual, expected, tol=1e-12):
        if isinstance(actual, torch.Tensor):
            self.assertIn(actual.dtype, (torch.float64, torch.complex128))
            actual = actual.resolve_conj().cpu().numpy()
        self.assertEqual(actual.shape, expected.shape)
        self.assertLess(np.max(np.abs(actual - expected)), tol)

    def test_invalid_sampler_parameters(self):
        base = dict(n=2, g=1., theta=.2, slices=4, warmup=0, sweeps=1, chains=2, device="cpu")
        for bad in (dict(g=-.01), dict(g=4.01), dict(g=math.nan), dict(theta=0.),
                    dict(theta=-.2), dict(bridge_weight=-.1), dict(bridge_weight=math.inf),
                    dict(bridge_theta0=0.), dict(stabilization="unknown"), dict(step=0.),
                    dict(step=-.1), dict(step=1.01), dict(step=math.nan),
                    dict(method="mala", step=1e-200), dict(method="mala", step=1e200)):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                run_gpu(**dict(base, **bad))

    def test_extreme_bridge_chunked_weights_and_measurement_schedule(self):
        for device in DEVICES:
            for strength in (0., 1e300):
                with self.subTest(device=device, strength=strength), patch.object(
                    torch_gpu, "summarize_correlators", wraps=torch_gpu.summarize_correlators,
                ) as correlators, patch.object(
                    torch_gpu, "_measurement_summary", wraps=torch_gpu._measurement_summary,
                ) as midpoint:
                    result = run_gpu(2, 1., .2, 4, 0, 4, 5, seed=413, step=.3, device=device,
                                     chunk_chains=2, bridge_weight=strength, bridge_theta0=.55,
                                     correlator_tau_steps=[0, 2], measure_every=2, measure_offset=1)
                    samples, = midpoint.call_args.args
                    weights = midpoint.call_args.kwargs["weights"]
                    self.assertEqual(samples.shape, (4, 5, 2))
                    self.assertEqual(weights.shape, (4, 5))
                    self.assertEqual(result["weight_log_scale"],
                                     torch_gpu._bridge_weight_log_scale(strength))
                    self.assertTrue((weights >= np.finfo(float).tiny).all())
                    raw, = correlators.call_args.args
                    self.assertEqual(raw["count"], 2)
                    self.assertEqual(correlators.call_args.kwargs["deterministic_weights"],
                                     strength == 0.)
                    expected = weights[1::2].sum(axis=0)
                    m, e = np.frexp(expected)
                    np.testing.assert_array_equal(raw["chain_weights"], expected)
                    np.testing.assert_array_equal(raw["chain_weights_xf"][0], m)
                    np.testing.assert_array_equal(raw["chain_weights_xf"][1], e)
                    if strength:
                        self.assertGreater(np.ptp(expected), 0.)
        result = run_gpu(2, 1., .2, 4, 0, 1, 2, device="cpu",
                         correlator_tau_steps=[0], measure_every=3, measure_offset=1)
        self.assertNotIn("correlators", result)

    def test_accumulator_zero_weights_and_extended_exponents(self):
        # Zero weights can mask even unusable paths. The full observable schema
        # and canonical (0, 0) weights must survive an all-inactive export.
        for device in DEVICES:
            layers = _layers(3, 4, .2)
            cpu = CorrelatorAccumulator(3, 1., 4, .05, [0, 2])
            gpu = TorchCorrelatorAccumulator(3, 1., 4, .05, [0, 2], device)
            bad = np.full_like(layers, np.nan)
            for path, weights in ((bad, [0., 0.]), (layers, [np.finfo(float).max, 0.]),
                                  (layers, [np.finfo(float).max, 0.])):
                cpu.accumulate(path, weights=weights)
                gpu.accumulate(torch.as_tensor(path, device=device), weights=weights)
                ref, actual = cpu.export_chain_means(), gpu.export_chain_means()
                for key in ("chain_weights", "chain_weights_xf"):
                    np.testing.assert_array_equal(actual[key], ref[key])
                for key in torch_gpu._MEANS:
                    self.assertEqual(set(actual[key]), set(ref[key]))
                    for name, expected in ref[key].items():
                        np.testing.assert_allclose(actual[key][name], expected, atol=1e-12,
                                                   rtol=1e-12, equal_nan=True)
            self.assertTrue(np.isposinf(actual["chain_weights"][0]))
            self.assertEqual(int(actual["chain_weights_xf"][1][0]), 1025)
            before = gpu.export_chain_means()
            with self.assertRaises(FloatingPointError):
                gpu.accumulate(torch.as_tensor(bad, device=device), weights=[1., 0.])
            self.assertEqual(gpu.count, before["count"])
            # The weight ratio alone would underflow. The weighted numerator
            # is representable once the observable's exponent is included.
            x = torch.tensor([[2.**1000], [np.finfo(float).max]], dtype=REAL, device=device)
            m = torch.tensor([.5, .75], dtype=REAL, device=device)
            shift = torch.tensor([-1800, 0], dtype=torch.int32, device=device)
            expected = np.ldexp(np.frexp(x.cpu().numpy())[0] * m.cpu().numpy()[:, None],
                                np.frexp(x.cpu().numpy())[1] + shift.cpu().numpy()[:, None])
            np.testing.assert_array_equal(torch_gpu._scaled_weighted_tensor(x, m, shift).cpu(),
                                          expected)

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
                        self.assertAlmostEqual(gpu.generator_norm_bound, ref.generator_norm_bound, places=13)

    def test_frame_transport_and_layer_guard_parity(self):
        layers = _layers(4, 16, 0.8)
        trial_np = _trial(4, 2)
        bridges = _make_unitary_bridges(4, 0.9)
        cpu_tr = FrameTransport(trial_np)
        for device in DEVICES:
            with self.subTest(device=device):
                gpu_tr = TorchFrameTransport(torch.tensor(trial_np, dtype=COMPLEX, device=device))
                cpu_cur = FrameTransport(trial_np)
                for idx, lay in enumerate(layers):
                    if idx == 8:
                        cpu_cur = cpu_cur.rotated(bridges[0])
                        gpu_tr = gpu_tr.rotated(torch.tensor(bridges[0], dtype=COMPLEX, device=device))
                    qc, _, sc = cpu_cur.advance(lay)
                    qg, _, sg = gpu_tr.advance(torch.tensor(lay, dtype=COMPLEX, device=device))
                    self.parity(sg, sc, 1e-12)
                    self.parity(gpu_tr.radius, cpu_cur.radius, 1e-12)
                    # Projector Q Q^H is gauge-invariant across Householder sign conventions.
                    self.parity(qg @ qg.mH, qc @ qc.conj().swapaxes(-1, -2), 1e-12)
                bad = torch.tensor(layers.copy(), dtype=COMPLEX, device=device)
                bad[0] = bad[0] * 1.01
                with self.assertRaisesRegex(FloatingPointError, "J-pseudo-unitary"):
                    _check_layers(bad, _metric(4, device))
        self.assertIsNotNone(cpu_tr)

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

    def test_correlator_all_channels_and_weighted_parity(self):
        steps = [0, 1, 2, 3]
        pairs, _ = build_time_pairs(8, steps, n_anchors=1)
        for n in (3, 5):
            layers = _layers(n, 8, .4)
            cache = PropagatorCache(layers)
            for device in DEVICES:
                x = torch.tensor(layers, device=device)
                gpu = TorchPropagatorCache(x, stabilization="full_qr")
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
                cpu_acc = CorrelatorAccumulator(n, 1., 8, .05, steps, n_anchors=1)
                gpu_acc = TorchCorrelatorAccumulator(n, 1., 8, .05, steps, device, n_anchors=1)
                weight_seq = (np.array([1e-200, 0.35]), np.array([1e-198, 0.90]))
                for config, w in zip((layers, layers[::-1].copy()), weight_seq):
                    cpu_acc.accumulate(config, weights=w)
                    gpu_acc.accumulate(torch.tensor(config, device=device), weights=w)
                cpu_raw, raw = cpu_acc.export_chain_means(), gpu_acc.export_chain_means()
                for key in ("step_map", "unique_times", "count", "singlet_labels"):
                    self.assertEqual(raw[key], cpu_raw[key])
                np.testing.assert_allclose(raw["chain_weights"], cpu_raw["chain_weights"], rtol=1e-12, atol=0.0)
                np.testing.assert_allclose(raw["chain_weights_xf"][0], cpu_raw["chain_weights_xf"][0], rtol=1e-12)
                np.testing.assert_array_equal(raw["chain_weights_xf"][1], cpu_raw["chain_weights_xf"][1])
                for key in ("means_2pt", "means_1pt_by_time", "means_1pt_t2", "means_1pt_t1"):
                    for channel, baseline in cpu_raw[key].items():
                        self.parity(raw[key][channel], baseline, 1e-11)

    def test_bridged_target_and_drift_parity(self):
        n, g, dt = 4, 1.0, 0.05
        ref = BandedChannels(n, g, dt)
        rng = np.random.default_rng(512)
        fields = rng.normal(size=(3, ref.n_fields))
        layers = _batched_expm(ref.assemble(fields))
        right = np.linalg.qr(layers[:, :, ::2])[0]
        left = np.linalg.qr(layers.conj().transpose(0, 2, 1)[:, :, ::2])[0]
        bridges = _make_unitary_bridges(n, 0.9)
        log_pref = np.array([-1.2, -0.4, 0.3])
        err_budget = np.array([1e-13, 2e-13, 1.5e-13])
        cpu_terms = [
            (u.conj().T @ left, right, log_pref + 0.1 * idx, err_budget)
            for idx, u in enumerate(bridges)
        ]
        c_ell0, c_tot, c_drift = eval_bridged_log_weights_and_drift(
            fields, ref, left, right, layers, bridge_terms=cpu_terms, want_drift=True
        )
        for device in DEVICES:
            with self.subTest(device=device):
                ch = TorchBandedChannels(n, g, dt, device)
                gpu_terms = [
                    (torch.tensor(lb, dtype=COMPLEX, device=device),
                     torch.tensor(rb, dtype=COMPLEX, device=device),
                     torch.tensor(lp, dtype=REAL, device=device),
                     torch.tensor(eb, dtype=REAL, device=device))
                    for lb, rb, lp, eb in cpu_terms
                ]
                g_ell0, g_tot, g_drift = _eval_bridged_target(
                    ch,
                    torch.tensor(left, dtype=COMPLEX, device=device),
                    torch.tensor(right, dtype=COMPLEX, device=device),
                    torch.tensor(layers, dtype=COMPLEX, device=device),
                    torch.tensor(fields, dtype=REAL, device=device),
                    bridge_terms=gpu_terms, want_drift=True,
                )
                self.parity(g_ell0, c_ell0, 1e-12)
                self.parity(g_tot, c_tot, 1e-12)
                self.parity(g_drift, c_drift, 1e-12)

    def test_full_qr_udv_qr_and_deep_theta_bridged_unlock(self):
        layers = _layers(5, 60, 3.)
        for device in DEVICES:
            x = torch.tensor(layers, device=device)
            caches = [TorchPropagatorCache(x, stabilization=s) for s in ("full_qr", "udv", "qr")]
            overlaps = []
            for cache in caches:
                right, factors = cache.q_up, cache.g_up
                for t, factor in enumerate(factors):
                    self.assertLess((x[t] @ right[t] - right[t+1] @ factor).abs().max().item(), 1e-12)
                phase, logabs = torch.linalg.slogdet(right[0].mH @ right[-1])
                signs, scales = torch.linalg.slogdet(torch.stack(factors))
                overlaps.append((phase * signs.prod(0), logabs + scales.sum(0)))
            for other in overlaps[1:]:
                for a, b in zip(overlaps[0], other):
                    self.parity(a, b.cpu().numpy(), 1e-11)
            for pair in ((30, 30), (18, 41), (21, 53)):
                ref_pair = caches[0].displaced_pair(*pair)
                for other_cache in caches[1:]:
                    for a, b in zip(ref_pair, other_cache.displaced_pair(*pair)):
                        self.parity(a, b.resolve_conj().cpu().numpy(), 1e-11)
            with self.assertRaises(FloatingPointError):
                _factor(torch.zeros_like(x[0, :, :, :5]), "udv")
            deep = run_gpu(12, 1.0092383457693275, 10., 200, 2, 2, 2,
                           bridge_weight=0.25, stabilization="full_qr", device=device)
            self.assertEqual(deep["stabilization"], "full_qr")
            self.assertAlmostEqual(deep["bridge_weight"], 0.25)
            self.assertGreater(deep["reweight_ess_fraction"], 0.0)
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
            self.parity(drift, force - fields)
            self.parity(weight, 2*np.linalg.slogdet(left.conj().transpose(0, 2, 1) @ layers @ right)[1])

    def test_exact_configurationwise_afqmc_ed_parity(self):
        n, g, theta, slices = 1, 0.0, 10.0, 200
        steps = [0, 4, 12]
        ref_eq = exact(n, g, theta)
        ref_corr = exact_correlators(n, g, theta, [theta * d / slices for d in steps])
        for device in DEVICES:
            for method in ("pcn", "mala"):
                with self.subTest(device=device, method=method):
                    res = run_gpu(n, g, theta, slices, 0, 2, 3, seed=137, step=0.2,
                                  method=method, stabilization="full_qr", device=device,
                                  correlator_tau_steps=steps, n_anchors=1, bridge_weight=0.25)
                    for key in ("energy", "m2"):
                        self.assertAlmostEqual(res[key], ref_eq[key], places=11)
                    for name, values in ref_corr["channels"].items():
                        np.testing.assert_allclose(res["correlators"]["channels"][name]["C"],
                                                   values, atol=2e-11, rtol=2e-11)
                    np.testing.assert_allclose(res["correlators"]["channels"]["singlet_S"]["C_matrix"],
                                               ref_corr["singlet_S_matrix"], atol=2e-11, rtol=2e-11)

    def test_run_gpu_end_to_end_bridged_and_richardson(self):
        for device in DEVICES:
            # Verify warmup < 20 gate matches CPU (step stays fixed), while warmup >= 20 tunes step.
            r_no_tune = run_gpu(3, 1., .6, 12, 4, 2, 4, seed=400, step=.35,
                                method="pcn", device=device, auto_tune_step=True)
            self.assertAlmostEqual(r_no_tune["tuned_step_mean"], .35, places=14)
            runs = []
            for scale, method in ((1, "pcn"), (2, "mala")):
                r = run_gpu(3, 1., .6, 12 * scale, 20, 6, 24, seed=408 + scale,
                            step=.35, method=method, stabilization="full_qr", device=device,
                            chunk_chains=13, angular=True, bridge_weight=0.25,
                            correlator_tau_steps=[0, 2 * scale, 4 * scale],
                            n_anchors=1, min_buffer=2 * scale, measure_every=2)
                json.dumps(r, allow_nan=False)
                self.assertEqual(len(r["multipoles"]["multipole_chain_means"]), 24)
                self.assertEqual(len(r["s0_chain_means"]), 24)
                self.assertGreater(r["acceptance"], 0.)
                self.assertGreater(r["reweight_ess_fraction"], 0.1)
                self.assertGreater(r["slice_update_ms_per_chain"], 0.)
                self.assertGreater(r["correlator_ms_per_pair_per_chain"], 0.)
                self.assertGreater(abs(r["tuned_step_mean"] - .35), 1e-3)
                runs.append(r)
            result = richardson_extrapolate_dt(*runs)
            for group, name in (("observables", "energy"), ("gaps", "current_J"),
                                ("dimensions", "phi_perp")):
                entry = result[group][name]
                self.assertEqual(entry["status"], "ok", entry)
                self.assertTrue(math.isfinite(entry["value"]), entry)
                self.assertTrue(math.isfinite(entry["se"]), entry)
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
                                method="mala", stabilization="full_qr", bridge_weight=0.25,
                                device=device, correlator_tau_steps=[0, 2], n_anchors=1,
                                measure_every=1)
                    self.assertTrue(np.isfinite(r["energy"]))
                    self.assertLess(r["cross_slice_max_err"], 1e-10)
                    self.assertLess(r["idempotency_max_err"], 1e-12)


if __name__ == "__main__":
    unittest.main()
