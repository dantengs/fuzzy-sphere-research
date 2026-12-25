"""Fail-closed node guards and independent deep-projector numerical oracles."""
import math
import unittest
from unittest.mock import patch

import numpy as np

try:
    import torch
except ImportError as exc:
    raise unittest.SkipTest("torch not installed") from exc

from .torch_gpu import (
    COMPLEX, REAL, TorchBandedChannels, TorchFrameTransport, TorchPropagatorCache,
    _check_cut_overlap, _coordinates, _eval_bridged_target, _left_stack_and_scales,
)
from .afqmc import _make_unitary_bridges, _trial
from .banded import BandedChannels
from .correlators import PropagatorCache
from .mala import _batched_expm, eval_bridged_log_weights_and_drift


DEVICES = ["cpu"] + (["cuda"] if torch.cuda.is_available() else [])


def _array(x):
    return x.detach().resolve_conj().cpu().numpy()


class TestTorchCutStability(unittest.TestCase):
    def test_strict_small_root_boundaries(self):
        from .stabilization import MAX_CERTIFIED_RADIUS, _certified_radius as numpy_radius
        from .torch_gpu import _certified_radius

        for device in DEVICES:
            with self.subTest(device=device):
                a0 = torch.tensor([[0.0], [2e-8]], dtype=REAL, device=device)
                a2 = torch.tensor([0.0, 1.e5], dtype=REAL, device=device)
                radius = _certified_radius(a0, a2)
                np.testing.assert_array_max_ulp(_array(radius), numpy_radius(_array(a0), _array(a2)), maxulp=1)
                self.assertEqual(radius.shape, (2, 2))
                self.assertEqual(radius[0, 0].item(), math.ulp(0.0))
                self.assertTrue((radius[1] > math.sqrt(np.finfo(float).eps)).all())
                self.assertTrue((radius < MAX_CERTIFIED_RADIUS).all())
                # Both coefficients are powers of two, so equality in 4*a0*a2 is exact.
                a = 2.**-20
                for constant, quadratic in ((a, 2.**18), (a, 2.**19), (MAX_CERTIFIED_RADIUS, 0.0),
                                            (0.9 * MAX_CERTIFIED_RADIUS, 2.e4)):
                    with self.subTest(a0=constant, a2=quadratic), self.assertRaises(FloatingPointError):
                        _certified_radius(torch.tensor(constant, dtype=REAL, device=device), quadratic)
                for invalid in (-1.0, math.nan, math.inf, -math.inf):
                    bad = torch.tensor(invalid, dtype=REAL, device=device)
                    with self.assertRaises(FloatingPointError):
                        _certified_radius(bad, 0.)
                    with self.assertRaises(FloatingPointError):
                        _certified_radius(0., bad)

    def test_transport_prefix_gain_and_zero_denominator(self):
        from .stabilization import MAX_CERTIFIED_RADIUS

        for device in DEVICES:
            with self.subTest(device=device):
                trial = torch.eye(2, dtype=COMPLEX, device=device)[None, :, :1]
                transport = TorchFrameTransport(trial)
                one = trial.real.new_ones(1)
                transport.p = torch.full_like(transport.p, 3e-8)
                transport.s = torch.full_like(transport.s, 3e-8)
                transport._update(one, one, one)
                self.assertGreater(transport.radius.item(), math.sqrt(np.finfo(float).eps))
                self.assertLess(transport.radius.item(), MAX_CERTIFIED_RADIUS)
                # b >= 1 makes (1-b) unavailable even with no quadratic term.
                with self.assertRaises(FloatingPointError):
                    transport._update(one, 1.e9 * one, 0. * one)
                transport = TorchFrameTransport(trial)
                with self.assertRaises(FloatingPointError):
                    transport._update(0. * one, 0. * one, 0. * one)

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
        with self.assertRaisesRegex(FloatingPointError, "transverse roundoff"):
            TorchPropagatorCache(layers, stabilization="full_qr")

    def test_full_qr_matches_cpu_opposing_boost_threshold_and_monotone_pass(self):
        for device in DEVICES:
            with self.subTest(device=device):
                tx = torch.tensor([[0., 1.], [1., 0.]], dtype=COMPLEX, device=device)
                plus = torch.linalg.matrix_exp(tx)[None]
                minus = torch.linalg.matrix_exp(-tx)[None]
                for k in (8, 9):
                    with self.subTest(k=k):
                        adverse = torch.stack([plus] * k + [minus] * k)
                        with self.assertRaisesRegex(FloatingPointError, "transverse roundoff"):
                            TorchPropagatorCache(adverse, stabilization="full_qr")
                outward = torch.stack([plus] * 46)
                cache = TorchPropagatorCache(outward, stabilization="full_qr")
                self.assertLess(cache.q_up.radii[-1].item(), 1e-7)
                self.assertTrue(torch.isfinite(cache.equal_time(23)[0]).all())

    def test_sparse_cache_matches_eager_and_still_checks_all_layers(self):
        for device in DEVICES:
            with self.subTest(device=device):
                generator = torch.tensor([[0., .2], [.2, 0.]], dtype=COMPLEX, device=device)
                layers = torch.linalg.matrix_exp(generator)[None, None].repeat(8, 1, 1, 1)
                eager = TorchPropagatorCache(layers)
                pairs = [(2, 4), (4, 4)]
                sparse = TorchPropagatorCache(layers, pairs=pairs)
                for pair in pairs:
                    for actual, expected in zip(sparse.displaced_pair(*pair), eager.displaced_pair(*pair)):
                        torch.testing.assert_close(actual, expected, rtol=1e-13, atol=1e-14)
                with self.assertRaises(ValueError):
                    sparse.displaced_pair(1, 5)
                malformed = layers.clone()
                malformed[0] *= 1.01
                with self.assertRaisesRegex(FloatingPointError, "J-pseudo-unitary"):
                    TorchPropagatorCache(malformed, pairs=[(4, 4)], left_up=eager.l_up,
                                         right_qr_up=(eager.q_up, eager.g_up))


class TestTorchBridgeNodes(unittest.TestCase):
    def inputs(self, device, overlaps):
        ch = TorchBandedChannels(1, 1.0, 0.05, device)
        batch = len(overlaps)
        layer = torch.eye(2, dtype=COMPLEX, device=device).expand(batch, -1, -1)
        bare = layer[:, :, :1]
        small = torch.tensor(overlaps, dtype=REAL, device=device)
        lb = torch.stack((small, (1.0 - small.square()).sqrt()), dim=-1)[:, :, None].to(COMPLEX)
        fields = torch.zeros((batch, ch.n_fields), dtype=REAL, device=device)
        return ch, bare, layer, fields, lb

    def test_near_and_exact_nodes_with_material_weight_fail_closed(self):
        for device in DEVICES:
            for overlap in (0.0, 1e-12):
                for drift in (False, True):
                    with self.subTest(device=device, overlap=overlap, drift=drift):
                        ch, bare, layer, fields, lb = self.inputs(device, [overlap])
                        with self.assertRaisesRegex(FloatingPointError, "unresolved bridge"):
                            _eval_bridged_target(ch, bare, bare, layer, fields,
                                bridge_terms=[(bare, bare, 0.0), (lb, bare, 80.0, 0.0)], want_drift=drift)

    def test_weight_negligible_node_still_rejects_material_mala_force(self):
        for device in DEVICES:
            for overlap, pref in ((0.0, 1e9), (1e-12, 1e6)):
                with self.subTest(device=device, overlap=overlap):
                    ch, bare, layer, fields, lb = self.inputs(device, [overlap])
                    terms = [(lb, bare, math.log(pref), 0.0)]
                    ell0, total, _ = _eval_bridged_target(
                        ch, bare, bare, layer, fields, bridge_terms=terms, want_drift=False)
                    torch.testing.assert_close(total, ell0, rtol=0.0, atol=1e-15)
                    with self.assertRaisesRegex(FloatingPointError, "unresolved bridge"):
                        _eval_bridged_target(ch, bare, bare, layer, fields,
                                            bridge_terms=terms, want_drift=True)

    def test_exact_and_underflowed_nodes_do_not_enter_force_solve(self):
        for device in DEVICES:
            with self.subTest(device=device):
                ch, bare, layer, fields, lb = self.inputs(device, [0.0, 1e-300, 1.0])
                pref = torch.tensor([0.0, -1000.0, 0.0], dtype=REAL, device=device)
                from . import torch_gpu
                original = torch_gpu._force_from_overlap
                seen = []

                def checked_force(channels, right, adj, propagated, overlap):
                    self.assertTrue((overlap.abs().flatten(1).amax(1) > 1e-250).all())
                    seen.append(len(overlap))
                    return original(channels, right, adj, propagated, overlap)

                with patch.object(torch_gpu, "_force_from_overlap", side_effect=checked_force):
                    result = _eval_bridged_target(ch, bare, bare, layer, fields,
                        bridge_terms=[(lb, bare, pref)], want_drift=True)
                self.assertEqual(seen, [3, 1])
                expected = eval_bridged_log_weights_and_drift(
                    _array(fields), BandedChannels(1, 1.0, .05), _array(bare), _array(bare),
                    _array(layer), bridge_terms=[(_array(lb), _array(bare), _array(pref))])
                for actual, ref in zip(result, expected):
                    np.testing.assert_allclose(_array(actual), ref, rtol=1e-13, atol=1e-14)

    def test_nonfinite_or_negative_node_error_budget_rejected(self):
        for device in DEVICES:
            ch, bare, layer, fields, lb = self.inputs(device, [0.0])
            for error in (math.nan, math.inf, -1e-10):
                with self.subTest(device=device, error=error):
                    with self.assertRaises(FloatingPointError):
                        _eval_bridged_target(ch, bare, bare, layer, fields,
                                             bridge_terms=[(lb, bare, 0.0, error)])

    def test_nonfinite_log_weight_arithmetic_cannot_be_silently_dropped(self):
        from . import torch_gpu
        for device in DEVICES:
            ch, bare, layer, fields, _ = self.inputs(device, [1.0])
            for logabs in (1e308, -1e308, math.nan):
                with self.subTest(device=device, logabs=logabs):
                    def fake_logdet(matrix, **kwargs):
                        shape = matrix.shape[:-2]
                        return (torch.ones(shape, dtype=torch.bool, device=device),
                                torch.full(shape, logabs, dtype=REAL, device=device))
                    with patch.object(torch_gpu, "_slogdet_allow_singular", side_effect=fake_logdet):
                        with self.assertRaisesRegex(FloatingPointError, "component log weight"):
                            _eval_bridged_target(ch, bare, bare, layer, fields,
                                                 bridge_terms=[(bare, bare, 0.0)])

    def test_qr_fallback_resolves_exact_rank_deficient_node(self):
        from . import torch_gpu
        for device in DEVICES:
            with self.subTest(device=device):
                eye = torch.eye(4, dtype=COMPLEX, device=device)
                bare = eye[None, :, :2]
                lb = torch.stack((eye[:, 0] + eye[:, 2], eye[:, 0] - eye[:, 2]), -1)[None] / math.sqrt(2)
                rb = torch.stack((eye[:, 0] + eye[:, 1], eye[:, 0] - eye[:, 1]), -1)[None] / math.sqrt(2)
                overlap = lb.mH @ rb
                self.assertEqual(np.linalg.slogdet(_array(overlap))[0][0], 0.)
                ch = TorchBandedChannels(2, 1.0, .05, device)
                fields = torch.zeros((1, ch.n_fields), dtype=REAL, device=device)
                # Exercise the exact fallback used for sm75/missing LU kernels,
                # including the force path: the singular component must not solve.
                with patch.object(torch.linalg, "slogdet", side_effect=RuntimeError("no kernel image")):
                    nonzero, _ = torch_gpu._slogdet_allow_singular(overlap)
                    self.assertFalse(nonzero.any())
                    small = torch.diag(torch.tensor([1., 1e-12], dtype=COMPLEX, device=device))[None]
                    nonzero, logabs = torch_gpu._slogdet_allow_singular(small)
                    self.assertTrue(nonzero.all())
                    self.assertAlmostEqual(logabs.item(), math.log(1e-12), places=12)
                    actual = _eval_bridged_target(ch, bare, bare, eye[None], fields,
                        bridge_terms=[(lb, rb, 0.0)], want_drift=True)
                expected = _eval_bridged_target(ch, bare, bare, eye[None], fields, want_drift=True)
                for a, e in zip(actual, expected):
                    torch.testing.assert_close(a, e, rtol=0., atol=1e-14)


class TestTorchDeepConfiguration(unittest.TestCase):
    def test_n6_theta16_sixty_digit_occupied_overlap_oracle(self):
        try:
            import mpmath as mp
        except ImportError:
            self.skipTest("mpmath not installed: independent 60-digit oracle unavailable")
        n, theta, slices, mid = 6, 16., 160, 80
        channels = BandedChannels(n, 1., theta / slices)
        fields = np.random.default_rng(6173).normal(size=(slices, 1, channels.n_fields))
        layers = np.stack([_batched_expm(channels.assemble(f)) for f in fields])
        bridges = _make_unitary_bridges(n, .9)
        pairs = ((mid, mid), (mid-12, mid+12))
        needed = {t for pair in pairs for t in pair}
        with mp.workdps(60):
            mats = [mp.matrix(a.tolist()) for a in layers[:, 0]]
            prefix, suffix = {}, {}
            product = mp.eye(2*n)
            for t, layer in enumerate(mats):
                if t in needed:
                    prefix[t] = product.copy()
                product = layer * product
            total = product
            product = mp.eye(2*n)
            for t in reversed(range(slices)):
                product = product * mats[t]
                if t in needed:
                    suffix[t] = product.copy()
            trials = [mp.matrix(np.eye(2*n)[:, spin::2].tolist()) for spin in (0, 1)]
            overlaps = [trial.H * total * trial for trial in trials]
            expected_logdet = float(mp.log(abs(mp.det(overlaps[0]))))

            def solve_rows(overlap, rhs):
                solved = mp.matrix(n, 2*n)
                for j in range(2*n):
                    solved[:, j] = mp.lu_solve(overlap, rhs[:, j])
                return solved

            def hole(t1, t2, spin):
                trial = trials[spin]
                return prefix[t1] * trial * solve_rows(overlaps[spin], trial.H * suffix[t2])

            def array(a):
                return np.array(a.tolist(), dtype=complex)[None]

            metric = mp.diag([1, -1] * n)
            expected = {}
            for t1, t2 in pairs:
                hu, hd = hole(t1, t2, 0), hole(t1, t2, 1)
                expected[(t1, t2)] = list(map(array, (
                    hole(t1, t1, 0), hole(t1, t1, 1), hole(t2, t2, 0), hole(t2, t2, 1),
                    hu, hd, metric * hd.H * metric, metric * hu.H * metric)))
            weight = abs(mp.det(overlaps[0]))**2
            for u in bridges:
                joined = trials[0].H * suffix[mid] * mp.matrix(u.tolist()) * prefix[mid] * trials[0]
                weight += mp.mpf("0.125") * abs(mp.det(joined))**2
            expected_total = float(mp.log(weight))

        cpu = PropagatorCache(layers)
        for device in DEVICES:
            with self.subTest(device=device):
                x = torch.tensor(layers, dtype=COMPLEX, device=device)
                cache = TorchPropagatorCache(x)
                factors = torch.stack(cache.g_up)
                scales_r = factors.diagonal(dim1=-2, dim2=-1).abs().log().sum(-1)
                logdet = scales_r.sum(0) + torch.linalg.slogdet(cache.q_up[0].mH @ cache.q_up[-1]).logabsdet
                self.assertAlmostEqual(logdet.item(), expected_logdet, places=10)
                for pair in pairs:
                    for actual, cpu_actual, ref in zip(cache.displaced_pair(*pair), cpu.displaced_pair(*pair), expected[pair]):
                        np.testing.assert_allclose(_array(actual), ref, rtol=3e-10, atol=3e-11)
                        np.testing.assert_allclose(cpu_actual, ref, rtol=3e-10, atol=3e-11)
                trial = torch.tensor(_trial(n, 1), dtype=COMPLEX, device=device)
                left, scales_l, _ = _left_stack_and_scales(x, trial, "full_qr")
                terms = [(left[mid+1], torch.tensor(u, dtype=COMPLEX, device=device)
                          @ cache.q_up[mid], math.log(.125)) for u in bridges]
                ch = TorchBandedChannels(n, 1., theta / slices, device)
                _, relative_total, _ = _eval_bridged_target(ch, left[mid+1], cache.q_up[mid],
                    x[mid], torch.tensor(fields[mid], dtype=REAL, device=device), bridge_terms=terms)
                absolute_total = relative_total + 2 * (scales_l[mid+1] + scales_r[:mid].sum(0))
                self.assertAlmostEqual(absolute_total.item(), expected_total, places=10)

    def test_deep_theta_cpu_configuration_parity(self):
        n, slices, theta = 3, 200, 10.0
        ch = BandedChannels(n, 1.0, theta / slices)
        fields = np.random.default_rng(1731).normal(size=(slices, 2, ch.n_fields))
        layers = np.stack([_batched_expm(ch.assemble(f)) for f in fields])
        cpu = PropagatorCache(layers)
        for device in DEVICES:
            with self.subTest(device=device):
                gpu = TorchPropagatorCache(torch.tensor(layers, dtype=COMPLEX, device=device))
                for pair in ((100, 100), (86, 114), (70, 130)):
                    for actual, expected in zip(gpu.displaced_pair(*pair), cpu.displaced_pair(*pair)):
                        np.testing.assert_allclose(_array(actual), expected, atol=3e-11, rtol=3e-11)
                trial = torch.tensor(_trial(n, 2), dtype=COMPLEX, device=device)
                left, scales, _ = _left_stack_and_scales(
                    torch.tensor(layers, dtype=COMPLEX, device=device), trial, "full_qr")
                ch_t = TorchBandedChannels(n, 1.0, theta / slices, device)
                t = slices // 2
                terms_t, terms_cpu = [], []
                for u in _make_unitary_bridges(n, .9):
                    rb = torch.tensor(u, dtype=COMPLEX, device=device) @ gpu.q_up[t]
                    terms_t.append((left[t+1], rb, math.log(.125)))
                    terms_cpu.append((_array(left[t+1]), _array(rb), math.log(.125)))
                actual = _eval_bridged_target(ch_t, left[t+1], gpu.q_up[t],
                    torch.tensor(layers[t], dtype=COMPLEX, device=device),
                    torch.tensor(fields[t], dtype=REAL, device=device),
                    bridge_terms=terms_t, want_drift=True)
                expected = eval_bridged_log_weights_and_drift(fields[t], ch,
                    _array(left[t+1]), _array(gpu.q_up[t]), layers[t],
                    bridge_terms=terms_cpu, want_drift=True)
                for a, e in zip(actual, expected):
                    np.testing.assert_allclose(_array(a), e, atol=3e-11, rtol=3e-11)

    def test_sixty_digit_direct_product_deep_theta_oracle(self):
        try:
            import mpmath as mp
        except ImportError as exc:
            self.skipTest("mpmath not installed: independent 60-digit oracle unavailable")
        # Theta = 30, with changing complex boost direction: the full product
        # loses its contracting direction in FP64. The oracle multiplies raw
        # layers at 60 digits and never calls QR or production transport code.
        slices, dt = 240, .125
        angles = .12 * np.sin(.037 * np.arange(slices))
        layers = np.empty((slices, 1, 2, 2), dtype=complex)
        layers[:, 0, 0, 0] = layers[:, 0, 1, 1] = math.cosh(dt)
        layers[:, 0, 0, 1] = math.sinh(dt) * np.exp(1j * angles)
        layers[:, 0, 1, 0] = layers[:, 0, 0, 1].conj()
        bridges = _make_unitary_bridges(1, .9)
        pairs = ((120, 120), (105, 135), (80, 160))
        with mp.workdps(60):
            mats = [mp.matrix(a.tolist()) for a in layers[:, 0]]
            prefix = [mp.eye(2)]
            for a in mats:
                prefix.append(a * prefix[-1])
            suffix = [None] * slices + [mp.eye(2)]
            for t in reversed(range(slices)):
                suffix[t] = suffix[t+1] * mats[t]
            total = prefix[-1]
            expected_logdet = float(mp.log(abs(total[0, 0])))
            self.assertGreater(expected_logdet, 25.)

            def density(t, spin):
                col = prefix[t][:, spin]
                row = suffix[t][spin, :]
                return col * row / total[spin, spin]

            def array(a):
                return np.array(a.tolist(), dtype=complex)[None]

            expected = {}
            metric = mp.diag([1, -1])
            for t1, t2 in pairs:
                hu = prefix[t1][:, 0] * suffix[t2][0, :] / total[0, 0]
                hd = prefix[t1][:, 1] * suffix[t2][1, :] / total[1, 1]
                expected[(t1, t2)] = list(map(array, (
                    density(t1, 0), density(t1, 1), density(t2, 0), density(t2, 1),
                    hu, hd, metric * hd.H * metric, metric * hu.H * metric)))
            mid = slices // 2
            weight = abs(total[0, 0])**2
            for u in bridges:
                joined = suffix[mid] * mp.matrix(u.tolist()) * prefix[mid]
                weight += mp.mpf("0.125") * abs(joined[0, 0])**2
            expected_total = float(mp.log(weight))

        for device in DEVICES:
            with self.subTest(device=device):
                x = torch.tensor(layers, dtype=COMPLEX, device=device)
                cache = TorchPropagatorCache(x)
                factors = torch.stack(cache.g_up)
                logdet = (factors.diagonal(dim1=-2, dim2=-1).abs().log().sum()
                          + (cache.q_up[0].mH @ cache.q_up[-1]).abs().log().sum())
                self.assertAlmostEqual(logdet.item(), expected_logdet, places=11)
                for pair in pairs:
                    for actual, ref in zip(cache.displaced_pair(*pair), expected[pair]):
                        np.testing.assert_allclose(_array(actual), ref, rtol=3e-11, atol=3e-12)
                left, scales, _ = _left_stack_and_scales(x, cache.q_up[0], "full_qr")
                terms = [(left[mid+1], torch.tensor(u, dtype=COMPLEX, device=device)
                          @ cache.q_up[mid], math.log(.125)) for u in bridges]
                ch = TorchBandedChannels(1, 1.0, dt, device)
                fields = torch.zeros((1, ch.n_fields), dtype=REAL, device=device)
                _, relative_total, _ = _eval_bridged_target(
                    ch, left[mid+1], cache.q_up[mid], x[mid], fields, bridge_terms=terms)
                right_scale = factors[:mid].diagonal(dim1=-2, dim2=-1).abs().log().sum()
                actual_total = relative_total + 2 * (scales[mid+1] + right_scale)
                self.assertAlmostEqual(actual_total.item(), expected_total, places=11)


class TestTorchCertifiedCutsAndDeepBridge(unittest.TestCase):
    def test_asymmetric_radii_control_overlap_resolution(self):
        from .torch_gpu import _check_overlap, _overlap_error

        for device in DEVICES:
            with self.subTest(device=device):
                overlap = torch.tensor([[[1.e-10]], [[1.e-6]]], dtype=COMPLEX, device=device)
                zeros = torch.zeros(2, dtype=REAL, device=device)
                _check_overlap(overlap, 1.0, left_radius=zeros, right_radius=zeros)
                with self.assertRaisesRegex(FloatingPointError, "unresolved occupied"):
                    _check_overlap(
                        overlap, 1.0,
                        left_radius=torch.tensor([2.e-10, 0.0], dtype=REAL, device=device),
                        right_radius=zeros,
                    )
                with self.assertRaisesRegex(FloatingPointError, "unresolved occupied"):
                    _check_overlap(
                        overlap, 1.0,
                        left_radius=zeros,
                        right_radius=torch.tensor([2.e-10, 0.0], dtype=REAL, device=device),
                    )
                delta = _overlap_error(1.0, 2.e-10, 3.e-10, overlap[:1])
                with self.assertRaises(FloatingPointError):
                    _check_overlap(
                        delta.reshape(1, 1, 1).to(COMPLEX), 1.0,
                        left_radius=2.e-10, right_radius=3.e-10,
                    )

    def test_cache_provenance_validation_and_uncertified_rebuild(self):
        from . import torch_gpu
        from .torch_gpu import _BackwardFrames

        for device in DEVICES:
            with self.subTest(device=device):
                layers = torch.eye(4, dtype=COMPLEX, device=device)[None, None].repeat(4, 2, 1, 1)
                baseline = TorchPropagatorCache(layers, stabilization="full_qr")
                udv_cache = TorchPropagatorCache(layers, stabilization="udv")
                # Plain lists and uncertified UDV stacks must rebuild under full_qr.
                plain_left = [q.clone() for q in baseline.l_up]
                plain_right = ([q.clone() for q in baseline.q_up], list(baseline.g_up))
                for left_in, right_in in ((plain_left, plain_right), (udv_cache.l_up, None)):
                    with patch.object(torch_gpu, "_left_stack", wraps=torch_gpu._left_stack) as left_build:
                        rebuilt = TorchPropagatorCache(
                            layers, stabilization="full_qr", left_up=left_in, right_qr_up=right_in
                        )
                    self.assertEqual(left_build.call_count, 2)
                    self.assertTrue(rebuilt.l_up.certified)
                    self.assertTrue(rebuilt.q_up.certified)
                reused = TorchPropagatorCache(
                    layers, stabilization="full_qr",
                    left_up=baseline.l_up, right_qr_up=(baseline.q_up, baseline.g_up),
                )
                self.assertIs(reused.l_up, baseline.l_up)
                self.assertIs(reused.q_up, baseline.q_up)
                # Truncated or None-containing radii/factors fail with ValueError.
                bad_left = _BackwardFrames(4, baseline.l_up[4], baseline.l_up.radii[4])
                for t in range(4):
                    bad_left[t] = baseline.l_up[t]
                    bad_left.radii[t] = baseline.l_up.radii[t]
                bad_left.radii = bad_left.radii[:3]
                with self.assertRaisesRegex(ValueError, "cover every projector cut"):
                    TorchPropagatorCache(layers, left_up=bad_left,
                                         right_qr_up=(baseline.q_up, baseline.g_up))
                with self.assertRaisesRegex(ValueError, "cover every projector cut"):
                    TorchPropagatorCache(layers, left_up=baseline.l_up,
                                         right_qr_up=(baseline.q_up, baseline.g_up[:2]))

    def test_unrequested_cut_inflated_radius_and_subset_scalar_radii(self):
        from . import torch_gpu
        from .torch_gpu import TorchCorrelatorAccumulator, _BackwardFrames, _ForwardFrames, _select_frames

        for device in DEVICES:
            with self.subTest(device=device):
                layers = torch.eye(2, dtype=COMPLEX, device=device)[None, None].repeat(4, 1, 1, 1)
                base = TorchPropagatorCache(layers)
                left = _BackwardFrames(4, base.l_up[4].clone(), torch.zeros(1, dtype=REAL, device=device))
                for t in range(4):
                    left[t] = base.l_up[t].clone()
                    left.radii[t] = torch.zeros(1, dtype=REAL, device=device)
                left[1] = torch.tensor([[[1.e-6], [math.sqrt(1.0 - 1.e-12)]]],
                                       dtype=COMPLEX, device=device)
                TorchPropagatorCache(layers, pairs=[(2, 2)], left_up=left,
                                     right_qr_up=(base.q_up, base.g_up))
                left.radii[1] = torch.tensor([2.e-6], dtype=REAL, device=device)
                with self.assertRaisesRegex(FloatingPointError, "principal angle"):
                    TorchPropagatorCache(layers, pairs=[(2, 2)], left_up=left,
                                         right_qr_up=(base.q_up, base.g_up))

                # Scalar radii broadcast cleanly in _select_frames, and per-chain
                # radii survive active-chain subsetting in TorchCorrelatorAccumulator.
                layers3 = torch.eye(4, dtype=COMPLEX, device=device)[None, None].repeat(4, 3, 1, 1)
                cache3 = TorchPropagatorCache(layers3)
                scalar_frames = _ForwardFrames(cache3.q_up[0], torch.tensor(1.e-12, dtype=REAL, device=device))
                selected = _select_frames(scalar_frames, torch.tensor([1], dtype=torch.long, device=device))
                torch.testing.assert_close(selected.radii[0], torch.tensor([1.e-12], dtype=REAL, device=device))
                for stack in (cache3.l_up, cache3.q_up):
                    stack.radii = [torch.tensor([1.e-12, 2.e-12, 3.e-12], dtype=REAL, device=device)
                                   for _ in stack]
                acc = TorchCorrelatorAccumulator(2, 1.0, 4, 0.05, [0, 2], device=device)
                original = torch_gpu.TorchPropagatorCache
                seen = []

                def inspected(sub_layers, **kwargs):
                    self.assertEqual(sub_layers.shape[1], 1)
                    for stack in (kwargs["left_up"], kwargs["right_qr_up"][0]):
                        self.assertEqual(len(stack.radii), 5)
                        for radius in stack.radii:
                            torch.testing.assert_close(
                                radius, torch.tensor([2.e-12], dtype=REAL, device=device)
                            )
                    seen.append(True)
                    return original(sub_layers, **kwargs)

                with patch.object(torch_gpu, "TorchPropagatorCache", side_effect=inspected):
                    acc.accumulate(layers3, left_up=cache3.l_up,
                                   right_qr_up=(cache3.q_up, cache3.g_up),
                                   weights=np.array([0.0, 1.0, 0.0]))
                self.assertEqual(seen, [True])

    def test_sampler_supplies_bare_and_bridge_radii_and_node_guards(self):
        from . import torch_gpu
        from .torch_gpu import run_gpu

        for device in DEVICES:
            for method in ("pcn", "mala"):
                with self.subTest(device=device, method=method):
                    original = torch_gpu._eval_bridged_target
                    seen = []

                    def inspected(*args, **kwargs):
                        lr = kwargs.get("left_radius")
                        rr = kwargs.get("right_radius")
                        self.assertIsNotNone(lr)
                        self.assertIsNotNone(rr)
                        terms = kwargs.get("bridge_terms")
                        self.assertEqual(len(terms), 2)
                        for term in terms:
                            self.assertEqual(len(term), 5)
                            self.assertEqual(tuple(term[3].shape), (2,))
                            self.assertEqual(tuple(term[4].shape), (2,))
                        seen.append((_array(lr), _array(rr)))
                        return original(*args, **kwargs)

                    with patch.object(torch_gpu, "_eval_bridged_target", side_effect=inspected):
                        res = run_gpu(2, 1.0, 0.08, 4, 0, 1, 2, seed=681, step=0.05,
                                      method=method, bridge_weight=0.2, device=device)
                    self.assertEqual(len(seen), 8)
                    self.assertTrue(any(np.any(lr > 0) for lr, _ in seen))
                    self.assertTrue(any(np.any(rr > 0) for _, rr in seen))
                    self.assertTrue(math.isfinite(res["energy"]))

            with self.subTest(device=device, case="bridge_force_and_nonfinite_svd"):
                ch = TorchBandedChannels(1, 1.0, 0.1, device)
                fields = torch.zeros((1, ch.n_fields), dtype=REAL, device=device)
                layer = torch.eye(2, dtype=COMPLEX, device=device)[None]
                trial = torch.tensor([[[1.0], [0.0]]], dtype=COMPLEX, device=device)

                def eval_bridge(value, radius, want_drift=True, log_pref=-100.0):
                    bridge = torch.tensor([[[value], [math.sqrt(1.0 - value ** 2)]]],
                                          dtype=COMPLEX, device=device)
                    return _eval_bridged_target(
                        ch, trial, trial, layer, fields,
                        left_radius=0.0, right_radius=0.0, want_drift=want_drift,
                        bridge_terms=[(bridge, trial, log_pref, radius, 0.0)],
                    )

                self.assertTrue(torch.isfinite(eval_bridge(1.e-12, 0.0, True)[2]).all())
                self.assertTrue(torch.isfinite(eval_bridge(1.e-12, 1.e-10, False)[1]).all())
                with self.assertRaisesRegex(FloatingPointError, "unresolved bridge"):
                    eval_bridge(1.e-12, 1.e-10, True)
                for value in (0.0, 1.e-300):
                    ell0, total, drift = eval_bridge(value, 1.e-10, True)
                    torch.testing.assert_close(total, ell0, rtol=0.0, atol=0.0)
                    self.assertTrue(torch.isfinite(drift).all())
                # Standalone 3-entry terms match explicit (0.0, 0.0) radii.
                orth = torch.tensor([[[0.0], [1.0]]], dtype=COMPLEX, device=device)
                cert = _eval_bridged_target(
                    ch, trial, trial, layer, fields, left_radius=0.0, right_radius=0.0,
                    bridge_terms=[(orth, trial, 0.0, 0.0, 0.0)], want_drift=True,
                )
                standalone = _eval_bridged_target(
                    ch, trial, trial, layer, fields, left_radius=0.0, right_radius=0.0,
                    bridge_terms=[(orth, trial, 0.0)], want_drift=True,
                )
                for a, b in zip(standalone, cert):
                    torch.testing.assert_close(a, b, rtol=0.0, atol=0.0)
                # Negligible -inf weight_bound matches mala.py parity.
                ell0, total, drift = _eval_bridged_target(
                    ch, trial, trial, 1.e150 * layer, fields, left_radius=0.0, right_radius=0.0,
                    bridge_terms=[(orth, trial, -1.7976931348623157e308, 0.0, 0.0)],
                    want_drift=True,
                )
                torch.testing.assert_close(total, ell0, rtol=0.0, atol=0.0)
                self.assertTrue(torch.isfinite(drift).all())
                # Nonfinite svdvals on the bridge overlap (2nd svdvals call,
                # after bare overlap check) must fail closed instead of bypassing node guards.
                real_svdvals = torch.linalg.svdvals
                calls = [0]

                def bridge_nan_svdvals(mat):
                    calls[0] += 1
                    if calls[0] == 1:
                        return real_svdvals(mat)
                    return torch.full(mat.shape[:-1], math.nan, dtype=REAL, device=device)

                with patch.object(torch.linalg, "svdvals", side_effect=bridge_nan_svdvals):
                    with self.assertRaisesRegex(FloatingPointError, "nonfinite bridge overlap singular"):
                        eval_bridge(1.e-12, 1.e-10, True)

    def test_n16_theta920_and_n12_theta8_deep_bridged_certificates(self):
        from .stabilization import FrameTransport, MAX_CERTIFIED_RADIUS
        from .torch_gpu import run_gpu

        # 1. Exact USTC0 A100 large-sphere bridged geometry (previously failed at ~1.53e-8).
        n16, theta16, slices16 = 16, 9.20, 230
        ch16 = BandedChannels(n16, 1.0, theta16 / slices16)
        fields16 = np.random.default_rng(21181486).normal(size=(slices16, 2, ch16.n_fields))
        layers16 = np.stack([_batched_expm(ch16.assemble(f)) for f in fields16])
        trial16 = _trial(n16, 2)
        bridge16 = _make_unitary_bridges(n16, 0.9)[0]
        cpu_tr = FrameTransport(trial16)
        for t in range(slices16):
            if t == slices16 // 2:
                cpu_br = cpu_tr.rotated(bridge16)
            cpu_tr.advance(layers16[t])
            if t >= slices16 // 2:
                cpu_br.advance(layers16[t])
        for device in DEVICES:
            with self.subTest(device=device, geometry="N16_Th920_L230"):
                gpu_tr = TorchFrameTransport(torch.tensor(trial16, dtype=COMPLEX, device=device))
                b_t = torch.tensor(bridge16, dtype=COMPLEX, device=device)
                for t in range(slices16):
                    lay_t = torch.tensor(layers16[t], dtype=COMPLEX, device=device)
                    if t == slices16 // 2:
                        gpu_br = gpu_tr.rotated(b_t)
                    gpu_tr.advance(lay_t)
                    if t >= slices16 // 2:
                        gpu_br.advance(lay_t)
                self.assertLess(float(gpu_tr.radius.max().item()), MAX_CERTIFIED_RADIUS / 100.0)
                self.assertLess(float(gpu_br.radius.max().item()), MAX_CERTIFIED_RADIUS / 100.0)
                np.testing.assert_allclose(_array(gpu_tr.radius), cpu_tr.radius, rtol=2e-2, atol=1e-13)
                np.testing.assert_allclose(_array(gpu_br.radius), cpu_br.radius, rtol=2e-2, atol=1e-13)
                res = run_gpu(n16, 1.0, theta16, slices16, 0, 1, 2, seed=2118, step=0.08,
                              method="pcn", stabilization="full_qr", bridge_weight=0.25,
                              device=device)
                self.assertLess(res["cross_slice_max_err"], 1e-10)
                self.assertLess(res["idempotency_max_err"], 1e-12)

        # 2. 60-digit mpmath oracle check of TorchFrameTransport on N=12, Theta=8.0, L=400 bridged.
        try:
            import mpmath as mp
        except ImportError:
            self.skipTest("mpmath not installed: independent 60-digit oracle unavailable")
        n, theta, dt, length = 12, 8.0, 0.02, 400
        ch = BandedChannels(n, 1.0, dt)
        trial = _trial(n, 1)[0].copy()
        bridge = _make_unitary_bridges(n)[0]
        fields = np.random.default_rng(8112).normal(size=(length, 1, ch.n_fields))
        layers = np.stack([_batched_expm(ch.assemble(f))[0] for f in fields])
        with mp.workdps(60):
            exact = mp.matrix(trial.tolist())
            snapshots = {}
            for cut, lay in enumerate(layers, 1):
                exact = mp.matrix(lay.tolist()) * exact
                if cut in (200, 400):
                    snapshots[(cut, False)] = exact.copy()
                if cut == length // 2:
                    exact = mp.matrix(bridge.tolist()) * exact
                    snapshots[(cut, True)] = exact.copy()
            ref_logdet = float(mp.log(abs(mp.det(mp.matrix(trial.tolist()).H * exact))))
            exact_proj = {
                key: np.asarray((mat * ((mat.H * mat) ** -1) * mat.H).tolist(), dtype=complex)
                for key, mat in snapshots.items()
            }
            for device in DEVICES:
                with self.subTest(device=device, geometry="N12_Th800_L400_60dps"):
                    tr = TorchFrameTransport(torch.tensor(trial, dtype=COMPLEX, device=device)[None])
                    b_t = torch.tensor(bridge, dtype=COMPLEX, device=device)
                    cum_logdet = 0.0
                    max_rad = 0.0
                    for cut, lay in enumerate(layers, 1):
                        _, _, inc = tr.advance(torch.tensor(lay, dtype=COMPLEX, device=device)[None])
                        cum_logdet += float(inc.item())
                        max_rad = max(max_rad, float(tr.radius.max().item()))
                        if (cut, False) in snapshots:
                            q_mp = mp.matrix(_array(tr.q[0]).tolist())
                            v_mp = mp.matrix(_array(tr.v[0]).tolist())
                            g_mat = (v_mp.H * snapshots[(cut, False)]) * ((q_mp.H * snapshots[(cut, False)]) ** -1)
                            g_err = float(np.linalg.norm(np.asarray(g_mat.tolist(), dtype=complex), 2))
                            p_err = float(np.linalg.norm(_array(tr.q[0] @ tr.q[0].mH) - exact_proj[(cut, False)], 2))
                            rad = float(tr.radius.max().item())
                            self.assertLessEqual(g_err, rad)
                            self.assertLessEqual(p_err, rad)
                            self.assertLess(p_err, 2e-10)
                        if cut == length // 2:
                            tr = tr.rotated(b_t)
                            max_rad = max(max_rad, float(tr.radius.max().item()))
                            q_mp = mp.matrix(_array(tr.q[0]).tolist())
                            v_mp = mp.matrix(_array(tr.v[0]).tolist())
                            g_mat = (v_mp.H * snapshots[(cut, True)]) * ((q_mp.H * snapshots[(cut, True)]) ** -1)
                            g_err = float(np.linalg.norm(np.asarray(g_mat.tolist(), dtype=complex), 2))
                            p_err = float(np.linalg.norm(_array(tr.q[0] @ tr.q[0].mH) - exact_proj[(cut, True)], 2))
                            rad = float(tr.radius.max().item())
                            self.assertLessEqual(g_err, rad)
                            self.assertLessEqual(p_err, rad)
                            self.assertLess(p_err, 2e-10)
                    actual_logdet = cum_logdet + np.linalg.slogdet(trial.conj().T @ _array(tr.q[0]))[1]
                    self.assertLess(abs(actual_logdet - ref_logdet), 2e-10)
                    self.assertLessEqual(max_rad, MAX_CERTIFIED_RADIUS / 100.0)


if __name__ == "__main__":
    unittest.main()
