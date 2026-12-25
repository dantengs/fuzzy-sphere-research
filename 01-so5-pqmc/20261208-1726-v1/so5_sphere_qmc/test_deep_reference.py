"""Independent 60-digit, same-layer references for deep projector propagation.

Propagation comparisons never recompute a layer exponential: mpmath receives
the exact binary64 entries supplied to the production implementation. Thus
these comparisons isolate stabilization errors from errors in exp(A).
Separate derivative and ED tests explicitly use arbitrary precision expm.
"""

import json
import tempfile
import unittest
from pathlib import Path

try:
    import mpmath as mp
except ImportError:
    mp = None
import numpy as np

from .afqmc import (
    _left_bases_and_scales, _make_unitary_bridges, _trial, run, run_chains_raw,
)
from .banded import BandedChannels
from .correlators import PropagatorCache
from .ed import exact, hamiltonian
from .ed_correlators import exact_correlators
from .mala import _batched_expm, determinant_force, eval_bridged_log_weights_and_drift
from .parallel import run_parallel


def _mp(a):
    return mp.matrix(np.asarray(a).tolist())


def _np(a):
    return np.array(a.tolist(), dtype=complex)


def same_layer_reference(layers, times):
    """Direct products and inverses, without QR or pseudo-unitary identities."""
    length, dim, _ = layers.shape
    n = dim // 2
    cuts = sorted(set([0, length] + list(times)))
    segments = []
    for lo, hi in zip(cuts[:-1], cuts[1:]):
        p = mp.eye(dim)
        for layer in layers[lo:hi]:
            p = _mp(layer) * p
        segments.append(p)
    prefix = {0: mp.eye(dim)}
    for hi, segment in zip(cuts[1:], segments):
        prefix[hi] = segment * prefix[max(t for t in prefix if t < hi)]
    suffix = {length: mp.eye(dim)}
    for lo, segment in reversed(list(zip(cuts[:-1], segments))):
        suffix[lo] = suffix[min(t for t in suffix if t > lo)] * segment
    trials = [mp.eye(dim)[:, valley::2] for valley in (0, 1)]
    inverse = []
    logs = []
    for trial in trials:
        overlap = trial.H * prefix[length] * trial
        inverse.append(overlap ** -1)
        logs.append(mp.log(abs(mp.det(overlap))))

    def rho(t, spin):
        trial = trials[spin]
        return prefix[t] * trial * inverse[spin] * trial.H * suffix[t]

    def pair(t1, t2):
        # Independently build P(t2,t1); no metric identity is used for G.
        p21 = mp.eye(dim)
        for lo, hi, seg in zip(cuts[:-1], cuts[1:], segments):
            if lo >= t1 and hi <= t2:
                p21 = seg * p21
        densities = [rho(t, s) for t in (t1, t2) for s in (0, 1)]
        holes = [prefix[t1] * tr * inv * tr.H * suffix[t2]
                 for tr, inv in zip(trials, inverse)]
        particles = [p21 - prefix[t2] * tr * inv * tr.H * suffix[t1]
                     for tr, inv in zip(trials, inverse)]
        return densities + holes + particles

    return dict(logs=logs, rho=rho, pair=pair, prefix=prefix,
                suffix=suffix, trials=trials)


class DeepReferenceTests(unittest.TestCase):
    @unittest.skipIf(mp is None, "mpmath not installed")
    def test_monotone_and_reversing_boosts(self):
        # The same e^23 outward growth is harmless until an opposing leg
        # makes the occupied cut nearly orthogonal. Use the *rounded* layers
        # even here: a one-ulp asymmetry in expm can change the final det.
        tx = np.array([[0., 1.], [1., 0.]], dtype=complex)
        plus, minus = _batched_expm(np.array([tx, -tx]))
        with mp.workdps(60):
            r = (_mp(plus)**23)[:, 0]
            l = ((_mp(minus)**23).H)[:, 0]
            angle = abs((l.H * r)[0]) / (mp.norm(l) * mp.norm(r))
            self.assertLess(float(angle), 128 * np.finfo(float).eps)
            adverse = np.array([plus] * 23 + [minus] * 23)[:, None]
            with self.assertRaises(FloatingPointError):
                _left_bases_and_scales(adverse, _trial(1, 1))
            with self.assertRaises(FloatingPointError):
                PropagatorCache(adverse)
            outward = np.array([plus] * 46)
            ref = same_layer_reference(outward, [11, 34])
            left, scales, _ = _left_bases_and_scales(outward[:, None], _trial(1, 1))
            logdet = scales[0][0] + np.log(abs(left[0][0, 0, 0]))
            self.assertLess(abs(logdet - float(ref["logs"][0])), 1e-12)
            pair = PropagatorCache(outward[:, None]).displaced_pair(11, 34)
            for actual, expected in zip(pair, ref["pair"](11, 34)):
                np.testing.assert_allclose(actual[0], _np(expected), atol=1e-12, rtol=1e-12)

    def _deep_case(self, n, theta, seed, sample=False):
        slices = int(round(theta / 0.05))
        channels = BandedChannels(n, 1.0, theta / slices)
        if sample:
            simulation = run_chains_raw(
                n, 1.0, theta, slices, 3, 1, 1, seed, 0.15,
                method="mala", bridge_weight=0.25, return_state=True,
            )
            fields = simulation["final_fields"]
        else:
            fields = np.random.default_rng(seed).normal(size=(slices, 1, channels.n_fields))
        layers = np.stack([_batched_expm(channels.assemble(f)) for f in fields])
        t1, t2, mid = slices // 4, 3 * slices // 4, slices // 2
        with mp.workdps(60):
            ref = same_layer_reference(layers[:, 0], [t1, mid - 1, mid, t2])
            cache = PropagatorCache(layers)
            left, scales, _ = _left_bases_and_scales(layers, _trial(n, 1))
            # Cache coordinate factors need not be triangular and its frames
            # need not be Euclidean orthonormal.
            right_scale = 0.0
            log_errors = []
            for t in range(slices + 1):
                if t in (0, t1, mid, t2, slices):
                    ov = left[t][0].conj().T @ cache.q_up[t][0]
                    logdet = np.linalg.slogdet(ov)[1] + scales[t][0] + right_scale
                    log_errors.append(abs(logdet - float(ref['logs'][0])))
                if t < slices:
                    right_scale += np.linalg.slogdet(cache.t_up[t][0])[1]
            actual = cache.displaced_pair(t1, t2)
            expected = ref['pair'](t1, t2)
            errors = [float(np.max(np.abs(a[0] - _np(b))))
                      for a, b in zip(actual, expected)]
            midpoint = cache.equal_time(mid)
            midpoint_errors = [float(np.max(np.abs(a[0] - _np(ref['rho'](mid, spin)))))
                               for spin, a in enumerate(midpoint)]
            print(json.dumps(dict(n=n, theta=theta, dps=60,
                                  logdet_max_abs=max(log_errors),
                                  rho_midpoint_max_abs=midpoint_errors,
                                  rho_H_G_max_abs=errors)), flush=True)
            self.assertLess(max(log_errors), 2e-11)
            for a, b in zip(actual, expected):
                np.testing.assert_allclose(a[0], _np(b), atol=2e-11, rtol=2e-11)
            for spin, a in enumerate(midpoint):
                np.testing.assert_allclose(a[0], _np(ref['rho'](mid, spin)), atol=2e-11, rtol=2e-11)
            # Grouped traversal must preserve every Green function too.
            for (_, _), values in cache.iter_pairs([(t1, t2)]):
                for a, b in zip(values, expected):
                    np.testing.assert_allclose(a[0], _np(b), atol=2e-11, rtol=2e-11)
            if n == 6:
                self._bridge_drift_reference(channels, fields, layers, cache, left, scales, ref, mid)

    def _bridge_drift_reference(self, channels, fields, layers, cache, left, scales, ref, mid):
        t = mid - 1
        bridges = _make_unitary_bridges(channels.n)
        terms = [(u.conj().T @ left[mid], cache.q_up[t], np.array([np.log(0.125)]))
                 for u in bridges]
        ell0, total, drift = eval_bridged_log_weights_and_drift(
            fields[t], channels, left[mid], cache.q_up[t], layers[t], bridge_terms=terms)
        trial = ref['trials'][0]
        r = ref['prefix'][mid] * trial
        lh = trial.H * ref['suffix'][mid]
        component_weights, forces = [], []
        for weight, u in [(1.0, np.eye(2 * channels.n))] + [(0.125, u) for u in bridges]:
            lhu = lh * _mp(u)
            overlap = lhu * r
            component_weights.append(mp.mpf(weight) * abs(mp.det(overlap)) ** 2)
            kernel = r * (overlap ** -1) * lhu
            # The documented MALA drift is an endpoint approximation, so its
            # reference is 2 Re Tr(G_a rho), not a Frechet derivative.
            forces.append(2 * channels.traces(_np(kernel)[None]).real[0])
        weights = np.array([float(w / sum(component_weights)) for w in component_weights])
        expected_drift = weights @ np.array(forces) - fields[t, 0]
        expected_relative = float(mp.log(sum(component_weights) / component_weights[0]))
        drift_error = float(np.max(np.abs(drift[0] - expected_drift)))
        print(json.dumps(dict(n=channels.n, bridge_drift_max_abs=drift_error,
                              bridge_log_ratio_abs=abs(total[0]-ell0[0]-expected_relative))), flush=True)
        np.testing.assert_allclose(drift[0], expected_drift, atol=2e-11, rtol=2e-11)
        self.assertLess(abs(total[0] - ell0[0] - expected_relative), 2e-11)
        exact_force = determinant_force(fields[t], channels, left[mid], cache.q_up[t], layers[t], exact=True)[0]
        argument = _mp(channels.assemble(fields[t])[0])
        right_before = ref['prefix'][t] * trial
        directions = np.random.default_rng(903).normal(size=(2, channels.n_fields))
        for direction in directions:
            direction /= np.linalg.norm(direction)
            tangent = _mp(channels.assemble(direction[None])[0])
            h = mp.mpf('1e-20')
            values = [2 * mp.log(abs(mp.det(lh * mp.expm(argument + sign*h*tangent) * right_before)))
                      for sign in (-1, 1)]
            derivative = float((values[1] - values[0]) / (2*h))
            self.assertLess(abs(exact_force @ direction - derivative), 2e-11)

    @unittest.skipIf(mp is None, "mpmath not installed")
    def test_n6_theta16_same_layers_60_digits(self):
        self._deep_case(6, 16.0, 7106)

    @unittest.skipIf(mp is None, "mpmath not installed")
    def test_n12_theta10_same_layers_60_digits(self):
        self._deep_case(12, 10.0, 7112)

    @unittest.skipIf(mp is None, "mpmath not installed")
    def test_n12_theta12_sampled_configuration_60_digits(self):
        self._deep_case(12, 12.0, 7212, sample=True)

    @unittest.skipIf(mp is None, "mpmath not installed")
    def test_n24_theta10_same_layers_60_digits(self):
        self._deep_case(24, 10.0, 7124)

    @unittest.skipIf(mp is None, "mpmath not installed")
    def test_finite_theta_ed_independent_dense_exponential(self):
        n, g, theta = 2, 0.93, 1.7
        states, h = hamiltonian(n, g)
        bits = sum((1 << (4*m)) | (1 << (4*m+3)) for m in range(n))
        with mp.workdps(60):
            hm = _mp(h.toarray())
            trial = mp.zeros(len(states), 1)
            trial[states.index(bits)] = 1
            p = lambda t: mp.expm(-mp.mpf(t) * hm)
            ket = p(theta / 2) * trial
            norm = (ket.H * ket)[0]
            energy = float(mp.re((ket.H * hm * ket)[0] / norm))
            diagonal = [(2 * bin(st & bits).count('1') - 2*n) / n for st in states]
            order = mp.diag(diagonal)
            m2 = float(mp.re((ket.H * order * order * ket)[0] / norm))
            eq = exact(n, g, theta)
            self.assertAlmostEqual(eq['energy'], energy, places=11)
            self.assertAlmostEqual(eq['m2'], m2, places=11)
            # m2 is normalized by N^2; the L=0 correlator uses Y_00=1.
            order = n * order
            taus = [0.0, 0.4, 0.9]
            pairs = [[(0.3, 0.3)], [(0.2, 0.6), (0.8, 1.2)], [(0.1, 1.0)]]
            corr = exact_correlators(n, g, theta, taus, time_pairs_by_tau=pairs)
            self.assertAlmostEqual(corr['energy'], energy, places=11)
            z = (trial.H * p(theta) * trial)[0]
            for k, ps in enumerate(pairs):
                vals = []
                for a, b in ps:
                    raw = (trial.H * p(theta-b) * order * p(b-a) * order * p(a) * trial)[0] / z
                    v1 = (trial.H * p(theta-a) * order * p(a) * trial)[0] / z
                    v2 = (trial.H * p(theta-b) * order * p(b) * trial)[0] / z
                    vals.append(mp.re(raw - v1*v2))
                self.assertAlmostEqual(corr['channels']['phi_para'][k], float(sum(vals)/len(vals)), places=11)

    def test_deep_checkpoint_resume_matches_uninterrupted(self):
        params = dict(n=6, g=1.0, theta=16.0, slices=320, warmup=0,
                      chains=2, seed=891, step=0.08, method='mala', backend='banded',
                      workers=1, batch_sweeps=1, auto_tune_step=False, bridge_weight=0.25,
                      correlator_tau_steps=[0, 8, 16])
        with tempfile.TemporaryDirectory() as tmp:
            checkpoint = Path(tmp) / 'checkpoint'
            run_parallel(**params, sweeps=1, checkpoint_dir=checkpoint)
            resumed = run_parallel(**params, sweeps=2, checkpoint_dir=checkpoint, resume=True)
            fresh = run_parallel(**params, sweeps=2)
        for key in ('energy', 'm2', 'energy_se', 'm2_se', 'reweight_ess_fraction'):
            self.assertEqual(resumed[key], fresh[key])
        np.testing.assert_array_equal(resumed['acceptance_by_chain'], fresh['acceptance_by_chain'])
        for name in resumed['correlators']['channels']:
            for key in ('C', 'C_se', 'C_matrix', 'C_matrix_se'):
                if key in resumed['correlators']['channels'][name]:
                    np.testing.assert_array_equal(resumed['correlators']['channels'][name][key],
                                                  fresh['correlators']['channels'][name][key])

    def test_exact_configurationwise_afqmc_ed_parity(self):
        # At N=1,g=0 the fixed-charge Hamiltonian is proportional to identity.
        # The trial remains an eigenstate, making this exact at finite dt and
        # finite Theta, with no stochastic error allowance or extrapolation.
        n, g, theta, slices = 1, 0.0, 10.0, 200
        steps = [0, 4, 12]
        ref_eq = exact(n, g, theta)
        ref_corr = exact_correlators(n, g, theta, [theta*d/slices for d in steps])
        for method in ('pcn', 'mala'):
            result = run(n, g, theta, slices, 0, 2, 3, 137, 0.2, method=method,
                         correlator_tau_steps=steps, bridge_weight=0.25)
            for key in ('energy', 'm2'):
                self.assertAlmostEqual(result[key], ref_eq[key], places=11)
            for name, values in ref_corr['channels'].items():
                np.testing.assert_allclose(result['correlators']['channels'][name]['C'],
                                           values, atol=2e-11, rtol=2e-11)
            np.testing.assert_allclose(result['correlators']['channels']['singlet_S']['C_matrix'],
                                       ref_corr['singlet_S_matrix'], atol=2e-11, rtol=2e-11)


if __name__ == '__main__':
    unittest.main()

