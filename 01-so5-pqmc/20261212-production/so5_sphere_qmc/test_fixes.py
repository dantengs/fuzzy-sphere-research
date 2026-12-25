"""Regression tests covering all initial fixes and Codex Round 1 counterexamples."""

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from .__main__ import linear_limit
from .afqmc import (
    DenseChannels,
    _left_bases_and_scales,
    _log_abs_diag_det,
    _log_modulus,
    _loo_sums,
    _make_unitary_bridges,
    _measurement_summary,
    _trial,
    run,
    run_chains_raw,
)
from .angular import (
    multipole_ed,
    multipole_qmc,
    spherical_harmonic_bands,
    summarize_angular,
    summarize_multipoles,
)
from .banded import BandedChannels
from .correlators import (
    CorrelatorAccumulator,
    PropagatorCache,
    build_time_pairs,
    summarize_correlators,
)
from .critical_analysis import (
    estimate_crossings,
    fit_scaling_drift,
    richardson_extrapolate_dt,
)
from .ed import exact
from .ed_correlators import exact_correlators
from .mala import eval_bridged_log_weights_and_drift
from .parallel import run_parallel
from .resources import ResourceMonitor, fit_scaling_model, predict_resources


class BugFixTests(unittest.TestCase):
    def test_unitary_bridges_and_qr_scale_identity_all_slices(self):
        for n in (1, 3, 5):
            with self.subTest(n=n):
                bridges = _make_unitary_bridges(n, theta0=0.9)
                self.assertEqual(len(bridges), 2)
                for u in bridges:
                    np.testing.assert_allclose(u.conj().T @ u, np.eye(2 * n), atol=1e-13)

                rng = np.random.default_rng(700 + n)
                slices, chains = 10, 3
                mid = slices // 2
                ch = BandedChannels(n, 1.0, 0.2)
                fields = rng.normal(size=(slices, chains, ch.n_fields))
                layers = np.stack([expm(ch.assemble(f)) for f in fields])
                trial = _trial(n, chains)

                b_bare = np.broadcast_to(np.eye(2 * n, dtype=complex), (chains, 2 * n, 2 * n)).copy()
                b_br = [b_bare.copy() for _ in bridges]
                for t in range(slices):
                    if t == mid:
                        for kb, u in enumerate(bridges):
                            b_br[kb] = u @ b_br[kb]
                    b_bare = layers[t] @ b_bare
                    for kb in range(len(bridges)):
                        b_br[kb] = layers[t] @ b_br[kb]
                adj_tr = trial.conj().swapaxes(-1, -2)
                exact_bare = np.linalg.slogdet(adj_tr @ b_bare @ trial)[1]
                exact_br = [np.linalg.slogdet(adj_tr @ b @ trial)[1] for b in b_br]

                left, ls_left, bridge_lefts = _left_bases_and_scales(layers, trial, bridges)
                right = trial
                ls_right = np.zeros(chains, dtype=float)
                bridge_rights = None
                for t in range(slices):
                    if t == mid:
                        bridge_rights = [[u @ right, ls_right.copy()] for u in bridges]
                    est_bare = _log_modulus(left[t + 1], layers[t], right) + ls_left[t + 1] + ls_right
                    np.testing.assert_allclose(est_bare, exact_bare, atol=1e-11)
                    for kb in range(len(bridges)):
                        if t < mid:
                            lfb, llb = bridge_lefts[kb]
                            est_b = _log_modulus(lfb[t + 1], layers[t], right) + llb[t + 1] + ls_right
                        else:
                            rb, lrb = bridge_rights[kb]
                            est_b = _log_modulus(left[t + 1], layers[t], rb) + ls_left[t + 1] + lrb
                        np.testing.assert_allclose(est_b, exact_br[kb], atol=1e-11)
                    q, r = np.linalg.qr(layers[t] @ right)
                    right = q
                    ls_right = ls_right + _log_abs_diag_det(r)
                    if t >= mid:
                        for kb in range(len(bridges)):
                            qb, rb = np.linalg.qr(layers[t] @ bridge_rights[kb][0])
                            bridge_rights[kb][0] = qb
                            bridge_rights[kb][1] = bridge_rights[kb][1] + _log_abs_diag_det(rb)

    def test_no_weight_deletion_at_extreme_bridge_weight_and_j_stability_detection(self):
        # Finding #1: bridge_weight=1e26 must NOT delete positive-weight measurements
        res = run(1, 0.0, 0.2, 2, 0, 2, 2, 9, 0.7, bridge_weight=1e26)
        self.assertTrue(np.isfinite(res["energy"]))
        self.assertTrue(np.isfinite(res["m2"]))
        self.assertGreater(res["reweight_ess_fraction"], 0.0)

        # Finding #2: 23 layers exp(+tau_x) followed by 23 layers exp(-tau_x) must raise FloatingPointError
        tx = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
        layers_ce = np.stack([expm(tx)[None, :, :]] * 23 + [expm(-tx)[None, :, :]] * 23)
        with self.assertRaises(FloatingPointError):
            _left_bases_and_scales(layers_ce, _trial(1, 1))
        with self.assertRaises(FloatingPointError):
            PropagatorCache(layers_ce)

    def test_exact_loo_sums_no_cancellation_and_no_1e300_floor(self):
        # Finding #5: [1, 1e-20, 1e-20] must not cancel to 0 when deleting the first chain
        w = np.array([1.0, 1e-20, 1e-20])
        loo = _loo_sums(w)
        self.assertAlmostEqual(loo[0], 2e-20, places=34)

        # Tiny weights 1e-310 must still yield exact chain mean 1.0 (not 1e-10 via 1e-300 floor)
        samples_ang = np.ones((1, 2, 2), dtype=float)
        tiny_w = np.array([[1e-310, 1e-310]])
        ang = summarize_angular(samples_ang, weights=tiny_w)
        self.assertAlmostEqual(ang["s0"], 1.0, places=12)
        self.assertAlmostEqual(ang["s0_chain_means"][0], 1.0, places=12)

        # Zero-weight chain reports None instead of silently substituting pooled mean
        samp = np.array([[[2.0, 3.0], [4.0, 5.0], [6.0, 7.0]]])
        w_zero = np.array([[1.0, 1.0, 0.0]])
        ms = _measurement_summary(samp, weights=w_zero)
        self.assertIsNone(ms["energy_chain_means"][2])
        self.assertAlmostEqual(ms["energy"], 3.0, places=12)

    def test_mala_zero_weight_bridge_isolation_and_step_validation(self):
        # Finding #6: inactive bridge component near underflow must not poison batch with 0 * NaN
        ch = BandedChannels(1, 1.0, 0.1)
        fields = np.zeros((2, ch.n_fields), dtype=float)
        layers = np.broadcast_to(np.eye(2, dtype=complex), (2, 2, 2)).copy()
        e1 = np.broadcast_to(np.array([[1.0], [0.0]], dtype=complex), (2, 2, 1)).copy()
        lb = np.array([[[1e-309], [1.0]], [[1.0], [0.0]]], dtype=complex)
        bridge_terms = [(lb, e1, np.zeros(2, dtype=float))]
        ell0, lse, drift = eval_bridged_log_weights_and_drift(
            fields, ch, e1, e1, layers, bridge_terms=bridge_terms, want_drift=True
        )
        self.assertTrue(np.all(np.isfinite(lse)))
        self.assertTrue(np.all(np.isfinite(drift)))

        # Finding #9: extreme steps and subnormal bridge_weight
        with self.assertRaises(ValueError):
            run_chains_raw(1, 1.0, 0.2, 2, 0, 1, 2, 1, 1e-200, method="mala")
        with self.assertRaises(ValueError):
            run_chains_raw(1, 1.0, 0.2, 2, 0, 1, 2, 1, 1e200, method="mala")
        # Subnormal bridge_weight must not underflow to zero before log
        raw_sub = run_chains_raw(1, 0.0, 0.2, 2, 0, 1, 2, 1, 0.5, method="pcn", bridge_weight=np.nextafter(0.0, 1.0))
        self.assertTrue(np.all(np.isfinite(raw_sub["weights"])))

        # Finding #11: DenseChannels memory guard rejects N=64
        with self.assertRaises(ValueError):
            DenseChannels(64, 1.0, 0.05)

    def test_independent_per_chain_step_adaptation(self):
        # Finding #8: chains inside the same worker must adapt independently (1-chain == slice of multi-chain)
        raw_multi = run_chains_raw(
            2, 1.0, 0.4, 4, 24, 4, 4, 555, 0.4, method="pcn", auto_tune_step=True
        )
        steps = raw_multi["tuned_step_by_chain"]
        self.assertEqual(steps.shape, (4,))
        # Independent chains with different acceptance histories generally reach distinct steps
        self.assertGreater(len(np.unique(np.round(steps, 12))), 1)

    def test_bridged_pcn_and_mala_unbiased_and_dense_banded_match(self):
        n, g, theta, slices = 2, 1.1, 0.6, 16
        tau_steps = [0, 2, 4]
        ed_eq = exact(n, g, theta)
        ed = exact_correlators(n, g, theta, [d * (theta / slices) for d in tau_steps])
        for method in ("pcn", "mala"):
            with self.subTest(method=method):
                traj_params = dict(
                    n=3, g=1.0, theta=0.4, slices=4, warmup=2, sweeps=4,
                    chains=4, seed=511, step=0.75, method=method, bridge_weight=0.2,
                )
                d_res = run(**traj_params, backend="dense")
                b_res = run(**traj_params, backend="banded")
                np.testing.assert_array_equal(d_res["acceptance_by_chain"], b_res["acceptance_by_chain"])
                np.testing.assert_allclose(d_res["energy_chain_means"], b_res["energy_chain_means"], atol=3e-12)
                np.testing.assert_allclose(
                    d_res["reweight_ess_fraction"], b_res["reweight_ess_fraction"], atol=1e-12
                )

                res = run(
                    n=n, g=g, theta=theta, slices=slices, warmup=80, sweeps=350,
                    chains=16, seed=9100 + (0 if method == "pcn" else 1), step=0.85,
                    method=method, backend="banded", bridge_weight=0.25,
                    angular=True, multipoles=True, correlator_tau_steps=tau_steps,
                )
                self.assertGreater(res["reweight_ess_fraction"], 0.85)
                self.assertLessEqual(res["reweight_ess_fraction"], 1.0 + 1e-12)
                self.assertLess(abs(res["energy"] - ed_eq["energy"]), 4.0 * res["energy_se"] + 0.08)
                self.assertLess(abs(res["m2"] - ed_eq["m2"]), 4.0 * res["m2_se"] + 0.06)
                self.assertLess(
                    abs(res["multipoles"]["s0_iso"] - ed["multipoles"]["s0_iso"]),
                    4.0 * res["multipoles"]["s0_iso_se"] + 0.06,
                )
                for ch in ("phi_perp", "current_J", "tensor_T"):
                    qc = res["correlators"]["channels"][ch]["C"]
                    qe = res["correlators"]["channels"][ch]["C_se"]
                    ec = ed["channels"][ch]
                    for vq, sq, ve in zip(qc, qe, ec):
                        self.assertLess(abs(vq - ve), 4.0 * max(sq, 1e-6) + 0.08 * max(1.0, abs(ve)))

    def test_multi_anchor_connected_subtraction_and_ed_matching_pairs(self):
        # Findings #13 & #14: exact per-anchor connected subtraction vs exact_correlators(time_pairs_by_tau=...)
        n, g, theta, slices = 2, 1.0, 1.0, 4
        dt = theta / slices
        _, sm = build_time_pairs(slices, [1], n_anchors=1)
        self.assertEqual(sm[1], [(1, 2), (2, 3)])
        ed_matched = exact_correlators(
            n, g, theta, [dt], time_pairs_by_tau=[[(t1 * dt, t2 * dt) for t1, t2 in sm[1]]]
        )
        ed_centered = exact_correlators(n, g, theta, [dt])
        # Codex exact N=2, g=1, theta=1, L=4, d=1 values: matched=2.16689449 vs centered=2.40608607
        self.assertAlmostEqual(ed_matched["channels"]["phi_para"][0], 2.16689449, places=6)
        self.assertAlmostEqual(ed_centered["channels"]["phi_para"][0], 2.40608607, places=6)

        # Verify summarize_correlators subtracts per-anchor mu(t2)*mu(t1), not mean(mu2)*mean(mu1)
        merged = {
            "n": 2,
            "taus": [dt],
            "tau_steps": [1],
            "unique_times": [1, 2, 3],
            "step_map": {1: [[1, 2], [2, 3]]},
            "singlet_labels": ["H_pair"],
            "count": 10,
            "means_2pt": {"phi_para": np.full((4, 1), 10.0)},
            # mu(1)=1, mu(2)=2, mu(3)=5 -> exact avg mu(t2)*mu(t1) = 0.5*(2*1 + 5*2) = 6.0 -> C=4.0
            # wrong mean(mu2)*mean(mu1) would be 3.5 * 1.5 = 5.25 -> C=4.75
            "means_1pt_by_time": {"phi_para": np.tile([1.0, 2.0, 5.0], (4, 1))},
        }
        summ = summarize_correlators(merged)
        self.assertAlmostEqual(summ["channels"]["phi_para"]["C"][0], 4.0, places=12)

    def test_build_time_pairs_strict_reflection_symmetry_and_validation(self):
        for slices in (20, 100):
            for n_anchors in (1, 3, 5):
                tau_steps = [0, 1, 2, 3, 5, 8]
                _, step_map = build_time_pairs(slices, tau_steps, n_anchors=n_anchors, min_buffer=2)
                for d, pairs in step_map.items():
                    pair_set = set(pairs)
                    for t1, t2 in pairs:
                        self.assertEqual(t2 - t1, d)
                        self.assertIn((slices - t2, slices - t1), pair_set)
                    mean_mid = float(np.mean([0.5 * (t1 + t2) for t1, t2 in pairs]))
                    self.assertAlmostEqual(mean_mid, 0.5 * slices, places=12)
                    if n_anchors == 1 and d % 2 == 1:
                        self.assertEqual(len(pairs), 2)

        # Finding #21: reject float lags, duplicate/unsorted lags, nonpositive n_anchors
        with self.assertRaises(ValueError):
            build_time_pairs(10, [0, 1.5])
        with self.assertRaises(ValueError):
            build_time_pairs(10, [0, 2, 2])
        with self.assertRaises(ValueError):
            build_time_pairs(10, [2, 1])
        with self.assertRaises(ValueError):
            build_time_pairs(10, [0, 1], n_anchors=0)

    def test_irregular_grid_singlet_fit_guards_and_gevp_checks(self):
        # Finding #15: irregular noiseless exp(-2*t) must disable differencing and recover exact 2.0
        taus_irreg = np.array([0.0, 0.10, 0.20, 0.35, 0.55, 0.85, 1.25, 1.75])
        s2_irreg = np.broadcast_to(np.exp(-2.0 * taus_irreg)[None, :, None, None], (4, len(taus_irreg), 1, 1)).copy()
        s1_irreg = np.zeros((4, len(taus_irreg), 1), dtype=float)
        merged_irreg = {
            "n": 2,
            "taus": taus_irreg.tolist(),
            "singlet_labels": ["H_pair"],
            "count": 10,
            "means_2pt": {"singlet_S": s2_irreg},
            "means_1pt_t2": {"singlet_S": s1_irreg},
            "means_1pt_t1": {"singlet_S": s1_irreg},
        }
        summ_irreg = summarize_correlators(merged_irreg)
        s_irreg = summ_irreg["channels"]["singlet_S"]
        self.assertEqual(s_irreg["diff_taus"], [])
        self.assertIsNone(s_irreg["gevp_ps_raw"])  # Finding #20: no aliasing for <3 ops
        self.assertAlmostEqual(s_irreg["gap"], 2.0, places=11)

        # Finding #17: fit_tau_min=1.1 with high-noise proportional chains must NOT bypass guards
        chains_scale = np.array([1.0, 1.0, 1.0, 50.0])
        c_noisy = chains_scale[:, None] * np.exp(-2.0 * taus_irreg)[None, :]
        merged_noisy = {
            "n": 2,
            "taus": taus_irreg.tolist(),
            "singlet_labels": ["H_pair"],
            "count": 10,
            "means_2pt": {"phi_perp": c_noisy},
        }
        summ_noisy = summarize_correlators(merged_noisy, fit_tau_min=1.1)
        self.assertIsNone(summ_noisy["channels"]["phi_perp"]["gap"])
        self.assertIsNone(summ_noisy["A_phi"])

        # Finding #18: negative reference eigenvalue in GEVP must be rejected
        taus_neg = np.arange(8) * 0.1
        vals_neg = np.array([1.0, 1.0, -1.0, -1.0, 2.0, 1.0, 0.5, 0.25])
        s2_neg = np.broadcast_to(vals_neg[None, :, None, None], (4, 8, 1, 1)).copy()
        s1_neg = np.zeros((4, 8, 1), dtype=float)
        summ_neg = summarize_correlators({
            "n": 2,
            "taus": taus_neg.tolist(),
            "singlet_labels": ["H_pair"],
            "count": 10,
            "means_2pt": {"singlet_S": s2_neg},
            "means_1pt_t2": {"singlet_S": s1_neg},
            "means_1pt_t1": {"singlet_S": s1_neg},
        })
        self.assertIsNone(summ_neg["channels"]["singlet_S"]["gevp_raw"]["gap"])

        # Finding #20: rising phi_perp must reject gap AND emit A_phi=None
        c_rise = np.broadcast_to(np.exp(+2.0 * taus_irreg)[None, :], (4, len(taus_irreg))).copy()
        summ_rise = summarize_correlators({
            "n": 2, "taus": taus_irreg.tolist(), "singlet_labels": ["H_pair"],
            "count": 10, "means_2pt": {"phi_perp": c_rise},
        })
        self.assertIsNone(summ_rise["channels"]["phi_perp"]["gap"])
        self.assertIsNone(summ_rise["A_phi"])

    def test_fixed_vector_gevp_unbiased_and_even_singlet_shift(self):
        rng = np.random.default_rng(202612)
        chains = 64
        tau_steps = list(range(0, 13))
        dt = 0.05
        taus = np.array(tau_steps, dtype=float) * dt
        v_mat = np.array([
            [1.0, 0.6, 0.2],
            [0.8, -0.5, 0.4],
            [0.5, 0.3, -0.7],
        ], dtype=float)
        energies = np.array([1.5, 5.0, 9.0])
        vev = np.array([0.4, 0.1, 0.05])

        c_exact = np.zeros((len(taus), 3, 3), dtype=float)
        for ti, tau in enumerate(taus):
            c_exact[ti] = v_mat @ np.diag(np.exp(-energies * tau)) @ v_mat.T

        noise = 2e-3 * rng.normal(size=(chains, len(taus), 3, 3))
        noise = 0.5 * (noise + noise.swapaxes(-1, -2))
        s2 = c_exact[None, ...] + np.outer(vev, vev)[None, None, ...] + noise
        s1 = np.broadcast_to(vev[None, None, :], (chains, len(taus), 3)).copy()
        c_j = 1.0 * np.exp(-2.0 * taus)[None, :] + 1e-3 * rng.normal(size=(chains, len(taus)))
        c_bad = 0.02 * np.exp(+0.5 * taus)[None, :] + 0.01 * rng.normal(size=(chains, len(taus)))

        merged = {
            "n": 5,
            "taus": taus.tolist(),
            "tau_steps": tau_steps,
            "singlet_labels": ["H_pair", "V2_pair", "V4_pair"],
            "count": 100,
            "means_2pt": {"singlet_S": s2, "current_J": c_j, "stress_Tmn": c_bad},
            "means_1pt_t2": {"singlet_S": s1},
            "means_1pt_t1": {"singlet_S": s1},
        }
        summary = summarize_correlators(merged)
        s_ch = summary["channels"]["singlet_S"]
        self.assertEqual(s_ch["diff_shift_steps"] % 2, 0)
        self.assertEqual(s_ch["gevp_raw"]["gevp_mode"], "fixed_vector")
        self.assertFalse(s_ch["gevp_raw"]["used_training_point_in_fit"])
        self.assertIsNotNone(s_ch["gevp_raw"]["gap"])
        self.assertLess(abs(s_ch["gevp_raw"]["gap"] - 1.5), 0.12)
        self.assertIsNone(summary["channels"]["stress_Tmn"]["gap"])
        self.assertNotIn("stress_Tmn", summary["self_calibrated"]["dimensions"])

    def test_angular_guards_immutable_bands_integer_rho_and_mixed_ed(self):
        # Finding #22: reject negative and sign-changing denominators
        neg = np.array([[[-1.0, 1.0], [-1.0, 1.0], [-1.0, 1.0], [-1.0, 1.0]]])
        r_neg = summarize_angular(neg)
        self.assertIsNone(r_neg["correlation_ratio"])
        self.assertEqual(r_neg["correlation_ratio_status"], "non_positive_s0")

        flip = np.array([[[-1.0, 1.0], [-1.0, 1.0], [1.0, 1.0], [1.02, 1.0]]])
        r_flip = summarize_angular(flip)
        self.assertIsNone(r_flip["correlation_ratio_se"])
        self.assertEqual(r_flip["correlation_ratio_status"], "non_positive_leave_one_chain_s0")

        # Finding #23: integer density input must match float input, and bands must be read-only
        rho_int = np.diag([1, 0, 1, 0])[None, :, :]
        rho_flt = rho_int.astype(float)
        np.testing.assert_allclose(multipole_qmc(rho_int), multipole_qmc(rho_flt), atol=1e-13)
        bands = spherical_harmonic_bands(3, lmax=2)
        with self.assertRaises(TypeError):
            bands[0] = ()
        with self.assertRaises(ValueError):
            bands[1][0][1][0] = 999.0

        # Finding #23: mixed valley-charge superposition at N=1 must give s0_perp == 4.0
        # States at N=1 (2 particles): up0+dn1 (bit 0 | bit 3 = 9), up1+dn0 (bit 1 | bit 2 = 6),
        # up0+dn0 (bit 0 | bit 2 = 5), up1+dn1 (bit 1 | bit 3 = 10)
        # Equal superposition of all 4 states is eigenstate of sum(tau_x) with eigenvalue +2 -> <O^2> = 4
        # Wait: (|v0>+|v1>)/sqrt(2) for both spins: |0,2> + |0,3> + |1,2> + |1,3> has signs:
        # c^dag_0 c^dag_2 = 5 (+1), c^dag_0 c^dag_3 = 9 (+1), c^dag_1 c^dag_2 = 6 (+1), c^dag_1 c^dag_3 = 10 (+1)
        mp_mix = multipole_ed([5, 6, 9, 10], np.array([1.0, 1.0, 1.0, 1.0]) / 2.0, 1)
        self.assertAlmostEqual(mp_mix["s0_perp"], 4.0, places=12)

        # Finding #24: exact_correlators validates NaN lags and negative theta
        with self.assertRaises(ValueError):
            exact_correlators(2, 1.0, 0.5, [float("nan")])
        with self.assertRaises(ValueError):
            exact_correlators(2, 1.0, -0.5, [])

    def test_critical_analysis_guards_crossings_and_linear_limit_sorting(self):
        # Findings #26, #27, #28: incompatible metadata rejected, noisy/negative/out-of-bounds blocked
        def make_run(n, g, theta, dt, stress_gap, stress_se, nonpos_gap, r_iso=0.75):
            return {
                "n": n, "g": g, "theta": theta, "dt": dt,
                "energy": 12.0 + 2.0 * dt, "energy_se": 0.05,
                "m2": 1.2 + 0.5 * dt, "m2_se": 0.01,
                "multipoles": {"r_iso": r_iso, "r_iso_se": 0.01},
                "correlators": {
                    "n_anchors": 1,
                    "min_buffer": 0,
                    "channels": {
                        "current_J": {
                            "gap": 4.0, "gap_se": 0.04,
                            "fit_window_taus": [0.2, 0.3, 0.4],
                            "fit_weights": [1.0 / 3, 1.0 / 3, 1.0 / 3],
                        },
                        "phi_perp": {
                            "gap": 1.8 + 0.5 * dt, "gap_se": 0.02,
                            "fit_window_taus": [0.2, 0.3, 0.4],
                            "fit_weights": [1.0 / 3, 1.0 / 3, 1.0 / 3],
                        },
                        "stress_Tmn": {
                            "gap": stress_gap, "gap_se": stress_se,
                            "fit_window_taus": [0.2, 0.3, 0.4],
                            "fit_weights": [1.0 / 3, 1.0 / 3, 1.0 / 3],
                        },
                        "dJ": {
                            "gap": nonpos_gap, "gap_se": 0.05,
                            "fit_window_taus": [0.2, 0.3, 0.4],
                            "fit_weights": [1.0 / 3, 1.0 / 3, 1.0 / 3],
                        },
                        "singlet_S": {
                            "gap": 2.0, "gap_se": 0.1,
                            "gap_method": "gevp_ps_diff" if dt == 0.05 else "v2_pair_raw",
                            "fit_window_taus": [0.2, 0.3, 0.4],
                            "fit_weights": [1.0 / 3, 1.0 / 3, 1.0 / 3],
                        },
                    },
                    "self_calibrated": {
                        "alpha_qmc": 0.5, "alpha_qmc_se": 0.01,
                        "dimensions": {
                            "stress_Tmn": {"Delta": 0.5 * stress_gap, "Delta_se": 0.5 * stress_se},
                        },
                    },
                },
            }

        coarse = make_run(10, 1.0, 5.0, 0.05, stress_gap=6.427, stress_se=1.099, nonpos_gap=5.0, r_iso=0.8)
        fine = make_run(10, 1.0, 5.0, 0.025, stress_gap=2.445, stress_se=1.793, nonpos_gap=2.0, r_iso=1.0)
        ext = richardson_extrapolate_dt(coarse, fine)

        self.assertIsNone(ext["gaps"]["stress_Tmn"]["value"])
        self.assertEqual(ext["gaps"]["stress_Tmn"]["status"], "insufficient_snr")
        self.assertIsNone(ext["gaps"]["dJ"]["value"])
        self.assertEqual(ext["gaps"]["dJ"]["status"], "non_positive_extrap")
        self.assertEqual(ext["gaps"]["singlet_S"]["status"], "method_mismatch")
        # R_iso extrapolating to 1.2 > 1.0 must be flagged out_of_physical_bounds
        self.assertIsNone(ext["observables"]["r_iso"]["value"])
        self.assertEqual(ext["observables"]["r_iso"]["status"], "out_of_physical_bounds")
        self.assertAlmostEqual(ext["gaps"]["phi_perp"]["value"], 1.8, places=12)

        with self.assertRaises(ValueError):
            richardson_extrapolate_dt(coarse, make_run(12, 1.0, 5.0, 0.025, 2.0, 0.1, 2.0))
        with self.assertRaises(ValueError):
            richardson_extrapolate_dt(coarse, make_run(10, 1.0, 5.0, float("nan"), 2.0, 0.1, 2.0))

        # Findings #29 & #30: crossing outside [0, 1] must NOT be accepted; JSON string keys & n_boot=0 work
        scan_out = {
            "16": [{"g": 0.0, "r_iso": 0.0, "r_iso_se": 0.01}, {"g": 1.0, "r_iso": 1.0, "r_iso_se": 0.01}],
            "24": [{"g": 0.0, "r_iso": -1.1, "r_iso_se": 0.01}, {"g": 1.0, "r_iso": 0.9, "r_iso_se": 0.01}],
        }
        cr_out = estimate_crossings(scan_out, deg=1, n_boot=0)
        self.assertEqual(cr_out[0]["status"], "no_crossing_in_window")

        # Duplicate ns in fit_scaling_drift returns None instead of LinAlgError
        self.assertIsNone(fit_scaling_drift([4, 4], [1.0, 1.0], [0.01, 0.02]))

        # Finding #31: linear_limit sorts rows by dt before finest_two_intercept
        rows_unsorted = [
            {"qmc": {"dt": dt, "energy": dt ** 2, "energy_se": 0.01}, "ed": {"energy": 0.0}}
            for dt in (0.025, 0.05, 0.1)
        ]
        ll = linear_limit(rows_unsorted, "energy")
        self.assertAlmostEqual(ll["finest_two_intercept"], -0.00125, places=12)

    def test_parallel_checkpoint_strict_validation_cadence_and_shifted_ess(self):
        with tempfile.TemporaryDirectory() as tmp:
            ckpt = Path(tmp) / "ckpt_bridge"
            run_parallel(
                n=2, g=1.0, theta=0.4, slices=8, warmup=4, sweeps=8,
                chains=4, seed=777, step=0.8, method="pcn", backend="banded",
                workers=2, batch_sweeps=4, checkpoint_dir=ckpt, resume=False,
                angular=True, multipoles=True, correlator_tau_steps=[0, 1, 2],
                bridge_weight=0.15,
            )
            resumed = run_parallel(
                n=2, g=1.0, theta=0.4, slices=8, warmup=4, sweeps=16,
                chains=4, seed=777, step=0.8, method="pcn", backend="banded",
                workers=2, batch_sweeps=4, checkpoint_dir=ckpt, resume=True,
                angular=True, multipoles=True, correlator_tau_steps=[0, 1, 2],
                bridge_weight=0.15,
            )
            fresh = run_parallel(
                n=2, g=1.0, theta=0.4, slices=8, warmup=4, sweeps=16,
                chains=4, seed=777, step=0.8, method="pcn", backend="banded",
                workers=2, batch_sweeps=4, checkpoint_dir=None, resume=False,
                angular=True, multipoles=True, correlator_tau_steps=[0, 1, 2],
                bridge_weight=0.15,
            )
            self.assertAlmostEqual(resumed["energy"], fresh["energy"], places=12)
            self.assertAlmostEqual(resumed["energy_se"], fresh["energy_se"], places=12)
            self.assertAlmostEqual(resumed["reweight_ess_fraction"], fresh["reweight_ess_fraction"], places=12)
            self.assertAlmostEqual(resumed["s0"], fresh["s0"], places=12)
            self.assertAlmostEqual(resumed["multipoles"]["s0_iso"], fresh["multipoles"]["s0_iso"], places=12)
            np.testing.assert_allclose(
                resumed["correlators"]["channels"]["phi_perp"]["C"],
                fresh["correlators"]["channels"]["phi_perp"]["C"],
                atol=1e-12,
            )

            # Finding #33: changing correlator_tau_steps on resume MUST raise ValueError
            with self.assertRaises(ValueError):
                run_parallel(
                    n=2, g=1.0, theta=0.4, slices=8, warmup=4, sweeps=20,
                    chains=4, seed=777, step=0.8, method="pcn", backend="banded",
                    workers=2, batch_sweeps=4, checkpoint_dir=ckpt, resume=True,
                    angular=True, multipoles=True, correlator_tau_steps=[1, 2],
                    bridge_weight=0.15,
                )

            # Finding #34: requesting fewer sweeps than checkpoint's done_sweeps MUST raise ValueError
            with self.assertRaises(ValueError):
                run_parallel(
                    n=2, g=1.0, theta=0.4, slices=8, warmup=4, sweeps=4,
                    chains=4, seed=777, step=0.8, method="pcn", backend="banded",
                    workers=2, batch_sweeps=4, checkpoint_dir=ckpt, resume=True,
                    angular=True, multipoles=True, correlator_tau_steps=[0, 1, 2],
                    bridge_weight=0.15,
                )

            # Finding #35: batch_sweeps must NOT change measured correlator configurations
            r_b2 = run_parallel(
                n=2, g=1.0, theta=0.4, slices=4, warmup=0, sweeps=6,
                chains=2, seed=4, step=0.8, method="pcn", backend="banded",
                workers=1, batch_sweeps=2, correlator_tau_steps=[0, 1],
                measure_every=3, auto_tune_step=False,
            )
            r_b6 = run_parallel(
                n=2, g=1.0, theta=0.4, slices=4, warmup=0, sweeps=6,
                chains=2, seed=4, step=0.8, method="pcn", backend="banded",
                workers=1, batch_sweeps=6, correlator_tau_steps=[0, 1],
                measure_every=3, auto_tune_step=False,
            )
            np.testing.assert_allclose(
                r_b2["correlators"]["channels"]["phi_perp"]["C"],
                r_b6["correlators"]["channels"]["phi_perp"]["C"],
                atol=1e-13,
            )

            # Finding #21: NumPy array correlator_tau_steps must work cleanly
            r_np = run_parallel(
                n=2, g=1.0, theta=0.4, slices=4, warmup=0, sweeps=4,
                chains=2, seed=4, step=0.8, method="pcn", backend="banded",
                workers=1, correlator_tau_steps=np.array([0, 2]), auto_tune_step=False,
            )
            self.assertIn("correlators", r_np)

            # Finding #36: cross-batch tau_int_energy matches uninterrupted run even when batch_sweeps < 32,
            # and survives resuming a completed checkpoint
            ckpt36 = Path(tmp) / "ckpt36"
            r_unint = run_parallel(
                n=2, g=1.0, theta=0.4, slices=4, warmup=4, sweeps=40,
                chains=3, seed=36, step=0.7, method="pcn", backend="banded",
                workers=2, batch_sweeps=40, auto_tune_step=False,
            )
            r_batched = run_parallel(
                n=2, g=1.0, theta=0.4, slices=4, warmup=4, sweeps=40,
                chains=3, seed=36, step=0.7, method="pcn", backend="banded",
                workers=2, batch_sweeps=8, checkpoint_dir=ckpt36, resume=False,
                auto_tune_step=False,
            )
            r_completed_resume = run_parallel(
                n=2, g=1.0, theta=0.4, slices=4, warmup=4, sweeps=40,
                chains=3, seed=36, step=0.7, method="pcn", backend="banded",
                workers=2, batch_sweeps=8, checkpoint_dir=ckpt36, resume=True,
                auto_tune_step=False,
            )
            self.assertIsNotNone(r_unint["tau_int_energy"])
            self.assertAlmostEqual(r_batched["tau_int_energy"], r_unint["tau_int_energy"], places=12)
            self.assertAlmostEqual(r_completed_resume["tau_int_energy"], r_unint["tau_int_energy"], places=12)

            # Finding #39: concurrent checkpoint directory lock prevents clobbering
            lock_dir = Path(tmp) / "ckpt_locked"
            lock_dir.mkdir(parents=True, exist_ok=True)
            (lock_dir / ".so5_ckpt.lock").write_text("pid=999999\n", encoding="utf-8")
            with self.assertRaises(RuntimeError):
                run_parallel(
                    n=2, g=1.0, theta=0.4, slices=4, warmup=0, sweeps=2,
                    chains=2, seed=1, step=0.7, method="pcn", backend="banded",
                    workers=1, checkpoint_dir=lock_dir, auto_tune_step=False,
                )

            # Finding #32: transfer_check Sobol clipping prevents ndtri(0) = -inf
            from .transfer_check import integrate as transfer_integrate
            tchk = transfer_integrate(power=2, replicas=2, seed=7, batch_size=4)
            self.assertTrue(all(np.isfinite(row["energy"]) for row in tchk["rows"]))

            # Finding #37: shifted-moment delta-method variance preserves precision at y ~ 1e8 + O(1)
            from .afqmc import _measurement_summary
            arr_hi = np.array([
                [[1e8 - 1.0, 1e8 + 2.0], [1e8 + 1.0, 1e8 - 2.0]],
                [[1e8 + 1.0, 1e8 - 2.0], [1e8 - 1.0, 1e8 + 2.0]],
                [[1e8 + 0.5, 1e8 + 0.5], [1e8 - 0.5, 1e8 - 0.5]],
                [[1e8 - 0.5, 1e8 - 0.5], [1e8 + 0.5, 1e8 + 0.5]],
            ])
            ms_hi = _measurement_summary(arr_hi)
            self.assertAlmostEqual(ms_hi["energy"], 1e8, places=6)
            self.assertAlmostEqual(ms_hi["energy_se"], 0.0, places=10)

    def test_resources_bounded_monitor_and_cli_qmc_only_invariance(self):
        # Finding #41: missing method raises ValueError in predict_resources
        rows = [
            {
                "n": n, "slices": 80, "method": "mala", "chains_per_worker": 1,
                "slice_update_ms_per_chain": 0.1 * n, "equal_measure_ms_per_chain": 0.05 * n,
                "worker_peak_rss_mib": 40.0 + n,
            }
            for n in (4, 8, 12)
        ]
        model = fit_scaling_model(rows)
        with self.assertRaises(ValueError):
            predict_resources(model, n=16, slices=80, warmup=10, sweeps=10, chains=4, workers=2, method="pcn")

        # Finding #42: ResourceMonitor bounds internal sample buffer
        mon = ResourceMonitor(interval_sec=0.05, max_points=4)
        mon._t0 = 0.0
        mon._cpu0 = {"total_cpu_s": 0.0}
        for _ in range(25):
            mon._record()
        self.assertLessEqual(len(mon._samples), 8)
        self.assertEqual(mon._total_samples, 25)

        # Finding #43: --qmc-only must NOT change QMC energy or step size
        base_cmd = [
            sys.executable, "-m", "so5_sphere_qmc",
            "--n", "2", "--g", "1.0", "--theta", "0.4", "--slices", "4",
            "--warmup", "2", "--sweeps", "4", "--chains", "2",
            "--seed", "42", "--step", "0.5", "--method", "pcn",
        ]
        out_ed = json.loads(subprocess.check_output(base_cmd, text=True))
        out_qmc = json.loads(subprocess.check_output(base_cmd + ["--qmc-only"], text=True))
        self.assertAlmostEqual(out_ed["rows"][0]["qmc"]["energy"], out_qmc["rows"][0]["qmc"]["energy"], places=13)
        self.assertAlmostEqual(out_ed["rows"][0]["qmc"]["tuned_step"], out_qmc["rows"][0]["qmc"]["tuned_step"], places=13)
        self.assertIn("comparison", out_ed["rows"][0])
        self.assertNotIn("ed", out_qmc["rows"][0])

    def test_round2_audit_counterexamples(self):
        # Round 2 #2: N=64 Gram=I with log_scale=0.3 (drift=0.6) MUST fail absolute tolerance
        from .afqmc import _check_j_stability, _measurement_summary, _trial
        with self.assertRaises(FloatingPointError):
            _check_j_stability(_trial(64, 1), np.array([0.3]), sign_j=1.0)

        # Round 2 #9: subnormal step^2 (2e-162) rejected in both afqmc and mala
        with self.assertRaises(ValueError):
            run(1, 0.0, 0.2, 2, 0, 2, 2, 1, 2e-162, method="mala")

        # Round 2 #10 & new_issue #5: bool n rejected & failed validation never strands lockfile
        with tempfile.TemporaryDirectory() as tmp:
            lock_dir = Path(tmp) / "lock_test"
            with self.assertRaises(ValueError):
                run_parallel(
                    n=True, g=1.0, theta=0.4, slices=4, warmup=0, sweeps=2,
                    chains=2, seed=1, step=0.5, method="pcn", checkpoint_dir=lock_dir,
                )
            with self.assertRaises(TypeError):
                run_parallel(
                    n=2, g=None, theta=0.4, slices=4, warmup=0, sweeps=2,
                    chains=2, seed=1, step=0.5, method="pcn", checkpoint_dir=lock_dir,
                )
            self.assertFalse((lock_dir / ".so5_ckpt.lock").exists())

        # Round 2 #15, #17, new_issue #4: bad leading lag skipped; rel_se > max_rel_se rejected; tiny-dt irregular rejected
        from .correlators import _select_fit_window
        win_skip = _select_fit_window(
            np.array([0.1, 0.2, 0.3, 0.4]),
            np.array([-1.0, 4.0, 2.0, 1.0]),
            np.array([0.1, 0.05, 0.05, 0.05]),
            tau_min=0.05, max_rel_se=0.25, min_points=3,
        )
        self.assertEqual(win_skip, [1, 2, 3])
        # Chains with amplitudes [1, 1, 1, 3.4] -> rel_se=0.375 > 0.25 MUST NOT pass max_rel_se=0.25
        win_noisy = _select_fit_window(
            np.array([0.1, 0.2, 0.3]),
            np.array([1.6, 0.8, 0.4]),
            np.array([0.6, 0.3, 0.15]),
            tau_min=0.05, max_rel_se=0.25, min_points=2,
        )
        self.assertEqual(win_noisy, [])
        # Tiny dt irregular integer grid must disable fixed-index differencing
        irreg_steps = [0, 1, 2, 4, 6, 8, 10, 12]
        dt_tiny = 5e-13
        taus_tiny = [d * dt_tiny for d in irreg_steps]
        m2_tiny = {
            "phi_perp": np.ones((4, len(irreg_steps))),
            "singlet_S": np.tile(np.eye(2), (4, len(irreg_steps), 1, 1)),
        }
        s_tiny = summarize_correlators({
            "n": 3, "theta": 12 * dt_tiny, "taus": taus_tiny, "tau_steps": irreg_steps,
            "singlet_labels": ["H_pair", "V2_pair"],
            "means_2pt": m2_tiny,
            "means_1pt_t2": {"singlet_S": np.zeros((4, len(irreg_steps), 2))},
            "means_1pt_t1": {"singlet_S": np.zeros((4, len(irreg_steps), 2))},
        })
        self.assertIsNone(s_tiny["channels"]["singlet_S"]["diff_shift_tau"])

        # Round 2 #22 & #23: unresolved denominator [-1.9, 1, 1, 1] rejected; setflags(write=True) isolated
        ang_unres = np.stack([np.array([-1.9, 1.0, 1.0, 1.0]), np.array([0.2, 0.2, 0.2, 0.2])], axis=-1)[None, :, :]
        res_unres = summarize_angular(ang_unres)
        self.assertEqual(res_unres["correlation_ratio_status"], "unresolved_s0")
        self.assertIsNone(res_unres["correlation_ratio"])
        self.assertIsNone(res_unres["correlation_ratio_se"])

        b1 = spherical_harmonic_bands(3)
        orig_val = float(b1[1][0][1][0])
        v_mut = b1[1][0][1]
        v_mut.setflags(write=True)
        v_mut[:] = 999.0
        self.assertAlmostEqual(float(spherical_harmonic_bands(3)[1][0][1][0]), orig_val, places=14)

        # Round 2 new_issue #2, #28, #30, new_issue #10: window mismatch, ratio SE gate, g=None skip, 1e-160 SVD
        c_win = {
            "n": 6, "g": 1.0, "theta": 5.0, "dt": 0.1,
            "s0": 2.0, "s0_se": 0.01, "s1": 0.5, "s1_se": 0.01,
            "correlation_ratio": 0.75, "correlation_ratio_se": 0.24,
            "correlators": {
                "n_anchors": 1, "min_buffer": 0,
                "channels": {"phi_perp": {"gap": 2.168673, "gap_se": 0.01, "fit_window_taus": [0.1, 0.2], "fit_weights": [0.5, 0.5]}},
            },
        }
        f_win = {
            "n": 6, "g": 1.0, "theta": 5.0, "dt": 0.05,
            "s0": 2.0, "s0_se": 0.01, "s1": 0.5, "s1_se": 0.01,
            "correlation_ratio": 0.75, "correlation_ratio_se": 0.24,
            "correlators": {
                "n_anchors": 1, "min_buffer": 0,
                "channels": {"phi_perp": {"gap": 1.286834, "gap_se": 0.01, "fit_window_taus": [0.7, 0.8], "fit_weights": [0.5, 0.5]}},
            },
        }
        ext_w = richardson_extrapolate_dt(c_win, f_win)
        self.assertEqual(ext_w["gaps"]["phi_perp"]["status"], "window_mismatch")
        self.assertIsNone(ext_w["gaps"]["phi_perp"]["value"])
        self.assertEqual(ext_w["observables"]["correlation_ratio"]["status"], "insufficient_snr")
        self.assertAlmostEqual(ext_w["observables"]["s0"]["value"], 2.0, places=12)

        scan_none_g = {
            "16": [{"g": None, "r_iso": 0.5, "r_iso_se": 0.01}, {"g": 0.0, "r_iso": 0.0, "r_iso_se": 0.01}, {"g": 1.0, "r_iso": 1.0, "r_iso_se": 0.01}],
            "24": [{"g": 0.0, "r_iso": 0.2, "r_iso_se": 0.01}, {"g": 1.0, "r_iso": 0.8, "r_iso_se": 0.01}],
        }
        cr_ng = estimate_crossings(scan_none_g, deg=1, n_boot=0)
        self.assertEqual(cr_ng[0]["status"], "ok")
        self.assertAlmostEqual(cr_ng[0]["g_c"], 0.5, places=12)

        drift_tiny = fit_scaling_drift([4.0, 8.0], [1.0, 2.0], [1e-160, 1e-160])
        self.assertGreater(drift_tiny["models"]["inv_N"]["extrapolated_se"], 0.0)
        rows_tiny = [
            {"qmc": {"dt": 0.1, "energy": 1.1, "energy_se": 1e-160}, "ed": {"energy": 1.0}},
            {"qmc": {"dt": 0.05, "energy": 1.05, "energy_se": 1e-160}, "ed": {"energy": 1.0}},
        ]
        ll_tiny = linear_limit(rows_tiny, "energy")
        self.assertGreater(ll_tiny["intercept_se"], 0.0)

        # Round 2 #37: tiny equal weights 1e-200 yield Kish ESS fraction == 1.0
        ms_tiny = _measurement_summary(np.ones((4, 2, 2)), weights=np.full((4, 2), 1e-200))
        self.assertAlmostEqual(ms_tiny["reweight_ess_fraction"], 1.0, places=12)

        # Round 2 new_issue #3 & Round 3 O(1) pending memory: coarsened tau_int keeps O(1) pending
        from .parallel import _append_tau_history, _compute_tau_int_blocks
        rng_wn = np.random.default_rng(12345)
        wn = rng_wn.normal(size=(256, 8))
        hw, hwdy, pu, pudy, pcnt, bsz = None, None, None, None, 0, 2
        for t in range(256):
            hw, hwdy, pu, pudy, pcnt, bsz = _append_tau_history(
                hw, hwdy, pu, pudy, pcnt, bsz, np.ones((1, 8)), wn[t:t + 1, :, None]
            )
        self.assertEqual(hw.shape, (128, 8))
        self.assertEqual(pcnt, 0)
        self.assertEqual(pu.shape, (8,))
        tau_wn, n_val = _compute_tau_int_blocks(hwdy[:, :, 0], bin_size=2, raw_var_per_chain=wn.var(axis=0, ddof=1))
        self.assertEqual(n_val, 8)
        self.assertGreater(tau_wn, 0.5)
        self.assertLess(tau_wn, 1.5)
        # Verify O(1) pending state even with max_rows=2 and 1023 singleton appends
        hw2, hwdy2, pu2, pudy2, pcnt2, bsz2 = None, None, None, None, 0, 1
        for _ in range(1023):
            hw2, hwdy2, pu2, pudy2, pcnt2, bsz2 = _append_tau_history(
                hw2, hwdy2, pu2, pudy2, pcnt2, bsz2, np.ones((1, 2)), np.ones((1, 2, 2)), max_rows=2
            )
        self.assertLessEqual(hw2.shape[0], 2)
        self.assertEqual(pu2.shape, (2,))
        self.assertEqual(hw2.shape[0] * bsz2 + pcnt2, 1023)

        # Round 2 new_issue #9 & Round 3: negative g allowed; theta=1e12, tau=0, pair=(0, 0.5) rejected
        ed_neg = exact_correlators(1, -1.0, 0.0, [0.0])
        self.assertTrue(np.isfinite(ed_neg["energy"]))
        with self.assertRaises(ValueError):
            exact_correlators(1, 1.0, 1e-10, [0.0], time_pairs_by_tau=[[(0.0, 1e-10)]])
        with self.assertRaises(ValueError):
            exact_correlators(1, 1.0, 1e12, [0.0], time_pairs_by_tau=[[(0.0, 0.5)]])

        # Round 3 regressions:
        # (a) Cancellation-free distinct-chain VEV product on [2**54, 1, 1] and [1, 1e-20, 1e-20]
        big_a = np.array([float(2 ** 54), 1.0, 1.0])
        s_big = summarize_correlators({
            "n": 2, "theta": 0.4, "slices": 4, "dt": 0.1,
            "taus": [0.0, 0.2], "tau_steps": [0, 2],
            "unique_times": [1, 2, 3], "step_map": {0: [(2, 2)], 2: [(1, 3)]},
            "singlet_labels": ["H_pair"],
            "means_2pt": {"phi_para": np.zeros((3, 2)), "singlet_S": np.zeros((3, 2, 1, 1))},
            "means_1pt_by_time": {
                "phi_para": np.repeat(big_a[:, None], 3, axis=1),
                "singlet_S": np.repeat(big_a[:, None, None], 3, axis=1),
            },
        })
        expected_prod = (4.0 * float(2 ** 54) + 2.0) / 6.0
        self.assertAlmostEqual(-s_big["channels"]["phi_para"]["C"][0] / expected_prod, 1.0, places=14)
        self.assertEqual(s_big["connected_vev_mode"], "cross_chain_unbiased")

        s_skew = summarize_correlators({
            "n": 2, "theta": 0.4, "slices": 4, "dt": 0.1,
            "taus": [0.0, 0.2], "tau_steps": [0, 2],
            "unique_times": [1, 2, 3], "step_map": {0: [(2, 2)], 2: [(1, 3)]},
            "singlet_labels": ["H_pair"],
            "chain_weights": np.array([1.0, 1e-20, 1e-20]),
            "means_2pt": {"phi_para": np.zeros((3, 2)), "singlet_S": np.zeros((3, 2, 1, 1))},
            "means_1pt_by_time": {
                "phi_para": np.ones((3, 3)) * 3.0,
                "singlet_S": np.ones((3, 3, 1)) * 3.0,
            },
        })
        self.assertAlmostEqual(-s_skew["channels"]["phi_para"]["C"][0], 9.0, places=12)
        self.assertEqual(s_skew["connected_vev_mode"], "cross_chain_weighted_ratio")

        # (b) Richardson rejects fit_weights mismatch, missing provenance, isolates n_anchors, allows s1=0+/-0
        r_wt1 = {
            "n": 1, "g": 1.0, "theta": 1.0, "dt": 0.1,
            "energy": 1.0, "energy_se": 0.01, "s1": 0.0, "s1_se": 0.0,
            "correlators": {
                "n_anchors": 1, "min_buffer": 0,
                "channels": {
                    "phi_perp": {"gap": 1.917, "gap_se": 0.01, "fit_window_taus": [0.1, 0.3, 0.5], "fit_weights": [25, 1, 1]},
                },
                "self_calibrated": {"alpha_qmc": 0.5, "alpha_qmc_se": 0.01, "dimensions": {"singlet_V2_diff": {"Delta": 1.0, "Delta_se": 0.01}}},
            },
        }
        r_wt2 = {
            "n": 1, "g": 1.0, "theta": 1.0, "dt": 0.05,
            "energy": 1.0, "energy_se": 0.01, "s1": 0.0, "s1_se": 0.0,
            "correlators": {
                "n_anchors": 1, "min_buffer": 0,
                "channels": {
                    "phi_perp": {"gap": 1.847, "gap_se": 0.01, "fit_window_taus": [0.1, 0.3, 0.5], "fit_weights": [1, 1, 25]},
                },
                "self_calibrated": {"alpha_qmc": 0.5, "alpha_qmc_se": 0.01, "dimensions": {"singlet_V2_diff": {"Delta": 1.0, "Delta_se": 0.01}}},
            },
        }
        ext_wt = richardson_extrapolate_dt(r_wt1, r_wt2)
        self.assertEqual(ext_wt["gaps"]["phi_perp"]["status"], "fit_weights_mismatch")
        self.assertEqual(ext_wt["observables"]["alpha_qmc"]["status"], "missing_provenance")
        self.assertEqual(ext_wt["dimensions"]["singlet_V2_diff"]["status"], "missing_provenance")
        self.assertEqual(ext_wt["observables"]["s1"]["status"], "ok")
        self.assertEqual(ext_wt["observables"]["s1"]["value"], 0.0)

        # (c) Mixed extreme SEs in fit_scaling_drift & subnormal weights in _measurement_summary
        drift_mix = fit_scaling_drift([2.0, 4.0, 8.0, 16.0], [0.0] * 4, [1e-170, 1e-170, 1.0, 1.0])
        self.assertAlmostEqual(
            drift_mix["models"]["inv_N"]["extrapolated_se"] / (np.sqrt(5.0) * 1e-170), 1.0, places=6
        )
        sub_w = np.full((3, 2), np.nextafter(0.0, 1.0))
        ms_sub = _measurement_summary(np.full((3, 2, 2), 0.25), weights=sub_w)
        self.assertAlmostEqual(ms_sub["energy"], 0.25, places=12)

        # (d) Keyword call summarize_angular(samples=...), inconsistent tau_steps/taus rejected, double root = 1
        self.assertEqual(summarize_angular(samples=np.ones((1, 2, 2)))["correlation_ratio_status"], "ok")
        with self.assertRaises(ValueError):
            summarize_correlators({
                "n": 2, "theta": 0.4, "taus": [0.0, 0.1, 0.2, 0.4], "tau_steps": [0, 1, 2, 3],
                "singlet_labels": ["H_pair"],
                "means_2pt": {"phi_perp": np.ones((3, 4))},
            })
        from .critical_analysis import _find_poly_crossing
        root_dbl, n_dbl = _find_poly_crossing([0.25, -1.0, 1.0], [0.0, 0.0, 0.0], 0.0, 1.0, return_count=True)
        self.assertEqual(n_dbl, 1)
        self.assertAlmostEqual(root_dbl, 0.5, places=6)

        # Round 2 #43: CLI rejects preset-unsupported flags, --workers 0, and negative --tau-max
        for bad_args in (
            ["--group", "n2", "--workers", "2"],
            ["--workers", "0"],
            ["--correlators", "--tau-max", "-1.0"],
        ):
            proc = subprocess.run(
                [sys.executable, "-m", "so5_sphere_qmc"] + bad_args,
                capture_output=True, text=True,
            )
            self.assertNotEqual(proc.returncode, 0)

    def test_round4_audit_counterexamples(self):
        from .afqmc import _measurement_summary
        from ._xfloat import (
            batch_chain_moments,
            chain_resid_norms,
            combine_chain_moments,
            xf_add,
            xf_div,
            xf_hypot,
            xf_mul,
            xf_to_float,
        )
        from .critical_analysis import _find_poly_crossing, _weights_match

        # R4-1: resuming bridge_weight=1e100 with nextafter(1e100, inf) MUST raise ValueError
        with tempfile.TemporaryDirectory() as tmp:
            ckpt_r41 = Path(tmp) / "ckpt_r41"
            run_parallel(
                n=1, g=0.0, theta=0.2, slices=2, warmup=0, sweeps=2,
                chains=2, seed=11, step=0.5, method="pcn", backend="banded",
                workers=1, batch_sweeps=2, checkpoint_dir=ckpt_r41, resume=False,
                auto_tune_step=False, bridge_weight=1e100, bridge_theta0=0.9,
            )
            with self.assertRaises(ValueError):
                run_parallel(
                    n=1, g=0.0, theta=0.2, slices=2, warmup=0, sweeps=4,
                    chains=2, seed=11, step=0.5, method="pcn", backend="banded",
                    workers=1, batch_sweeps=2, checkpoint_dir=ckpt_r41, resume=True,
                    auto_tune_step=False, bridge_weight=float(np.nextafter(1e100, np.inf)),
                    bridge_theta0=0.9,
                )

            # #33: halving acc_su2_m in a completed checkpoint MUST be rejected (no Kish fraction=4)
            ckpt_file = ckpt_r41 / "chunk_0000.npz"
            with np.load(ckpt_file, allow_pickle=False) as d_in:
                tampered = {k: d_in[k] for k in d_in.files}
            # Halving sU2 shifts exp2 down by 1 while keeping canonical mantissa
            tampered["acc_su2_e"] = tampered["acc_su2_e"] - 1
            np.savez(ckpt_file, **tampered)
            with self.assertRaises(ValueError):
                run_parallel(
                    n=1, g=0.0, theta=0.2, slices=2, warmup=0, sweeps=2,
                    chains=2, seed=11, step=0.5, method="pcn", backend="banded",
                    workers=1, batch_sweeps=2, checkpoint_dir=ckpt_r41, resume=True,
                    auto_tune_step=False, bridge_weight=1e100, bridge_theta0=0.9,
                )

        # R4-2 & #13: [1, 1e-200, 1e-200] LOO distinct-chain VEV does NOT underflow; equal explicit weights != unbiased
        s_r42 = summarize_correlators({
            "n": 2, "theta": 0.4, "slices": 4, "dt": 0.1,
            "taus": [0.0, 0.2], "tau_steps": [0, 2],
            "unique_times": [1, 2, 3], "step_map": {0: [(2, 2)], 2: [(1, 3)]},
            "singlet_labels": ["H_pair"],
            "chain_weights": np.array([1.0, 1e-200, 1e-200]),
            "means_2pt": {"phi_para": np.zeros((3, 2)), "singlet_S": np.zeros((3, 2, 1, 1))},
            "means_1pt_by_time": {
                "phi_para": np.ones((3, 3)),
                "singlet_S": np.ones((3, 3, 1)),
            },
        })
        self.assertAlmostEqual(-s_r42["channels"]["phi_para"]["C"][0], 1.0, places=14)
        self.assertEqual(s_r42["channels"]["phi_para"]["C_se"][0], 0.0)
        # Explicit chain_weights=[1,1,1] without deterministic_weights=True -> weighted_ratio
        s_eq_exp = summarize_correlators({
            "n": 2, "theta": 0.4, "slices": 4, "dt": 0.1,
            "taus": [0.0, 0.2], "tau_steps": [0, 2],
            "unique_times": [1, 2, 3], "step_map": {0: [(2, 2)], 2: [(1, 3)]},
            "singlet_labels": ["H_pair"],
            "chain_weights": np.array([1.0, 1.0, 1.0]),
            "means_2pt": {"phi_para": np.zeros((3, 2)), "singlet_S": np.zeros((3, 2, 1, 1))},
            "means_1pt_by_time": {
                "phi_para": np.ones((3, 3)),
                "singlet_S": np.ones((3, 3, 1)),
            },
        })
        self.assertEqual(s_eq_exp["connected_vev_mode"], "cross_chain_weighted_ratio")

        # R4-3: w=[1e-200, 1e160, 1e160], y=[1e300, 0, 0] -> exact mean 5e-61 and chain 0 unmasked
        ms_r43 = _measurement_summary(
            np.array([[[1e300, 0.0], [0.0, 0.0], [0.0, 0.0]]]),
            weights=np.array([[1e-200, 1e160, 1e160]]),
        )
        self.assertAlmostEqual(ms_r43["energy"] / 5e-61, 1.0, places=12)
        self.assertAlmostEqual(ms_r43["energy_chain_means"][0] / 1e300, 1.0, places=12)

        # R4-4: w=[1e-200, 1e-200, 1, 1], y=[1e150, 1e150, 0, 0] -> exact pooled resid_sq = 8e-100
        cs_r44 = [
            batch_chain_moments([1e-200, 1e-200], [1e150, 1e150]),
            batch_chain_moments([1e-200, 1e-200], [1e150, 1e150]),
            batch_chain_moments([1.0, 1.0], [0.0, 0.0]),
            batch_chain_moments([1.0, 1.0], [0.0, 0.0]),
        ]
        tw = (0.0, 0)
        twy = (0.0, 0)
        for st in cs_r44:
            tw = xf_add(tw, st["W"])
            twy = xf_add(twy, st["WY"])
        mp = xf_div(twy, tw)
        rn = (0.0, 0)
        for st in cs_r44:
            rn = xf_hypot(rn, chain_resid_norms(st, mp)[0])
        self.assertAlmostEqual(xf_to_float(xf_mul(rn, rn)) / 8e-100, 1.0, places=12)

        # R4-5: singleton (1e-200, 1e308) + (1, 0) -> resid_sq = 2e216 (no NaN); equal 1e-150 +/-1e160 + (1,0) -> 2e20
        cb_5a = combine_chain_moments(batch_chain_moments([1e-200], [1e308]), batch_chain_moments([1.0], [0.0]))
        rn_5a = chain_resid_norms(cb_5a, xf_div(cb_5a["WY"], cb_5a["W"]))[0]
        self.assertAlmostEqual(xf_to_float(xf_mul(rn_5a, rn_5a)) / 2e216, 1.0, places=12)
        cb_5b = combine_chain_moments(
            batch_chain_moments([1e-150, 1e-150], [1e160, -1e160]), batch_chain_moments([1.0], [0.0])
        )
        rn_5b = chain_resid_norms(cb_5b, xf_div(cb_5b["WY"], cb_5b["W"]))[0]
        self.assertAlmostEqual(xf_to_float(xf_mul(rn_5b, rn_5b)) / 2e20, 1.0, places=12)

        # R4-6: alternating u=0.5, 1, y_pm = +/- (3*2^40 + s_t)/u -> exact within-chain variance ~ 1
        n_sw = 256
        u_alt = np.where(np.arange(n_sw) % 2 == 0, 0.5, 1.0)
        s_blk = np.where((np.arange(n_sw) // 16) % 2 == 0, 1.0, -1.0)
        y_p = (3.0 * (2.0 ** 40) + s_blk) / u_alt
        st_p = combine_chain_moments(batch_chain_moments(u_alt[:128], y_p[:128]), batch_chain_moments(u_alt[128:], y_p[128:]))
        wi_p = chain_resid_norms(st_p, (0.0, 0))[1]
        var_p = xf_to_float(xf_mul(wi_p, wi_p)) / (n_sw - 1)
        self.assertAlmostEqual(var_p, n_sw / (n_sw - 1), places=12)

        # R4-7: ED accepts valid QMC pair (49999*dt, 50000*dt) at dt=1e-5, theta=1.0
        dt_r47 = 1e-5
        ed_r47 = exact_correlators(
            1, 1.0, 1.0, [dt_r47],
            time_pairs_by_tau=[[(49999 * dt_r47, 50000 * dt_r47)]],
        )
        self.assertTrue(np.isfinite(ed_r47["energy"]))

        # R4-8 & R4-9: narrow scan [0, 1e-6] keeps 2e-7 and 8e-7 distinct; Voronoi+slope tracks branch cleanly
        r_narrow, n_narrow = _find_poly_crossing(
            [1.6e-13, -1e-6, 1.0], [0.0, 0.0, 0.0], 0.0, 1e-6, return_count=True
        )
        self.assertEqual(n_narrow, 2)
        self.assertIn(round(r_narrow * 1e7), (2, 8))

        # R4-10: SVD prefactor never overflows representable SE (7e307 in linear_limit, 5.5e307 in fit_scaling_drift)
        rows_hi = [
            {"qmc": {"dt": 1.0, "energy": 0.0, "energy_se": 7e307}, "ed": {"energy": 0.0}},
            {"qmc": {"dt": 2.0, "energy": 0.0, "energy_se": 7e307}, "ed": {"energy": 0.0}},
        ]
        ll_hi = linear_limit(rows_hi, "energy")
        self.assertTrue(np.isfinite(ll_hi["intercept_se"]))
        self.assertAlmostEqual(ll_hi["intercept_se"] / (np.sqrt(5.0) * 7e307), 1.0, places=12)
        dr_hi = fit_scaling_drift([1.0, 2.0], [0.0, 0.0], [5.5e307, 5.5e307])
        self.assertTrue(np.isfinite(dr_hi["models"]["inv_N"]["extrapolated_se"]))

        # R4-13 & Round 2 #2 / #27: [1.7e308, 1e308] vs reversed rejected; two records omitting fit_weights rejected
        self.assertFalse(_weights_match([1.7e308, 1e308], [1e308, 1.7e308], 2))
        self.assertFalse(_weights_match(None, None, 3))
        r_leg1 = {
            "n": 6, "g": 1.0, "theta": 5.0, "dt": 0.1,
            "correlators": {
                "n_anchors": 1, "min_buffer": 0,
                "channels": {"phi_perp": {"gap": 1.917336, "gap_se": 0.01, "fit_window_taus": [0.1, 0.3, 0.5]}},
            },
        }
        r_leg2 = {
            "n": 6, "g": 1.0, "theta": 5.0, "dt": 0.05,
            "correlators": {
                "n_anchors": 1, "min_buffer": 0,
                "channels": {"phi_perp": {"gap": 1.847374, "gap_se": 0.01, "fit_window_taus": [0.1, 0.3, 0.5]}},
            },
        }
        ext_leg = richardson_extrapolate_dt(r_leg1, r_leg2)
        self.assertEqual(ext_leg["gaps"]["phi_perp"]["status"], "fit_weights_mismatch")

        # Round 3 #9: unequal physical shifts with consecutive tau_steps=[0,1,2,3] rejected
        with self.assertRaises(ValueError):
            summarize_correlators({
                "n": 2, "theta": 2.0,
                "taus": [1.0, 1.0 + 1e-10, 1.0 + 2e-10, 1.0 + 6e-10],
                "tau_steps": [0, 1, 2, 3],
                "singlet_labels": ["H_pair"],
                "means_2pt": {"phi_perp": np.ones((3, 4))},
            })

        # Correlator accumulator extreme weight 3 * 7e307 must NOT overflow
        from .correlators import CorrelatorAccumulator
        acc_hi = CorrelatorAccumulator(1, 0.0, 4, 0.1, [0, 2], n_anchors=1)
        layers_hi = np.broadcast_to(np.eye(2, dtype=complex), (4, 3, 2, 2)).copy()
        for _ in range(3):
            acc_hi.accumulate(layers_hi, weights=np.full(3, 7e307))
        exp_hi = acc_hi.export_chain_means()
        self.assertTrue(np.all(np.isfinite(exp_hi["means_2pt"]["phi_perp"])))
        s_hi_corr = summarize_correlators(exp_hi)
        self.assertTrue(np.all(np.isfinite(s_hi_corr["channels"]["phi_perp"]["C"])))


if __name__ == "__main__":
    unittest.main()
