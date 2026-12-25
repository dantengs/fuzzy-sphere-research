"""Deterministic and stochastic validation suite for ising_sphere_v2."""

import ast
from pathlib import Path
import unittest
import numpy as np
from numpy.testing import assert_allclose
from scipy.linalg import expm

from dqcp_v2 import stabilization as dqcp_stab
from ising_sphere_v2 import (
    CenteredDensityPropagator,
    JointLayerMALASampler,
    JointLayerSlicePCNSampler,
    SphericalIsingModel,
    cross_cut_diagnostics,
    gaunt_vertices_reference,
    measure_midpoint,
    midpoint_green_and_phase,
    run_ising_chains,
    verify_path_high_precision,
)
from ising_sphere_v2 import ed
from ising_sphere_v2.observables import measure_midpoint_via_dqcp_v2


class IndependenceAndFreezeTests(unittest.TestCase):
    def test_no_import_of_frozen_v1_packages(self):
        forbidden = {"so5_sphere_qmc", "cpp_cpu", "cuda_gpu", "cluster", "scripts"}
        pkg_root = Path(__file__).resolve().parents[1]
        for path in pkg_root.rglob("*.py"):
            tree = ast.parse(path.read_text(encoding="utf8"), filename=str(path))
            for node in ast.walk(tree):
                names = (
                    [alias.name for alias in node.names]
                    if isinstance(node, ast.Import)
                    else [node.module or ""]
                    if isinstance(node, ast.ImportFrom) and node.level == 0
                    else []
                )
                for name in names:
                    self.assertNotIn(name.split(".")[0], forbidden, f"{path}:{node.lineno}")


class ModelAndPropagatorTests(unittest.TestCase):
    def test_quadrature_matches_gaunt_wigner_3j_and_gamma_relations(self):
        for n_cut in (1, 2, 3):
            model = SphericalIsingModel(n_cut)
            t_ref, a_ref, q_labels = gaunt_vertices_reference(n_cut)
            t_quad, a_quad = model.full_vertices()
            self.assertEqual(q_labels, model.q_labels)
            assert_allclose(t_quad, t_ref, atol=1e-14, rtol=1e-14)
            assert_allclose(a_quad, a_ref, atol=1e-14, rtol=1e-14)

            gamma = np.block([
                [np.zeros((model.n0, model.n0)), np.eye(model.n0)],
                [np.eye(model.n0), np.zeros((model.n0, model.n0))],
            ])
            for q in range(model.n_channels):
                assert_allclose(t_quad[q], gamma @ a_quad[q], atol=1e-14)
                assert_allclose(t_quad[q], a_quad[q] @ gamma, atol=1e-14)
                if q > 0:
                    self.assertLess(abs(np.trace(t_quad[q])), 1e-14)

    def test_half_block_j_duality_propagator_and_force(self):
        rng = np.random.default_rng(2026)
        for n_cut in (1, 2, 3):
            prop = CenteredDensityPropagator(n_cut, g=15.1, dt=0.07)
            x = rng.standard_normal(prop.n_fields)
            b_fast = prop.layer(x)
            b_ref = prop.layer_reference_expm(x)
            assert_allclose(b_fast, b_ref, atol=1e-14, rtol=1e-14)

            # Force formula vs explicit dense trace Eq. (S26)
            r_right = rng.standard_normal((prop.dim, prop.n0)) + 1j * rng.standard_normal((prop.dim, prop.n0))
            l_left = rng.standard_normal((prop.dim, prop.n0)) + 1j * rng.standard_normal((prop.dim, prop.n0))
            y_right = b_fast @ r_right
            ov = l_left.conj().T @ y_right
            z_right = np.linalg.solve(ov.T, y_right.T).T
            f_fast = prop.determinant_drift_from_factors(z_right, l_left)

            rho_t = z_right @ l_left.conj().T
            rt = prop.dk_inv[:, None] * rho_t * prop.dk[None, :]
            t_full, _ = prop.model.full_vertices()
            f_ref = np.array(
                [-prop.alpha * np.trace(t_full[q] @ rt).imag for q in range(1, prop.model.n_channels)]
            )
            assert_allclose(f_fast, f_ref, atol=1e-13, rtol=1e-13)


class ExactDiagonalizationAndWickTests(unittest.TestCase):
    def test_paper_fig_s1_exact_ed_benchmark_and_fierz_identity(self):
        # Free-sea check at Theta = 0: S_0 = N_0 / (4*pi), Z_k = 1
        free = ed.exact_projected_observables(2, g=15.1, theta=0.0)
        self.assertAlmostEqual(free["S0"], 6.0 / (4.0 * np.pi), places=13)
        assert_allclose(free["Z_k"], np.ones(2), atol=1e-13)

        # Paper Fig. S1 exact benchmark: N_0 = 6 (n_cut = 2), g = 15.1, t_proj = 0.6
        res = ed.exact_projected_observables(2, g=15.1, t_proj=0.6)
        self.assertLess(res["fierz_max_diff"], 1e-13)
        self.assertAlmostEqual(res["energy"], res["energy_dens"], places=12)
        self.assertAlmostEqual(round(res["energy"], 6), -10.021432, places=6)
        self.assertAlmostEqual(round(res["S0"], 6), 0.849332, places=6)

    def test_fixed_path_fock_lift_dqcp_v2_and_50_digit_precision(self):
        rng = np.random.default_rng(137)
        n_cut = 2
        g = 15.1
        slices = 6
        dt = 0.08
        prop = CenteredDensityPropagator(n_cut, g=g, dt=dt)
        sys = ed.build_ed_system(n_cut, g)
        fields = rng.standard_normal((slices, prop.n_fields))
        layers = [prop.layer(fields[t]) for t in range(slices)]

        # 1. Cross-cut invariance across all cuts 0..slices
        greens, logabs, phases, diag = cross_cut_diagnostics(layers, prop.model.trial)
        self.assertLess(diag.max_cut_logabs_spread, 1e-12)
        self.assertLess(diag.max_cut_phase_spread, 1e-12)

        # 2. Cross-validate midpoint density matrix against dqcp_v2.stabilization.stabilized_cut_greens
        layers_batched = np.asarray(layers)[:, None, :, :]
        trial_batched = prop.model.trial[None, :, :]
        dqcp_greens, _ = dqcp_stab.stabilized_cut_greens(layers_batched, trial_batched)
        mid = slices // 2
        assert_allclose(greens[mid], dqcp_greens[mid, 0], atol=1e-13, rtol=1e-13)

        # 3. Cross-validate Wick contractions against dqcp_v2.correlators and full 924-dim Fock space
        obs_fast = measure_midpoint(prop.model, greens[mid], g, check_density_energy=True)
        obs_dqcp = measure_midpoint_via_dqcp_v2(prop.model, greens[mid], g)
        self.assertLess(abs(obs_fast["energy"] - obs_dqcp["energy"]), 1e-12)
        assert_allclose(obs_fast["S_ell"], obs_dqcp["S_ell"], atol=1e-13, rtol=1e-13)
        assert_allclose(obs_fast["Z_k"], obs_dqcp["Z_k"], atol=1e-13, rtol=1e-13)

        # Exact Fock-space lift check on n_cut = 1 (dim_mb = 6) and midpoint on n_cut = 2 (dim_mb = 924)
        psi_r = sys["trial_vector"].copy()
        for t in range(mid):
            psi_r = ed.fock_lift_one_body(sys["basis"], layers[t]) @ psi_r
        psi_l = sys["trial_vector"].copy()
        for t in range(slices - 1, mid - 1, -1):
            psi_l = ed.fock_lift_one_body(sys["basis"], layers[t].conj().T) @ psi_l

        ov_mb = complex(np.vdot(psi_l, psi_r))
        det_slater = np.exp(logabs[mid]) * phases[mid]
        assert_allclose(det_slater, ov_mb, rtol=1e-12, atol=1e-12)

        e_mb = complex(np.vdot(psi_l, sys["H_mass"] @ psi_r) / ov_mb)
        s0_mb = complex(np.vdot(psi_l, (sys["Q_ops"][0] @ sys["Q_ops"][0]) @ psi_r) / ov_mb)
        self.assertLess(abs(obs_fast["energy"] - e_mb), 1e-11)
        self.assertLess(abs(obs_fast["S_ell"][0] - s0_mb), 1e-12)

        # 4. 50-digit Decimal high-precision check
        hp = verify_path_high_precision(layers, prop.model.trial, precision_digits=50)
        self.assertLess(hp["max_abs_rho_diff"], 1e-12)
        self.assertLess(hp["abs_log_weight_diff"], 1e-12)
        self.assertLess(hp["abs_phase_diff"], 1e-12)

    def test_joint_layer_local_discretization_is_second_order_in_dt(self):
        # Verify SM Sec. C claim: noncommuting density modes in exp(i W_t) yield local O(dt^2) error.
        # At n_cut = 1 (N0 = 2, 15 active fields), use fixed deterministic Quasi-Monte-Carlo /
        # antithetic normal draws or exact 4th-moment expansion check:
        # E[exp(i sqrt(dt u0) sum_q x_q P_q)] = I - (dt u0 / 2) sum_q P_q^2 + (dt u0)^2 / 8 E[(sum_q x_q P_q)^4]
        # vs exp(-(dt u0 / 2) sum_q P_q^2) = I - (dt u0 / 2) sum_q P_q^2 + (dt u0)^2 / 8 (sum_q P_q^2)^2.
        # Because [P_q, P_{q'}] != 0, E[(sum_q x_q P_q)^4] = sum_q 3 P_q^4 + sum_{q!=q'} (P_q^2 P_{q'}^2 + P_q P_{q'} P_q P_{q'} + P_q P_{q'}^2 P_q)
        # != 3 (sum_q P_q^2)^2 / 3 ... wait: (sum_q P_q^2)^2 = sum_q P_q^4 + sum_{q!=q'} P_q^2 P_{q'}^2,
        # whereas (1/3) E[(sum x_q P_q)^4] = sum_q P_q^4 + (1/3) sum_{q!=q'} (P_q^2 P_{q'}^2 + P_q P_{q'} P_q P_{q'} + P_q P_{q'}^2 P_q)!
        sys = ed.build_ed_system(1, g=12.0)
        p_ops = sys["P_bar_ops"][1:]
        sum_p2 = sum(p @ p for p in p_ops)
        exact_fourth = 3.0 * (sum_p2 @ sum_p2)
        hs_fourth = sum(3.0 * (p @ p @ p @ p) for p in p_ops)
        for i, pa in enumerate(p_ops):
            for j, pb in enumerate(p_ops):
                if i != j:
                    hs_fourth += (pa @ pa @ pb @ pb) + (pa @ pb @ pa @ pb) + (pa @ pb @ pb @ pa)
        comm_mismatch = np.linalg.norm(hs_fourth - exact_fourth)
        self.assertGreater(comm_mismatch, 1e-2)


class SamplerAndParallelTests(unittest.TestCase):
    def test_process_count_invariance_and_mala_vs_slice_pcn_agreement(self):
        # 1. Process-count bitwise/numerical invariance
        r1 = run_ising_chains(
            n_cut=1, g=10.0, slices=4, dt=0.1, chain_ids=(0, 1, 2, 3),
            root_seed=99, task_id="test_inv", warmup_pairs=15, measurements=25,
            sampler="mala", processes=1, check_density_energy=True,
        )
        r2 = run_ising_chains(
            n_cut=1, g=10.0, slices=4, dt=0.1, chain_ids=(0, 1, 2, 3),
            root_seed=99, task_id="test_inv", warmup_pairs=15, measurements=25,
            sampler="mala", processes=2, check_density_energy=True,
        )
        assert_allclose(r1["summary"]["central"]["energy"], r2["summary"]["central"]["energy"], atol=1e-13)
        assert_allclose(r1["summary"]["central"]["S_ell"], r2["summary"]["central"]["S_ell"], atol=1e-13)
        self.assertLess(r1["max_fierz_diff"], 1e-12)

        # 2. MALA and SlicePCN sample the exact same finite-dt distribution at n_cut=1
        m_res = run_ising_chains(
            n_cut=1, g=12.0, slices=6, dt=0.05, chain_ids=range(8),
            root_seed=314, task_id="cmp_mala", warmup_pairs=80, measurements=200,
            sampler="mala", processes=1,
        )
        p_res = run_ising_chains(
            n_cut=1, g=12.0, slices=6, dt=0.05, chain_ids=range(8),
            root_seed=271, task_id="cmp_pcn", warmup_pairs=80, measurements=200,
            sampler="slice_pcn", processes=1,
        )
        for key in ("energy", "S0", "Z1"):
            diff = abs(m_res["summary"]["central"][key] - p_res["summary"]["central"][key])
            comb_se = np.hypot(m_res["summary"]["se"][key], p_res["summary"]["se"][key])
            self.assertLess(diff, 3.5 * comb_se + 1e-3, f"mismatch in {key}: diff={diff}, se={comb_se}")

    def test_audit_regression_fixes_realspace_se_and_selection_rules(self):
        """Regression test for real-space angle-averaged jackknife SE, per-angle masking, and selection rules."""
        from ising_sphere_v2.scaling import fit_mass_ratio_collapse, fit_realspace_eta_phi_angles

        # 1. Selection rules: no unused csr_real_T attribute and exact agreement with analytic 3j vertices
        m3 = SphericalIsingModel(3)
        self.assertFalse(hasattr(m3, "csr_real_T"))
        self.assertFalse(hasattr(m3, "csr_imag_T"))

        # 2. Real-space angle-averaged jackknife SE satisfies Minkowski inequality
        #    (SE of angle-averaged estimator <= average of pointwise SEs) and survives negative edge angles
        runs = []
        for idx, n_cut in enumerate((1, 2, 3)):
            r = run_ising_chains(
                n_cut=n_cut,
                g=12.0,
                slices=4,
                dt=0.08,
                chain_ids=(0, 1, 2, 3, 4, 5),
                root_seed=500 + idx,
                task_id=f"rs_reg_{n_cut}",
                warmup_pairs=10,
                measurements=18,
                sampler="mala",
                processes=1,
            )
            self.assertIn("autocorr_S0_unsigned", r)
            self.assertIn("autocorr_phase", r)
            self.assertTrue(np.isfinite(r["drift_B3_minus_B2_S0_z"]))
            runs.append(r)

        rs = fit_realspace_eta_phi_angles(runs, n0_min_list=(2,), theta_deg_grid=np.linspace(5.0, 355.0, 37))
        entry = rs[2]
        self.assertTrue(np.isfinite(entry["mean_90_270"]))
        self.assertTrue(np.isfinite(entry["mean_90_270_se"]))
        self.assertGreater(entry["mean_90_270_se"], 0.0)
        self.assertLessEqual(entry["mean_90_270_se"], entry["mean_90_270_se_pointwise_avg"] + 1e-12)

        # Inject a negative correlator value at theta=5 deg in one LOO replicate by strongly perturbing S_1
        # and confirm valid interior angles [90, 270] STILL retain full nonzero jackknife variance!
        runs_edge = [dict(r) for r in runs]
        loo_copy = [dict(x) for x in runs[0]["summary"]["loo"]]
        bad_s = np.array(loo_copy[0]["S_ell"], copy=True)
        bad_s[1] = -5.0 * abs(bad_s[0])
        loo_copy[0]["S_ell"] = bad_s
        runs_edge[0]["summary"] = {**runs[0]["summary"], "loo": loo_copy}
        rs_edge = fit_realspace_eta_phi_angles(
            runs_edge, n0_min_list=(2,), theta_deg_grid=np.linspace(5.0, 355.0, 37)
        )[2]
        self.assertTrue(np.isfinite(rs_edge["mean_90_270_se"]))
        self.assertGreater(rs_edge["mean_90_270_se"], 0.0)

        # 3. Smooth fixed-fraction spline collapse converges deterministically
        synth_pts = []
        for n0 in (20, 42, 72, 110):
            rad = np.sqrt(n0 / 2.0)
            for g_val in (13.0, 14.5, 15.0, 15.5, 17.0):
                x = (g_val - 15.05) * (rad ** 1.22)
                y = 0.45 + 0.08 * np.tanh(0.15 * x)
                synth_pts.append({"N0": n0, "g": g_val, "r_mass": float(y), "r_mass_se": 0.004})
        col = fit_mass_ratio_collapse(synth_pts, n_internal_knots=4)
        self.assertAlmostEqual(col["g_c"], 15.05, delta=0.05)
        self.assertAlmostEqual(col["inv_nu"], 1.22, delta=0.08)


if __name__ == "__main__":
    unittest.main()
