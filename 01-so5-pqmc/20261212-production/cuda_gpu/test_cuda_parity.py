"""Unified A100 parity suite. Run with python -B -m unittest cuda_gpu.test_cuda_parity."""
import unittest

import numpy as np

from . import CudaEngine, run_cuda_gpu


class Binary64(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.engine = CudaEngine(1, 0., .05)

    def test_nextafter_bit_patterns(self):
        limits = np.finfo(np.float64)
        x = np.array([-np.inf, -limits.max, -1., -limits.tiny, -limits.smallest_subnormal,
                      -0., 0., limits.smallest_subnormal, limits.tiny, 1e-5, 1.,
                      limits.max, np.inf, np.nan])
        with np.errstate(over="ignore", under="ignore"):
            ref = np.nextafter(x, np.inf)
        actual = self.engine.nextafter_up(x)
        np.testing.assert_array_equal(actual.view(np.uint64), ref.view(np.uint64))

    def test_extended_exponent_scaling(self):
        x = np.array([2.**-900, -(2.**-900), 2.**900, -(2.**900),
                      0., -0., 2.**900, 2.**-900, .5])
        shift = np.array([1800, 1800, -1800, -1800, 1800, -1800, 1800, -1800, 1024])
        with np.errstate(over="ignore", under="ignore"):
            ref = np.ldexp(x, shift)
        actual = self.engine.corr_ldexp(x, shift)
        np.testing.assert_array_equal(actual.view(np.uint64), ref.view(np.uint64))


    def test_complete_wy_qr_at_every_dispatch_size(self):
        rng = np.random.default_rng(17048)
        eps = np.finfo(float).eps
        for n in range(17, 49):
            with self.subTest(n=n):
                a = rng.normal(size=(3, 2*n, n)) + 1j*rng.normal(size=(3, 2*n, n))
                # Absolute residuals depend on the operand scale. Exercise a
                # small physical input and large/small power-of-two rescalings.
                a /= 16*np.linalg.norm(a, axis=(-2, -1))[:, None, None]
                a *= np.array([1., 2.**90, 2.**-90])[:, None, None]
                full, r = self.engine.complete_qr(a)
                gram = full.conj().swapaxes(-1, -2) @ full - np.eye(2*n)
                defect = np.linalg.norm(gram, axis=(-2, -1))
                self.assertTrue(np.all(defect <= 64*n*n*eps), defect)
                residual = np.linalg.norm(a - full[..., :n] @ r, axis=(-2, -1))
                self.assertLessEqual(residual[0], eps)
                self.assertTrue(np.all(residual <= 8*n*eps*np.linalg.norm(a, axis=(-2, -1))), residual)
                piv = np.diagonal(r, axis1=-2, axis2=-1)
                self.assertTrue(np.all((piv.imag == 0.) & (piv.real > 0.)))
                self.assertEqual(np.count_nonzero(np.tril(r, -1)), 0)


class Production(unittest.TestCase):
    @staticmethod
    def n1(slices, seed):
        return run_cuda_gpu(
            n=1, g=0., theta=.4, slices=slices, warmup=1, sweeps=3, chains=4,
            seed=seed, chunk_chains=2, angular=True, multipoles=True, bridge_weight=0.,
            correlator_tau_steps=[0, slices//4, slices//2], auto_tune_step=False)

    def test_one_orbital_exact(self):
        from so5_sphere_qmc.angular import angular_ed, multipole_ed
        result = self.n1(4, 19)
        # At fixed particle number two the g=0 contact Hamiltonian counts
        # ordered distinct occupied pairs. The polarized trial ket is an
        # eigenstate with occupations 1001 and interaction energy 2.
        states, ket = [0b1001], np.array([1.+0.j])
        self.assertAlmostEqual(result["energy"], 2., delta=1e-12)
        s0, s1 = angular_ed(states, ket, 1)
        self.assertAlmostEqual(result["m2"], s0, delta=1e-12)
        self.assertAlmostEqual(result["correlation_ratio"], 1.-s1/s0, delta=1e-12)
        exact = multipole_ed(states, ket, 1)
        for name in ("s0_para", "s0_perp", "s2_iso", "r20_iso"):
            self.assertAlmostEqual(result["multipoles"][name], exact[name], delta=1e-12)
        # Both spin flips connect to degenerate eigenstates. The diagonal
        # order parameter has zero connected variance in this ket.
        channels = result["correlators"]["channels"]
        for name, expected in (("phi_perp", 2.), ("phi_para", 0.), ("dphi", 0.),
                               ("dphi_para", 0.), ("current_J", 0.), ("tensor_T", 0.)):
            np.testing.assert_allclose(channels[name]["C"], expected, rtol=0., atol=1e-12,
                                       err_msg=name)

    def test_richardson_production(self):
        from so5_sphere_qmc.critical_analysis import richardson_extrapolate_dt
        coarse, fine = self.n1(4, 317), self.n1(8, 751)
        extrap = richardson_extrapolate_dt(coarse, fine)
        self.assertEqual(extrap["dt_coarse"], coarse["dt"])
        self.assertEqual(extrap["dt_fine"], fine["dt"])
        for name, expected in (("energy", 2.), ("m2", 4.)):
            self.assertAlmostEqual(extrap["observables"][name]["value"], expected, delta=1e-12)


class UniformLog(np.ndarray):
    def __array_finalize__(self, source):
        self.decisions = getattr(source, "decisions", None)

    def __lt__(self, rhs):
        keep = np.asarray(self) < rhs
        self.decisions.append(keep.copy())
        return keep


class Tape(np.random.Generator):
    def __init__(self, noise, uniform):
        super().__init__(np.random.PCG64(0))
        self.noise = iter(noise.reshape((-1,) + noise.shape[-2:]))
        self.uniforms = iter(uniform.reshape(-1, uniform.shape[-1]))
        self.decisions = []

    def standard_normal(self, size):
        row = next(self.noise)
        if tuple(size) != row.shape:
            raise AssertionError("reference requested an unexpected noise shape")
        return row

    def normal(self, size):
        return self.standard_normal(size)

    def random(self, size):
        u = next(self.uniforms).view(UniformLog)
        if u.shape != (size,):
            raise AssertionError("reference requested an unexpected uniform shape")
        u.decisions = self.decisions
        return u


class CpuReplay(unittest.TestCase):
    def test_tapes_with_bridges_and_tuning(self):
        from so5_sphere_qmc.afqmc import run_chains_raw
        for method, warmup in (("pcn", 20), ("mala", 1)):
            with self.subTest(method=method):
                n, dt, length, chains, sweeps = 5, .025, 4, 3, 2
                engine = CudaEngine(n, 1., dt)
                rng = np.random.default_rng(701)
                x = rng.normal(size=(length, chains, engine.ch.n_fields))
                z = rng.normal(size=(sweeps+warmup,)+x.shape)
                u = rng.random(z.shape[:-1])
                tapes = Tape(z, u)
                opts = dict(step=.31, method=method, bridge_weight=.25, auto_tune_step=True)
                ref = run_chains_raw(n, 1., dt*length, length, warmup, sweeps, chains, tapes,
                                     initial_fields=x.copy(), return_state=True, angular=True,
                                     multipoles=True, correlator_tau_steps=[0, 1], **opts)
                actual = engine.run(x, z, u, warmup=warmup, tau_steps=[0, 1], chunk_chains=2, **opts)
                np.testing.assert_array_equal(actual["decisions"], np.array(tapes.decisions).reshape(u.shape))
                for key in ("accepts", "samples", "angular_samples", "multipole_samples", "weights",
                            "tuned_step_by_chain", "final_fields"):
                    np.testing.assert_allclose(actual[key], ref[key], rtol=0., atol=1e-12, err_msg=key)


def load_tests(loader, tests, pattern):
    # Discovery imports the individual modules itself. The named entry point
    # assembles exactly the same suite without running those cases twice.
    if pattern is None:
        for module in ("test_b7_host_checks", "test_cuda_primitives", "test_cuda_target", "test_measurement_parity",
                       "test_torch_replay", "test_v3_kernels_host", "test_neumann_host", "test_v3_cuda"):
            tests.addTests(loader.loadTestsFromName("cuda_gpu." + module))
    return tests


if __name__ == "__main__":
    unittest.main()
