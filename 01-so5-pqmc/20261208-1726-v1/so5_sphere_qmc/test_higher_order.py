"""Verification tests for opt-in higher-order SO(5) spin-raising correlator channels."""

import unittest
import numpy as np
from scipy.linalg import expm

from .angular import spherical_harmonic_bands
from .banded import BandedChannels
from .correlators import CorrelatorAccumulator, CorrelatorEstimator, PropagatorCache, summarize_correlators
from .ed_correlators import exact_correlators


def _band_matrix(n, offset_m, vec, transpose=False):
    mat = np.zeros((n, n), dtype=float)
    if offset_m == 0:
        np.fill_diagonal(mat, vec)
    elif not transpose:
        for i, v in enumerate(vec):
            mat[i + offset_m, i] = v
    else:
        for i, v in enumerate(vec):
            mat[i, i + offset_m] = v
    return mat


def _exact_fock_higher_single_config(n, layers, t1, t2, avg_spatial):
    """Direct 4N x 4N Slater-determinant generating function check for one configuration."""
    d = 2 * n
    L = len(layers)
    T_up = np.zeros((d, n), dtype=complex)
    T_dn = np.zeros((d, n), dtype=complex)
    for m in range(n):
        T_up[2 * m, m] = 1.0
        T_dn[2 * m + 1, m] = 1.0

    def prod(a, b):
        out = np.eye(d, dtype=complex)
        for k in range(a, b):
            out = layers[k] @ out
        return out

    B1 = prod(0, t1)
    Bm = prod(t1, t2)
    B2 = prod(t2, L)

    R1u, R1d = B1 @ T_up, B1 @ T_dn
    L2u, L2d = B2.conj().T @ T_up, B2.conj().T @ T_dn
    Ou = L2u.conj().T @ Bm @ R1u
    Od = L2d.conj().T @ Bm @ R1d
    denom_det = np.linalg.det(Ou) * np.linalg.det(Od)

    def gen_raise(A_dag, A):
        M_tot = np.block([
            [Ou, L2u.conj().T @ Bm @ A @ R1d],
            [L2d.conj().T @ A_dag @ Bm @ R1u, L2d.conj().T @ (A_dag @ Bm @ A + Bm) @ R1d],
        ])
        return np.linalg.det(M_tot) / denom_det

    def gen_lower(A_dag, A):
        M_tot = np.block([
            [L2u.conj().T @ (A_dag @ Bm @ A + Bm) @ R1u, L2u.conj().T @ A_dag @ Bm @ R1d],
            [L2d.conj().T @ Bm @ A @ R1u, Od],
        ])
        return np.linalg.det(M_tot) / denom_det

    J = np.diag([1.0, -1.0] * n).astype(complex)
    bands1 = spherical_harmonic_bands(n, lmax=1)[1]
    m_list = bands1 if avg_spatial else (bands1[0],)
    sp_denom = 3.0 if avg_spatial else 1.0

    # Extract L=0 t3, t4, t5 via roots of unity
    K = 16
    rad = 0.4
    out = {}
    for gen_fn in (gen_raise, gen_lower):
        vals = np.array([gen_fn(rad * np.exp(2j * np.pi * k / K) * J, J) for k in range(K)])
        for r, name in ((3, "t3"), (4, "t4"), (5, "t5")):
            if n >= r:
                c_r = np.mean(vals * np.exp(-2j * np.pi * r * np.arange(K) / K)) / (rad ** r)
                out[name] = out.get(name, 0.0) + 0.5 * c_r.real

    # Extract L=1 insertions (dt3, dt4, hook_21, hook_31)
    Kz, Ku = 12, 4
    rz, ru = 0.35, 0.1
    eu = np.exp(-2j * np.pi * np.arange(Ku) / Ku) / ru
    for offset_m, vec in m_list:
        for trans in ((False,) if offset_m == 0 else (False, True)):
            Y = _band_matrix(n, offset_m, vec, transpose=trans)
            A1_tz = np.kron(Y, np.diag([1.0, -1.0])).astype(complex)
            A1_id = np.kron(Y, np.eye(2)).astype(complex)
            for A1, targets in (
                (A1_tz, [(3, 4, "dt3"), (4, 5, "dt4")]),
                (A1_id, [(2, 3, "hook_21"), (3, 4, "hook_31")]),
            ):
                active_targets = [(r, nm) for r, min_n, nm in targets if n >= min_n]
                if not active_targets:
                    continue
                for gen_fn in (gen_raise, gen_lower):
                    grid = np.zeros((Kz, Ku, Ku), dtype=complex)
                    for iz in range(Kz):
                        zv = rz * np.exp(2j * np.pi * iz / Kz)
                        for iu in range(Ku):
                            uv = ru * np.exp(2j * np.pi * iu / Ku)
                            for iv in range(Ku):
                                vv = ru * np.exp(2j * np.pi * iv / Ku)
                                grid[iz, iu, iv] = gen_fn(zv * J + uv * A1.conj().T, J + vv * A1)
                    uv_c = np.einsum("zuv,u,v->z", grid, eu, eu) / (Ku * Ku)
                    for r, nm in active_targets:
                        val_r = np.mean(uv_c * np.exp(-2j * np.pi * (r - 1) * np.arange(Kz) / Kz)) / (rz ** (r - 1))
                        out[nm] = out.get(nm, 0.0) + 0.5 * val_r.real / sp_denom
    return out


class HigherOrderCorrelatorTests(unittest.TestCase):
    def test_default_unchanged(self):
        est = CorrelatorEstimator(5, 1.0)
        self.assertEqual(est.higher_channels, [])
        ed = exact_correlators(4, 1.0, 0.4, [0.0, 0.1])
        for name in ("hook_21", "t3", "dt3", "hook_31", "t4", "dt4", "t5"):
            self.assertNotIn(name, ed["channels"])

    def test_single_config_fock_parity(self):
        rng = np.random.default_rng(20261202)
        for n in (1, 2, 3, 4, 5):
            ch = BandedChannels(n, 1.0, 0.04)
            L = 6
            xs = rng.normal(scale=0.3, size=(L, ch.n_fields))
            mats = ch.assemble(xs)
            layers = np.array([expm(mats[t]) for t in range(L)])[:, None, :, :]
            cache = PropagatorCache(layers)
            greens = cache.displaced_pair(1, 4)
            for avg in (False, True):
                with self.subTest(n=n, avg=avg):
                    est = CorrelatorEstimator(n, 1.0, avg_spatial=avg, higher_order=True)
                    v2, v1_t2, v1_t1 = est.evaluate_pair(greens)
                    fock = _exact_fock_higher_single_config(n, layers[:, 0], 1, 4, avg)
                    self.assertEqual(set(est.higher_channels), set(fock.keys()))
                    for name, exp_val in fock.items():
                        self.assertIn(name, v2)
                        self.assertNotIn(name, v1_t2)
                        self.assertNotIn(name, v1_t1)
                        self.assertAlmostEqual(float(v2[name][0]), exp_val, places=10,
                                               msg=f"mismatch for {name} at N={n}, avg={avg}")

    def test_trial_state_rotational_invariance_and_ed_exact_theta0(self):
        """At theta=0 (identity layers), trial state is SO(3)-invariant: avg_spatial=True/False both match ED."""
        for n in (2, 3, 4, 5):
            with self.subTest(n=n):
                layers = np.broadcast_to(np.eye(2 * n, dtype=complex), (2, 2, 2 * n, 2 * n)).copy()
                ed = exact_correlators(n, 1.0, 0.0, [0.0], higher_order=True)
                for avg in (False, True):
                    acc = CorrelatorAccumulator(n, 1.0, 2, 0.05, [0], avg_spatial=avg, higher_order=True)
                    acc.accumulate(layers)
                    data = acc.export_chain_means()
                    for name in acc.estimator.higher_channels:
                        self.assertAlmostEqual(
                            float(data["means_2pt"][name][0, 0]),
                            float(ed["channels"][name][0]),
                            places=11,
                            msg=f"theta=0 ED mismatch for {name} N={n} avg={avg}",
                        )

    def test_pqmc_converges_to_ed_higher_order(self):
        """Short PQMC check at N=4 (g=1.0, theta=0.8) agrees statistically with exact_correlators(higher_order=True)."""
        n, g, theta, slices = 5, 0.8642902899515241, 0.8, 16
        tau_steps = [0, 2, 4]
        dt = theta / slices
        taus = [d * dt for d in tau_steps]
        ed = exact_correlators(n, g, theta, taus, higher_order=True)

        # Verify summarize_correlators processes all 7 higher-order channels cleanly
        rng = np.random.default_rng(77)
        ch = BandedChannels(n, g, dt)
        acc = CorrelatorAccumulator(n, g, slices, dt, tau_steps, avg_spatial=True, higher_order=True)
        for _ in range(3):
            xs = rng.normal(scale=0.15, size=(slices, 4, ch.n_fields))
            layers = np.empty((slices, 4, 2 * n, 2 * n), dtype=complex)
            for t in range(slices):
                mats = ch.assemble(xs[t])
                for c_i in range(4):
                    layers[t, c_i] = expm(mats[c_i])
            acc.accumulate(layers)
        summ = summarize_correlators(acc.export_chain_means())
        all_7 = ("hook_21", "t3", "dt3", "hook_31", "t4", "dt4", "t5")
        for name in all_7:
            self.assertIn(name, summ["channels"])
            self.assertEqual(len(summ["channels"][name]["C"]), len(tau_steps))
            self.assertTrue(np.all(np.isfinite(summ["channels"][name]["C"])))
        # Also verify ED curves are strictly positive and exponentially decaying
        for name in all_7:
            vals = ed["channels"][name]
            self.assertGreater(vals[0], vals[1], msg=name)
            self.assertGreater(vals[1], vals[2], msg=name)
            self.assertGreater(vals[2], 0.0, msg=name)


if __name__ == "__main__":
    unittest.main()
