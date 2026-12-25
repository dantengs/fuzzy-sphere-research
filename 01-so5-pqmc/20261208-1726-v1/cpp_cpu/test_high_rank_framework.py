"""Independent Slater-determinant and near-node oracles for the planned C ABI."""
from decimal import Decimal, localcontext
from itertools import combinations
from pathlib import Path
import math
import sys
import unittest

import numpy as np
from scipy.linalg import block_diag, expm

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from cpp_cpu.operators import (SpinRaisingCustomMatrix, SpinRaisingInserted, SpinRaisingPure,
                               extended_high_rank_operators)
from cpp_cpu.wrapper import measure_pair_cpp
from so5_sphere_qmc.angular import spherical_harmonic_bands
from so5_sphere_qmc.banded import BandedChannels
from so5_sphere_qmc.correlators import CorrelatorEstimator, PropagatorCache


def physical_configuration(n):
    rng = np.random.default_rng(831 + n)
    channels = BandedChannels(n, 1.0, .04)
    fields = rng.normal(scale=.3, size=(4, channels.n_fields))
    layers = np.stack([expm(x) for x in channels.assemble(fields)])
    greens = PropagatorCache(layers[:, None]).displaced_pair(1, 3)
    return layers, greens


class FockDeterminant:
    """det(1-P+K P) on all 4N spin-orbitals, with P the occupied trial projector.

    K propagates three intervals separated by nilpotent spin kicks exp(Q)=1+Q.
    The Fourier grid exceeds the maximum polynomial degree in *each* variable
    (N occupied particles per spin). No Green matrices, Wick contractions or
    reference estimator enter this oracle.
    """
    def __init__(self, layers):
        self.d = len(layers[0])
        n = self.d // 2
        self.j = np.diag([1., -1.] * n)
        self.ident = np.eye(2 * self.d, dtype=complex)
        occupied = np.r_[np.tile([1., 0.], n), np.tile([0., 1.], n)]
        self.empty = np.diag(1. - occupied)
        self.before = block_diag(layers[0], layers[0]) * occupied
        mid = layers[2] @ layers[1]
        self.between = block_diag(mid, mid)
        self.after = block_diag(layers[3], layers[3])
        self.denom = np.linalg.det(self.empty + self.after @ self.between @ self.before)
        self.roots = np.exp(2j * np.pi * np.arange(n + 1) / (n + 1))

    def coefficients(self, left=None, right=None):
        """Extract [z^r] or [z^r x y] with kicks z(J+x A_L^H), J+y A_R."""
        inserted = left is not None
        roots = self.roots
        grid = np.zeros((len(roots),) * (3 if inserted else 1), dtype=complex)
        for reverse in (False, True):
            early = (slice(0, self.d), slice(self.d, None))
            late = early[::-1]
            if reverse:
                early, late = late, early
            if inserted:
                # Batched matmul/determinants over independent left and right sources.
                lkick = np.tile(self.ident, (len(roots), len(roots), 1, 1))
                rkick = np.tile(self.ident, (len(roots), 1, 1))
                lkick[(...,) + late] = roots[:, None, None, None] * (
                    self.j + roots[None, :, None, None] * left.conj().T)
                rkick[(...,) + early] = self.j + roots[:, None, None] * right
                k = ((self.after @ lkick @ self.between)[:, :, None]
                     @ (rkick @ self.before)[None, None])
            else:
                lkick = np.tile(self.ident, (len(roots), 1, 1))
                rkick = self.ident.copy()
                lkick[(...,) + late] = roots[:, None, None] * self.j
                rkick[early] = self.j
                k = self.after @ lkick @ self.between @ rkick @ self.before
            grid += .5 * np.linalg.det(self.empty + k) / self.denom
        coefficients = np.fft.fftn(grid) / grid.size
        return coefficients[:, 1, 1] if inserted else coefficients


def orbital_matrices(n, ell, avg, valley):
    for offset, band in spherical_harmonic_bands(n, max(1, ell))[ell]:
        y = np.diag(band, -offset)
        yield np.kron(y, valley)
        if not avg:
            break
        if offset:
            yield np.kron(y.T, valley)


def metric_pair(hu, hd):
    """Only the displaced matrices enter the spin-raising Wick topology."""
    zero = np.zeros_like(hu)
    j = np.tile([1., -1.], len(hu) // 2)
    def greater(h):
        return j[:, None] * h.conj().T * j
    return (zero, zero, zero, zero, hu, hd, greater(hd), greater(hu))


class HighRankFramework(unittest.TestCase):
    def test_rank_one_and_two_normalizations(self):
        n = 4
        layers, greens = physical_configuration(n)
        fock = FockDeterminant(layers)
        pure = fock.coefficients()
        for avg in (True, False):
            stable = measure_pair_cpp(n, 1., .04, greens, avg_spatial=avg, operators=[
                SpinRaisingPure('rank_one', 1), SpinRaisingPure('rank_two', 2, scale=2.),
                SpinRaisingInserted('rank_two_L1', 2),
            ])[0]
            baseline = measure_pair_cpp(n, 1., .04, greens, avg_spatial=avg)[0]
            inserted = np.mean([fock.coefficients(a, a)[2]
                                for a in orbital_matrices(n, 1, avg, np.diag([1., -1.]))])
            for key, reference, determinant in [
                    ('rank_one', baseline['phi_perp'][0] / 2, pure[1]),
                    ('rank_two', baseline['tensor_T'][0], 4 * pure[2]),
                    ('rank_two_L1', baseline['dT'][0], inserted)]:
                np.testing.assert_allclose(stable[key][0], [reference, determinant.real],
                                           rtol=0., atol=1e-12)

    def test_conv1_against_python_and_full_fock_determinant(self):
        for n in range(1, 7):
            layers, greens = physical_configuration(n)
            fock = FockDeterminant(layers)
            pure = fock.coefficients()
            for avg in (False, True):
                with self.subTest(n=n, avg=avg):
                    estimate = CorrelatorEstimator(n, 1., avg_spatial=avg, higher_order=True)
                    expected = estimate.evaluate_pair(greens)
                    result = measure_pair_cpp(n, 1., .04, greens, avg_spatial=avg, higher_order=True)
                    for native, python in zip(result, expected):
                        self.assertEqual(native.keys(), python.keys())
                        for key in native:
                            np.testing.assert_allclose(native[key], python[key], atol=1e-12, rtol=0,
                                                       err_msg=key)
                    if n < 3:
                        continue
                    curves = {}
                    for tag, valley in [('dt', np.diag([1., -1.])), ('hook', np.eye(2))]:
                        terms = [fock.coefficients(a, a) for a in orbital_matrices(n, 1, avg, valley)]
                        curves[tag] = np.mean(terms, axis=0)
                    for key in estimate.higher_channels:
                        if key.startswith('hook'):
                            target = curves['hook'][int(key[5])]
                        elif key.startswith('dt'):
                            target = curves['dt'][int(key[2:])]
                        else:
                            target = pure[int(key[1:])]
                        self.assertLess(abs(result[0][key][0] - target.real), 1e-12, key)

    def test_extended_and_complex_cross_correlators(self):
        n = 6
        layers, greens = physical_configuration(n)
        fock = FockDeterminant(layers)
        rng = np.random.default_rng(942)
        def dense():
            return (rng.normal(size=(12, 12)) + 1j * rng.normal(size=(12, 12))) / 4
        left, right = dense(), dense()
        specs = list(extended_high_rank_operators(n))
        for r in (1, 3, 6):
            for comp in ('real', 'imag'):
                specs.append(SpinRaisingCustomMatrix('cross_%d_%s' % (r, comp), r,
                                                     left, right, component=comp))
        two = measure_pair_cpp(n, 1., .04, greens, operators=specs)[0]
        self.assertLess(abs(two['t6'][0] - fock.coefficients()[6].real), 1e-11)
        for name, r, ell, valley in [('dt5', 5, 1, np.diag([1., -1.])),
                                     ('hook_41', 4, 1, np.eye(2)),
                                     ('ddt3', 3, 2, np.diag([1., -1.]))]:
            val = np.mean([fock.coefficients(a, a)[r]
                           for a in orbital_matrices(n, ell, True, valley)])
            self.assertLess(abs(two[name][0] - val.real), 1e-11, name)
        cross = fock.coefficients(left, right)
        for r in (1, 3, 6):
            actual = two['cross_%d_real' % r][0] + 1j * two['cross_%d_imag' % r][0]
            self.assertLess(abs(actual - cross[r]), 1e-11)

    def test_two_boosts_against_decimal_subset_sum(self):
        # At the two exterior endpoints H_s = T_s [T_s^H B^2 T_s]^-1 T_s^H.
        # Its occupied orbital entries are sech(2x_m). For M=0 each subset
        # contributes prod(sech^2) times (sum Y_m)^2 to the mixed derivative.
        n = 5
        for x in [(0, 4, 4, 4, 4), (0, 8, 8, 8, 8), (6, 10, 10, 10, 10)]:
            with self.subTest(x=x), localcontext() as ctx:
                ctx.prec = 90
                s = [2 / ((2 * Decimal(i)).exp() + (-2 * Decimal(i)).exp()) for i in x]
                y = [(Decimal(m - 2) * Decimal(3).sqrt() / 3) for m in range(n)]
                layer = block_diag(*[np.array([[np.cosh(t), np.sinh(t)],
                                               [np.sinh(t), np.cosh(t)]], dtype=complex) for t in x])
                greens = PropagatorCache(np.stack([layer, layer])[:, None]).displaced_pair(0, 2)
                measured = measure_pair_cpp(n, 1., .04, greens, higher_order=True, avg_spatial=False)[0]
                for r in (2, 3, 4, 5):
                    pure = Decimal(0)
                    mixed = Decimal(0)
                    for group in combinations(range(n), r):
                        product = math.prod(s[i] ** 2 for i in group)
                        pure += product
                        mixed += product * sum(y[i] for i in group) ** 2
                    targets = [('t%d' % r, pure)] if r >= 3 else []
                    if r in (2, 3):
                        targets.append(('hook_%d1' % r, mixed))
                    if r in (3, 4):
                        targets.append(('dt%d' % r, mixed))
                    for key, target in targets:
                        self.assertGreater(measured[key][0], 0, key)
                        self.assertLess(abs(measured[key][0] / float(target) - 1), 1e-10, key)

    def test_rank_five_gram_and_scaled_elementary_coefficients(self):
        diag = np.array([1., 1., 1., 1., 2.**27, 0., 0., 0., 0., 0.])
        for extra in (False, True):
            h = np.diag(diag)
            if extra:
                h[5, 4] = 2.**27  # squared column norm is exactly 2^55
            value = measure_pair_cpp(5, 1., .04, metric_pair(h, h),
                                     operators=[SpinRaisingPure('rank5', 5)])[0]['rank5']
            self.assertLess(abs(value / 2.**(54 + int(extra)) - 1), 1e-12)
        # Full rank d=2 (greater than physical N=1). e_2 is exactly order one
        # even though max-normalizing H before squaring loses its smaller entry.
        h = np.diag([1e100, 1e-100])
        s = [SpinRaisingPure('p', 2), SpinRaisingCustomMatrix('i', 2, np.diag([1., -1.]))]
        two = measure_pair_cpp(1, 1., .04, metric_pair(h, h), operators=s)[0]
        self.assertAlmostEqual(two['p'], 1., places=12)
        self.assertAlmostEqual(two['i'], 4., places=12)

    def test_full_svd_extreme_tail_and_complex_insertion(self):
        # Above the divide-and-conquer crossover, JOBZ='A' on affected
        # LAPACK builds returns 26 singular values near 1e84 instead of 1e-100.
        n, d = 26, 52
        sigma = np.repeat([1e100, 1e-100], n)
        metric = np.diag([1., -1.] * n)
        perm = np.random.default_rng(71).permutation(d)
        phased = np.eye(d)[perm] * np.tile([1., 1j, -1., -1j], d // 4)
        b = np.zeros((d, d), dtype=complex)
        b[n, n + 1] = 1.
        left = metric @ b.conj().T
        graded = sigma.copy()
        # The inaccurate driver can return the small subspace in a different
        # order. Substituting just the corrected singular values swaps these
        # two weights in the inserted channel while leaving the determinant intact.
        graded[n] /= 4
        graded[-1] *= 4
        for label, u, s in [('diagonal', np.eye(d), sigma), ('permuted complex', phased, graded)]:
            with self.subTest(matrix=label), localcontext() as ctx:
                ctx.prec = 100
                singular = [Decimal.from_float(float(x)) for x in s]
                pure = math.prod(singular) ** 2
                off_one = singular[n] * singular[n + 1]
                off_last = pure / off_one
                # H = U diag(sigma), so V=I. The sole off-diagonal term
                # has B_ij=1, C_ji=i with both indices in the small subspace.
                h = u * s
                right = metric @ u @ (1j * b.conj().T) @ u.conj().T
                specs = [SpinRaisingPure('full', d),
                         SpinRaisingCustomMatrix('off1', 1, left, right, component='imag'),
                         SpinRaisingCustomMatrix('off51', d - 1, left, right, component='imag')]
                two = measure_pair_cpp(n, 1., .04, metric_pair(h, h), operators=specs)[0]
                for key, expected in [('full', pure), ('off1', off_one), ('off51', off_last)]:
                    self.assertLess(abs(two[key].item() / float(expected) - 1), 1e-12, key)

    def test_uniform_scale_and_metric_rejection(self):
        h = np.diag([.5, 1.3, .7, .8, 1.5, 1.1])
        h[2, 4] = .3
        specs = [SpinRaisingPure('t3', 3),
                 SpinRaisingCustomMatrix('mixed', 3, np.diag(np.arange(6) + .2))]
        def evaluate(scale):
            return measure_pair_cpp(3, 1., .04, metric_pair(scale*h, scale*h), operators=specs)[0]
        reference = evaluate(1.)
        for alpha in [1e-30, 1., 1e30]:
            actual = evaluate(alpha)
            for key, v in actual.items():
                self.assertLess(abs(v / (alpha**6 * reference[key]) - 1), 1e-12)
        inconsistent = list(metric_pair(h, h))
        inconsistent[-1][0, 0] += .1
        with self.assertRaisesRegex(FloatingPointError, 'J'):
            measure_pair_cpp(3, 1., .04, inconsistent, operators=specs)

    def test_mixed_identity_at_all_degrees_of_full_rank_complex_h(self):
        # The physical trial projector has only N occupied states per spin.
        # A general metric-consistent input exercises r=N+1,...,2N as well.
        n, d = 2, 4
        rng = np.random.default_rng(4980)
        def matrix():
            return (rng.normal(size=(d, d)) + 1j*rng.normal(size=(d, d))) / 4
        left, right, hu, hd = [matrix() for _ in range(4)]
        specs = [SpinRaisingCustomMatrix('%d_%s' % (r, comp), r, left, right, component=comp)
                 for r in range(1, d + 1) for comp in ('real', 'imag')]
        two = measure_pair_cpp(n, 1., .04, metric_pair(hu, hd), operators=specs)[0]
        j = np.diag([1., -1.] * n)
        roots = np.exp(2j*np.pi*np.arange(d + 1)/(d + 1))
        z, x, y = np.meshgrid(roots, roots, roots, indexing='ij')
        ident = np.eye(d)
        grid = 0.
        for hole in (hd, hu):
            greater = j @ hole.conj().T @ j
            mat = ((j + x[..., None, None] * left.conj().T) @ greater
                   @ (j + y[..., None, None] * right) @ hole)
            grid += .5 * np.linalg.det(ident + z[..., None, None] * mat)
        coeff = np.fft.fftn(grid) / grid.size
        for rank in range(1, d + 1):
            value = two['%d_real' % rank] + 1j * two['%d_imag' % rank]
            self.assertLess(abs(value - coeff[rank, 1, 1]), 1e-12)


if __name__ == '__main__':
    unittest.main()
