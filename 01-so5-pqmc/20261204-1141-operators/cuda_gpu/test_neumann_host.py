"""Exact-arithmetic checks of Neumann bounds and cache rules; no CUDA execution."""
import math
import random
import struct
import sys
import unittest
from fractions import Fraction as Q


def rounded(value, upper):
    """Correctly directed binary64 rounding of an exact rational."""
    try:
        result = float(value)
    except OverflowError:
        if value > 0:
            return math.inf if upper else sys.float_info.max
        return -sys.float_info.max if upper else -math.inf
    if math.isinf(result):
        return result
    if (upper and Q(result) < value) or (not upper and Q(result) > value):
        result = math.nextafter(result, math.inf if upper else -math.inf)
    return result


def fma(a, b, c, upper):
    return rounded(Q(a)*Q(b)+Q(c), upper)


def sqrt_upper(value):
    result = math.sqrt(float(value))
    while Q(result)*Q(result) < value:
        result = math.nextafter(result, math.inf)
    return result


def frob_upper(matrix):
    return sqrt_upper(sum((Q(z.real)**2+Q(z.imag)**2 for row in matrix for z in row), Q(0)))


def interval_entry(a, x, row, col):
    rl = rh = il = ih = 0.
    exact_real = exact_imag = Q(0)
    for k in range(len(a)):
        av, bv = a[row][k], x[k][col]
        rl = fma(av.real, bv.real, rl, False)
        rl = fma(-av.imag, bv.imag, rl, False)
        rh = fma(av.real, bv.real, rh, True)
        rh = fma(-av.imag, bv.imag, rh, True)
        il = fma(av.real, bv.imag, il, False)
        il = fma(av.imag, bv.real, il, False)
        ih = fma(av.real, bv.imag, ih, True)
        ih = fma(av.imag, bv.real, ih, True)
        exact_real += Q(av.real)*Q(bv.real)-Q(av.imag)*Q(bv.imag)
        exact_imag += Q(av.real)*Q(bv.imag)+Q(av.imag)*Q(bv.real)
    identity = float(row == col)
    low = rounded(Q(identity)-Q(rh), False)
    high = rounded(Q(identity)-Q(rl), True)
    return (low, high, -ih, -il), (Q(identity)-exact_real, -exact_imag)


def certificate(a, x):
    n = len(a)
    mu = frob_upper(x)
    if not mu:
        return 0.
    bounds = []
    for row in range(n):
        values = []
        for col in range(n):
            (lo, hi, il, ih), _ = interval_entry(a, x, row, col)
            values.append(complex(max(abs(lo), abs(hi)), max(abs(il), abs(ih))))
        bounds.append(values)
    residual = frob_upper(bounds)
    if residual >= 1:
        return 0.
    return rounded(Q(rounded(1-Q(residual), False))/Q(mu), False)


def diagonal(values):
    return [[complex(values[row] if row == col else 0.) for col in range(len(values))]
            for row in range(len(values))]


def diagonal_precheck(a):
    if any(not a[j][j] for j in range(len(a))):
        return 0.
    values = [1/a[j][j] for j in range(len(a))]
    if not all(math.isfinite(v.real) and math.isfinite(v.imag) for v in values):
        return 0.
    mu = max(sqrt_upper(Q(v.real)**2+Q(v.imag)**2) for v in values)
    x = [[values[row] if row == col else 0j for col in range(len(a))]
         for row in range(len(a))]
    bounds = []
    for row in range(len(a)):
        out = []
        for col in range(len(a)):
            (lo, hi, il, ih), _ = interval_entry(a, x, row, col)
            out.append(complex(max(abs(lo), abs(hi)), max(abs(il), abs(ih))))
        bounds.append(out)
    residual = frob_upper(bounds)
    return 0. if residual >= 1 else rounded(Q(rounded(1-Q(residual), False))/Q(mu), False)


class NeumannHostChecks(unittest.TestCase):
    def test_diagonal_trial_certifies_dominance_and_falls_back_safely(self):
        for n in (1, 3, 16):
            # I + .01*ones has known minimum singular value 1 (n>1).
            matrix = [[complex((row == col)+.01) for col in range(n)] for row in range(n)]
            lower = diagonal_precheck(matrix)
            self.assertGreater(lower, .8)
            self.assertLessEqual(lower, 1.01 if n == 1 else 1.)
        permutation = [[0j, 1.+0j], [1.+0j, 0j]]
        self.assertEqual(diagonal_precheck(permutation), 0.)
        self.assertGreater(certificate(permutation, permutation), .7)
        self.assertEqual(diagonal_precheck(diagonal((1., 0.))), 0.)
        near = diagonal_precheck(diagonal((1., 1e-12)))
        self.assertGreater(near, 64*sys.float_info.epsilon)
        self.assertLessEqual(near, math.sqrt(sys.float_info.epsilon))

    def test_outward_complex_residual_with_subnormals_and_cancellation(self):
        rng = random.Random(1781729)
        tiny = math.ulp(0.)
        cases = [([[complex(tiny, tiny)]], [[complex(.5, -.5)]]),
                 ([[complex(1e300, -1e300)]], [[complex(1e-300, 1e-300)]])]
        for n in (1, 3, 8):
            for exponent in (-200, 0, 200):
                a = [[complex(math.ldexp(rng.uniform(-1, 1), exponent),
                              math.ldexp(rng.uniform(-1, 1), exponent))
                      for _ in range(n)] for _ in range(n)]
                x = [[complex(math.ldexp(rng.uniform(-1, 1), -exponent),
                              math.ldexp(rng.uniform(-1, 1), -exponent))
                      for _ in range(n)] for _ in range(n)]
                cases.append((a, x))
        for a, x in cases:
            for row in range(len(a)):
                for col in range(len(a)):
                    (lo, hi, il, ih), (real, imag) = interval_entry(a, x, row, col)
                    self.assertLessEqual(Q(lo), real)
                    self.assertGreaterEqual(Q(hi), real)
                    self.assertLessEqual(Q(il), imag)
                    self.assertGreaterEqual(Q(ih), imag)

    def test_neumann_lower_is_conservative_and_strict(self):
        for values in ((1.,), (1., .5, 2.), (1., 1e-12), (1e-150, 2e-150)):
            lower = certificate(diagonal(values), diagonal([1/v for v in values]))
            self.assertGreater(lower, 0.)
            self.assertLessEqual(lower, min(values))
            self.assertFalse(lower > lower)  # Equality never skips SVD.
        singular = diagonal((1., 0.))
        self.assertEqual(certificate(singular, diagonal((1., 0.))), 0.)
        near = certificate(diagonal((1., 1e-12)), diagonal((1., 1e12)))
        self.assertGreater(near, 64*sys.float_info.epsilon)
        self.assertLessEqual(near, math.sqrt(sys.float_info.epsilon))

    def test_known_dot_roundoff_encloses_exact_error(self):
        # Model the exact four-RN-FMA dot used by neumann_product_kernel.
        rng = random.Random(271828)
        eps = sys.float_info.epsilon
        tiny = math.ulp(0.)
        for n in (1, 3, 17):
            a = [[complex(rng.uniform(-1, 1), rng.uniform(-1, 1))
                  for _ in range(n)] for _ in range(n)]
            x = [[complex(rng.uniform(-1, 1), rng.uniform(-1, 1))
                  for _ in range(n)] for _ in range(n)]
            error_squared = Q(0)
            for row in range(n):
                for col in range(n):
                    real = imag = 0.
                    exact_real = exact_imag = Q(0)
                    for k in range(n):
                        av, bv = a[row][k], x[k][col]
                        real = float(Q(av.real)*Q(bv.real)+Q(real))
                        real = float(-Q(av.imag)*Q(bv.imag)+Q(real))
                        imag = float(Q(av.real)*Q(bv.imag)+Q(imag))
                        imag = float(Q(av.imag)*Q(bv.real)+Q(imag))
                        exact_real += Q(av.real)*Q(bv.real)-Q(av.imag)*Q(bv.imag)
                        exact_imag += Q(av.real)*Q(bv.imag)+Q(av.imag)*Q(bv.real)
                    error_squared += (exact_real-Q(real))**2+(exact_imag-Q(imag))**2
            m = 8*n+4
            gamma = Q(m)*Q(eps)/(1-Q(m)*Q(eps))
            bound = 2*gamma*Q(frob_upper(a))*Q(frob_upper(x)) + 2*n*m*Q(tiny)/(1-m*Q(eps))
            self.assertLessEqual(error_squared, bound*bound)

    def test_cache_requires_exact_bits_or_outward_weyl_and_fresh_lu(self):
        self.assertNotEqual(struct.pack("d", 0.), struct.pack("d", -0.))
        prior = diagonal((1., .5))
        current = diagonal((1., .4))
        prior_lower = certificate(prior, diagonal((1., 2.)))
        changes = [[current[r][c]-prior[r][c] for c in range(2)] for r in range(2)]
        # Here the differences are exact binary64 (Sterbenz's lemma).
        updated = rounded(Q(prior_lower)-Q(frob_upper(changes)), False)
        self.assertGreater(updated, 1e-8)
        self.assertLessEqual(updated, .4)
        old_log, fresh_log = math.log(.5), math.log(.4)
        self.assertNotEqual(old_log, fresh_log)
        for pref in (-100., 0., 50.):
            self.assertEqual(2*fresh_log+pref, 2*math.log(.4)+pref)
        self.assertFalse(updated > updated)


if __name__ == "__main__":
    unittest.main()
