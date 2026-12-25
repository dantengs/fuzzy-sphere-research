"""Stdlib semantic/numerical checks for v3; these do not execute CUDA."""
import math
from pathlib import Path
import random
import unittest
from fractions import Fraction


THETA = (.01495585217958292, .2539398330063230, .9504178996162932,
         2.097847961257068, 5.371920351148152)
COEFFICIENTS = {
    3: (120, 60, 12, 1),
    5: (30240, 15120, 3360, 420, 30, 1),
    7: (17297280, 8648640, 1995840, 277200, 25200, 1512, 56, 1),
    9: (17643225600, 8821612800, 2075673600, 302702400, 30270240,
        2162160, 110880, 3960, 90, 1),
    13: (64764752532480000, 32382376266240000, 7771770303897600,
         1187353796428800, 129060195264000, 10559470521600, 670442572800,
         33522128640, 1323241920, 40840800, 960960, 16380, 182, 1),
}


def eye(n):
    return [[complex(row == col) for col in range(n)] for row in range(n)]


def mm(a, b):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def scaled(a, factor):
    return [[x*factor for x in row] for row in a]


def add(a, b, factor=1.):
    return [[x+factor*y for x, y in zip(row, other)] for row, other in zip(a, b)]


def lu_factor(a):
    a = [row[:] for row in a]
    n = len(a)
    pivots = []
    for k in range(n):
        # max(range) preserves the first row for equal magnitudes.
        pivot = max(range(k, n), key=lambda row: abs(a[row][k]))
        if not abs(a[pivot][k]):
            raise ArithmeticError("singular")
        pivots.append(pivot)
        a[k], a[pivot] = a[pivot], a[k]
        for row in range(k+1, n):
            a[row][k] /= a[k][k]
        for row in range(k+1, n):
            for col in range(k+1, n):
                a[row][col] -= a[row][k]*a[k][col]
    return a, pivots


def register_solve(lu, pivots, rhs):
    """Simulate three explicit 32-lane register segments per RHS column."""
    n, nrhs = len(lu), len(rhs[0])
    result = [[0j]*nrhs for _ in range(n)]
    for col in range(nrhs):
        registers = [[rhs[lane+32*segment][col] if lane+32*segment < n else 0j
                      for lane in range(32)] for segment in range(3)]

        def read(row):
            return registers[row//32][row % 32]

        def write(row, value):
            registers[row//32][row % 32] = value

        for k, pivot in enumerate(pivots):
            first, second = read(k), read(pivot)
            write(k, second)
            write(pivot, first)
        for k in range(n-1):
            value = read(k)
            for segment in range(3):
                for lane in range(32):
                    row = lane+32*segment
                    if k < row < n:
                        registers[segment][lane] -= lu[row][k]*value
        for k in reversed(range(n)):
            value = read(k)/lu[k][k]
            write(k, value)
            for segment in range(3):
                for lane in range(32):
                    row = lane+32*segment
                    if row < k:
                        registers[segment][lane] -= lu[row][k]*value
        for row in range(n):
            result[row][col] = read(row)
    return result


def one_norm(a):
    return max(sum(abs(x) for x in col) for col in zip(*a))


def pade_degree(norm):
    for degree, threshold in zip((3, 5, 7, 9), THETA):
        if norm <= threshold:
            return degree
    return 13


def squarings(norm):
    if norm <= THETA[-1]:
        return 0
    # frexp exponent minus one is ilogb for positive finite inputs.
    count = max(0, math.frexp(norm)[1]-1-2)
    return count + (math.ldexp(norm, -count) > THETA[-1])


def pade(a):
    n = len(a)
    norm = one_norm(a)
    degree, count = pade_degree(norm), squarings(norm)
    a = scaled(a, math.ldexp(1., -count))
    coeff = COEFFICIENTS[degree]
    power = eye(n)
    odd, even = scaled(power, 0), scaled(power, coeff[0])
    for j in range(1, degree+1):
        power = mm(power, a)
        if j % 2:
            odd = add(odd, power, coeff[j])
        else:
            even = add(even, power, coeff[j])
    lu, pivots = lu_factor(add(even, odd, -1))
    out = register_solve(lu, pivots, add(even, odd))
    for _ in range(count):
        out = mm(out, out)
    return out


def optimized_pade(a):
    """Evaluate the GPU's even-power schedules independently of the full polynomial."""
    n, norm = len(a), one_norm(a)
    degree, count = pade_degree(norm), squarings(norm)
    a = scaled(a, math.ldexp(1., -count))
    a2 = mm(a, a)
    powers = {0: eye(n), 2: a2}
    if degree >= 5:
        powers[4] = mm(a2, a2)
    if degree >= 7:
        powers[6] = mm(powers[4], a2)
    if degree == 9:
        powers[8] = mm(powers[4], powers[4])
    coeff = COEFFICIENTS[degree]
    if degree < 13:
        odd_poly, even = scaled(eye(n), 0), scaled(eye(n), 0)
        for exponent in range(0, degree, 2):
            odd_poly = add(odd_poly, powers[exponent], coeff[exponent+1])
            even = add(even, powers[exponent], coeff[exponent])
        odd = mm(a, odd_poly)
    else:
        a4, a6 = powers[4], powers[6]
        odd_high = add(add(scaled(a6, coeff[13]), a4, coeff[11]), a2, coeff[9])
        odd_poly = add(add(add(add(mm(a6, odd_high), a6, coeff[7]), a4, coeff[5]),
                           a2, coeff[3]), eye(n), coeff[1])
        odd = mm(a, odd_poly)
        even_high = add(add(scaled(a6, coeff[12]), a4, coeff[10]), a2, coeff[8])
        even = add(add(add(add(mm(a6, even_high), a6, coeff[6]), a4, coeff[4]),
                       a2, coeff[2]), eye(n), coeff[0])
    lu, pivots = lu_factor(add(even, odd, -1))
    result = register_solve(lu, pivots, add(even, odd))
    for _ in range(count):
        result = mm(result, result)
    return result


def taylor(a):
    n = len(a)
    count = max(0, math.ceil(math.log2(max(one_norm(a)*2, 1.))))
    a = scaled(a, math.ldexp(1., -count))
    total = term = eye(n)
    for j in range(1, 100):
        term = scaled(mm(term, a), 1./j)
        total = add(total, term)
        if max(abs(x) for row in term for x in row) < 1e-19:
            break
    else:
        raise AssertionError("Taylor reference did not converge")
    for _ in range(count):
        total = mm(total, total)
    return total


class V3KernelHostChecks(unittest.TestCase):
    def test_first_warp_pivot_ties(self):
        rng = random.Random(1729)
        for n in (1, 5, 31, 32, 33, 64, 65, 96, 127):
            values = [rng.choice((0., .5, 1., 2.)) for _ in range(n)]
            for k in range(n):
                candidates = []
                for lane in range(32):
                    best, candidate = 0., n
                    for row in range(k+lane, n, 32):
                        magnitude = values[row]
                        if magnitude > best or (magnitude == best and row < candidate):
                            best, candidate = magnitude, row
                    candidates.append((best, candidate))
                for step in (16, 8, 4, 2, 1):
                    old = candidates[:]
                    for lane in range(32-step):
                        best, candidate = old[lane]
                        other, row = old[lane+step]
                        if other > best or (other == best and row < candidate):
                            candidates[lane] = other, row
                expected = max(range(k, n), key=values.__getitem__)
                self.assertEqual(candidates[0], (values[expected], expected))

    def test_warp_rhs_register_boundaries_and_pivoting(self):
        rng = random.Random(6174)
        for n in (1, 5, 16, 31, 32, 33, 48, 64, 65, 96):
            nrhs = n if n == 96 else 9
            a = [[complex(rng.uniform(-.01, .01), rng.uniform(-.01, .01)) +
                  (2. if row == col else 0.) for col in range(n)] for row in range(n)]
            a.reverse()  # Force swaps across both 32-row register boundaries.
            x = [[complex(rng.uniform(-1, 1), rng.uniform(-1, 1)) for _ in range(nrhs)]
                 for _ in range(n)]
            b = mm(a, x)
            lu, pivots = lu_factor(a)
            actual = register_solve(lu, pivots, b)
            self.assertLessEqual(max(abs(v-w) for r, s in zip(actual, x)
                                     for v, w in zip(r, s)), 1e-12, n)
            residual = add(mm(a, actual), b, -1)
            self.assertLessEqual(max(abs(x) for row in residual for x in row), 1e-12, n)

    def test_pade_coefficients_and_thresholds(self):
        for m, coeff in COEFFICIENTS.items():
            for j, value in enumerate(coeff):
                exact = Fraction(math.factorial(2*m-j)*math.factorial(m),
                                 math.factorial(2*m)*math.factorial(m-j)*math.factorial(j))
                self.assertEqual(Fraction(value, coeff[0]), exact)
        degrees = (3, 5, 7, 9, 13)
        for idx, threshold in enumerate(THETA[:-1]):
            self.assertEqual(pade_degree(threshold), degrees[idx])
            self.assertEqual(pade_degree(math.nextafter(threshold, math.inf)), degrees[idx+1])
        for exponent in (0, 1, 5, 100, 500, 1000):
            threshold = math.ldexp(THETA[-1], exponent)
            for norm in (math.nextafter(threshold, 0.), threshold,
                         math.nextafter(threshold, math.inf)):
                count = squarings(norm)
                self.assertLessEqual(math.ldexp(norm, -count), THETA[-1])
                if count:
                    self.assertGreater(math.ldexp(norm, 1-count), THETA[-1])

    def test_adaptive_pade_against_independent_taylor(self):
        rng = random.Random(314159)
        norms = (0., .01, .02, .2, .4, .9, 1.3, 2., 2.2, 5., 8., 20.)
        for n in (1, 3, 5):
            raw = [[complex(rng.uniform(-1, 1), rng.uniform(-1, 1)) for _ in range(n)]
                   for _ in range(n)]
            skew = [[raw[row][col]-raw[col][row].conjugate() for col in range(n)]
                    for row in range(n)]
            base_norm = one_norm(skew)
            for norm in norms:
                a = scaled(skew, norm/base_norm)
                actual, expected = optimized_pade(a), taylor(a)
                self.assertLessEqual(max(abs(v-w) for r, s in zip(actual, expected)
                                         for v, w in zip(r, s)), 1e-12, (n, norm))
                full = pade(a)
                self.assertLessEqual(max(abs(v-w) for r, s in zip(actual, full)
                                         for v, w in zip(r, s)), 1e-12, (n, norm))
        nilpotent = [[0j, 20.+3j, 0j], [0j, 0j, -2.+1j], [0j, 0j, 0j]]
        expected = add(add(eye(3), nilpotent), mm(nilpotent, nilpotent), .5)
        actual = optimized_pade(nilpotent)
        self.assertLessEqual(max(abs(v-w) for r, s in zip(actual, expected)
                                 for v, w in zip(r, s)), 1e-12)

    def test_shared_band_projection(self):
        rng = random.Random(161803)
        for n, channels in ((1, 2), (5, 3), (16, 5), (48, 5)):
            d = 2*n
            fields = [rng.uniform(-1., 1.) for _ in range(n*n*channels)]
            bands = [rng.uniform(-1., 1.) for _ in range(n*n*n)]
            pauli = [complex(rng.uniform(-1, 1), rng.uniform(-1, 1)) for _ in range(4*channels)]
            expected, actual = [0j]*(d*d), [None]*(d*d)

            def offset(diff):
                return 0 if diff == 0 else channels*(n+2*((diff-1)*n-(diff-1)*diff//2))

            for col in range(d):
                for row in range(d):
                    ro, co = row//2, col//2
                    diff, orbital = abs(ro-co), min(ro, co)
                    lanes, start = (2 if diff else 1)*channels, offset(diff)
                    normalization = 2**-.5 if diff else 1.
                    value = 0j
                    for channel in range(channels):
                        real = sum(bands[diff*n*n+k*n+orbital]*fields[start+k*lanes+channel]
                                   for k in range(n-diff))
                        imag = sum(bands[diff*n*n+k*n+orbital]*fields[start+k*lanes+channels+channel]
                                   for k in range(n-diff)) if diff else 0.
                        if ro < co:
                            imag = -imag
                        value += complex(real*normalization, imag*normalization)*pauli[4*channel+2*(row % 2)+col % 2]
                    expected[row+d*col] = value
            for diff in range(n):
                width, lanes, start = n-diff, (2 if diff else 1)*channels, offset(diff)
                normalization = 2**-.5 if diff else 1.
                projected = []
                for orbital in range(width):
                    for channel in range(channels):
                        real = sum(bands[diff*n*n+k*n+orbital]*fields[start+k*lanes+channel]
                                   for k in range(width))
                        imag = sum(bands[diff*n*n+k*n+orbital]*fields[start+k*lanes+channels+channel]
                                   for k in range(width)) if diff else 0.
                        projected.append(complex(real*normalization, imag*normalization))
                for orbital in range(width):
                    for vr in range(2):
                        for vc in range(2):
                            lo = 0j
                            for ch in range(channels):
                                lo += projected[orbital*channels+ch]*pauli[4*ch+2*vr+vc]
                            actual[2*(orbital+diff)+vr+d*(2*orbital+vc)] = lo
                            if diff:
                                hi = 0j
                                for ch in range(channels):
                                    hi += projected[orbital*channels+ch].conjugate()*pauli[4*ch+2*vr+vc]
                                actual[2*orbital+vr+d*(2*(orbital+diff)+vc)] = hi
            self.assertEqual(actual, expected, n)


if __name__ == "__main__":
    unittest.main()
