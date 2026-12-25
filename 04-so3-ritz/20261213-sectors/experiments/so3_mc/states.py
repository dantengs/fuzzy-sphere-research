"""Local amplitudes for definite (ell, C2, parity). No basis list or spectral input."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
from math import comb, factorial, sqrt

import numpy as np

CHANNELS = ("vac", "J", "phi", "T")
PAIRS = ((0, 3), (1, 2))
CACHE = 2048


def shell(n, bits):
    """Uniform S^4 average of a two-filled-flavor Slater determinant."""
    counts = [0] * 16
    for j in range(n):
        pair = (bits >> (4*j)) & 15
        if pair.bit_count() != 2:
            return 0.
        counts[pair] += 1
    p, q, r, u = (counts[k] for k in (9, 6, 3, 5))
    if r != counts[12] or u != counts[10]:
        return 0.
    k = r + u
    return ((-1)**r * 6 * factorial(p+k+1) * factorial(q+k+1)
            * factorial(r) * factorial(u) / (factorial(n+3) * factorial(k+1)))


def contact(n):
    """Group all orbital terms of A_ff' by t and flavor."""
    table = []
    for t in range(2*n-1):
        modes = {}
        for f, h in combinations(range(4), 2):
            modes[f, h] = [
                (1 << (4*i+f), 1 << (4*(t-i)+h),
                 sqrt(comb(n-1, i)*comb(n-1, t-i)/comb(2*n-2, t)))
                for i in range(max(0, t-n+1), min(n, t+1))]
        table.append(modes)
    return table


def toggle(bits, i, j):
    """Toggle mode i first, then j. Modes specified by one-bit masks."""
    tmp = bits ^ i
    odd = ((bits & (i-1)).bit_count() + (tmp & (j-1)).bit_count()) & 1
    return tmp ^ j, 1 - 2*odd


class Local:
    """Each row is computed from the occupied modes. Caches have fixed capacity."""
    def __init__(self, n, g, cache=CACHE):
        self.n, self.g = n, g
        self.unit = 2*n - 1
        self.shift = 2*self.unit
        self.table = contact(n)
        self.row = lru_cache(cache)(self._row)
        self.shell = lru_cache(cache)(lambda x: shell(n, x))
        self.power = lru_cache(6*cache)(self._power)

    def _row(self, x):
        """Nonzero elements of B=(H-shift)/unit, and rank-two pair insertion on A."""
        n = self.n
        row = defaultdict(float)
        row[x] = -self.shift
        stress = 0.
        for t, modes in enumerate(self.table):
            quad = 3*(t-n+1)**2 - n*(n-1)
            for f, left in modes.items():
                for i, j, a in left:
                    occupied = x & (i | j)
                    if occupied == (i | j):
                        mid, sign = toggle(x, i, j)
                        for h in PAIRS if f in PAIRS else (f,):
                            for k, l, b in modes[h]:
                                if mid & (k | l):
                                    continue
                                y, s = toggle(mid, l, k)
                                w = sign*s*a*b
                                row[y] += (2*(h == f) - self.g*(f in PAIRS))*w
                                if f in PAIRS:
                                    stress += quad*w*self.shell(y)
                    elif not occupied and f in PAIRS:
                        mid, sign = toggle(x, j, i)
                        for h in PAIRS:
                            for k, l, b in modes[h]:
                                if mid & (k | l) != (k | l):
                                    continue
                                y, s = toggle(mid, k, l)
                                stress += quad*sign*s*a*b*self.shell(y)
        edges = tuple((y, w/self.unit) for y, w in sorted(row.items()) if w)
        return edges, stress/(2*n*(n-1))

    def _power(self, x, k):
        """Return (B^k seed)(x) for all channels by a fixed-depth local recursion."""
        edges, stress = self.row(x)
        if k:
            v = np.zeros(len(CHANNELS))
            for y, w in edges:
                v += w*self.power(y, k-1)
            return v
        a = self.shell(x)
        jz = phi = 0
        for i in range(self.n):
            pair = (x >> (4*i)) & 15
            jz += (2*i-self.n+1)*((pair & 3).bit_count() - (pair & 12).bit_count())
            phi += (pair & 9).bit_count() - (pair & 6).bit_count()
        return np.array([a, a*jz/2, a*phi, stress])


def sampler(n):
    """Count completions and unrank a uniform configuration at M=Q1=Q2=0."""
    @lru_cache(None)
    def count(j, total, up, even, orb):
        if min(total, up, even, orb) < 0 or max(up, even, total-up, total-even) > 2*j:
            return 0
        if not j:
            return int(total == up == even == orb == 0)
        return sum(count(*next_key) for _, next_key in branches(j, total, up, even, orb))

    def branches(j, total, up, even, orb):
        for b in range(16):
            k = b.bit_count()
            yield b, (j-1, total-k, up-(b & 3).bit_count(),
                      even-(b & 5).bit_count(), orb-(j-1)*k)

    start = (n, 2*n, n, n, n*(n-1))
    size = count(*start)

    @lru_cache(CACHE)
    def unrank(rank):
        if not 0 <= rank < size:
            raise ValueError(rank)
        key, x = start, 0
        while key[0]:
            for b, nxt in branches(*key):
                ways = count(*nxt)
                if rank < ways:
                    x = (x << 4) | b
                    key = nxt
                    break
                rank -= ways
            else:
                raise ArithmeticError("counting inconsistency")
        return x

    return size, unrank
