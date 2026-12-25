"""Closed one/two/three-pair Wick contractions with bounded scalar caches.

This retains the original PairKernel registration and the four-pair reference
recurrence. No many-body vectors are formed. Trace-reversal reductions below
require the TOTAL registered pair matrix to be antisymmetric; its individual
Kronecker summands need not be antisymmetric.
"""
from collections import OrderedDict
from itertools import permutations, product
import numpy as np

from contractions.pair_kernel import PairKernel


class _FlatScalarCache:
    """LRU for flat integer tuple keys, with conservative O(1) byte charging.

    Charge includes tuple/integers/complex/dict-node slack, intentionally counts
    shared integer storage repeatedly, and is not a claim about total RSS.
    """
    def __init__(self, budget):
        self.budget = max(0, int(budget))
        self.data = OrderedDict()
        self.bytes = self.peak = 0
        self.hits = self.misses = self.evictions = 0

    @staticmethod
    def charge(key):
        # Fallback recurrence uses nested keys; they are flattened at its adapter.
        return 512 + 40 * len(key)

    def get(self, key):
        value = self.data.get(key)
        if value is None:
            self.misses += 1
        else:
            self.hits += 1
            self.data.move_to_end(key)
        return value

    def put(self, key, value):
        cost = self.charge(key)
        if cost > self.budget:
            return
        if key in self.data:
            self.data.move_to_end(key)
            self.data[key] = complex(value)
            return
        while self.bytes + cost > self.budget:
            old, _ = self.data.popitem(last=False)
            self.bytes -= self.charge(old)
            self.evictions += 1
        self.data[key] = complex(value)
        self.bytes += cost
        self.peak = max(self.peak, self.bytes)

    def clear(self):
        self.data.clear()
        self.bytes = 0


class _FallbackCache:
    """Flatten only the rare r=4 baseline's nested keys into the shared cache."""
    def __init__(self, cache):
        self.cache = cache

    @staticmethod
    def flatten(key):
        def encode(x):
            if isinstance(x, tuple):
                return (-(len(x) + 1),) + tuple(v for y in x for v in encode(y))
            if isinstance(x, str):
                return ({"overlap": -100, "connected": -101,
                         "flavour_trace": -102, "orbital_trace": -103}[x],)
            return (int(x),)
        return (-999,) + encode(key)

    def get(self, key):
        return self.cache.get(self.flatten(key))

    def put(self, key, value):
        return self.cache.put(self.flatten(key), value)


_PERM3 = tuple(permutations(range(3)))
_OTHER3 = ((1, 2), (0, 2), (0, 1))


class FastPairKernel(PairKernel):
    """Drop-in PairKernel; flavour protection is carved from cache_bytes."""
    def __init__(self, cache_bytes=64 * 1024**2, max_pairs=4, validate=True,
                 flavour_cache_bytes=1024**2):
        super().__init__(cache_bytes=0, max_pairs=max_pairs, validate=validate)
        budget = max(0, int(cache_bytes))
        flavour = min(max(0, int(flavour_cache_bytes)), budget // 4)
        self._regular = _FlatScalarCache(budget - flavour)
        self._flavour_cache = _FlatScalarCache(flavour)
        self._cache = _FallbackCache(self._regular)
        self._fast_evaluations = 0
        self._fallback_calls = 0
        self._pure_sectors = {}
        self._sector_factorizations = 0
        self._coalesced_terms = 0

    def register_terms(self, terms, key=None):
        terms = tuple((np.asarray(k, dtype=np.complex128),
                       np.asarray(f, dtype=np.complex128)) for k, f in terms)
        if not terms:
            raise ValueError("at least one Kronecker term is required")
        original = len(terms)
        shape = (terms[0][0].shape, terms[0][1].shape)
        if any((k.shape, f.shape) != shape for k, f in terms):
            raise ValueError("all pair terms must have the same factor shapes")
        # Bilinearity: K1 tensor F + K2 tensor F = (K1+K2) tensor F.
        # No tolerance or projection: combine only exactly identical factors.
        # Repeat the two grouping directions only while term count decreases.
        while True:
            before = len(terms)
            for common_index in (1, 0):
                groups = {}
                for k, f in terms:
                    common, varying = (f, k) if common_index else (k, f)
                    digest = (common.shape, common.tobytes())
                    if digest in groups:
                        saved, summed = groups[digest]
                        groups[digest] = (saved, summed + varying)
                    else:
                        groups[digest] = (common, varying)
                terms = tuple((varying, common) if common_index else (common, varying)
                              for common, varying in groups.values()
                              if np.any(common) and np.any(varying))
            if not terms:
                terms = ((np.zeros(shape[0], dtype=complex),
                          np.zeros(shape[1], dtype=complex)),)
                break
            if len(terms) >= before:
                break
        self._coalesced_terms += original - len(terms)
        return super().register_terms(terms, key=key)

    def _pure_sector(self, pair):
        sector = self._pure_sectors.get(pair)
        if sector is not None:
            return sector
        # Last flavour is scalar. A safe sufficient test on every summand
        # identifies a pair entirely inside one of two disjoint mode sets.
        ss = vv = True
        for _, fid in self._pairs[pair]:
            f = self._flavour[fid][0]
            ss = ss and not (np.any(f[:-1, :]) or np.any(f[:, :-1]))
            vv = vv and not (np.any(f[-1, :]) or np.any(f[:, -1]))
        sector = 1 if ss else (2 if vv else 3)
        self._pure_sectors[pair] = sector
        return sector

    def _overlap(self, bra, ket):
        r = len(bra)
        if not r:
            return 1 + 0j
        if ket < bra:
            return self._overlap(ket, bra).conjugate()
        key = (0,) + bra + ket
        result = self._regular.get(key)
        if result is not None:
            return result
        self._fast_evaluations += 1
        if r > 1:
            bs = tuple(self._pure_sector(b) for b in bra)
            ks = tuple(self._pure_sector(a) for a in ket)
            if 3 not in bs and 3 not in ks:
                nb, nk = bs.count(1), ks.count(1)
                if nb != nk:
                    self._regular.put(key, 0j)
                    return 0j
                if 0 < nb < r:
                    # Pair creators are even, so tensor-factor regrouping
                    # introduces no fermionic sign.
                    result = self._overlap(tuple(b for b, s in zip(bra, bs) if s == 1),
                                           tuple(a for a, s in zip(ket, ks) if s == 1))
                    result *= self._overlap(tuple(b for b, s in zip(bra, bs) if s == 2),
                                            tuple(a for a, s in zip(ket, ks) if s == 2))
                    self._sector_factorizations += 1
                    self._regular.put(key, result)
                    return result
        if r > 3:
            # A mixed four-pair word has already split into at most three
            # pairs per disjoint mode sector. Only unsplit words need the
            # reference recurrence (in particular, four vector-only pairs).
            self._fallback_calls += 1
            result = super()._overlap(bra, ket)
            self._regular.put(key, result)
            return result
        if r == 1:
            result = 0.5 * self._pair_trace(bra, ket)
        elif r == 2:
            b0, b1 = bra; a0, a1 = ket
            result = (self._one(b0, a0) * self._one(b1, a1)
                      + self._one(b0, a1) * self._one(b1, a0)
                      - self._pair_trace(bra, ket))
        else:
            t = [[self._one(b, a) for a in ket] for b in bra]
            result = sum(t[0][p[0]] * t[1][p[1]] * t[2][p[2]] for p in _PERM3)
            for i, (ib, jb) in enumerate(_OTHER3):
                for j, (ia, ja) in enumerate(_OTHER3):
                    if t[i][j] != 0:
                        result -= t[i][j] * self._pair_trace(
                            (bra[ib], bra[jb]), (ket[ia], ket[ja]))
            result += sum(self._pair_trace(bra, tuple(ket[i] for i in p)) for p in _PERM3)
        self._regular.put(key, result)
        return result

    def _one(self, b, a):
        return self._overlap((b,), (a,))

    def _pair_trace(self, bra, ket):
        r = len(bra)
        conjugate = False
        if r <= 2:
            # For antisymmetric total matrices tr(B0†A0B1†A1) is symmetric
            # independently in the two B's and two A's (transpose + cyclicity).
            bra, ket = tuple(sorted(bra)), tuple(sorted(ket))
            if ket < bra:
                bra, ket = ket, bra
                conjugate = True
        key = (1,) + bra + ket
        value = self._regular.get(key)
        if value is None:
            value = 0j
            for bt in product(*(self._pairs[idx] for idx in bra)):
                for kt in product(*(self._pairs[idx] for idx in ket)):
                    fw = tuple(v for b, a in zip(bt, kt) for v in (b[1], a[1]))
                    flavour = self._trace_flat(fw, 1)
                    if flavour == 0:
                        self._flavour_zero_skips += 1
                        continue
                    kw = tuple(v for b, a in zip(bt, kt) for v in (b[0], a[0]))
                    value += flavour * self._trace_flat(kw, 0)
            self._regular.put(key, value)
        return value.conjugate() if conjugate else value

    def _trace_flat(self, word, which):
        cache = self._flavour_cache if which else self._regular
        key = word if which else (2,) + word
        value = cache.get(key)
        if value is not None:
            return value
        self._trace_evals += 1
        factors = self._flavour if which else self._orbital
        if len(word) == 2:
            value = complex(np.vdot(factors[word[0]][0], factors[word[1]][0]))
        else:
            matrix = factors[word[0]][1] @ factors[word[1]][0]
            for i in range(2, len(word), 2):
                matrix = (matrix @ factors[word[i]][1]) @ factors[word[i + 1]][0]
            value = complex(np.trace(matrix))
        cache.put(key, value)
        return value

    def _factor_trace(self, word, which):
        return self._trace_flat(tuple(v for pair in word for v in pair), which)

    def clear_cache(self):
        self._regular.clear()
        self._flavour_cache.clear()

    def stats(self):
        caches = (self._regular, self._flavour_cache)
        factor_bytes = sum(m.nbytes + adj.nbytes
                           for m, adj in self._orbital + self._flavour)
        return dict(backend="FastPairKernel_closed_r123", overlap_calls=self._calls,
                    registered_pairs=len(self._pairs), orbital_factors=len(self._orbital),
                    flavour_factors=len(self._flavour), registered_factor_array_bytes=factor_bytes,
                    connected_evaluations=self._connected_evals,
                    fast_overlap_evaluations=self._fast_evaluations,
                    fallback_r4_calls=self._fallback_calls,
                    pure_sector_factorizations=self._sector_factorizations,
                    registration_terms_coalesced=self._coalesced_terms,
                    factor_trace_evaluations=self._trace_evals,
                    flavour_zero_skips=self._flavour_zero_skips,
                    cache_hits=sum(c.hits for c in caches),
                    cache_misses=sum(c.misses for c in caches),
                    cache_entries=sum(len(c.data) for c in caches),
                    cache_evictions=sum(c.evictions for c in caches),
                    cache_accounted_bytes=sum(c.bytes for c in caches),
                    cache_peak_accounted_bytes=sum(c.peak for c in caches),
                    cache_budget_bytes=sum(c.budget for c in caches),
                    regular_cache_bytes=self._regular.bytes,
                    protected_flavour_cache_bytes=self._flavour_cache.bytes,
                    protected_flavour_cache_budget=self._flavour_cache.budget,
                    protected_flavour_hits=self._flavour_cache.hits,
                    protected_flavour_misses=self._flavour_cache.misses,
                    cache_accounting="conservative flat scalar-entry accounting; not process RSS")
