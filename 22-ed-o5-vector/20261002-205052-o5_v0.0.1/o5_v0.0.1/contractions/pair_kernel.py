"""Exact pair-product overlaps using linked Wick cycles, never Fock vectors.

P+(A) = 1/2 sum_ij A_ij c+_i c+_j, A = sum_t K_t tensor F_t.
All source occurrences are distinguished even when registered pair IDs repeat.
The cache budget covers conservatively charged scalar cache entries; registered
single-particle factors are persistent and reported separately in ``stats``.
"""
from __future__ import annotations

from collections import OrderedDict
from itertools import combinations, permutations, product
import hashlib
import sys
import numpy as np


class _ScalarLRU:
    def __init__(self, budget):
        self.budget = max(0, int(budget))
        self.data = OrderedDict()
        self.bytes = 0
        self.peak = 0
        self.hits = self.misses = self.evictions = 0

    @staticmethod
    def charge(key):
        # Deliberately count shared tuple members repeatedly, plus dict/node
        # overhead, so this is a conservative accounting budget, not RSS.
        def size(x):
            return sys.getsizeof(x) + (sum(size(v) for v in x)
                                      if isinstance(x, tuple) else 0)
        return size(key) + sys.getsizeof(0j) + 192

    def get(self, key):
        item = self.data.get(key)
        if item is None:
            self.misses += 1
            return None
        self.hits += 1
        self.data.move_to_end(key)
        return item[0]

    def put(self, key, value):
        charge = self.charge(key)
        if charge > self.budget:
            return
        old = self.data.pop(key, None)
        if old is not None:
            self.bytes -= old[1]
        while self.bytes + charge > self.budget:
            _, (_, removed) = self.data.popitem(last=False)
            self.bytes -= removed
            self.evictions += 1
        self.data[key] = (complex(value), charge)
        self.bytes += charge
        self.peak = max(self.peak, self.bytes)

    def clear(self):
        self.data.clear()
        self.bytes = 0


class PairKernel:
    """Register antisymmetric single-particle pairs and contract their products.

    ``register`` does not normalize its arguments.  ``register_terms`` accepts
    a sum of Kronecker terms, useful for hA + Ah.T insertions; individual terms
    need not be antisymmetric, but their sum must be.  Matrices returned by
    ``factors`` are read-only.  The default limits products to four pairs.
    """
    def __init__(self, cache_bytes=64 * 1024**2, max_pairs=4, validate=True):
        self.max_pairs = int(max_pairs)
        if self.max_pairs < 0:
            raise ValueError("max_pairs must be nonnegative")
        self.validate = bool(validate)
        self._cache = _ScalarLRU(cache_bytes)
        self._orbital = []
        self._flavour = []
        self._factor_index = ({}, {})
        self._pairs = []
        self._pair_index = {}
        self._keys = {}
        self._shape = None
        self._calls = 0
        self._connected_evals = 0
        self._trace_evals = 0
        self._flavour_zero_skips = 0

    def _intern(self, matrix, which):
        mat = np.array(matrix, dtype=np.complex128, order="C", copy=True)
        if mat.ndim != 2 or mat.shape[0] != mat.shape[1]:
            raise ValueError("Kronecker factors must be square matrices")
        if not np.all(np.isfinite(mat)):
            raise ValueError("pair matrices must be finite")
        digest = (mat.shape, hashlib.blake2b(mat.tobytes(), digest_size=16).digest())
        collection = self._orbital if which == 0 else self._flavour
        bucket = self._factor_index[which].setdefault(digest, [])
        for idx in bucket:
            if np.array_equal(collection[idx][0], mat):
                return idx
        adj = mat.conj().T.copy()
        mat.flags.writeable = False
        adj.flags.writeable = False
        idx = len(collection)
        collection.append((mat, adj))
        bucket.append(idx)
        return idx

    def register(self, K, F, key=None):
        return self.register_terms(((K, F),), key=key)

    def register_terms(self, terms, key=None):
        terms = tuple((np.asarray(k, dtype=np.complex128),
                       np.asarray(f, dtype=np.complex128)) for k, f in terms)
        if not terms:
            raise ValueError("at least one Kronecker term is required")
        shape = (terms[0][0].shape, terms[0][1].shape)
        if any((k.shape, f.shape) != shape for k, f in terms):
            raise ValueError("all pair terms must have the same factor shapes")
        if any(len(s) != 2 or s[0] != s[1] for s in shape):
            raise ValueError("Kronecker factors must be square matrices")
        if self._shape is not None and self._shape != shape:
            raise ValueError("all registered pairs must share factor dimensions")
        if self.validate:
            # This is only a 6n by 6n single-particle matrix, never a many-body
            # matrix. Production contractions below stay Kronecker-factored.
            matrix = sum((np.kron(k, f) for k, f in terms))
            scale = np.linalg.norm(matrix)
            if np.linalg.norm(matrix + matrix.T) > 1e-12 * max(scale, 1.0):
                raise ValueError("the registered pair matrix is not antisymmetric")
        ids = tuple(sorted((self._intern(k, 0), self._intern(f, 1))
                           for k, f in terms))
        if key is not None and key in self._keys:
            idx = self._keys[key]
            if self._pairs[idx] != ids:
                raise ValueError("registration key already names a different pair")
            return idx
        idx = self._pair_index.get(ids)
        if idx is None:
            idx = len(self._pairs)
            self._pairs.append(ids)
            self._pair_index[ids] = idx
        if key is not None:
            self._keys[key] = idx
        self._shape = shape
        return idx

    def factors(self, pair_id):
        """Return read-only (K,F) terms defining a registered pair."""
        self._check_id(pair_id)
        return tuple((self._orbital[k][0], self._flavour[f][0])
                     for k, f in self._pairs[int(pair_id)])

    def _check_id(self, idx):
        if not isinstance(idx, (int, np.integer)) or not 0 <= idx < len(self._pairs):
            raise ValueError("unknown pair ID: %r" % (idx,))

    @staticmethod
    def _canonical_words(bra, ket):
        if ket < bra:
            return ket, bra, True
        return bra, ket, False

    def overlap(self, bra_ID_tuple, ket_ID_tuple):
        """Return <prod P+(bra)|prod P+(ket)>, including repeated IDs."""
        self._calls += 1
        bra = tuple(sorted(bra_ID_tuple))
        ket = tuple(sorted(ket_ID_tuple))
        for idx in bra + ket:
            self._check_id(idx)
        if max(len(bra), len(ket)) > self.max_pairs:
            raise ValueError("pair product exceeds max_pairs")
        if len(bra) != len(ket):
            return 0j
        return self._overlap(bra, ket)

    def _overlap(self, bra, ket):
        if not bra:
            return 1 + 0j
        bra, ket, conjugate = self._canonical_words(bra, ket)
        key = ("overlap", bra, ket)
        value = self._cache.get(key)
        if value is None:
            r = len(bra)
            value = 0j
            # Partition into connected components, fixing the first bra source
            # in the first component. Sources are positional, not unique IDs.
            for size in range(1, r + 1):
                for rest in combinations(range(1, r), size - 1):
                    ib = (0,) + rest
                    cb = tuple(bra[i] for i in ib)
                    rb = tuple(bra[i] for i in range(r) if i not in ib)
                    for ik in combinations(range(r), size):
                        ck = tuple(ket[i] for i in ik)
                        rk = tuple(ket[i] for i in range(r) if i not in ik)
                        connected = self._connected(cb, ck)
                        if connected:
                            value += connected * self._overlap(rb, rk)
            self._cache.put(key, value)
        return value.conjugate() if conjugate else value

    def _connected(self, bra, ket):
        bra, ket, conjugate = self._canonical_words(bra, ket)
        key = ("connected", bra, ket)
        value = self._cache.get(key)
        if value is None:
            self._connected_evals += 1
            # Coefficient of log F. Cyclic invariance fixes one bra source;
            # the original 1/(2k) becomes 1/2, with (-1)^(k+1).
            total = 0j
            for tail in permutations(bra[1:]):
                ordered_bra = (bra[0],) + tail
                for ordered_ket in permutations(ket):
                    total += self._pair_trace(ordered_bra, ordered_ket)
            value = (0.5 if len(bra) % 2 else -0.5) * total
            self._cache.put(key, value)
        return value.conjugate() if conjugate else value

    def _pair_trace(self, bra, ket):
        total = 0j
        for bt in product(*(self._pairs[idx] for idx in bra)):
            for kt in product(*(self._pairs[idx] for idx in ket)):
                fw = tuple((b[1], a[1]) for b, a in zip(bt, kt))
                flavour = self._factor_trace(fw, 1)
                if flavour == 0:
                    self._flavour_zero_skips += 1
                    continue
                kw = tuple((b[0], a[0]) for b, a in zip(bt, kt))
                total += flavour * self._factor_trace(kw, 0)
        return total

    def _factor_trace(self, word, which):
        word = min(word[i:] + word[:i] for i in range(len(word)))
        key = ("flavour_trace" if which else "orbital_trace", word)
        value = self._cache.get(key)
        if value is None:
            self._trace_evals += 1
            factors = self._flavour if which else self._orbital
            b, a = word[0]
            matrix = factors[b][1] @ factors[a][0]
            for b, a in word[1:]:
                matrix = (matrix @ factors[b][1]) @ factors[a][0]
            value = complex(np.trace(matrix))
            self._cache.put(key, value)
        return value

    def clear_cache(self):
        """Drop contraction caches, preserving registered pairs and counters."""
        self._cache.clear()

    def stats(self):
        c = self._cache
        factor_bytes = sum(m.nbytes + adj.nbytes
                           for m, adj in self._orbital + self._flavour)
        return dict(overlap_calls=self._calls,
                    registered_pairs=len(self._pairs),
                    orbital_factors=len(self._orbital),
                    flavour_factors=len(self._flavour),
                    registered_factor_array_bytes=factor_bytes,
                    connected_evaluations=self._connected_evals,
                    factor_trace_evaluations=self._trace_evals,
                    flavour_zero_skips=self._flavour_zero_skips,
                    cache_hits=c.hits, cache_misses=c.misses,
                    cache_entries=len(c.data), cache_evictions=c.evictions,
                    cache_accounted_bytes=c.bytes,
                    cache_peak_accounted_bytes=c.peak,
                    cache_budget_bytes=c.budget,
                    cache_accounting="conservative scalar-entry accounting; not process RSS")
