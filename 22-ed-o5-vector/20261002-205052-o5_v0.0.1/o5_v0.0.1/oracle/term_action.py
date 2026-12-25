"""Sparse bitmask action of authoritative exported O5Vector model terms.

Fock ket = c†_0 c†_1 ... |vac> with occupied indices ascending.
All actions are right-to-left; each c/c† gets (-1)**popcount(lower bits).
No parent-sector configuration enumeration or many-body matrix is used.
"""
from __future__ import annotations
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
import json
from typing import Mapping, Sequence
from collections import OrderedDict
import sys

State = dict[int, complex]

@dataclass(frozen=True)
class Term:
    coefficient: complex
    # (creation: 1 or annihilation: 0, zero-based mode), LEFT to RIGHT.
    ops: tuple[tuple[int, int], ...]

def act_string(mask: int, ops: Sequence[tuple[int, int]]) -> tuple[int, int] | None:
    """Return (output mask, fermionic sign); None for Pauli-forbidden action."""
    sign = 1
    for create, mode in reversed(ops):
        bit = 1 << mode
        occupied = bool(mask & bit)
        if occupied == bool(create):
            return None
        if (mask & (bit - 1)).bit_count() & 1:
            sign = -sign
        mask ^= bit
    return mask, sign

def apply_terms(state: Mapping[int, complex], terms: Sequence[Term], *, atol: float = 0.0) -> State:
    """Apply terms to a sparse ket. Never prune an intermediate contribution."""
    out: State = {}
    for mask, amplitude in state.items():
        if not amplitude:
            continue
        for term in terms:
            result = act_string(mask, term.ops)
            if result is not None:
                dest, sign = result
                out[dest] = out.get(dest, 0j) + sign * term.coefficient * amplitude
    return {k: v for k, v in out.items() if abs(v) > atol}

@lru_cache(maxsize=8)
def load_model(n: int, directory: str | None = None) -> dict[str, tuple[Term, ...]]:
    """Load N=3,4,6 exports once; file coefficients include all contractions."""
    path = (Path(directory) if directory else Path(__file__).parent) / f"terms_n{n}.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    if data["Norb"] != n or data["Nf"] != 6 or data["schema"] != 1:
        raise ValueError("Incompatible term export")
    result = {}
    for name, entries in data["terms"].items():
        terms = []
        for re, im, cstr in entries:
            ops = tuple((p, idx - 1) for p, idx in zip(cstr[::2], cstr[1::2]) if p != -1)
            if any(p not in (0,1) or not 0 <= idx < 6*n for p, idx in ops):
                raise ValueError("Invalid operator string")
            terms.append(Term(complex(re, im), ops))
        result[name] = tuple(terms)
    return result

class TermOperator:
    """One-column-at-a-time sparse action with bounded column cache.

    Grouping by required annihilation mask avoids checking every term per
    input determinant. Exported SimplifyTerms outputs must be normal ordered.
    """
    def __init__(self, terms: Sequence[Term], cache_size: int = 4096, cache_mib: float = 8):
        if cache_size < 0 or cache_mib < 0:
            raise ValueError("Cache limits must be nonnegative")
        groups = {}
        for term in terms:
            kinds = [p for p, _ in term.ops]
            if kinds != sorted(kinds, reverse=True):
                raise ValueError("TermOperator requires normal-ordered terms")
            required = sum(1 << idx for p, idx in term.ops if p == 0)
            groups.setdefault(required, []).append(term)
        self.groups = tuple((required, tuple(ts)) for required, ts in groups.items())
        self.cache_size = cache_size
        self.cache_budget_bytes = int(cache_mib * 1024**2)
        self._cache = OrderedDict()
        self.cache_stats = {"bytes":0,"peak_bytes":0,"hits":0,"misses":0,
                            "evictions":0,"oversized_skips":0,"budget_bytes":self.cache_budget_bytes}

    def column(self, mask: int) -> tuple[tuple[int, complex], ...]:
        if mask in self._cache:
            self.cache_stats["hits"] += 1
            self._cache.move_to_end(mask)
            return self._cache[mask][0]
        self.cache_stats["misses"] += 1
        column = self._column(mask)
        # Conservatively charge all reachable pair/int/complex allocations,
        # including shared small integers, plus 256 B for OrderedDict bookkeeping.
        size = 256 + sys.getsizeof(mask) + sys.getsizeof(column)
        size += sum(sys.getsizeof(pair)+sys.getsizeof(pair[0])+sys.getsizeof(pair[1]) for pair in column)
        if self.cache_size == 0 or size > self.cache_budget_bytes:
            self.cache_stats["oversized_skips"] += 1
            return column
        while self._cache and (len(self._cache) >= self.cache_size or
                               self.cache_stats["bytes"] + size > self.cache_budget_bytes):
            _, (_, old_size) = self._cache.popitem(last=False)
            self.cache_stats["bytes"] -= old_size
            self.cache_stats["evictions"] += 1
        self._cache[mask] = (column, size)
        self.cache_stats["bytes"] += size
        self.cache_stats["peak_bytes"] = max(self.cache_stats["peak_bytes"], self.cache_stats["bytes"])
        return column

    def _column(self, mask: int) -> tuple[tuple[int, complex], ...]:
        out = {}
        for required, terms in self.groups:
            if mask & required != required:
                continue
            for term in terms:
                result = act_string(mask, term.ops)
                if result is not None:
                    dest, sign = result
                    out[dest] = out.get(dest, 0j) + sign * term.coefficient
        return tuple((dest, value) for dest, value in out.items() if value != 0)

    def __call__(self, state: Mapping[int, complex], *, atol: float = 0.0) -> State:
        out = {}
        for mask, amplitude in state.items():
            if amplitude:
                for dest, value in self.column(mask):
                    out[dest] = out.get(dest, 0j) + value * amplitude
        return {k: v for k, v in out.items() if abs(v) > atol}

def hamiltonian_terms(n: int, U1: float, h1: float) -> tuple[Term, ...]:
    model = load_model(n)
    return tuple(Term(scale*t.coefficient, t.ops)
                 for name, scale in (("density",1.0),("gradient",-U1),("field",h1))
                 for t in model[name] if scale*t.coefficient != 0)

def inner(left: Mapping[int, complex], right: Mapping[int, complex]) -> complex:
    return sum(complex(a).conjugate()*right.get(mask, 0j) for mask, a in left.items())
