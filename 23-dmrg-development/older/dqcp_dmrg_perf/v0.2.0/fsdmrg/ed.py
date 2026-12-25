"""Small independent Fock-space checks (validation only, N <= 8).

Jordan-Wigner order = spin-orbital index; sector fixed by (Ne, 2Lz, Q13, Q24).
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla

from .model import Op, charges


def sector_states(nm: int, target):
    """Join complementary charges of two half strings in ascending bit order."""
    if not 1 <= nm <= 8:
        raise ValueError("full-vector checks limited to N <= 8")
    width = 2 * nm
    bits = np.arange(1 << width, dtype=np.int64)
    occ = (bits[:, None] >> np.arange(width)) & 1
    ch = np.asarray(charges(nm))
    left = {}
    for lo, q in enumerate(occ @ ch[:, :width].T):
        left.setdefault(tuple(q), []).append(lo)
    out = []
    for hi, q in enumerate(np.asarray(target) - occ @ ch[:, width:].T):
        out.extend((hi << width) | lo for lo in left.get(tuple(q), ()))
    return np.asarray(out, dtype=np.int64)


def _parity_below(s, o):
    return np.bitwise_count(s & ((1 << o) - 1)) & 1


def _annihilate(s, sign, o):
    ok = ((s >> o) & 1) == 1
    sign = np.where(_parity_below(s, o) == 1, -sign, sign)
    return s ^ (1 << o), sign, ok


def _create(s, sign, o):
    ok = ((s >> o) & 1) == 0
    sign = np.where(_parity_below(s, o) == 1, -sign, sign)
    return s ^ (1 << o), sign, ok


def _entries(op: Op, states: np.ndarray):
    """One partial permutation per normal-ordered monomial in a sorted basis."""
    n = states.size
    idx = np.arange(n)
    yield idx, idx, np.full(n, op.const)

    def indices(new, sign, i, v):
        j = np.searchsorted(states, new)
        good = (j < n)
        good[good] = states[j[good]] == new[good]
        return j[good], i[good], v * sign[good]

    for (a, b), v in op.one.items():
        mask = (1 << a) | (1 << b)
        i = np.flatnonzero((states & mask) == (1 << b))
        s, sg, _ = _annihilate(states[i], 1., b)
        s, sg, _ = _create(s, sg, a)
        yield indices(s, sg, i, v)
    for (a, b, c, d), v in op.two.items():
        if a == b or c == d:
            continue
        # On a normal-ordered string, the annihilated modes must be
        # occupied. Every other created mode must be empty.
        occupied = (1 << c) | (1 << d)
        mask = (1 << a) | (1 << b) | occupied
        i = np.flatnonzero((states & mask) == occupied)
        s, sg, _ = _annihilate(states[i], 1., d)
        s, sg, _ = _annihilate(s, sg, c)
        s, sg, _ = _create(s, sg, b)
        s, sg, _ = _create(s, sg, a)
        yield indices(s, sg, i, v)


def matrix(op: Op, states: np.ndarray) -> sp.csr_matrix:
    n = states.size
    rows, cols, vals = zip(*_entries(op, states))
    return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))


def apply_columns(op: Op, states: np.ndarray, vectors: np.ndarray) -> np.ndarray:
    """Apply a real operator to all Ritz columns without materializing the matrix."""
    if vectors.ndim != 2 or vectors.shape[0] != len(states):
        raise ValueError("expected one vector row per basis state")
    result = np.zeros_like(vectors, dtype=np.result_type(vectors, float))
    for row, col, value in _entries(op, states):
        # A fixed string acts by XOR on its allowed inputs, so row is unique
        # within this term. Contributions from other strings add sequentially.
        result[row] += value[:, None] * vectors[col]
    return result


def lowest(H: sp.csr_matrix, k: int):
    if H.shape[0] <= 400:
        e, v = np.linalg.eigh(H.toarray())
        return e[:k], v[:, :k]
    e, v = sla.eigsh(H, k=min(k, H.shape[0] - 2), which="SA", tol=1e-13)
    o = np.argsort(e)
    return e[o], v[:, o]


def classify(nm, target, ops: dict, k=12):
    """Lowest k states of ops['H'] in a sector, with expectation values of the other operators."""
    st = sector_states(nm, target)
    mats = {name: matrix(o, st) for name, o in ops.items()}
    e, v = lowest(mats["H"], k)
    out = []
    for i in range(e.size):
        row = {"E": float(e[i])}
        for name, M in mats.items():
            if name != "H":
                row[name] = float(v[:, i] @ (M @ v[:, i]))
        out.append(row)
    return st.size, out
