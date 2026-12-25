"""Small independent Fock-space ED (validation only, N <= 6).

Jordan-Wigner order = spin-orbital index; sector fixed by (Ne, 2Lz, Q13, Q24).
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla

from .model import Op, charges


def sector_states(nm: int, target):
    no = 4 * nm
    if no > 26:
        raise ValueError("ED oracle limited to N <= 6")
    ne, lz2, q13, q24 = target
    st = np.arange(1 << no, dtype=np.int64)
    st = st[np.bitwise_count(st) == ne]
    ch = charges(nm)
    tot = [np.zeros(st.size, np.int64) for _ in range(3)]
    for o in range(no):
        occ = (st >> o) & 1
        tot[0] += occ * ch[1][o]
        tot[1] += occ * ch[2][o]
        tot[2] += occ * ch[3][o]
    keep = (tot[0] == lz2) & (tot[1] == q13) & (tot[2] == q24)
    return st[keep]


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


def matrix(op: Op, states: np.ndarray) -> sp.csr_matrix:
    n = states.size
    rows, cols, vals = [np.arange(n)], [np.arange(n)], [np.full(n, op.const)]
    idx = np.arange(n)

    def push(new, sign, ok, v):
        new, sign, i = new[ok], sign[ok], idx[ok]
        j = np.searchsorted(states, new)
        good = (j < n)
        good[good] = states[j[good]] == new[good]
        rows.append(j[good]); cols.append(i[good]); vals.append(v * sign[good])

    one = np.ones(n)
    for (a, b), v in op.one.items():
        s, sg, ok1 = _annihilate(states, one, b)
        s, sg, ok2 = _create(s, sg, a)
        push(s, sg, ok1 & ok2, v)
    for (a, b, c, d), v in op.two.items():
        s, sg, k1 = _annihilate(states, one, d)
        s, sg, k2 = _annihilate(s, sg, c)
        s, sg, k3 = _create(s, sg, b)
        s, sg, k4 = _create(s, sg, a)
        push(s, sg, k1 & k2 & k3 & k4, v)
    return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))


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
