"""Physical Sp(4) -> SU(2)_A x SU(2)_B embeddings at fixed orbital occupations.

Fock bits 4*m+f use the model's original (A+, B+, A-, B-) order.  Columns of
T[a,b][x,y] are AB highest magnetic components of one branch, one column per
copy of the parent.  Different branches have *the same* copy coordinates.
Never take separate QR/SVD gauges of these columns across branches.
"""
from collections import defaultdict
from functools import lru_cache
from math import comb, prod
from operator import index

import numpy as np
from scipy.linalg import qr
from scipy.sparse import coo_matrix, vstack

from fsdmrg import ed, model
from multiplet_bounds import AB, C2, dimension
from spin5_budget import _weyl, branches


_TOL = 1.e-10


def _check(a):
    if a.size and not np.max(np.abs(a)) < _TOL:
        raise ValueError("Sp(4) intertwiner identity failed")


def _bits(t):
    states = np.zeros(1, dtype=np.int64)
    for m, n in enumerate(t):
        local = np.array([s << (4*m) for s in range(16) if bin(s).count("1") == n])
        states = (local[:, None] | states).ravel()
    occ = (states[:, None] >> np.arange(4*len(t))) & 1
    weights = occ @ np.asarray(model.charges(len(t))[2:]).T
    groups = defaultdict(list)
    for s, (x, y) in zip(states, weights):
        if x >= 0 and y >= 0:
            groups[int(x),int(y)].append(s)
    return {q:np.asarray(g) for q,g in groups.items()}


def _root(k, src, dst, terms):
    """Sum E_ij = sum_m c^dagger_mi c_mj with the true fermionic signs."""
    rows, cols, data = [], [], []
    for i,j,c in terms:
        for m in range(k):
            b,sg,ok = ed._annihilate(src, float(c), 4*m+j)
            b,sg,free = ed._create(b, sg, 4*m+i)
            idx = np.flatnonzero(ok & free)
            pos = np.searchsorted(dst, b[idx])
            if not np.array_equal(dst[pos], b[idx]):
                raise ValueError("missing target magnetic weight")
            rows.extend(pos)
            cols.extend(idx)
            data.extend(sg[idx])
    return coo_matrix((data,(rows,cols)), shape=(len(dst),len(src))).tocsr()


def _kernel(a, nullity):
    """Nullity is fixed by character differences, not by a fitted threshold."""
    n = a.shape[1]
    rank = n - nullity
    if not 0 <= rank <= min(a.shape):
        raise ValueError("invalid highest-weight multiplicity")
    if not rank:
        _check(a)
        return np.eye(n)
    q, r, _ = qr(a.T, mode="full", pivoting=True)
    if not np.min(np.abs(r.diagonal()[:rank])) > _TOL:
        raise ValueError("lost a root direction")
    _check(r[rank:])
    return q[:, rank:]


def _step(u, lower):
    # By equivariance and multiplicity-free branching, lowering followed
    # by projection acts on ALL copies by the same nonzero reduced scalar.
    z = lower @ u
    gram = z.T @ z
    scale2 = gram.trace()/u.shape[1]
    if not scale2 > _TOL:
        raise ValueError("zero allowed reduced transition")
    _check(gram/scale2 - np.eye(u.shape[1]))
    return z/np.sqrt(scale2)


@lru_cache(maxsize=64)
def _canonical(t):
    bits = _bits(t)
    k = len(t)
    basis = {}
    for (x,y), src in bits.items():
        ar, br, both = (x+2,y), (x,y+2), (x+2,y+2)
        h = len(src) - len(bits.get(ar,())) - len(bits.get(br,())) + len(bits.get(both,()))
        if h:
            mats = [_root(k, src, bits[q], (op,)) for q,op in
                    ((ar,(0,2,1)), (br,(1,3,1))) if q in bits]
            stacked = vstack(mats).toarray() if mats else np.empty((0,len(src)))
            basis[x,y] = _kernel(stacked, h)
    mult = {q:u.shape[1] for q,u in basis.items()}
    size = prod(comb(4,n) for n in t)
    if sum(dimension(*q,AB)*count for q,count in mult.items()) != size:
        raise ValueError("incomplete AB highest weights")

    # Simple cross root X+ = E01-E32, Y+ = E03+E12. For an AB highest
    # vector, [S_B+, X+] = -Y+. Both projected raising tests are needed.
    lower = {}
    for (x,y), u in basis.items():
        for dst, terms in (((x-1,y+1), ((1,0,1),(2,3,-1))),
                           ((x-1,y-1), ((3,0,1),(2,1,1)))):
            if dst in basis:
                op = _root(k, bits[x,y], bits[dst], terms)
                lower[(x,y),dst] = basis[dst].T @ (op @ u)

    result = {}
    for (a,b), h in mult.items():
        if a < b:
            continue
        copies = sum(sign*mult.get((x,y),0) for sign,x,y in _weyl(a,b))
        if not copies:
            continue
        raising = [lower[p,(a,b)].T for p in ((a+1,b-1), (a+1,b+1)) if (p,(a,b)) in lower]
        top = _kernel(np.vstack(raising) if raising else np.empty((0,h)), copies)
        block = {(a,b):top}
        # Fixed order on every occupation pattern, including the sign gauge.
        for i in range(b+1):
            for j in range(a-b+1):
                if not i+j:
                    continue
                x,y = a-i-j,b-i+j
                dst = x,y
                p = (x+1,y-1) if j else (x+1,y+1)
                block[dst] = _step(block[p], lower[p,dst])
                if i and j:
                    alt = (x+1,y+1)
                    other = _step(block[alt], lower[alt,dst])
                    sign = np.sign(np.vdot(other, block[dst]))
                    _check(block[dst]-sign*other)
        if set(block) != set(branches(a,b)):
            raise ValueError("incorrect Sp(4) branches")
        result[a,b] = {q:basis[q] @ u for q,u in block.items()}

    for q, h in mult.items():
        merged = np.hstack([sub[q] for sub in result.values() if q in sub])
        if merged.shape[1] != h:
            raise ValueError("wrong restricted multiplicity")
        _check(merged.T @ merged - np.eye(h))
    if sum(dimension(*q,C2)*v[q].shape[1] for q,v in result.items()) != size:
        raise ValueError("incomplete Sp(4) highest weights")
    return bits, result


def intertwiners(t):
    """Return ascending nonnegative magnetic-weight bits and branch isometries.

    t is a sequence of 0..4 occupancies for 1..6 consecutive orbitals.
    A filled or empty orbital is trivial. At fixed occupations the sign of
    a permutation of entire orbitals is constant, common to every branch.
    Treat the returned arrays as read-only. Keep cross-pattern coherences
    when assembling a physical density at fixed (particle number, 2Lz).
    """
    t = tuple(map(index, t))
    if not 1 <= len(t) <= 6 or any(not 0 <= n <= 4 for n in t):
        raise ValueError("invalid orbital pattern")
    sites = sorted((m for m,n in enumerate(t) if 0 < n < 4), key=t.__getitem__)
    active = tuple(t[m] for m in sites)
    bits, result = _canonical(active)
    if active == t:
        return bits, result
    full = sum(15 << (4*m) for m,n in enumerate(t) if n == 4)
    mapped, order = {}, {}
    for q, s in bits.items():
        b = np.full_like(s, full)
        for i,m in enumerate(sites):
            b |= ((s >> (4*i)) & 15) << (4*m)
        order[q] = np.argsort(b)
        mapped[q] = b[order[q]]
    return mapped, {p:{q:u[order[q]] for q,u in v.items()} for p,v in result.items()}
