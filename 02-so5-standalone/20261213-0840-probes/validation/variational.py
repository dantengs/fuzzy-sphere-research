"""Independent two-particle algebra and half-filled Fock checks for variational probes."""
from functools import lru_cache
from math import sqrt

import numpy as np
from scipy import sparse

from .fock import I, X, Y, Z, bilinear, contact, generators, occ, projected
from .path import exterior, segment


# L, SO(5) Casimir in Tr(T_a T_b)=delta_ab/2, physical Tcc parity, delta Sz.
CHANNELS = {"phi_perp": (0, 2, -1, 1), "dJ": (2, 3, 1, 1),
            "tensor_T": (0, 5, 1, 2), "dT": (1, 5, 1, 2)}


def _operators(n, source, raised, flip):
    """Condon-Shortley coefficients for 1 x 1 -> 0 and 1 x 2 -> 1."""
    y = {(l, m): np.where(abs(a) > 1e-13, a, 0) for l, m, a in projected(n)}

    @lru_cache(None)
    def q(l, m, level=0, current=False):
        return flip(np.kron(y[l, m], I if current else Z), level)

    def pair(name, m):
        l, _, _, spin = CHANNELS[name]
        if spin == 1:
            op = q(l, m, current=name == "dJ")
            return op, raised @ op - op @ source
        # Coefficients in m1 = -1, 0, +1 order.
        if l == 0:
            cg = np.array([1, -1, 1])/sqrt(3)
        elif m == 0:
            cg = np.array([sqrt(3), -2, sqrt(3)])/sqrt(10)
        else:
            cg = np.array([sqrt(6), -sqrt(3), 1])[::m]/sqrt(10)
        return (q(0, 0, 1) @ q(l, m),
                sum(c*q(1, u, 1) @ q(l+1, m-u) for u, c in zip((-1, 0, 1), cg)))

    return {name: [pair(name, m) for m in range(-l, l+1)]
            for name, (l, *_) in CHANNELS.items()}


def fixed_field(path, pairs, g):
    """Insert both probes in the half-filled Fock space, without Wick contractions."""
    n = path.shape[1]//2
    if n not in (3, 4):
        raise ValueError("fixed-field validation requires N=3 or 4")
    states = occ(2*n, n)
    up = states.index(tuple(range(0, 2*n, 2)))
    down = states.index(tuple(range(1, 2*n, 2)))
    h0, _ = contact(n, (n, n), g, contact_only=True)
    h1, _ = contact(n, (n+1, n-1), g, contact_only=True)
    ops = _operators(n, h0, h1, lambda a, k: bilinear(n, (n+k, n-k), a, 0, 1))
    full = exterior(segment(path, 0, len(path)), n)
    den = full[up, up]*full[down, down]
    result = {name: [] for name in ops}
    for a, b in pairs:
        u = exterior(segment(path, b, len(path)), n)
        v = exterior(segment(path, 0, a), n)
        left = np.kron(u[up], u[down])
        right = np.kron(v[:, up], v[:, down])
        between = segment(path, a, b)
        mid = {k: (exterior(between, n+k), exterior(between, n-k)) for k in (1, 2)}
        for name, group in ops.items():
            # Factor the two spin sectors to avoid constructing a full
            # 4900 x 4900 complex propagation matrix at N=4.
            pu, pd = mid[CHANNELS[name][-1]]
            rows = []
            for doublet in group:
                bra = np.stack([(op @ left.conj()).conj() for op in doublet])
                ket = np.stack([op @ right for op in doublet])
                propagated = pu @ ket.reshape(2, len(pu), len(pd)) @ pd.T
                rows.append(bra @ propagated.reshape(2, -1).T / den)
            result[name].append(rows)
    return {name: np.array(rows) for name, rows in result.items()}


def two_particle(n, g):
    """Use normal-ordered density squares on the full antisymmetric pair space."""
    if n not in (3, 4, 5):
        raise ValueError("two-particle validation is limited to N=3,4,5")
    lift, casimir, parity, lp, lz = pair_symmetries(n)
    d = 4*n
    i, j = np.triu_indices(d, 1)
    h = np.zeros((len(i), len(i)), complex)
    for _, k, vertex in generators(n, g):
        v = np.kron(I, vertex)
        h += 2*k*(v[np.ix_(i, i)]*v[np.ix_(j, j)] - v[np.ix_(i, j)]*v[np.ix_(j, i)])
    h[abs(h) < 1e-13] = 0
    h = sparse.csr_matrix(h)
    plus = (X+1j*Y)/2
    ops = _operators(n, h, h, lambda v, _: lift(np.kron(plus, v)))
    return ops, lift, casimir, parity, lp, lz


def pair_symmetries(n):
    """Two-particle symmetry actions without constructing a spectrum or interaction."""
    d = 4*n
    i, j = np.triu_indices(d, 1)
    cols = np.arange(len(i))
    a = sparse.csr_matrix((np.repeat([1., -1.], len(i)),
                           (np.r_[d*i+j, d*j+i], np.tile(cols, 2))), shape=(d*d, len(i)))

    def lift(op):
        # The two direct terms of A^T (op x I) A already sum over both fermions.
        return (a.T @ sparse.kron(op, sparse.eye(d), format="csr") @ a).tocsr()

    # Pauli products selected by preservation of the symplectic form Omega.
    omega = np.kron(1j*Y, X)
    algebra = []
    for s in (I, X, Y, Z):
        for v in (I, X, Y, Z):
            t = np.kron(s, v)
            if not np.any(t.T @ omega + omega @ t):
                algebra.append(lift(np.kron(np.kron(s, np.eye(n)), v)/sqrt(8)))

    def casimir(op):
        result = 0
        for t in algebra:
            comm = t @ op - op @ t
            result += t @ comm - comm @ t
        return result

    # P sends creation into annihilation. Normal ordering the transformed
    # two-body vertex induces a single contraction. The constant vanishes
    # because the probes have nonzero spin charge.
    rev = np.fliplr(np.diag((-1.)**np.arange(n)))
    ph = np.kron(np.kron(1j*Y, rev), X)
    ph2 = sparse.csr_matrix(exterior(ph, 2))

    def parity(one, two):
        full = (a @ two @ a.T).toarray().reshape(d, d, d, d)
        contraction = np.einsum("ikjk->ij", full)
        return -ph @ (one+contraction).T @ ph.T, ph2 @ two.T @ ph2.T

    m = np.arange(n-1)
    raising = np.diag(np.sqrt((n-1-m)*(m+1)), -1)
    lp = lift(np.kron(np.kron(I, raising), I))
    lz = lift(np.kron(np.kron(I, np.diag(np.arange(n)-(n-1)/2)), I))
    return lift, casimir, parity, lp, lz
