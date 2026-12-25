"""Real SO(5) vertices and complex fixed-field Wick matrices for PP1.

Stored rows are the later, adjointed operator. Never symmetrize a field.
One-body indices run over spin, orbital, valley. Pair indices are ordered
i < j, k < l, multiplying c_i^+ c_j^+ c_l c_k without factorials.
"""
from copy import deepcopy
from functools import lru_cache

import numpy as np
from scipy import sparse

from . import vertices as v
from .operators import _harmonic


SCHEMA = "physical-probe/1"
NAMES = {"dJ": ["J2", "H_comm", "wedge", "pair_comm"],
         "tensor_T": ["global", "dipoles", "contact"]}


@lru_cache(maxsize=2)
def _operators(n, g):
    old, factors = v._operators(n, g)
    u, _ = v._interaction(n, g)
    # Within t the pair columns are 01,02,03,12,13,23.
    p = u[:, 2::6] + u[:, 3::6]
    contact = -2*(u[:, 0::6] @ u[:, 5::6].T)
    zero = np.zeros((4*n, 4*n))
    ops = {"tensor_T": [old["tensor_T"][0]+((zero, contact),)], "dJ": []}
    z = np.diag([1., -1.])
    plus = np.array([[0., 1.], [0., 0.]])

    def field(spin, ell, m):
        return np.kron(spin, np.kron(_harmonic(n, ell, m).real, z))

    a, b = field(plus, 0, 0), field(z, 0, 0)
    la, lb = v._lift(a), v._lift(b)
    extra = []
    for idx, pair in enumerate(old["dJ"]):
        c, d = field(plus, 2, idx-2), field(z, 2, idx-2)
        lc, ld = v._lift(c), v._lift(d)
        # 1/2 ({F+_0,Fz_2} - {Fz_0,F+_2}); anticommutators have
        # no one-body term because {s+,s_z}=0 and Y_00 is the identity.
        wedge = .5*(la@ld + ld@la - lb@lc - lc@lb)
        j = v._lift(pair[0][0])
        left = sparse.hstack([p, -j@p], format="csr")
        right = sparse.hstack([j.T@p, p], format="csr")
        comm = left@right.T
        ops["dJ"].append(pair+((zero, wedge), (zero, comm)))
        extra.append((factors["dJ"][idx], (left, right), (a, d, b, c)))
    return ops, extra


def basis(n, g):
    """Return independent copies in NAMES order, M increasing."""
    return deepcopy(_operators(n, g)[0])


@lru_cache(maxsize=2)
def _compiled(n, g):
    ops, extra = _operators(n, g)
    d = 2*n
    i, j = np.triu_indices(2*d, 1)
    tensor = [z[j < d][:, i >= d].tocsr() for _, z in ops["tensor_T"][0]]
    currents = []
    for part, (h, b, fields) in zip(ops["dJ"], extra):
        one = part[0][0][:d, d:]
        # Only the up,down block of the spectator contraction survives.
        rows = (np.arange(d)[:, None]*2*d + d + np.arange(d)).ravel()
        spectator = sparse.vstack([v._spectator(k, i, j, 2*d)[rows] for _, k in part[1:]],
                                  format="csr")
        # Shared exterior products for the two commutators. Keep factor labels
        # so the mixed terms are included in BOTH orientations.
        left, right = (sparse.hstack([x, y], format="csr") for x, y in zip(h, b))
        active = (left.getnnz(axis=0)>0) & (right.getnnz(axis=0)>0)
        tags = np.where(np.arange(len(active))[active] < h[0].shape[1], 1, 3)
        u = v._exterior(left[:, active], i, j, d)
        w = v._exterior(right[:, active], i, j, d)
        blocks = []
        for src, dest in (((0, 1), (0, 0)), ((1, 1), (0, 1))):
            if not np.array_equal(u[dest][0], w[src][0]):
                raise ArithmeticError("inconsistent spin sectors")
            labels = tags[u[dest][0]]
            blocks.append((u[dest], w[src], labels))
        # The wedge has high pair rank but is the difference of two
        # factorized one-body products. Evaluate only entries needed by
        # sparse vertices at the other end, without forming a dense wedge.
        keys = []
        for _, k in part[1:]:
            x = k.tocoo()
            keys.append((i[x.row], j[x.row], i[x.col], j[x.col], x.data))
        currents.append((one, spectator, blocks, fields, keys))
    return currents, tensor


def _wedge(green, hole, fields, keys):
    """Contract G^(2) W H^(2) with real sparse vertices at the opposite end."""
    a, b, c, d = (green@x@hole for x in fields)

    def dot(p, q, i, j, k, l, val):
        y = (p[i, k]*q[j, l] - p[i, l]*q[j, k]
             + q[i, k]*p[j, l] - q[i, l]*p[j, k])
        return val @ y

    return [dot(a, b, *key)-dot(c, d, *key) for key in keys]


def measure(n, g, packed):
    """Unweighted [pair, M, late, early] for the actual v4 Green layout."""
    d = 2*n
    packed = np.asarray(packed)
    if (packed.ndim != 4 or packed.shape[1:] != (4, d, d)
            or not len(packed) or not np.isfinite(packed).all()):
        raise ValueError("invalid Green layout")
    currents, tensor = _compiled(n, g)
    dj = np.empty((len(packed), 5, 4, 4), complex)
    tt = np.empty((len(packed), 1, 3, 3), complex)
    signs = np.tile([1., -1.], n)
    metric = signs[:, None]*signs
    for k, (b, a, gu, hu) in enumerate(packed):
        hd, gd = metric*gu.conj().T, metric*hu.conj().T
        da = v._block(a, np.eye(d)-metric*a.conj().T)
        db = v._block(b, np.eye(d)-metric*b.conj().T)
        density = np.column_stack((da.ravel(), db.conj().T.ravel()))
        green, hole = v._block(gu, gd), v._block(hu, hd)
        for m, (one, spectator, blocks, fields, keys) in enumerate(currents):
            ends = (spectator@density).T.reshape(2, 3, d, d)
            early, late = (np.concatenate((one[None], x)) for x in ends)
            lines = gu @ early @ hd
            mat = late.reshape(4, -1).conj() @ lines.reshape(4, -1).T
            for (u, w, lbl), particles, holes in zip(
                    blocks, ((gu, gu), (gu, gd)), ((hu, hd), (hd, hd))):
                pair = v._transport(u, particles)*v._transport(w, holes).T
                # Columns are already grouped by operator.
                cut = np.count_nonzero(lbl == 1)
                for row, ir in ((1, slice(cut)), (3, slice(cut, None))):
                    mat[row, 1] += pair[ir, :cut].sum()
                    mat[row, 3] += pair[ir, cut:].sum()
            mat[1:, 2] += _wedge(green, hole, fields, keys)
            # Transpose both lines for the reverse order, not conjugate transpose.
            mat[2, [1, 3]] += _wedge(green.T, hole.T, fields, (keys[0], keys[2]))
            dj[k, m] = mat
        gg, hh = v._minors(gu), v._minors(hd)
        x = np.stack([z.T @ gg for z in tensor])
        y = np.stack([z @ hh for z in tensor])
        tt[k, 0] = np.einsum("aij,bji->ab", x, y)
    if not (np.isfinite(dj).all() and np.isfinite(tt).all()):
        raise ArithmeticError("nonfinite physical matrix")
    return {"dJ": dj, "tensor_T": tt}
