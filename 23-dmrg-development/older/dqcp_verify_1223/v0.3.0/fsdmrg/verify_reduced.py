"""Full residuals in the left-coupled SU(2)_A x SU(2)_B path basis.

No Fock table, local projection, MPO stacking, or variational compression.  At
fixed final highest weight, distinct paths of intermediate spins and local
occupations are orthonormal by Clebsch-Gordan (CG) orthogonality.  Each QR
therefore eliminates a shared isometry without changing *any* column norm.

The largest workspace is controlled by the combined MPS/MPO bond dimensions
in each output sector, not by M alone.  Even exact blockwise QR can be costly.
"""
from collections import defaultdict
from functools import lru_cache, partial
from math import sqrt
from types import SimpleNamespace

import numpy as np

from . import ab, model
from .verify_state import _label


_ZERO = (0, 0, 0, 0)  # particle number, twice spin A, twice spin B, twice Lz


def _state(d, ket, tag, target):
    """Return reduced blocks A[a,x,c]. Only the verification copy may move."""
    copy, _ = d.adjust_mps(d.copy_mps(ket, tag=tag), dot=1)
    # In 0.5.4 left_split -> right_svd skips truncation only for bond_dim=0.
    # Changing coupling order for J can require more than the initial bond dim.
    d.align_mps_center(copy, int(copy.n_sites) - 1, max_bond_dim=0)
    if _label(copy.info.target) != target or copy.canonical_form[:-1] != "L" * (copy.n_sites - 1):
        raise ValueError("expected requested AB sector and rightmost center")
    unfused = d.bw.bs.UnfusedMPS(copy)
    sites = []
    for i, tensor in enumerate(unfused.tensors):
        site = defaultdict(list)
        for j, blocks in enumerate(tensor.data):
            x = _label(copy.info.basis[i].quanta[j])
            for (a, c), block in blocks:
                mat = np.asarray(block)
                if np.iscomplexobj(mat) or mat.shape[1] != 1:
                    raise ValueError("expected real AB tensors without local multiplicity")
                site[x].append((_label(a), _label(c), mat[:, 0, :].copy()))
        sites.append(site)
    return sites


def _raw_mpo(d, name, build, supplied=None):
    # Hidden identity alters the boundary tensors and drops prim_mpo. Keep
    # ab.build_mpo's reconstruction gate, overriding only this driver option.
    if supplied is None or isinstance(supplied, d.bw.bs.IdentityAddedMPO):
        driver = SimpleNamespace(expr_builder=d.expr_builder,
                                 get_mpo=partial(d.get_mpo, add_ident=False))
        supplied = ab.build_mpo(driver, build(), name=name)
    mpo = getattr(supplied, "prim_mpo", supplied)
    if mpo.schemer is not None or len(mpo.left_operator_exprs) or _label(mpo.left_vacuum) != _ZERO:
        raise ValueError("expected serial unsimplified GeneralMPO with trivial left vacuum")
    return mpo


def _op_blocks(mpo, i):
    """Adapt pyblock2.algebra.io.MPOTools.from_block2, retaining local rank y.

    Each entry has input x, output v, and virtual indices iL,iR with ranks b,d.
    Distinct y can occur for one edge even at identical (x,v,b,d).
    """
    from block2 import OpTypes

    mpo.load_tensor(i)
    mpo.load_left_operators(i)
    if i:
        mpo.load_left_operators(i - 1)
    try:
        left = [_label(o.q_label) for o in mpo.left_operator_names[i - 1].data] if i else [_ZERO]
        right = [_label(o.q_label) for o in mpo.left_operator_names[i].data]
        tensor = mpo.tensors[i]
        mat, ops = tensor.lmat, tensor.ops
        if mat != tensor.rmat or (mat.m, mat.n) != (len(left), len(right)):
            raise ValueError("unexpected MPO virtual dimensions or gauge")
        if i == 0:
            indices = ((0, j) for j in range(len(right)))
        elif i == mpo.n_sites - 1:
            indices = ((j, 0) for j in range(len(left)))
        else:
            indices = mat.indices
        if (len(mat.data) != (mat.n if i == 0 else mat.m if i == mpo.n_sites - 1 else len(indices))):
            raise ValueError("incomplete MPO tensor")
        edges = []
        for (l, r), expr in zip(indices, mat.data):
            if expr.get_type() == OpTypes.Zero:
                continue
            if expr.get_type() == OpTypes.Elem:
                terms = [(expr, expr.factor)]
            elif expr.get_type() == OpTypes.Sum:
                terms = []
                for t in expr.strings:
                    if t.b is not None or t.conj:
                        raise ValueError("unexpected product in local MPO sum")
                    terms.append((t.a, t.factor))
            else:
                raise ValueError("unsupported local MPO expression")
            for term, weight in terms:
                op = ops[term.abs()]
                if op.factor == 0 or op.info.n == 0:
                    continue
                dq = op.info.delta_quantum
                y = _label(dq)
                for p in range(op.info.n):
                    q = op.info.quanta[p]
                    x, v = _label(q.get_ket()), _label(q.get_bra(dq))
                    value = float(weight * op.factor * np.asarray(op[p]).item())
                    if value:
                        edges.append((l, r, left[l], right[r], x, v, y, value))
        return edges
    finally:
        mpo.unload_tensor(i)
        mpo.unload_left_operators(i)
        if i:
            mpo.unload_left_operators(i - 1)


@lru_cache(None)
def _couple(a, b):
    return tuple((a[0] + b[0], j, k, a[3] + b[3])
                 for j in range(abs(a[1] - b[1]), a[1] + b[1] + 1, 2)
                 for k in range(abs(a[2] - b[2]), a[2] + b[2] + 1, 2))


@lru_cache(None)
def _cg():
    from block2 import SU2CG
    return SU2CG()


@lru_cache(None)
def _spin(a, x, c, b, y, d, u, v, w):
    # block2 0.5.4 src/core/sparse_matrix.hpp:358-375, once per SU(2).
    return (sqrt((c+1)*(d+1)*(u+1)*(v+1)) *
            _cg().wigner_9j(a, x, c, b, y, d, u, v, w))


def _factor(a, x, c, b, y, d, u, v, w):
    sign = -1 if a[0] & y[0] & 1 else 1
    return (sign * _spin(a[1], x[1], c[1], b[1], y[1], d[1], u[1], v[1], w[1])
            * _spin(a[2], x[2], c[2], b[2], y[2], d[2], u[2], v[2], w[2]))


def _ph(q, cut, filled_lz):
    """Particle-hole image of a prefix of cut two-mode sites."""
    return 2*cut - q[0], q[1], q[2], filled_lz[cut] - q[3]


def _advance(env, states, i, reverse, edges, parity, filled_lz, *, skip_wide=False,
             explicit_rows=None, assemble=None):
    """Append one site. Split the reduced coordinates by source channel.

    Channel = (branch, root, input MPS label, MPO virtual index). The two
    branches are (I,O) or (O,P O); the latter uses O=I or O=L_minus.
    With explicit_rows, expose the unrotated last-site slices for recutting
    small open validation states. Do not enable along an entire long chain.
    A supplied assembly callback may return None for the original path.
    It never chooses the QR, column layout, or retained dimension.
    """
    groups = defaultdict(lambda: defaultdict(list))
    start, end = (i+1, i) if reverse else (i, i+1)
    for branch, actions in enumerate((edges if parity else None, edges)):
        ph = parity and branch == 1
        for root, sites in enumerate(states):
            site = sites[i]
            steps = actions if actions is not None else (
                (0, 0, _ZERO, _ZERO, x, x, _ZERO, 1.) for x in site)
            for l, r, b, d, x, v, y, scale in steps:
                n = v[0]
                if ph:
                    # (1,3,2,4) order: 0 -> ud, ud -> -0, singles fixed.
                    # One exchange per orbital relates the two filled vacua.
                    if n == 2:
                        scale = -scale
                    if i == 0 and len(sites)//2 % 2:
                        scale = -scale
                    n = 2-n
                for a, c, A in site.get(x, ()):
                    src, dst = (branch, root, a, l), (branch, root, c, r)
                    if reverse:
                        src, dst = dst, src
                    for before, R in env.get(src, {}).items():
                        row = (_ph(before, start, filled_lz) if ph else before, n)
                        for after in (_couple(a, b) if reverse else _couple(c, d)):
                            u, w = (after, before) if reverse else (before, after)
                            if w not in _couple(u, v):
                                continue
                            factor = scale if actions is None else scale * _factor(a, x, c, b, y, d, u, v, w)
                            if factor:
                                out = _ph(after, end, filled_lz) if ph else after
                                groups[out][row].append(((dst, after), R, A, factor))

    nxt = defaultdict(dict)
    while groups:
        sector, rows = groups.popitem()
        columns = {}
        width = height = 0
        for entries in rows.values():
            height += entries[0][1].shape[0]
            for key, _, mat, _ in entries:
                if key not in columns:
                    size = mat.shape[0 if reverse else 1]
                    columns[key] = slice(width, width + size)
                    width += size
        block = None
        if assemble is not None and explicit_rows is None:
            block = assemble(rows, columns, height, width, reverse)
            if block is not None and (block.shape != (height, width) or block.dtype != np.float64):
                raise ValueError("invalid sector assembly")
        if block is None:
            block = np.zeros((height, width))
            offset = 0
            for row, entries in rows.items():
                stop = offset + entries[0][1].shape[0]
                if explicit_rows is not None:
                    explicit_rows.setdefault(sector, {})[row] = slice(offset, stop)
                for key, R, mat, factor in entries:
                    block[offset:stop, columns[key]] += factor * (R @ (mat.T if reverse else mat))
                offset = stop
        # For h <= w the economy Q is h x h. Taking Q = I instead
        # preserves all column inner products and the same h x w shape.
        # All channels in this sector share this choice of row basis.
        keep = explicit_rows is not None or (skip_wide and height <= width)
        reduced = block if keep else np.linalg.qr(block, mode="r")
        for (dst, q), col in columns.items():
            nxt[dst][q] = reduced[:, col]
    return nxt


def _products(left, right, nr, cut, parity, filled_lz):
    """Pair matching virtual channels before the norm or any projection."""
    groups = defaultdict(lambda: defaultdict(list))
    for key, lhs in left.items():
        branch, root, _, _ = key
        rhs = right.get(key, {})
        for q, L in lhs.items():
            if q in rhs:
                out = _ph(q, cut, filled_lz) if parity and branch else q
                groups[out][branch*nr + root].append((L, rhs[q]))
    for sector, group in groups.items():
        # Each middle channel contributes an outer product, not a norm.
        # Channels leading to the same output path must interfere before QR.
        products = {}
        for col, pairs in group.items():
            ls, rs = zip(*pairs)
            products[col] = (np.hstack(ls), np.hstack(rs))
        yield sector, products


def _join(left, right, nr, cut, parity, filled_lz):
    """Join the two QR sweeps in their common orthonormal basis, in row tiles."""
    result = np.empty((0, 2*nr))
    for _, products in _products(left, right, nr, cut, parity, filled_lz):
        l, r = next(iter(products.values()))
        n, m = l.shape[0], r.shape[0]
        tile = max(1, 65536 // m)
        for start in range(0, n, tile):
            stop = min(start + tile, n)
            block = np.zeros(((stop-start)*m, 2*nr))
            for col, (L, R) in products.items():
                block[:, col] = (L[start:stop] @ R.T).ravel()
            result = np.linalg.qr(np.vstack((result, block)), mode="r")
    return result[:, :nr], result[:, nr:]


def _columns(states, target, mpo, parity=False, *, skip_wide=False):
    """Return simultaneous coordinates of the two branches for all roots."""
    nr, n = len(states), len(states[0])
    cut = n//2
    filled_lz = [0]
    for i in range(n):
        filled_lz.append(filled_lz[-1] + 2 * (2*(i//2) - (cut-1)))
    shift = (0, 0, 0, -2) if parity and mpo is not None else _ZERO
    if mpo is not None and (mpo.n_sites != n or _label(mpo.op.q_label) != shift):
        raise ValueError("unexpected MPO size or quantum numbers")
    if parity and mpo is not None and mpo.const_e != 0:
        raise ValueError("lowering operator must have zero constant")

    def half(reverse):
        in_q = target if reverse else _ZERO
        out_q = _couple(target, shift)[0] if reverse else _ZERO
        env = {(b, r, in_q, 0): {out_q: np.ones((1, 1))} for b in (0, 1) for r in range(nr)}
        for i in (range(n-1, cut-1, -1) if reverse else range(cut)):
            edges = _op_blocks(mpo, i) if mpo is not None else None
            env = _advance(env, states, i, reverse, edges, parity, filled_lz, skip_wide=skip_wide)
        return env

    x, y = _join(half(False), half(True), nr, cut, parity, filled_lz)
    if not parity:
        y += float(mpo.const_e) * x
    return x, y


def _lower(nm):
    # Same operator as verify_state._lower_current, with no Fock basis.
    op = model.Op()
    for m in range(1, nm):
        for f in range(4):
            op.add_one(model.orb(m-1, f), model.orb(m, f), sqrt(m * (nm-m)))
    return op


def verify(d, kets, coeff, nm, g, current, mpos=None, *, skip_wide=False):
    """verify_state.verify semantics for real AB states, without Fock expansion.

    mpos may supply raw GeneralMPOs or add_ident=False SimplifiedMPOs keyed by
    H, L2, C2 and optionally Lminus. Rebuild missing / identity-wrapped operators.
    skip_wide only omits basis rotations that eliminate no rows. The final
    joined QR and every tall sector still use the original factorization.
    """
    coeff = np.asarray(coeff)
    if not kets or coeff.shape != (len(kets), len(kets)) or np.iscomplexobj(coeff):
        raise ValueError("expected states and one square real Ritz matrix")
    if not np.isfinite(coeff).all() or any(ket.n_sites != 2*nm for ket in kets):
        raise ValueError("invalid Ritz coefficients or number of sites")
    j = 2 if current else 0
    target = (2*nm, j, 0, j)
    states = [_state(d, ket, f"QR{i}", target) for i, ket in enumerate(kets)]
    result = [dict() for _ in kets]
    norms = None
    builders = {"H": lambda: model.hamiltonian(nm, g),
                "L2": lambda: model.l_squared(nm), "C2": lambda: model.casimir_sp4(nm),
                "Lminus": lambda: _lower(nm)}
    for key in ("H", "L2", "C2", "parity"):
        parity = key == "parity"
        name = "Lminus" if parity else key
        mpo = None if parity and not current else _raw_mpo(d, name, builders[name], (mpos or {}).get(name))
        x, y = _columns(states, target, mpo, parity, skip_wide=skip_wide)
        x, y = x @ coeff, y @ coeff
        lengths = np.linalg.norm(x, axis=0)
        if not np.all(np.isfinite(lengths) & (lengths > 0)):
            raise ValueError("invalid reduced column norm")
        if norms is None:
            norms = lengths
        if current and parity:
            if not np.allclose((lengths/norms)**2, [r["L2"] for r in result], atol=1e-10, rtol=1e-10):
                raise ValueError("Lz=1 lowering norm disagrees with L²")
        elif not np.allclose(lengths, norms, atol=1e-10, rtol=1e-10):
            raise ValueError("inconsistent input norms between QR sweeps")
        x, y = x/lengths, y/lengths
        if parity and not np.allclose(np.linalg.norm(y, axis=0), 1., atol=1e-10, rtol=1e-10):
            raise ValueError("particle-hole transformation changed the norm")
        means = np.sum(x * y, axis=0)
        residuals = np.linalg.norm(y - x * means, axis=0)
        if not np.all(np.isfinite(means) & np.isfinite(residuals)):
            raise ValueError("non-finite reduced measurement")
        for row, norm, mean, residual in zip(result, norms, means, residuals):
            row["norm"] = float(norm)
            row["energy" if key == "H" else key] = float(mean)
            row[key + "_residual"] = float(residual)
    return result
