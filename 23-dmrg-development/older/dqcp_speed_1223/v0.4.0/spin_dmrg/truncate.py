"""Real Spin(5) singlet centers q=(n,a,b,2Lz) -> (one or two roots, left, right).

Adapted from v0.3.0/tests/native_basis._select and residual_spaces.parts.
The normalized singlet CG is included in the basis. Sum squared reduced
coefficients directly, with one unit of bond budget per multiplet copy.
"""
from collections import Counter
from operator import index

import numpy as np
from scipy.linalg import svd


def _squared(a):
    return np.einsum("ijk,ijk->i", a, a)


def _orthogonal(a, u):
    # A second pass suppresses spurious directions in an almost-parallel image.
    for _ in range(2):
        a = a - u @ (u.T @ a)
    return a


def _directions(blocks, right, tol, fixed):
    """Direct SVD of concatenated columns as in v0.3, never X X^T."""
    basis, order = {}, []
    for q, block in blocks.items():
        if (block.ndim != 3 or block.shape[0] not in (1,2) or min(block.shape) < 1
                or np.iscomplexobj(block)):
            raise ValueError(f"expected one or two nonempty real matrices at {q}")
        mat = np.hstack(block.transpose(0, 2, 1) if right else block).astype(float, copy=False)
        if q in fixed:
            mat = _orthogonal(mat, fixed[q])
        u, s, _ = svd(mat, full_matrices=False, overwrite_a=True)
        # In an equal mixture the probability is s**2/nroots. Ranking by
        # s gives the same order, with the absolute singular cutoff of D23.
        k = min(len(s), mat.shape[0] - (fixed[q].shape[1] if q in fixed else 0))
        basis[q] = u[:, :k]
        order.extend((-v, q) for v in s[:k] if v > tol)
    order.sort()
    return basis, [q for _, q in order]


def _prefix(basis, order):
    return {q: basis[q][:, :k].copy() for q, k in Counter(order).items()}


def _fraction(part, total):
    return np.divide(part, total, out=np.zeros_like(total), where=total > 0).tolist()


def select(x, cap, *, right=False, residual=None, extra=0, tol=1e-13):
    """Return the common isometries and per-root diagnostics for one side.

    Protect the leading cap-extra state directions (at least one), then add
    up to extra residual directions in their orthogonal complement. Refill
    spare slots from the state spectrum. Residual-only sectors are allowed.
    loss is the discarded squared norm. capture counts only residual-selected
    columns, residual_kept counts all columns, both relative to the supplied
    residual norm squared (zero for a vanishing or absent residual).
    """
    cap, extra = index(cap), index(extra)
    if cap < 1 or extra < 0 or not np.isfinite(tol) or tol < 0:
        raise ValueError("invalid bond cap, expansion count or cutoff")
    residual = {} if residual is None else residual
    for q in residual.keys() & x.keys():
        if residual[q].shape != x[q].shape:
            raise ValueError(f"state and residual shapes disagree at {q}")
    roots = {a.shape[0] if a.ndim==3 else 0 for blocks in (x,residual) for a in blocks.values()}
    if len(roots)!=1 or not roots<={1,2}:
        raise ValueError("inconsistent number of roots")
    nroots, = roots
    basis, order = _directions(x, right, tol, {})
    if not order:
        raise ValueError("no populated state direction above cutoff")
    reserve = min(extra, cap-1) if residual else 0
    protected = order[:cap-reserve]
    frames = _prefix(basis, protected)
    new = {}
    if reserve:
        candidates, ranking = _directions(residual, right, tol, frames)
        new = _prefix(candidates, ranking[:reserve])
        del candidates
    added = sum(v.shape[1] for v in new.values())
    if not added:
        if reserve:
            frames = _prefix(basis, order[:cap])
    else:
        for q, v in new.items():
            if q in frames:
                v, _ = np.linalg.qr(_orthogonal(v, frames[q]))
                new[q] = v
                frames[q] = np.hstack((frames[q], v))
            else:
                frames[q] = v
        # A candidate can coincide with a discarded state direction. Skip
        # dependent vectors without exhausting the remaining bond budget.
        used = len(protected) + added
        counts = Counter(protected)
        for q in order[len(protected):]:
            if used == cap:
                break
            v = basis[q][:, counts[q]:counts[q]+1]
            counts[q] += 1
            if q in frames:
                v = _orthogonal(v, frames[q])
                norm = np.linalg.norm(v)
                if norm <= max(tol, 32*np.finfo(float).eps):
                    continue
                v = np.hstack((frames[q], v/norm))
            frames[q] = v.copy()
            used += 1

    loss, total, gain, kept = np.zeros((4, nroots))
    for q, a in x.items():
        b = a.transpose(0, 2, 1) if right else a
        if q in frames:
            u = frames[q]
            b = b - u @ (u.T @ b)
        loss += _squared(b)
    for q, a in residual.items():
        if not reserve and (a.ndim != 3 or a.shape[0] != nroots or min(a.shape) < 1
                            or np.iscomplexobj(a) or not np.isfinite(a).all()):
            raise ValueError(f"invalid residual at {q}")
        b = a.transpose(0, 2, 1) if right else a
        total += _squared(b)
        if q in frames:
            kept += _squared(frames[q].T @ b)
        if q in new:
            gain += _squared(new[q].T @ b)
    return frames, dict(used=sum(v.shape[1] for v in frames.values()), added=added,
                        loss=loss.tolist(), capture=_fraction(gain, total),
                        residual_kept=_fraction(kept, total))


def select_pair(x, cap, *, residual=None, extra=0, tol=1e-13):
    """Independent frames, joint state loss and PP,QP,PQ,QQ residual squares.

    An unmatched sector is retained on its populated side, with zero joint
    weight. The left label is used for both frames, including on the right.
    """
    options = dict(residual=residual, extra=extra, tol=tol)
    left, sl = select(x, cap, **options)
    right, sr = select(x, cap, right=True, **options)
    roots = len(sl["loss"])
    loss = np.zeros(roots)
    for q, a in x.items():
        if q in left and q in right:
            u, v = left[q], right[q]
            a = a - u @ ((u.T @ a) @ v) @ v.T
        loss += _squared(a)
    parts = np.zeros((roots, 4))
    for q, a in (residual or {}).items():
        u = left.get(q, np.empty((a.shape[1], 0)))
        v = right.get(q, np.empty((a.shape[2], 0)))
        z = u.T @ a
        y = a - u @ z
        p, t = z @ v, y @ v
        parts += np.stack([_squared(b) for b in (p, t, z-p@v.T, y-t@v.T)], axis=1)
    return left, right, dict(left=sl, right=sr, loss=loss.tolist(), parts=parts.tolist())
