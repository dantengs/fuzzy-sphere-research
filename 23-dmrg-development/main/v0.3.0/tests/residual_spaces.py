"""D23 for released AB states. Cuts count sites on the left, sites start at 0.

A path matrix within a fixed prefix irrep is a bipartite coefficient matrix
because both total spins are zero. A window has free local occupations AND
intermediate couplings. For a nonzero total spin this path bipartition
includes a conjugate spin at the right edge. Contract paths before projecting.
"""
from collections import defaultdict

import numpy as np
from scipy.linalg import svd, svdvals

from fsdmrg import verify_reduced as qr

CUTS = range(6, 11)
# Absolute singular values of the concatenated normalized roots, no weights.
RANK_TOLS = (1e-13, 1e-14, 1e-12)


def center(states, mpo, coeff, *, target=(16, 0, 0, 0)):
    """Keep only four central sites explicit, using the validation QR outside."""
    nr, n = len(states), len(states[0])
    cut = n//2
    if n != target[0] or n not in (8, 16, 20) or nr not in (1, 2):
        raise ValueError("expected an N4 test or released N8/N10 validation state")
    maps = [{}, {}]
    halves = []
    for rev in (False, True):
        edge = target if rev else qr._ZERO
        env = {(b, r, edge, 0): {edge: np.ones((1, 1))} for b in (0, 1) for r in range(nr)}
        for i in (range(n-1, cut-1, -1) if rev else range(cut)):
            layout = maps[rev].setdefault(i + int(not rev), {}) if cut-2 <= i < cut+2 else None
            edges = qr._op_blocks(mpo, i) if mpo is not None else []
            env = qr._advance(env, states, i, rev, edges, False, None,
                              skip_wide=True, explicit_rows=layout)
        halves.append(env)
    data = {}
    for q, cols in qr._products(*halves, nr, cut, False, None):
        a, b = next(iter(cols.values()))
        block = np.zeros((2*nr, a.shape[0], b.shape[0]))
        for j, (l, r) in cols.items():
            block[j] = l @ r.T
        if mpo is not None:
            block[nr:] += float(mpo.const_e)*block[:nr]
        for j in (0, nr):
            rows = block[j:j+nr]
            rows[:] = (coeff.T @ rows.reshape(nr, -1)).reshape(rows.shape)
        data[q] = block

    def gram():
        return sum(x.reshape(2*nr, -1) @ x.reshape(2*nr, -1).T for x in data.values())

    g = gram()
    if np.max(abs(g[:nr, :nr] - np.eye(nr))) > 1e-10:
        raise ValueError("bad Ritz normalization")
    mu = g[:nr, nr:].diagonal() / g[:nr, :nr].diagonal()
    for x in data.values():
        x[nr:] -= mu[:, None, None]*x[:nr]
        x /= np.tile(np.sqrt(g.diagonal()[:nr]), 2)[:, None, None]
    check = gram()
    if np.max(abs(check[:nr, nr:].diagonal())) > 1e-10:
        raise ValueError("noncentered residual")
    return data, maps, mu, np.sqrt(check.diagonal()[nr:])


def recut(data, maps):
    """Reshape [left,site | right] to [left | site,right], or the reverse."""
    mid = max(maps[0])
    all_cuts = {mid: data}
    for rev in (False, True):
        step = 1 if rev else -1
        for c in (mid, mid+step):
            layout = maps[rev][c]
            inverse = maps[not rev].setdefault(c+step, {})
            blocks = defaultdict(list)
            widths = defaultdict(int)
            for q, x in all_cuts[c].items():
                for (a, n), s in layout[q].items():
                    part = x[:, :, s] if rev else x[:, s, :]
                    blocks[a].append(part)
                    start = widths[a]
                    widths[a] += x.shape[1 if rev else 2]
                    inverse.setdefault(a, {})[q, n] = slice(start, widths[a])
            all_cuts[c+step] = {a: np.concatenate(v, axis=1 if rev else 2)
                                for a, v in blocks.items()}
    return all_cuts


def bases(cuts):
    # Compute the common *populated* spaces, not arbitrary zero-weight columns
    # in an individually recanonicalized root. Never diagonalize X X^T here.
    for c, blocks in cuts.items():
        for q, x in blocks.items():
            for side in (0, 1):
                roots = x[:len(x)//2]
                m = np.hstack(roots if not side else roots.transpose(0, 2, 1))
                u, s, _ = svd(m, full_matrices=False)
                yield (c, q, side), (u, s)


def parts(x, u, v):
    """Norm squares in PP, QP, PQ, QQ, by direct orthogonal differences."""
    z = u.T @ x
    y = x - u @ z
    p, q = z @ v, y @ v
    return np.stack([np.sum(t*t, axis=(1, 2)) for t in (p, q, z-p@v.T, y-q@v.T)], axis=1)


def decompose(cuts, maps, norms, spaces, tol, retained=None):
    left, right = maps
    nr = len(norms)
    basis = {k: u[:, s > tol] for k, (u, s) in spaces.items()}
    inside, windows, ranks, tails, worst = {}, {}, {}, {}, {}
    for c, blocks in sorted(cuts.items()):
        scores, local, tail = np.zeros((2*nr, 4)), np.zeros((2*nr, 4)), np.zeros(nr)
        largest = (-1.,)
        ranks[c] = [sum(basis[c, q, side].shape[1] for q in blocks) for side in (0, 1)]
        if retained is not None:
            ranks[c].append(sum(retained[c].values()))
        for q, x in blocks.items():
            u, v = basis[c, q, 0], basis[c, q, 1]
            z = parts(x, u, v)
            scores += z
            if z[-1, 1:].sum() > largest[0]:
                saved = retained[c].get(q, 0) if retained is not None else None
                largest = (float(z[-1, 1:].sum()), q, u.shape[1], v.shape[1], saved)
            if retained is not None and tol == RANK_TOLS[0]:
                # Lower bound on the part of this fixed residual outside ANY
                # right subspace of the saved per-irrep dimensions.
                k = retained[c].get(q, 0)
                if k < min(x.shape[1:]):
                    tail += [np.sum(svdvals(a)[k:]**2) for a in x[nr:]]
            if c in left and c in right:
                for (l, _), sl in left[c][q].items():
                    for (r, _), sr in right[c][q].items():
                        local += parts(x[:, sl, sr], basis[c-1, l, 0], basis[c+1, r, 1])
        inside[c] = scores
        worst[c] = largest
        if retained is not None and tol == RANK_TOLS[0]:
            tails[c] = np.sqrt(tail).tolist()
        if c in left and c in right:
            windows[c-1] = local

    leak = closure = 0.
    for z in [*inside.values(), *windows.values()]:
        leak = max(leak, float(np.sqrt(z[:nr, 1:].sum(axis=1)).max()))
        closure = max(closure, float(np.abs(np.sqrt(z[nr:].sum(axis=1))-norms).max()))
        if not np.allclose(z[:nr].sum(axis=1), 1., atol=1e-11, rtol=0):
            raise ValueError("recut lost state weight")
    # Preserve the original N8 absolute test. The N4 random and N10
    # auxiliary residuals exceed unity. Account for their scale.
    limit = 1e-15
    if max(cuts) != 10 and max(norms) > 1:
        limit = 16*np.finfo(float).eps*max(norms)
    if leak > 1e-10 or not closure <= limit:
        raise ValueError(f"projection failed: {tol=} {leak=} {closure=}")
    return dict(tol=tol, closure=closure, state_leak=leak, ranks=ranks,
                cut={c: np.sqrt(z[nr:]).tolist() for c, z in inside.items()},
                window={i: np.sqrt(z[nr:]).tolist() for i, z in windows.items()},
                right_min=tails, worst_S=worst)


def analyze(states, mpo, coeff, retained):
    if len(states) != 2 or any(len(s) != 16 for s in states):
        raise ValueError("only open singlet N8 pairs")
    data, maps, mu, norms = center(states, mpo, coeff)
    cuts = recut(data, maps)
    spaces = dict(bases(cuts))
    rows = [decompose(cuts, maps, norms, spaces, t, retained) for t in RANK_TOLS]
    return dict(mean=mu.tolist(), residual=norms.tolist(), support=rows)
