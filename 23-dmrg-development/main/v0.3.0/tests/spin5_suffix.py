"""Right-half highest-weight factors at a complete orbital cut.

Rows are physical Fock states in the half-chain, ordered by 4*m+f starting
at m=0 on that half. Columns include effective left copies and the allowed
left spins. The squared column-factor singular values sum to the probability
of whole AB multiplets. For J these are the three-component triplet average.
"""
from collections import defaultdict
from functools import lru_cache

import numpy as np

from fsdmrg import verify_reduced as qr
from fsdmrg.ab import cg2
from schmidt_j import _recouple


def _basis(n, c):
    # (Ne,2mA,2mB,2Lz), retaining the original orbital angular momenta.
    rows = {n: {qr._ZERO: np.zeros(1, dtype=np.int64)}}
    local = {}
    for i in reversed(range(c, n)):
        pos = 4*((i-c)//2) + i%2
        z = 2*(i//2) - (n//2-1)
        a, b = 1-i%2, i%2
        local[i] = [(qr._ZERO, 0), ((1,a,b,z), 1 << pos),
                    ((1,-a,-b,z), 4 << pos), ((2,0,0,2*z), 5 << pos)]
        buf = defaultdict(list)
        for v, mask in local[i]:
            for t, bits in rows[i+1].items():
                buf[tuple(x+y for x,y in zip(v,t))].append(bits | mask)
        rows[i] = {s:np.sort(np.concatenate(parts)) for s, parts in buf.items()}
    return rows, local


def _channels(state, target, c):
    """Bare suffix spin s <- site v, shorter suffix t. u,w are prefix spins."""
    graph = {}
    allowed = {target: {qr._ZERO}}
    for i in reversed(range(c, len(state))):
        here, nxt = defaultdict(list), defaultdict(set)
        for v, entries in state[i].items():
            for u, w, a in entries:
                for t in allowed.get(w, ()):
                    for s in qr._couple(v,t):
                        if target not in qr._couple(u,s):
                            continue
                        f = (_recouple(u[1], v[1], w[1], t[1], s[1], target[1])
                             * _recouple(u[2], v[2], w[2], t[2], s[2], target[2]))
                        if f:
                            here[s].append((u,w,v,t,a,f))
                            nxt[u].add(s)
        graph[i], allowed = here, nxt
    return graph


def _suffix(state, target, c, rows, local):
    graph = _channels(state, target, c)

    @lru_cache(None)
    def positions(i, charge, suffix, mask):
        return np.searchsorted(rows[i][charge], rows[i+1][suffix] | mask)

    def terms(i, s, ma, mb):
        for u, w, v, t, a, f in graph[i][s]:
            for (n, x, y, _), mask in local[i]:
                if n != v[0]:
                    continue
                p, q = ma-x, mb-y
                g = f*cg2(v[1],x,t[1],p,s[1],ma)*cg2(v[2],y,t[2],q,s[2],mb)
                if g:
                    yield (t,p,q), u, w, mask, a, g

    need = {c: {(s,s[1],s[2]) for s in graph[c]}}
    for i in range(c, len(state)):
        need[i+1] = {term[0] for k in need[i] for term in terms(i, *k)}

    def expand(i, s, ma, mb, env):
        key = (s[0], ma, mb, s[3])
        out = {}
        for child, u, w, mask, a, g in terms(i, s, ma, mb):
            t, p, q = child
            where = positions(i, key, (t[0],p,q,t[3]), mask)
            if u not in out:
                out[u] = np.zeros((len(rows[i][key]), a.shape[0]))
            out[u][where] += g * (env[child][w] @ a.T)
        return out

    env = {(qr._ZERO, 0, 0): {target:np.ones((1, 1))}}
    for i in reversed(range(c+1, len(state))):
        env = {k:expand(i, *k, env) for k in need[i]}
    return graph[c].keys(), lambda s: expand(c, s, s[1], s[2], env)


def suffix(states, target, c, coeff):
    """Yield q, bits, list of factors in Ritz order. Mix with 1/sqrt(nroots)."""
    nr, n = len(states), len(states[0])
    if (n not in (8, 10, 12, 14, 16, 20) or c % 2 or not 0 < n-c <= 10
            or target not in ((n,0,0,0), (n,2,0,2)) or nr not in (1, 2)
            or np.shape(coeff) != (nr,nr) or np.iscomplexobj(coeff)):
        raise ValueError("expected a released AB pair or current and up to five right orbitals")
    # One QR for all raw roots preserves their relative left-copy coordinates.
    # An empty edge list retains just the identity branch of _advance.
    left = {(0,r,qr._ZERO,0): {qr._ZERO:np.ones((1,1))} for r in range(nr)}
    for i in range(c):
        left = qr._advance(left, states, i, False, [], False, None, skip_wide=True)
    rows, local = _basis(n, c)
    right = [_suffix(state, target, c, rows, local) for state in states]
    norms = np.zeros(nr)
    for s in sorted(set().union(*(qs for qs, _ in right))):
        bits = rows[c][s]
        # Site order within each orbital is 0,2,1,3. The cut is between
        # orbitals, so the left permutation drops out of the partial trace.
        sign = np.ones(len(bits))
        for k in range(0, 2*(n-c), 4):
            sign *= 1 - 2*((bits >> (k+1)) & (bits >> (k+2)) & 1)
        blocks = defaultdict(list)
        for r, (qs, get) in enumerate(right):
            if s not in qs:
                continue
            for u, mat in get(s).items():
                l = left.get((0,r,u,0), {}).get(u)
                if l is not None:
                    blocks[u].append((r, mat @ l.T))
        if not blocks:
            continue
        ys = [sign[:,None]*np.hstack([sum(coeff[r,j]*x for r,x in parts)
                                     for parts in blocks.values()]) for j in range(nr)]
        norms += [np.sum(y*y) for y in ys]
        yield s, bits, ys
    if not np.allclose(norms, 1., rtol=0., atol=1e-10):
        raise ValueError(f"right multiplet weight mismatch: {norms}")
