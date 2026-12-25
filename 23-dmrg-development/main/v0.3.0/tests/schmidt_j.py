"""Schmidt spectra of a released J checkpoint, without magnetic Fock expansion.

The input of analyze is one left-canonical chain from verify_reduced._state.
Each output cut counts sites on the left. The first two dictionaries hold
probability per multiplet for the three-component A-triplet average, indexed
by the charges of each physical half (n,2sA,2sB,2Lz). The third holds individual
Schmidt probabilities at highest weight, keyed by left (n,2mA,2mB,2Lz).
"""
from collections import defaultdict
from functools import lru_cache

import numpy as np
from scipy.linalg import svdvals

from fsdmrg.ab import cg2
from fsdmrg.verify_reduced import _couple, _ZERO


@lru_cache(None)
def _recouple(u, v, w, t, s, j):
    """Overlap of ((u v)w t)j and (u (v t)s)j at M=j, all spins doubled."""
    val = 0.
    for p in range(-u, u+1, 2):
        for q in range(-v, v+1, 2):
            r = j-p-q
            if abs(r) <= t:
                val += (cg2(u,p,v,q,w,p+q)*cg2(w,p+q,t,r,j,j)
                        *cg2(v,q,t,r,s,q+r)*cg2(u,p,s,q+r,j,j))
    return val


def _slices(sizes):
    result, offset = {}, 0
    for k, size in sizes.items():
        result[k] = slice(offset, offset+size)
        offset += size
    return result, offset


def _right(site, env, target):
    # At a cut after this site w labels a prefix, t a bare suffix. At the
    # preceding cut these become u and s. One common suffix gauge per s is
    # essential for interference between different left spins at fixed mA.
    groups = defaultdict(list)
    for v, entries in site.items():
        for u, w, a in entries:
            for t, r in env.get(w, {}).items():
                for s in _couple(v, t):
                    if target not in _couple(u, s):
                        continue
                    f = (_recouple(u[1], v[1], w[1], t[1], s[1], target[1])
                         * _recouple(u[2], v[2], w[2], t[2], s[2], target[2]))
                    if f:
                        groups[s].append(((t, v), u, r, a, f))
    nxt = defaultdict(dict)
    for s, entries in groups.items():
        rows, height = _slices({k:r.shape[0] for k, _, r, _, _ in entries})
        cols, width = _slices({u:a.shape[0] for _, u, _, a, _ in entries})
        block = np.zeros((height, width))
        for k, u, r, a, f in entries:
            block[rows[k], cols[u]] += f*(r @ a.T)
        if height > width:
            block = np.linalg.qr(block, mode="r")
        for u, sl in cols.items():
            nxt[u][s] = block[:, sl]
    return nxt


def _spectra(env):
    # Left prefix copies are orthonormal. env[u][s].T is the coefficient
    # matrix with the CG coupling u x s -> J stripped off.
    left, right, groups = {}, defaultdict(list), defaultdict(list)
    for u, suffixes in env.items():
        n, a, b, z = u
        left[u] = svdvals(np.vstack(list(suffixes.values())))**2
        for s, r in suffixes.items():
            right[s].append(r)
            for ma in range(-a, a+1, 2):
                f = cg2(a, ma, s[1], 2-ma, 2, 2)
                if f:
                    groups[n, ma, b, z].append((a, s[1], r, f))
    right = {s:svdvals(np.hstack(parts))**2 for s, parts in right.items()}
    # B is a singlet coupling. Different b are orthogonal on both sides
    # and every allowed mB gives the same probabilities within that b.
    highest = defaultdict(list)
    for (n, ma, b, z), entries in groups.items():
        rows, height = _slices({a:r.shape[1] for a, _, r, _ in entries})
        cols, width = _slices({sa:r.shape[0] for _, sa, r, _ in entries})
        block = np.zeros((height, width))
        for a, sa, r, f in entries:
            block[rows[a], cols[sa]] = f*r.T
        weights = svdvals(block)**2 / (b+1)
        for mb in range(-b, b+1, 2):
            highest[n, ma, mb, z].append(weights)
    highest = {k:np.sort(np.concatenate(parts))[::-1] for k, parts in highest.items()}
    for spec in (left, right, highest):
        if not abs(sum(p.sum() for p in spec.values())-1.) <= 1e-10:
            raise ValueError("J spectrum failed normalization")
    return left, right, highest


def analyze(state, target):
    """Return left-average, right-average and pure highest-weight spectra."""
    n = len(state)
    if n not in (8, 10, 12, 14, 16, 20) or target != (n, 2, 0, 2):
        raise ValueError("expected a released A-triplet current")
    env = {target: {_ZERO: np.ones((1, 1))}}
    spectra = {}
    for i in reversed(range(n//2-2, n)):
        env = _right(state[i], env, target)
        if i <= n//2+2:
            spectra[i] = _spectra(env)
    return spectra
