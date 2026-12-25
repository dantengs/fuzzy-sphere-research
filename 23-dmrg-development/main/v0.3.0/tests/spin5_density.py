"""Optimal invariant one-cut projectors on the actual N10 wavefunctions.

No inference of representation content from near-degenerate singular values.
The highest components are normalized per multiplet (magnetic sum included).
"""
from collections import defaultdict
from functools import lru_cache
from itertools import product

import numpy as np
from scipy.linalg import svd, svdvals

from fsdmrg import ab, verify_reduced as qr
from spin5_intertwine import intertwiners
from spin5_budget import branches


def _rows(state, c):
    # Vectorized half of verify_state._expand. Cache subtrees, not a table
    # of amplitudes over the full system.
    steps = [defaultdict(list) for _ in range(c)]
    for i, site in enumerate(state[:c]):
        for x, blocks in site.items():
            for a, b, mat in blocks:
                steps[i][b].append((a, x[0], mat))

    @lru_cache(None)
    def expand(k, b, ma, mb):
        if k == 0:
            return np.zeros(1, dtype=np.int64), np.ones((1, 1))
        i = k-1
        seg = i % 2
        shift = 4*(i//2)+seg
        parts = []
        for a, n, mat in steps[i][b]:
            for dm in ((1,-1) if n == 1 else (0,)):
                mag = [ma, mb]
                mag[seg] -= dm
                if abs(mag[seg]) > a[1+seg]:
                    continue
                m = mag[seg]
                f = ab.cg2(a[1+seg], m, 1, dm, b[1+seg], m+dm) if dm else 1.
                if f:
                    bits, y = expand(i, a, *mag)
                    code = (1 if dm == 1 else 4) if dm else (5 if n else 0)
                    parts.append((bits | (code << shift), (y @ mat)*f))
        labels = np.unique(np.concatenate([p for p,_ in parts]))
        z = np.zeros((len(labels), parts[0][1].shape[1]))
        for p, y in parts:
            z[np.searchsorted(labels,p)] += y
        return labels, z
    return expand


def prefix(states, target, c, coeff):
    """Yield (bare left q, ascending Fock bits, list of density factors)."""
    nr = len(states)
    env = {(0,r,target,0):{target:np.ones((1,1))} for r in range(nr)}
    for i in reversed(range(c,len(states[0]))):
        env = qr._advance(env,states,i,True,[],False,None,skip_wide=True)
    expansions = [_rows(s,c) for s in states]
    try:
        for q in sorted({k[2] for k in env}):
            inputs = []
            for r, expand in enumerate(expansions):
                if (0,r,q,0) not in env:
                    continue
                p, y = expand(c, q, *q[1:3])
                inputs.append((r,p,y @ env[0,r,q,0][q].T))
            bits = np.unique(np.concatenate([p for _,p,_ in inputs]))
            swaps = sum((bits >> (4*m+1)) & (bits >> (4*m+2)) & 1 for m in range(c//2))
            sign = (1-2*(swaps & 1))[:,None]
            out = [np.zeros((len(bits),inputs[0][2].shape[1])) for _ in range(nr)]
            for r,p,y in inputs:
                idx = np.searchsorted(bits,p)
                for i in range(nr):
                    out[i][idx] += coeff[r,i]*sign[idx]*y
            yield q,bits,out
    finally:
        for expand in expansions:
            expand.cache_clear()


def _spectra(factors, separate):
    nr = len(factors)
    if separate and nr > 1:
        each = [svdvals(y)**2 for y in factors]
    else:
        each = []
    _, s, vh = svd(np.hstack(factors),full_matrices=False)
    # Keep actual loss separately for the two roots in the common basis.
    chunks = np.split(vh,np.cumsum([y.shape[1] for y in factors])[:-1],axis=1)
    weights = np.array([np.sum(v*v,axis=1)*s**2 for v in chunks])
    return weights, each


def patterns_of(orbitals):
    patterns = defaultdict(list)
    for t in product(range(5), repeat=len(orbitals)):
        patterns[sum(t),sum(x*y for x,y in zip(t,orbitals))].append(t)
    return patterns


def channels(inputs, patterns):
    result = defaultdict(lambda: defaultdict(list))
    for t in patterns:
        basis, proj = intertwiners(t)
        slices = {}
        for mu in basis.keys() & inputs.keys():
            bits, factors = inputs[mu]
            where = np.searchsorted(basis[mu], bits)
            keep = where < len(basis[mu])
            keep[keep] = basis[mu][where[keep]] == bits[keep]
            slices[mu] = (where[keep], np.flatnonzero(keep), factors)
        for lam, isos in proj.items():
            for mu in branches(*lam):
                if mu in inputs:
                    dst, src, ys = slices[mu]
                    mat = isos[mu][dst].T
                    result[lam][mu].append([mat @ y[src] for y in ys])
    return {lam:{mu:[np.vstack(p) for p in zip(*parts)] for mu,parts in rows.items()}
            for lam,rows in result.items()}


def invariant(blocks, orbitals, nr):
    """Map SU(2)^2 density factors to exact Spin(5) multiplicity factors.

    For each irrep lambda, sum U^T D_mu U over its AB branches mu. A slot
    missing in D has zero weight. Stack occupations vertically BEFORE any
    SVD to retain all off-diagonal matrix elements at fixed (n,z).
    """
    patterns = patterns_of(orbitals)
    groups = defaultdict(dict)
    ab_spec, g_spec = {}, {}
    each = [dict() for _ in range(nr)]
    for (n,x,y,z),bits,factors in blocks:
        if len(factors)!=nr or np.any(np.diff(bits)<=0):
            raise ValueError("inconsistent multiplicity basis")
        groups[n,z][x,y] = bits,factors
        key = (n,x,y,z)
        ab_spec[key], single = _spectra(factors, True)
        for d,p in zip(each,single):
            d[key] = p

    while groups:
        (n,z), inputs = groups.popitem()
        for (a,b), parts in channels(inputs,patterns[n,z]).items():
            factors = [np.hstack(p) for p in zip(*parts.values())]
            g_spec[n,a,b,z] = _spectra(factors,False)[0]
    for spec in (ab_spec,g_spec):
        if not np.max(abs(sum(a.sum(axis=1) for a in spec.values())-1)) < 1e-10:
            raise ValueError("projected trace mismatch")
    return ab_spec, g_spec, each
