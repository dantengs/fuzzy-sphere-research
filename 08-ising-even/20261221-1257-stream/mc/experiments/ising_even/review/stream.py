"""Independent v4 replay, for externally locked MC and ED only.

stream.py test N
stream.py compare N MC_DIR ED_DIR ABS_NEW_DIR

N=8 requires an external N=7 pass. Do not release reports between sizes.
"""
from itertools import combinations
import math
import os
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path

import balanced
from compare import check, require
import order


METHOD, SEED = 'even-stream-v4', 0xD23A7F51
LD = np.longdouble


def counters(n, ham, trial, anchor, orders):
    # A transition between distinct determinants fixes both removed modes:
    # a single substitution would violate M or X. The nonzero support of H
    # therefore connects exactly the components touched by the pair factors.
    roots = np.flatnonzero(np.any(trial != 0, axis=1))
    edges = ham != 0
    np.fill_diagonal(edges, False)
    depth = shortest_path(csr_matrix(edges), directed=False, unweighted=True,
                          indices=roots).min(axis=0)
    active = np.isfinite(depth)
    # For each spectator determinant the missing orbital sum and the parity
    # of the pair are fixed. Each occupied pair has one nonzero channel.
    spectators = {s for keep, c in zip(active, balanced.determinants(n)) if keep
                  for s in combinations(c, n-2)}
    d, r = int(active.sum()), len(spectators)
    pairs = math.comb(n, 2)
    links = d*pairs
    # v3 allocates a map entry even for an amplitude that cancels. Each
    # active source scatters once per neighbor and once per occupied pair
    # back to itself. Count old X_j and HX_j as separate cache payloads.
    requested = np.unique(np.r_[anchor, orders.ravel()])
    cache = sum(np.count_nonzero(depth <= j)+np.count_nonzero(depth <= j+1)
                for j in requested)
    uses = np.maximum(0, requested[-1]+1-depth[active]).astype(np.int64)
    scatter = uses@(edges[active].sum(axis=1)+pairs)
    actions = int(max(orders[..., 0].max()+1, anchor.max()))
    unique = np.unique(orders.sum(axis=-1)).size
    size = np.dtype(LD).itemsize
    return dict(states=d, rows=r, links=links, actions=actions, unique_orders=unique,
                link_visits=2*links*actions, amplitude_bytes=4*d*size,
                factor_bytes=(d+2*math.comb(2*n, 2))*size+4*(r+1)+8*links,
                moment_bytes=7*unique*size,
                legacy_cache_amplitude_bytes=2*size*cache, legacy_scatter_terms=int(scatter))


def replay(ham, trial, q, shift, anchor, b, orders, weights, x):
    """One long-double two-column recurrence. Use the v2 unequal split."""
    h = csr_matrix(ham)
    r = csr_matrix((LD(shift)*np.eye(len(ham), dtype=LD)-ham)/q)
    m = orders.sum(axis=-1)
    unique = np.unique(m)
    need = set(anchor) | set(unique//3) | set(unique-unique//3)
    powers = {}
    y = trial
    for k in range(max(need)+1):
        if k:
            y = r@y
        if k in need:
            require(y.dtype == LD and np.isfinite(y).all())
            powers[k] = y

    for i, a in enumerate(anchor):
        tri = np.linalg.qr(powers[a].astype(float), mode='r')
        tri *= np.sign(tri.diagonal())[:, None]
        require(b[i, 1, 0] == 0 and (b[i].diagonal() > 0).all())
        check(b[i], np.linalg.inv(tri), 2e-10)
        for j in np.unique(m[i]):
            left, right = powers[j//3], powers[j-j//3]
            # Transform vectors before contraction. H and R commute, so
            # insertion on the right suffices. No production symmetrization.
            exact = []
            for u, v in ((left, right), (left@b[i], right@b[i])):
                exact.extend((u.T@v, u.T@(h@v)))
            mask = m[i] == j
            expected = weights[i][mask, None, None, None]*np.array(exact)
            scale = np.max(abs(expected), axis=(-1, -2), keepdims=True)
            require((abs(x[i][mask]-expected) <= 2e-11*np.maximum(scale, 1e-18)).all())


def audit(mc, ham, trial, q, shift, anchor, b, orders, w, x):
    stages = [mc[key+'_seconds'] for key in
              ('setup', 'action', 'preconditioner', 'contraction')]
    require(all(t >= 0 for t in stages) and sum(stages) <= mc['kernel_seconds'])
    expected = counters(mc['N'], ham, trial, anchor, orders)
    require(all(type(mc['stream'][k]) is int and mc['stream'][k] == value
                for k, value in expected.items()))
    replay(ham, trial, q, shift, anchor, b, orders, w, x)


def test(n):
    order.test(n)
    # At n=2 the two trial determinants span the entire sector. The only
    # spectator is the vacuum, and the legacy support never grows.
    toy = balanced.fock(2, 0.25, 1.25, 0.75)
    stat = counters(2, *toy, np.array([3]), np.array([[[[0, 0], [1, 2]]]]))
    size = np.dtype(LD).itemsize
    require(stat == dict(states=2, rows=1, links=2, actions=3, unique_orders=2,
                         link_visits=12, amplitude_bytes=8*size, factor_bytes=14*size+24,
                         moment_bytes=14*size, legacy_cache_amplitude_bytes=32*size,
                         legacy_scatter_terms=16))
    # Small synthetic comparison against the original dense rank updates
    # and matrix_power audit. Include shared orders, odd/even, and m=0.
    args = 4, 0.25, 1.25, 0.75
    ham, trial = balanced.fock(*args)
    old_h, old_trial = balanced.fock(*args, dense_update=True)
    check(ham, old_h, 0)
    check(trial, old_trial, 0)
    q, shift = 32., 31.
    r = (shift*np.eye(len(ham))-old_h)/q
    anchor = np.array([0, 6])
    m = np.array([[[0, 1, 8], [2, 8, 19]], [[3, 2, 9], [8, 12, 17]]])
    orders = np.stack((m//2, m-m//2), axis=-1)
    weights = (1+np.arange(m.size).reshape(m.shape))/8
    x = np.empty(m.shape+(4, 2, 2))
    b = np.empty((len(anchor), 2, 2))
    for i, a in enumerate(anchor):
        z = np.linalg.matrix_power(r, int(a))@old_trial
        b[i] = np.linalg.inv(np.linalg.cholesky((z.T@z).astype(float)).T)
        for ij in np.ndindex(m.shape[1:]):
            index = (i,)+ij
            v = np.linalg.matrix_power(r, int(m[index]))@old_trial
            g, k = old_trial.T@v, old_trial.T@old_h@v
            x[index] = weights[index]*np.array([g, k, b[i].T@g@b[i], b[i].T@k@b[i]])
        balanced.audit_moments(old_h, old_trial, q, shift, a, b[i], orders[i], weights[i], x[i])
    inputs = ham, trial, q, shift, anchor, b, orders, weights
    replay(*inputs, x)
    for matrix in range(4):
        bad = x.copy()
        bad[0, 1, 1, matrix, 0, 1] += 1e-5
        try:
            replay(*inputs, bad)
        except ValueError:
            continue
        raise AssertionError('altered repeated moment accepted')


if __name__ == '__main__':
    os.umask(0o077)
    np.seterr(divide='raise', invalid='raise', over='raise')
    require(np.finfo(LD).nmant >= 63 and len(sys.argv) in (3, 6))
    n = int(sys.argv[2])
    require(n in (7, 8))
    if len(sys.argv) == 3 and sys.argv[1] == 'test':
        test(n)
    else:
        require(len(sys.argv) == 6 and sys.argv[1] == 'compare')
        mc, ed, out = map(Path, sys.argv[3:])
        require(out.is_absolute())
        out.mkdir(mode=0o700)
        report = order.compare(n, mc, ed, method=METHOD, master=SEED, audit=audit)
        balanced.publish(out, report)
