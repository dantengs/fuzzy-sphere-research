"""Synthetic N=2,3,4 tests only. Direct up/down action, no spectrum."""
from itertools import combinations, product
from math import comb, sqrt

import numpy as np


def reference(n, h, v0, v1, q, shift, orders, labels):
    basis = list(combinations(range(2*n), n))
    index = {ket: k for k, ket in enumerate(basis)}

    # Start from up/down coefficients, independent of the kernel's D_ij.
    trial = np.zeros((len(basis), 2))
    for spins in product([0, 1], repeat=n):
        ket = tuple(2*i+s for i, s in enumerate(spins))
        pol = n-2*sum(spins)
        trial[index[ket]] = [1, (pol**2-n)/(2*sqrt(comb(n, 2)))]
    trial /= sqrt(2**n)
    terms = [((i,), (i ^ 1,), -h) for i in range(2*n)]
    for s in range(2*n-1):
        pairs = [(i, s-i) for i in range(n) if 0 <= s-i < n]
        y = np.array([sqrt(comb(n-1, i)*comb(n-1, j)) for i, j in pairs])
        z = y*np.array([i-j for i, j in pairs])
        u = v0*np.outer(y, y)/(y@y)
        if z@z:
            u += v1*np.outer(z, z)/(z@z)
        for r, (a, b) in enumerate(pairs):
            for t, (i, j) in enumerate(pairs):
                terms.append(((2*i, 2*j+1), (2*b+1, 2*a), u[r, t]))

    def action(x):
        out = np.zeros_like(x)
        for ket, vec in zip(basis, x):
            for remove, add, weight in terms:
                if not set(remove).issubset(ket):
                    continue
                occupied = list(ket)
                for i in remove:
                    weight *= (-1)**occupied.index(i)
                    occupied.remove(i)
                if set(add).intersection(occupied):
                    continue
                for i in add:
                    occupied.append(i)
                    occupied.sort()
                    weight *= (-1)**occupied.index(i)
                out[index[tuple(occupied)]] += weight*vec
        return out

    # Change basis via determinants of occupied one-body rotation minors.
    rotation = np.kron(np.eye(n), np.array([[1, 1], [1, -1]])/sqrt(2))
    transform = np.array([[np.linalg.det(rotation[np.ix_(u, v)])
                           for u in basis] for v in basis])
    minus = np.array([sum(i % 2 for i in ket) for ket in basis])
    cache = []
    x = trial
    for _ in range(int(orders.max())+1):
        hx = action(x)
        cache.append((transform@x, transform@hx))
        x = (shift*x-hx)/q
    g, k = [], []
    for (i, j), label in zip(orders, labels):
        sel = (minus % 4 == 2*label)
        l, hl = (a[sel] for a in cache[i])
        r, hr = (a[sel] for a in cache[j])
        a, b = l.T@r, l.T@hr + hl.T@r
        g.append(a+a.T)
        k.append((b+b.T)/2)
    return np.array(g), np.array(k)


def check(fn, measure, rate, solve):
    h, v0, v1 = 0.625, 2.375, 0.875
    orders = np.repeat(np.array([[0, 0], [0, 1], [3, 1], [2, 4], [4, 2]],
                                dtype=np.int64), 2, axis=0)
    labels = np.arange(len(orders), dtype=np.int64) % 2
    for n in (2, 3, 4):
        args = (n, h, v0, v1, *rate(n, h, v0), orders, labels)
        g, k, _ = measure(fn, *args)
        ref_g, ref_k = reference(*args)
        np.testing.assert_allclose(g, ref_g, atol=2e-13, rtol=2e-13)
        np.testing.assert_allclose(k, ref_k, atol=2e-13, rtol=2e-13)
        np.testing.assert_allclose(g[:2].mean(axis=0), np.eye(2), atol=1e-15)
        np.testing.assert_allclose(k[-4:-2], k[-2:], atol=3e-15, rtol=3e-15)
    m = np.array([[2., 1.], [-3., 4.]])
    g, k = m.T@m, m.T@np.diag([-7., 1.25])@m
    _, fit = solve(g, k)
    np.testing.assert_allclose(fit[-3:], [-7., 1.25, 8.25], rtol=1e-13)
    for x in (0., -1., 1e-10):
        if solve(np.diag([1., x]), k)[1] is not None:
            raise ArithmeticError("invalid metric accepted")
    try:
        measure(fn, 2, h, v0, v1, *rate(2, h, v0), orders, labels+2)
    except ArithmeticError:
        return
    raise ArithmeticError("invalid labels accepted")
