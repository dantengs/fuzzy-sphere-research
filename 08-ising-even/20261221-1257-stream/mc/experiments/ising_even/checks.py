"""Nonphysical N=2,3,4 tests and synthetic statistical identities only."""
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


def poisson(mu, m):
    # Independent recurrence for finite toy sums in tests only.
    p = np.empty(len(m))
    p[0] = np.exp(-mu)
    for j in m[1:]:
        p[j] = p[j-1]*mu/j
    return p


def strata(mix):
    """Conditional probabilities of orders in each of the 16 strata."""
    cdf = np.cumsum(mix)
    left = np.arange(16)[:, None]/16
    spans = np.minimum(cdf, left+1/16)-np.maximum(np.r_[0., cdf[:-1]], left)
    prob = 16*np.maximum(0, spans)
    np.testing.assert_allclose(prob.sum(axis=1), 1, atol=3e-14, rtol=0)
    return prob


def check_proposal(proposal):
    q, offset, r = 6.5, 2.5, 0.6
    m = np.arange(81)
    p = poisson(q, m)
    mix = (3*p+3*poisson(4, m)+poisson(q+1.5*sqrt(q), m)+poisson(2, m))/8
    u = (np.arange(16)+0.5)/16
    orders, weights = proposal(1., q, offset, u)
    np.testing.assert_array_equal(orders, np.searchsorted(np.cumsum(mix), u))
    np.testing.assert_allclose(weights, p[orders]/mix[orders], rtol=2e-14)
    prob = strata(mix)
    f = (p/mix)*r**m
    mu = np.exp(q*(r-1))
    np.testing.assert_allclose((prob@f).mean(), mu, rtol=2e-14)
    var = np.sum(prob@(f*f)-(prob@f)**2)/16**2
    iid = (np.exp(q*(r*r-1))-mu**2)/16
    if not 0 < var < iid:
        raise ArithmeticError("synthetic variance control failed")


def check_tail(proposal):
    # Two transfer eigenvalues 1 and kappa/mu, trial rotated by pi/4.
    # For G01/tr(G) the influence is (p_mu - p_kappa)/Q times
    # z/(1+z)^2, z=exp(kappa-mu). Drop the same factor for both designs.
    # This compares the linearized variance, not realized physical errors.
    mu, nu = 64., 56.
    kappa = nu-1.5*sqrt(nu)
    m = np.arange(241)
    a, b, c, d = [poisson(rate, m) for rate in (mu, nu, 76., kappa)]
    # Geometric bound for the largest-rate tail beyond the finite toy grid.
    if c[-1]*76/(241-76) >= 1e-40:
        raise ArithmeticError("insufficient synthetic order grid")
    old, new = (a+b)/2, (3*a+3*b+c+d)/8
    u = np.r_[2.**-36, (np.arange(16)+0.5)/16, 1-2.**-36]
    orders, weights = proposal(1., mu, mu-nu, u)
    np.testing.assert_array_equal(orders, np.searchsorted(np.cumsum(new), u))
    np.testing.assert_allclose(weights, a[orders]/new[orders], rtol=4e-14)

    def variance(mix):
        f = (a-d)/mix
        prob = strata(mix)
        np.testing.assert_allclose((prob@f).mean(), 0, rtol=0, atol=1e-13)
        return np.sum(prob*(f-(prob@f)[:, None])**2, axis=1)/16**2

    before, after = variance(old), variance(new)
    if not (before[0] > before.sum()/2 and 0 < after.sum() < before.sum()):
        raise ArithmeticError("synthetic low-order variance control failed")


def check_bias(summarize):
    # Exhaust every equally likely set of four independent binary groups.
    # At the population mean G=I and the lowest generalized energy is -1.
    def corrected(x):
        plug = -1/np.mean(x)
        return np.mean([len(x)*plug+(len(x)-1)/np.mean(np.delete(x, i))
                        for i in range(len(x))])

    rows = []
    for x in product([0.75, 1.25], repeat=4):
        g = np.array([np.diag([z, 1.]) for z in x])[:, None]
        k = np.broadcast_to(np.diag([-1., 1.5]), g.shape)
        result = summarize(0., 1., g, k, g, k)
        if result["status"] != "ok":
            raise ArithmeticError("synthetic ratio failed")
        outer = [corrected(np.delete(x, i)) for i in range(4)]
        np.testing.assert_allclose(result["corrected"][6], corrected(x), atol=2e-14, rtol=0)
        np.testing.assert_allclose(np.array(result["corrected_leave_one"])[:, 6],
                                   outer, atol=2e-14, rtol=0)
        np.testing.assert_allclose(result["se"][6], sqrt(3*np.var(outer)),
                                   atol=2e-14, rtol=0)
        rows.append([result["estimate"][6], result["corrected"][6]])
    before, after = np.abs(np.mean(rows, axis=0)+1)
    if not after < 0.1*before:
        raise ArithmeticError("synthetic bias control failed")


def check_stream(fn, measure, rate, regression):
    # A diagonal toy H. Unsorted levels, shared anchors, repeated orders and
    # a final anchor later than every measured order exercise deferred output.
    n, h = 4, .375
    q, shift = rate(n, h, 0.)
    anchor = np.array([9, 0, 9], dtype=np.int64)
    m = np.array([7, 0, 3, 3, 2, 6], dtype=np.int64)
    order = np.stack((m//2, (m+1)//2), axis=-1)
    orders = np.tile(order, (3, 2, 1, 1))
    bases, matrices, timing = measure(fn, n, h, 0., 0., q, shift, orders, anchor)
    energies = h*np.array([-n, 4-n])
    transfer = (shift-energies)/q
    for i, a in enumerate(anchor):
        np.testing.assert_allclose(bases[i], np.diag(transfer**(-a)), atol=2e-13, rtol=2e-13)
        for t, total in enumerate(m):
            g = np.diag(transfer**total)
            gb = np.diag(transfer**(total-2*a))
            for x, expected in zip(matrices, (g, g*energies, gb, gb*energies)):
                np.testing.assert_allclose(x[i, 0, t], expected, atol=2e-13, rtol=2e-13)
                np.testing.assert_array_equal(x[i, 0, t], x[i, 1, t])
    s = timing["stream"]
    ld = np.dtype(np.longdouble).itemsize
    expected = dict(states=7, rows=0, links=0, actions=9, unique_orders=5,
                    amplitude_bytes=4*7*ld, factor_bytes=7*ld+4, moment_bytes=7*5*ld,
                    link_visits=0, legacy_cache_amplitude_bytes=6*4*7*ld,
                    legacy_scatter_terms=0)
    if s != expected:
        raise ArithmeticError("invalid stream counters")
    # Regression checks reject a single altered sample even at tiny scales.
    for basis in (False, True):
        old = bases.copy() if basis else matrices[0]*1e-16
        new = old.copy()
        if not regression(new, old, basis)["passed"]:
            raise ArithmeticError("identical samples rejected")
        new.flat[-1] *= 1.01
        if regression(new, old, basis)["passed"]:
            raise ArithmeticError("altered sample accepted")


def check(fn, measure, rate, solve, proposal, summarize, regression):
    check_proposal(proposal)
    check_tail(proposal)
    check_bias(summarize)
    check_stream(fn, measure, rate, regression)
    h, v0, v1 = 0.625, 2.375, 0.875
    split = np.array([(i, m-i) for m in range(7) for i in range(m+1)
                      for _ in range(2)], dtype=np.int64)
    labels = np.arange(len(split), dtype=np.int64) % 2
    orders = np.array([[m//2, m-m//2] for m in range(7)], dtype=np.int64)
    orders = np.repeat(orders[None, None], 2, axis=0)
    anchor = np.array([0, 3], dtype=np.int64)
    for n in (2, 3, 4):
        args = (n, h, v0, v1, *rate(n, h, v0))
        bases, (g, k, gb, kb), timing = measure(fn, *args, orders, anchor)
        s = timing["stream"]
        if (s["actions"] != 4 or s["unique_orders"] != 7
                or s["links"] != s["states"]*comb(n, 2)
                or s["link_visits"] != 8*s["links"]):
            raise ArithmeticError("invalid factorized action counters")
        if n == 2 and (s["states"], s["rows"], s["legacy_scatter_terms"]) != (2, 1, 16):
            raise ArithmeticError("invalid two-state support")
        ref_g, ref_k = reference(*args, split, labels)
        for raw, balanced, ref in [(g, gb, ref_g), (k, kb, ref_k)]:
            # Each split, averaged over both labels, must give the same
            # conditional answer as the unique floor/ceil split in production.
            expected = ref.reshape(-1, 2, 2, 2).mean(axis=1)
            totals = split[::2].sum(axis=1)
            for t, b in enumerate(bases):
                np.testing.assert_allclose(raw[t, 0, totals], expected, atol=2e-13, rtol=2e-13)
                np.testing.assert_allclose(balanced[t, 0, totals], b.T@expected@b,
                                           atol=5e-13, rtol=5e-13)
                np.testing.assert_allclose(gb[t, 0, 2*anchor[t]], np.eye(2), atol=1e-14, rtol=0)
    # Strongly unequal mode damping in a closed two-dimensional synthetic
    # space. QR must preserve both roots and restore the anchor Gram matrix.
    order = np.full((1, 1, 1, 2), 24, dtype=np.int64)
    args = (2, h, v0, v1, *rate(2, h, v0))
    _, (g, _, gb, kb), _ = measure(fn, *args, order, np.array([24], dtype=np.int64))
    if np.linalg.cond(g.squeeze()) < 1e5:
        raise ArithmeticError("synthetic metric lacks stress")
    np.testing.assert_allclose(gb.squeeze(), np.eye(2), atol=3e-11, rtol=0)
    _, stabilized = solve(gb.squeeze(), kb.squeeze())
    radius = sqrt((2*h)**2+(v1/2)**2)
    np.testing.assert_allclose(stabilized[-3:], [v1/2-radius, v1/2+radius, 2*radius],
                               atol=3e-11, rtol=0)
    m = np.array([[2., 1.], [-3., 4.]])
    g, k = m.T@m, m.T@np.diag([-7., 1.25])@m
    _, fit = solve(g, k)
    np.testing.assert_allclose(fit[-3:], [-7., 1.25, 8.25], rtol=1e-13)
    for x in (0., -1., 1e-10):
        if solve(np.diag([1., x]), k)[1] is not None:
            raise ArithmeticError("invalid metric accepted")
    try:
        measure(fn, *args, orders, anchor-1)
    except ArithmeticError:
        return
    raise ArithmeticError("invalid anchor accepted")
